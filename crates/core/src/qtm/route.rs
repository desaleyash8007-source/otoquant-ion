// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! Frame route for non-Pauli events (removed gates, leaks, seeps).
//!
//! A shot's removed gates, leaks and seeps turn the circuit C into another stabilizer circuit C_s. A Pauli frame that skips
//! the same operations gives the correct variation of the record of C_s; the record is exact iff the reference record is a
//! possible noiseless record of C_s (masked frame + reference condition: Ellis, arXiv 2611.26173, Theorem 5; per-pattern
//! references: QuasiStim, arXiv 2610.15975). Two sources of that reference are used here:
//!  * certified: a per-qubit local basis in which every 2Q gate is a CSS gate up to a known Pauli. The all-zero local record
//!    is then possible for EVERY pattern of removed 2Q gates, leaks and seeps; removing a gate also removes its Pauli part,
//!    which goes to the frame. A removed 1Q gate is covered when the qubit is in a product state or is measured next.
//!  * algebraic: otherwise a small linear-algebra test (gauss.rs) tells whether the shared reference is still possible, and
//!    if not which record difference repairs it. Removed gates and leaks; not seeps.
//!  * pattern: otherwise one noiseless tableau run of C_s (kept in a map for single-event patterns).
//!
//! Shots with Pauli errors only take the parity route (parity.rs) when the circuit suits it, otherwise the frame.
//! Collapse-mode measurement crosstalk still uses the per-shot tableau of the parent module.

use super::*;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

mod gauss;
mod parity;
mod rows;
use gauss::{Gauss, Verdict};
use parity::Parity;
use rows::AnyRows;
use std::sync::OnceLock;

// ---------------------------------------------------------------- tableau for any n
/// Column-major stabilizer tableau, any n. Row multiplications are bit-sliced over rows.
#[derive(Clone)]
pub(super) struct WTab {
    n: usize,
    w: usize,
    /// x then z per column: d[2*j*w .. ] = x words, d[(2*j+1)*w ..] = z words. Rows 0..n destabilizers, n..2n stabilizers.
    d: Vec<u64>,
    r: Vec<u64>,
    m: Vec<u64>,
    c1: Vec<u64>,
    c2: Vec<u64>,
    a: Vec<u64>,
}

impl WTab {
    pub(super) fn new(n: usize) -> Self {
        let w = (2 * n).div_ceil(64);
        let mut t = WTab { n, w, d: vec![0; 2 * n * w], r: vec![0; w], m: vec![0; w], c1: vec![0; w], c2: vec![0; w], a: vec![0; w] };
        for i in 0..n {
            t.d[2 * i * w + (i >> 6)] |= 1 << (i & 63);
            let k = n + i;
            t.d[(2 * i + 1) * w + (k >> 6)] |= 1 << (k & 63);
        }
        t
    }
    fn apply(&mut self, p: Prim) {
        let w = self.w;
        match p {
            Prim::H(a) => {
                let (x, z) = self.d[2 * a * w..(2 * a + 2) * w].split_at_mut(w);
                for i in 0..w {
                    self.r[i] ^= x[i] & z[i];
                    std::mem::swap(&mut x[i], &mut z[i]);
                }
            }
            Prim::S(a) => {
                let (x, z) = self.d[2 * a * w..(2 * a + 2) * w].split_at_mut(w);
                for i in 0..w {
                    self.r[i] ^= x[i] & z[i];
                    z[i] ^= x[i];
                }
            }
            Prim::Cx(a, b) => {
                for i in 0..w {
                    let (ia, ib) = (2 * a * w + i, 2 * b * w + i);
                    let (xa, za, xb, zb) = (self.d[ia], self.d[ia + w], self.d[ib], self.d[ib + w]);
                    self.r[i] ^= xa & zb & !(xb ^ za);
                    self.d[ib] = xb ^ xa;
                    self.d[ia + w] = za ^ zb;
                }
            }
        }
    }
    /// Z measurement of `a`; a random outcome is set to `rnd`. Returns (outcome, deterministic).
    pub(super) fn measure_with(&mut self, a: usize, rnd: bool) -> (bool, bool) {
        self.measure_pauli(a, 3, rnd)
    }
    /// Measurement of the Pauli `pc` (1 X, 2 Y, 3 Z) on column `a`.
    fn measure_pauli(&mut self, a: usize, pc: u8, rnd: bool) -> (bool, bool) {
        let (n, w) = (self.n, self.w);
        let mut anti = std::mem::take(&mut self.a);
        for i in 0..w {
            let (x, z) = (self.d[2 * a * w + i], self.d[(2 * a + 1) * w + i]);
            anti[i] = if pc != 1 { x } else { 0 } ^ if pc != 3 { z } else { 0 };
        }
        let o = self.measure_anti(&anti, a, pc, rnd, n, w);
        self.a = anti;
        o
    }
    /// `anti`: rows that anticommute with the measured Pauli.
    fn measure_anti(&mut self, anti: &[u64], a: usize, pc: u8, rnd: bool, n: usize, w: usize) -> (bool, bool) {
        let mut p = usize::MAX;
        for i in (n >> 6)..w {
            let mut v = anti[i];
            if i == n >> 6 {
                v &= !0u64 << (n & 63);
            }
            if v != 0 {
                p = i * 64 + v.trailing_zeros() as usize;
                break;
            }
        }
        if p != usize::MAX {
            let (pw, pb) = (p >> 6, p & 63);
            self.m.copy_from_slice(anti);
            self.m[pw] &= !(1u64 << pb);
            self.c1.iter_mut().for_each(|v| *v = 0);
            self.c2.iter_mut().for_each(|v| *v = 0);
            let q = p - n;
            let (qw, qb) = (q >> 6, q & 63);
            for j in 0..n {
                let (x, z) = self.d[2 * j * w..(2 * j + 2) * w].split_at_mut(w);
                let x1 = (x[pw] >> pb) & 1 == 1;
                let z1 = (z[pw] >> pb) & 1 == 1;
                if x1 || z1 {
                    for i in 0..w {
                        let (x2, z2, m) = (x[i], z[i], self.m[i]);
                        let (pl, mi) = match (x1, z1) {
                            (true, true) => (z2 & !x2, x2 & !z2),
                            (true, false) => (z2 & x2, z2 & !x2),
                            _ => (x2 & !z2, x2 & z2),
                        };
                        let (pl, mi) = (pl & m, mi & m);
                        self.c2[i] ^= self.c1[i] & pl;
                        self.c1[i] ^= pl;
                        self.c2[i] ^= !self.c1[i] & mi;
                        self.c1[i] ^= mi;
                        if x1 {
                            x[i] ^= m;
                        }
                        if z1 {
                            z[i] ^= m;
                        }
                    }
                }
                // row p-n <- old row p ; row p <- the measured Pauli
                x[qw] = (x[qw] & !(1u64 << qb)) | ((x1 as u64) << qb);
                z[qw] = (z[qw] & !(1u64 << qb)) | ((z1 as u64) << qb);
                x[pw] = (x[pw] & !(1u64 << pb)) | (((j == a && pc != 3) as u64) << pb);
                z[pw] = (z[pw] & !(1u64 << pb)) | (((j == a && pc != 1) as u64) << pb);
            }
            let rp = (self.r[pw] >> pb) & 1 == 1;
            for i in 0..w {
                self.r[i] ^= self.c2[i] ^ if rp { self.m[i] } else { 0 };
            }
            self.r[qw] = (self.r[qw] & !(1u64 << qb)) | ((rp as u64) << qb);
            self.r[pw] = (self.r[pw] & !(1u64 << pb)) | ((rnd as u64) << pb);
            return (rnd, false);
        }
        // deterministic: product of the stabilizers i+n over destabilizers i with an X on `a`
        let bit = |v: &[u64], k: usize| (v[k >> 6] >> (k & 63)) & 1;
        self.m.iter_mut().for_each(|v| *v = 0);
        for i in 0..n {
            if bit(anti, i) == 1 {
                self.m[(n + i) >> 6] |= 1 << ((n + i) & 63);
            }
        }
        let prefix = |mut v: u64| {
            for s in [1, 2, 4, 8, 16, 32] {
                v ^= v << s;
            }
            v
        };
        let mut e = 0i64;
        for i in 0..w {
            e += 2 * (self.r[i] & self.m[i]).count_ones() as i64;
        }
        for j in 0..n {
            let (mut cx, mut cz) = (0u64, 0u64);
            for i in n >> 6..w {
                let (x1, z1) = (self.d[2 * j * w + i] & self.m[i], self.d[(2 * j + 1) * w + i] & self.m[i]);
                if x1 | z1 == 0 && cx | cz == 0 {
                    continue;
                }
                let (px, pz) = (prefix(x1) ^ cx, prefix(z1) ^ cz); // inclusive prefix parity
                let (x2, z2) = (px ^ x1, pz ^ z1); // accumulated row before this one
                cx = 0u64.wrapping_sub(px >> 63);
                cz = 0u64.wrapping_sub(pz >> 63);
                let (yy, xx, zz) = (x1 & z1, x1 & !z1, z1 & !x1);
                let pl = (yy & z2 & !x2) | (xx & z2 & x2) | (zz & x2 & !z2);
                let mi = (yy & x2 & !z2) | (xx & z2 & !x2) | (zz & x2 & z2);
                e += pl.count_ones() as i64 - mi.count_ones() as i64;
            }
        }
        (e.rem_euclid(4) == 2, true)
    }
    /// Conjugation by exp(-i pi/4 P), P = (-1)^neg A_a B_b.
    fn rot2(&mut self, a: usize, pa: u8, b: usize, pb: u8, neg: bool) {
        let w = self.w;
        let (ax, az, bx, bz) = (pa != 3, pa != 1, pb != 3, pb != 1);
        let on = |c: bool| 0u64.wrapping_sub(c as u64);
        let (axm, azm, bxm, bzm, s) = (on(ax), on(az), on(bx), on(bz), on(neg));
        // phase of P * row on one qubit: +1 and -1 masks
        let ph = |x1: u64, z1: u64, x2: u64, z2: u64| {
            let (yy, xx, zz) = (x1 & z1, x1 & !z1, z1 & !x1);
            ((yy & z2 & !x2) | (xx & z2 & x2) | (zz & x2 & !z2), (yy & x2 & !z2) | (xx & z2 & !x2) | (zz & x2 & z2))
        };
        let (da, db) = two_mut(&mut self.d, 2 * w, a, b);
        let (xa, za) = da.split_at_mut(w);
        let (xb, zb) = db.split_at_mut(w);
        for i in 0..w {
            let anti = (xa[i] & azm) ^ (za[i] & axm) ^ (xb[i] & bzm) ^ (zb[i] & bxm);
            let (p1, m1) = ph(axm, azm, xa[i], za[i]);
            let (p2, m2) = ph(bxm, bzm, xb[i], zb[i]);
            // exponent e = p1 - m1 + p2 - m2 is odd on `anti`; new row = -i P row, so the sign flips iff e = 3 mod 4
            let (neg1, neg2) = (m1, m2);
            // exactly one of the two qubits contributes on anti rows
            let e3 = (neg1 & !(p2 | m2)) | (neg2 & !(p1 | m1));
            let _ = (p1, p2);
            self.r[i] ^= anti & (e3 ^ s);
            xa[i] ^= anti & axm;
            za[i] ^= anti & azm;
            xb[i] ^= anti & bxm;
            zb[i] ^= anti & bzm;
        }
    }
}

impl Tab for WTab {
    fn app(&mut self, p: Prim) {
        self.apply(p)
    }
    fn meas(&mut self, q: usize, rnd: bool) -> bool {
        self.measure_with(q, rnd).0
    }
}

// ---------------------------------------------------------------- certificate
/// Signed Pauli: (code 1 X, 2 Y, 3 Z; negative sign).
type SP = (u8, bool);

/// i * a * b for two different Paulis.
fn i_mul(a: SP, b: SP) -> SP {
    let (c, neg) = match (a.0, b.0) {
        (1, 3) => (2, false),
        (3, 1) => (2, true),
        (1, 2) => (3, true),
        (2, 1) => (3, false),
        (2, 3) => (1, true),
        (3, 2) => (1, false),
        _ => unreachable!("i_mul on equal Paulis"),
    };
    (c, neg ^ a.1 ^ b.1)
}

/// For one qubit: which local Pauli a physical X / Z reads as.
#[derive(Clone, Copy, Debug)]
struct Loc {
    x: SP,
    z: SP,
}

impl Loc {
    const ID: Loc = Loc { x: (1, false), z: (3, false) };
    fn y(&self) -> SP {
        i_mul(self.x, self.z)
    }
    fn get(&self, p: u8) -> SP {
        match p {
            1 => self.x,
            2 => self.y(),
            _ => self.z,
        }
    }
    /// after the physical 1Q gate g: new(A) = old(g^-1 A g)
    fn prim(&mut self, p: Prim) {
        match p {
            Prim::H(_) => std::mem::swap(&mut self.x, &mut self.z),
            Prim::S(_) => {
                let y = self.y();
                self.x = (y.0, !y.1);
            }
            Prim::Cx(..) => unreachable!(),
        }
    }
    /// after the physical Pauli p
    fn pauli(&mut self, p: u8) {
        if p == 2 || p == 3 {
            self.x.1 = !self.x.1;
        }
        if p == 1 || p == 2 {
            self.z.1 = !self.z.1;
        }
    }
    /// physical Pauli that reads as local code c, with the sign of the reading
    fn find(&self, c: u8) -> SP {
        for p in 1..=3u8 {
            let l = self.get(p);
            if l.0 == c {
                return (p, l.1);
            }
        }
        unreachable!()
    }
}

struct Uf {
    p: Vec<usize>,
    d: Vec<bool>,
}
impl Uf {
    fn find(&mut self, i: usize) -> (usize, bool) {
        let (mut r, mut par) = (i, false);
        while self.p[r] != r {
            par ^= self.d[r];
            r = self.p[r];
        }
        let (mut c, mut cp) = (i, par);
        while self.p[c] != c {
            let (nx, nd) = (self.p[c], self.d[c]);
            self.p[c] = r;
            self.d[c] = cp;
            cp ^= nd;
            c = nx;
        }
        (r, par)
    }
    /// value(a) xor value(b) == diff
    fn join(&mut self, a: usize, b: usize, diff: bool) -> bool {
        let ((ra, pa), (rb, pb)) = (self.find(a), self.find(b));
        if ra == rb {
            return pa ^ pb == diff;
        }
        self.p[ra] = rb;
        self.d[ra] = pa ^ pb ^ diff;
        true
    }
}

const UNCOVERED: (u8, u8) = (255, 255);

pub(super) struct Cert {
    /// reference bit per Measure op, valid for every covered pattern
    kappa: Vec<bool>,
    /// per op: Pauli to put on the frame when the gate is removed; UNCOVERED if not covered
    drop: Vec<(u8, u8)>,
    /// per op, per operand: a reset to |0> just after the op: Some(frame X needed), None = not readable
    pz: Vec<[Option<bool>; 2]>,
}

pub(super) fn certify(circ: &Circuit, lowered: &[Vec<Prim>], em_pauli: &[Option<(u8, u8)>]) -> Option<Cert> {
    let n = circ.n_qubits;
    // pass 1: segments (cut after every measurement and reset) and the start-Paulis each one uses
    let mut seg_of: Vec<usize> = (0..n).collect();
    let mut uses: Vec<Vec<u8>> = vec![vec![3]; n]; // segment starts in a Z eigenstate
    let mut cur = vec![Loc::ID; n];
    let mut pairs: Vec<(usize, u8, usize, u8)> = vec![];
    for (oi, op) in circ.ops.iter().enumerate() {
        match *op {
            Op::Barrier => {}
            Op::G1(_, q) => {
                for &p in &lowered[oi] {
                    cur[q].prim(p);
                }
            }
            Op::Measure(q, _) | Op::Reset(q) => {
                if matches!(op, Op::Measure(..)) {
                    let c = cur[q].z.0;
                    if !uses[seg_of[q]].contains(&c) {
                        uses[seg_of[q]].push(c);
                    }
                }
                seg_of[q] = uses.len();
                uses.push(vec![3]);
                cur[q] = Loc::ID;
            }
            Op::Cx(a, b) => {
                let (pa, pb) = (cur[a].z.0, cur[b].x.0);
                for (q, c) in [(a, pa), (b, pb)] {
                    if !uses[seg_of[q]].contains(&c) {
                        uses[seg_of[q]].push(c);
                    }
                }
                pairs.push((seg_of[a], pa, seg_of[b], pb));
            }
            Op::Zz(..) | Op::Rzz(..) => {
                em_pauli[oi]?;
            }
        }
    }
    if uses.iter().any(|u| u.len() > 2) {
        return None;
    }
    // variable per segment: true if the start-Z reads as local X; the segment's second Pauli reads as the other one
    let mut uf = Uf { p: (0..uses.len()).collect(), d: vec![false; uses.len()] };
    for &(sa, pa, sb, pb) in &pairs {
        // type(p) = value(seg) xor (p != Z); the two types must differ
        if !uf.join(sa, sb, !((pa != 3) ^ (pb != 3))) {
            return None;
        }
    }
    let start = |uf: &mut Uf, s: usize, neg: bool| -> Loc {
        let v = uf.find(s).1;
        let (tz, to) = if v { (1u8, 3u8) } else { (3u8, 1u8) };
        let second = uses[s].get(1).copied().unwrap_or(1);
        let z = (tz, neg);
        if second == 1 { Loc { x: (to, false), z } } else { Loc { x: (2, false), z } }
    };
    // pass 2: signed tracking
    let mut seg_of: Vec<usize> = (0..n).collect();
    let mut next = n;
    let mut loc: Vec<Loc> = (0..n).map(|q| start(&mut uf, q, false)).collect();
    // Some(local Pauli) while the reference qubit is in a product state since its segment start
    let mut fresh: Vec<Option<SP>> = loc.iter().map(|l| Some((l.z.0, false))).collect();
    let mut kappa = vec![];
    let mut drop = vec![(0u8, 0u8); circ.ops.len()];
    let mut before = vec![Loc::ID; circ.ops.len()];
    let mut pz = vec![[None; 2]; circ.ops.len()];
    let read = |l: &Loc| if l.z.0 == 2 { None } else { Some(l.z.1) };
    for (oi, op) in circ.ops.iter().enumerate() {
        match *op {
            Op::Barrier => {}
            Op::G1(_, q) => {
                before[oi] = loc[q];
                let old = loc[q];
                for &p in &lowered[oi] {
                    loc[q].prim(p);
                }
                drop[oi] = match (em_pauli[oi], fresh[q]) {
                    (Some(r), _) => r,
                    (None, Some(f)) => {
                        // physical stabilizer before the gate, read in the frame after it
                        let (a, s) = old.find(f.0);
                        let now = loc[q].get(a);
                        if now.0 == 2 {
                            UNCOVERED
                        } else if now.1 ^ s {
                            (if a == 3 { 1 } else { 3 }, 0)
                        } else {
                            (0, 0)
                        }
                    }
                    _ => UNCOVERED,
                };
                pz[oi][0] = read(&loc[q]);
            }
            Op::Measure(q, _) | Op::Reset(q) => {
                let mut neg = false;
                if matches!(op, Op::Measure(..)) {
                    neg = loc[q].z.1;
                    kappa.push(neg);
                }
                seg_of[q] = next;
                next += 1;
                loc[q] = start(&mut uf, seg_of[q], neg);
                fresh[q] = Some((loc[q].z.0, false));
            }
            Op::Cx(a, b) => {
                let (zc, xt) = (loc[a].z, loc[b].x);
                if zc.0 == 2 || xt.0 == 2 || zc.0 == xt.0 {
                    return None;
                }
                let r = (if xt.1 { 3 } else { 0 }, if zc.1 { 1 } else { 0 });
                loc[a].pauli(r.0);
                loc[b].pauli(r.1);
                drop[oi] = r;
                fresh[a] = None;
                fresh[b] = None;
                pz[oi] = [read(&loc[a]), read(&loc[b])];
            }
            Op::Zz(a, b) | Op::Rzz(_, a, b) => {
                let r = em_pauli[oi]?;
                loc[a].pauli(r.0);
                loc[b].pauli(r.1);
                drop[oi] = r;
                pz[oi] = [read(&loc[a]), read(&loc[b])];
            }
        }
    }
    // pass 3 (backward): 1Q gates followed only by 1Q gates and then a measurement. tail[q] = (later 1Q prims, kappa bit)
    let mut tail: Vec<Option<(Vec<Prim>, bool)>> = vec![None; n];
    let mut mi = kappa.len();
    for (oi, op) in circ.ops.iter().enumerate().rev() {
        match *op {
            Op::Barrier => {}
            Op::Measure(q, _) => {
                mi -= 1;
                tail[q] = Some((vec![], kappa[mi]));
            }
            Op::Reset(q) => tail[q] = None,
            Op::Cx(a, b) | Op::Zz(a, b) | Op::Rzz(_, a, b) => {
                tail[a] = None;
                tail[b] = None;
            }
            Op::G1(_, q) => {
                if let Some((later, k)) = tail[q].as_mut() {
                    if drop[oi] == UNCOVERED {
                        let mut l = before[oi];
                        let mut back = Loc::ID;
                        for &p in later.iter() {
                            l.prim(p);
                            back.prim(p);
                        }
                        if l.z.0 != 2 {
                            // flip the measured Z iff the signs differ: a Pauli here that anticommutes with back(Z)
                            drop[oi] = if l.z.1 ^ *k { (if back.z.0 == 3 { 1 } else { 3 }, 0) } else { (0, 0) };
                        }
                    }
                    let mut v = lowered[oi].clone();
                    v.append(later);
                    *later = v;
                }
            }
        }
    }
    Some(Cert { kappa, drop, pz })
}

// ---------------------------------------------------------------- per-shot actions
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Act {
    /// skip the gate, then put this Pauli pair on the frame
    Drop(u8, u8),
    Pauli(u32, u8),
    /// Paulis on the op's own operand(s)
    Pair(u8, u8),
    /// Pair unless an operand is leaked when the op is reached
    Open(u8, u8),
    Leak(u32),
    /// unmark, reset to |0>, frame X if the flag is set
    Seep(u32, bool),
}

/// (op << 1 | seep) << 32 | qubit for leaks and seeps, qubit = u32::MAX for a removed gate
type Key = Vec<u64>;

pub(super) struct Router {
    pub(super) cert: Option<Cert>,
    kappa: Vec<bool>,
    /// per qubit, op indices of its resets
    resets: Vec<Vec<u32>>,
    single: Mutex<HashMap<u64, Arc<Vec<bool>>>>,
    src: Sources,
    two: Vec<Two>,
    /// saved states for pattern runs, made on first use
    refs: OnceLock<Refs>,
    parity: Option<Parity>,
    /// the parity route row by row: only Pauli noise, few readouts
    rows: Option<AnyRows>,
    /// most shots have a non-Pauli event: one frame for all beats the parity route plus a frame for those shots
    dense: bool,
    gauss: Option<Gauss>,
    /// measurement (by op) whose qubit is never used again before a reset: no new Z gauge needed
    last_use: Vec<bool>,
    /// per 1Q op: number of its run of consecutive 1Q gates on that qubit. Covers of 1Q removals hold for one per run.
    run_id: Vec<u32>,
}

pub(super) struct Stats {
    pub covered: usize,
    pub pattern: usize,
    pub tableau: usize,
}

struct Sampled {
    /// (op, shot, action), sorted by op, order within an op kept
    acts: Vec<(u32, u32, Act)>,
    /// shots that need their own reference
    keys: Vec<(u32, Key)>,
    /// shots resolved by the algebraic test, with the record difference to add to kappa (empty: none)
    shifts: Vec<(u32, Vec<u64>)>,
    /// shots for the parent's per-shot tableau: raw events
    slow: std::collections::BTreeMap<u32, (Vec<(usize, usize, Ev)>, Vec<(usize, usize, u8)>)>,
    stats: Stats,
    /// bit per shot: has a non-Pauli event (or a collapse)
    special: Vec<u64>,
    /// with `log`: Pauli events that went to the parity route
    log: Vec<(u32, u32, Act)>,
}

/// What a block is for.
#[derive(Clone, Copy)]
struct Ask {
    readout: bool,
    parity: bool,
    log: bool,
}

impl Router {
    /// Positive control: pretend a certificate exists where there is none (unsigned drops, any reference); with a real
    /// certificate, forget the Pauli parts of removed gates.
    pub(super) fn spoil(&mut self) {
        let n_ops = self.last_use.len();
        let pz = vec![[Some(false); 2]; n_ops];
        self.cert = Some(Cert { kappa: self.kappa.clone(), drop: vec![(0, 0); n_ops], pz });
    }

    pub(super) fn has_parity(&self) -> bool {
        self.parity.is_some()
    }

    pub(super) fn new(plan: &QtmPlan, use_cert: bool, use_gauss: bool, use_parity: bool) -> Router {
        let circ = &plan.circ;
        let cert = if use_cert { certify(circ, &plan.lowered, &plan.em_pauli) } else { None };
        let kappa = cert.as_ref().map(|c| c.kappa.clone()).unwrap_or_else(|| Refs::new(plan, false).base);
        let parity = if use_parity { Parity::new(plan, &kappa) } else { None };
        let mut resets = vec![vec![]; circ.n_qubits];
        let mut run_id = vec![0u32; circ.ops.len()];
        let mut cur_run: Vec<u32> = (0..circ.n_qubits as u32).collect();
        let mut runs = circ.n_qubits as u32;
        for (oi, op) in circ.ops.iter().enumerate() {
            let cut = match *op {
                Op::G1(_, q) => {
                    run_id[oi] = cur_run[q];
                    vec![]
                }
                Op::Measure(q, _) | Op::Reset(q) => vec![q],
                Op::Cx(a, b) | Op::Zz(a, b) | Op::Rzz(_, a, b) => vec![a, b],
                Op::Barrier => vec![],
            };
            for q in cut {
                cur_run[q] = runs;
                runs += 1;
            }
        }
        let mut last_use = vec![false; circ.ops.len()];
        let mut dead = vec![true; circ.n_qubits];
        for (oi, op) in circ.ops.iter().enumerate().rev() {
            match *op {
                Op::Reset(q) => {
                    resets[q].push(oi as u32);
                    dead[q] = true;
                }
                Op::Measure(q, _) => {
                    last_use[oi] = dead[q];
                    dead[q] = false;
                }
                Op::Barrier => {}
                _ => {
                    let (a, b) = QtmPlan::op_qubits(op);
                    dead[a] = false;
                    if b != usize::MAX {
                        dead[b] = false;
                    }
                }
            }
        }
        resets.iter_mut().for_each(|v| v.reverse());
        let m = &plan.m;
        let paulis = !m.has_leak() && m.p1_emission_ratio <= 0.0 && m.p2_emission_ratio <= 0.0 && !(m.xt_on && m.meas_crosstalk_p > 0.0);
        let rows = parity.as_ref().filter(|p| paulis && !p.cbit.is_empty()).and_then(AnyRows::new);
        Router {
            rows,
            dense: 1.0 - (-Sources::other(plan)).exp() > 0.65,
            cert,
            kappa,
            two: two_of(plan),
            refs: OnceLock::new(),
            parity,
            gauss: use_gauss.then(|| Gauss::new(plan)),
            src: Sources::new(plan),
            run_id,
            resets,
            single: Mutex::new(HashMap::new()),
            last_use,
        }
    }
}

/// State of a noiseless run: the tableau in per-qubit local bases (1Q gates only change the bases, a 2Q gate is one
/// two-qubit rotation), plus the leaked flags.
#[derive(Clone)]
struct Run {
    t: WTab,
    loc: Vec<Loc>,
    leaked: Vec<bool>,
}

#[derive(Clone, Copy)]
enum Two {
    None,
    Cx,
    /// exp(-/+ i pi/4 ZZ); true = +
    Szz(bool),
}

impl Run {
    fn new(n: usize) -> Run {
        Run { t: WTab::new(n), loc: vec![Loc::ID; n], leaked: vec![false; n] }
    }
    fn measure(&mut self, q: usize) -> bool {
        // a random outcome gives the physical record 0
        let (c, neg) = self.loc[q].z;
        self.t.measure_pauli(q, c, neg).0 ^ neg
    }
    fn pz(&mut self, q: usize) {
        if self.measure(q) {
            self.loc[q].pauli(1);
        }
    }
    fn step(&mut self, plan: &QtmPlan, two: Two, oi: usize, here: &[u64], out: &mut Vec<bool>) {
        match plan.circ.ops[oi] {
            Op::Measure(q, _) => out.push(if self.leaked[q] { false } else { self.measure(q) }),
            Op::Reset(q) => {
                self.leaked[q] = false;
                self.pz(q);
            }
            Op::Barrier => {}
            Op::G1(_, q) => {
                if !self.leaked[q] && here.iter().all(|&e| e as u32 != u32::MAX) {
                    for &p in &plan.lowered[oi] {
                        self.loc[q].prim(p);
                    }
                }
            }
            Op::Cx(a, b) | Op::Zz(a, b) | Op::Rzz(_, a, b) => {
                if !self.leaked[a] && !self.leaked[b] && here.iter().all(|&e| e as u32 != u32::MAX) {
                    match two {
                        Two::Cx => {
                            // CX = S_a sqrt(X)_b exp(+i pi/4 Z_a X_b) up to phase
                            let ((pa, na), (pb, nb)) = (self.loc[a].z, self.loc[b].x);
                            self.t.rot2(a, pa, b, pb, !(na ^ nb));
                            self.loc[a].prim(Prim::S(0));
                            for p in [Prim::H(0), Prim::S(0), Prim::H(0)] {
                                self.loc[b].prim(p);
                            }
                        }
                        Two::Szz(plus) => {
                            let ((pa, na), (pb, nb)) = (self.loc[a].z, self.loc[b].z);
                            self.t.rot2(a, pa, b, pb, na ^ nb ^ plus);
                        }
                        Two::None => {
                            if let Some((ra, rb)) = plan.em_pauli[oi] {
                                self.loc[a].pauli(ra);
                                self.loc[b].pauli(rb);
                            }
                        }
                    }
                }
            }
        }
        for &e in here {
            let q = e as u32;
            if q != u32::MAX {
                self.leaked[q as usize] = (e >> 32) & 1 == 0;
                self.pz(q as usize);
            }
        }
    }
}

/// Noiseless runs of the circuit with a pattern of removed gates, leaks and seeps, restarted from saved states.
struct Refs {
    two: Vec<Two>,
    /// (op index, state before that op, record so far), ascending
    saves: Vec<(usize, Run, Vec<bool>)>,
    base: Vec<bool>,
}

fn two_of(plan: &QtmPlan) -> Vec<Two> {
    let ops = &plan.circ.ops;
    ops.iter()
        .enumerate()
        .map(|(oi, op)| match *op {
            Op::Cx(..) => Two::Cx,
            Op::Zz(..) => Two::Szz(false),
            Op::Rzz(..) if plan.em_pauli[oi].is_none() => {
                // an odd number k of quarter turns; lower() pushes one H-CX-H-S-S block per quarter turn
                Two::Szz(plan.lowered[oi].len() / 5 % 4 == 3)
            }
            _ => Two::None,
        })
        .collect()
}

impl Refs {
    fn new(plan: &QtmPlan, saves_wanted: bool) -> Refs {
        let ops = &plan.circ.ops;
        let two = two_of(plan);
        let mut rf = Refs { two, saves: vec![], base: vec![] };
        let mut run = Run::new(plan.circ.n_qubits);
        // at most ~32 MB of saved states, at most one per 16 ops
        let bytes = run.t.d.len() * 8 + 64 * plan.circ.n_qubits + 64;
        let every = (ops.len() / (32_000_000 / bytes).max(1)).max(16);
        let mut out = vec![];
        for oi in 0..ops.len() {
            if saves_wanted && oi % every == 0 {
                rf.saves.push((oi, run.clone(), out.clone()));
            }
            run.step(plan, rf.two[oi], oi, &[], &mut out);
        }
        rf.base = out;
        rf
    }
    /// Record with the pattern applied (random outcomes 0; a leaked readout records false). `key` ascending in op.
    fn run(&self, plan: &QtmPlan, key: &[u64]) -> Vec<bool> {
        if key.is_empty() {
            return self.base.clone();
        }
        let first = (key[0] >> 33) as usize;
        let (from, st, out) = &self.saves[self.saves.partition_point(|e| e.0 <= first) - 1];
        let (mut st, mut out) = (st.clone(), out.clone());
        let mut k = 0;
        for oi in *from..plan.circ.ops.len() {
            let k0 = k;
            while k < key.len() && (key[k] >> 33) as usize == oi {
                k += 1;
            }
            st.step(plan, self.two[oi], oi, &key[k0..k], &mut out);
        }
        out
    }
}

/// ln(u) for u in (0, 1], u a normal f64. Exponent and mantissa split plus the atanh series; relative error below 1e-13.
#[inline(always)]
fn ln01(u: f64) -> f64 {
    let b = u.to_bits();
    // mantissa in [sqrt(1/2), sqrt(2))
    let k = b.wrapping_sub(0x3FE6_A09E_667F_3BCD) as i64 >> 52;
    let f = f64::from_bits(b.wrapping_sub((k as u64) << 52));
    let t = (f - 1.0) / (f + 1.0);
    let q = t * t;
    let mut p = 1.0 / 23.0;
    for c in [21.0, 19.0, 17.0, 15.0, 13.0, 11.0, 9.0, 7.0, 5.0, 3.0, 1.0] {
        p = p * q + 1.0 / c;
    }
    2.0 * t * p + k as f64 * std::f64::consts::LN_2
}

/// Fast random source of the event sampler: buffered words and buffered ln(uniform).
struct Fast {
    g: Gauge,
    w: [u64; 64],
    iw: usize,
    l: [f64; 64],
    il: usize,
}

impl Fast {
    fn new(rng: &mut Rng) -> Fast {
        Fast { g: Gauge::new(rng), w: [0; 64], iw: 64, l: [0.0; 64], il: 64 }
    }
    #[inline(always)]
    fn word(&mut self) -> u64 {
        if self.iw == 64 {
            self.g.fill(&mut self.w);
            self.iw = 0;
        }
        self.iw += 1;
        self.w[self.iw - 1]
    }
    #[inline(always)]
    fn ln_uniform(&mut self) -> f64 {
        if self.il == 64 {
            let mut u = [0u64; 64];
            self.g.fill(&mut u);
            for (l, u) in self.l.iter_mut().zip(u) {
                // (k + 1) / 2^53, k uniform in 0..2^53
                *l = ln01(((u >> 11) + 1) as f64 * (1.0 / (1u64 << 53) as f64));
            }
            self.il = 0;
        }
        self.il += 1;
        self.l[self.il - 1]
    }
    fn occurs(&mut self, p: f64) -> bool {
        p > 0.0 && (p >= 1.0 || ((self.word() >> 11) as f64) * (1.0 / (1u64 << 53) as f64) < p)
    }
}

/// Sparse Bernoulli(p) hits over `items` x `shots` trials, in ascending (item, shot) order: f(item, shot, source).
#[inline(always)]
fn hits(p: f64, items: usize, shots: usize, rng: &mut Fast, mut f: impl FnMut(usize, u32, &mut Fast)) {
    if p <= 0.0 || items == 0 {
        return;
    }
    if p >= 1.0 {
        for i in 0..items {
            (0..shots).for_each(|s| f(i, s as u32, rng));
        }
        return;
    }
    let c = 1.0 / (-p).ln_1p();
    let total = (items * shots) as f64;
    let (mut i, mut s) = (0usize, 0usize);
    loop {
        let g = rng.ln_uniform() * c;
        if g >= total {
            return;
        }
        s += g as usize;
        if s >= shots {
            if s < 4 * shots {
                while s >= shots {
                    s -= shots;
                    i += 1;
                }
            } else {
                i += s / shots;
                s %= shots;
            }
            if i >= items {
                return;
            }
        }
        f(i, s as u32, rng);
        s += 1;
    }
}

/// Walker alias table over at most 64 outcomes, one random word per draw.
struct Choice {
    bits: u32,
    /// (threshold on the low 58 bits, outcome below, outcome above)
    t: Vec<(u64, u8, u8)>,
}

impl Choice {
    fn new(w: &[f64]) -> Choice {
        let n = w.len().next_power_of_two();
        let sum: f64 = w.iter().sum();
        let mut p: Vec<f64> = (0..n).map(|i| w.get(i).map_or(0.0, |v| v / sum * n as f64)).collect();
        let mut t: Vec<(u64, u8, u8)> = (0..n).map(|i| (1u64 << 58, i as u8, i as u8)).collect();
        let (mut lo, mut hi): (Vec<usize>, Vec<usize>) = (0..n).partition(|&i| p[i] < 1.0);
        while let (Some(l), Some(&h)) = (lo.last().copied(), hi.last()) {
            lo.pop();
            t[l] = ((p[l] * (1u64 << 58) as f64) as u64, l as u8, h as u8);
            p[h] -= 1.0 - p[l];
            if p[h] < 1.0 {
                hi.pop();
                lo.push(h);
            }
        }
        // rounding leftovers: an outcome of weight 0 must stay impossible
        for &l in &lo {
            if w.get(l).is_none_or(|&v| v == 0.0) {
                let h = (0..w.len()).max_by(|&a, &b| w[a].total_cmp(&w[b])).unwrap();
                t[l] = (0, l as u8, h as u8);
            }
        }
        Choice { bits: n.trailing_zeros(), t }
    }
    #[inline(always)]
    fn draw(&self, u: u64) -> u8 {
        let (th, a, b) = self.t[(u >> 58) as usize & ((1 << self.bits) - 1)];
        if u & ((1 << 58) - 1) < th { a } else { b }
    }
}

/// Groups of (probability, items) so that one sparse stream covers all items with the same probability.
fn group<T>(it: impl Iterator<Item = (f64, T)>) -> Vec<(f64, Vec<T>)> {
    let mut g: Vec<(f64, Vec<T>)> = vec![];
    for (p, t) in it {
        if p <= 0.0 {
            continue;
        }
        match g.iter_mut().find(|e| e.0 == p) {
            Some(e) => e.1.push(t),
            None => g.push((p, vec![t])),
        }
    }
    g
}

#[derive(Clone, Copy)]
struct Gen {
    op: u32,
    shot: u32,
    q: u32,
    order: u8,
    em: bool,
    pa: u8,
    pb: u8,
}

type Outcome = (bool, u8, u8);

/// Tables of the event sampler.
struct Sources {
    /// (probability, [(op, 0 prep / 1 one-qubit / 2 two-qubit)])
    faults: Vec<(f64, Vec<(u32, u8)>)>,
    c1: Choice,
    out1: Vec<Outcome>,
    c2: Choice,
    out2: Vec<Outcome>,
    twos: Vec<(u32, u32)>,
    /// expected number of events per shot
    mean: f64,
}

impl Sources {
    /// Expected number of non-Pauli events per shot.
    fn other(plan: &QtmPlan) -> f64 {
        let (m, sc) = (&plan.m, Sources::new(plan));
        let em = [m.prep_leak_ratio, m.p1_emission_ratio, m.p2_emission_ratio];
        let share = |w: &[f64; 4]| w[3] / w.iter().sum::<f64>().max(1e-300);
        let faults: f64 = sc.faults.iter().map(|(p, v)| p * v.iter().map(|e| em[e.1 as usize]).sum::<f64>()).sum();
        let sin = if m.idle_after_2q_sin2_p > 0.0 { (m.idle_sin_w[3] * m.idle_sin_theta).sin().powi(2) } else { 0.0 };
        faults + (m.idle_after_2q_linear_p * share(&m.idle_lin_w) + sin) * sc.twos.len() as f64
    }
    fn new(plan: &QtmPlan) -> Sources {
        let (m, ops) = (&plan.m, &plan.circ.ops);
        let table = |er: f64, wp: &[f64], we: &[f64], two: bool| {
            let code = |i: usize| match i + 1 {
                k if !two => (k as u8, 0),
                k if k < 16 => ((k / 4) as u8, (k % 4) as u8),
                k => L2_KEYS[k - 16],
            };
            let mut out = vec![];
            let mut w = vec![];
            for (em, f, v) in [(false, 1.0 - er.clamp(0.0, 1.0), wp), (true, er.clamp(0.0, 1.0), we)] {
                let sum: f64 = v.iter().sum();
                for (i, &x) in v.iter().enumerate() {
                    if x > 0.0 && f > 0.0 {
                        out.push((em, code(i).0, code(i).1));
                        w.push(f * x / sum);
                    }
                }
            }
            if out.is_empty() {
                out.push((false, 0, 0));
                w.push(1.0);
            }
            (Choice::new(&w), out)
        };
        let (c1, out1) = table(m.p1_emission_ratio, &m.w1_pauli, &m.w1_em, false);
        let (c2, out2) = table(m.p2_emission_ratio, &m.w2_pauli, &m.w2_em, true);
        let faults = group(ops.iter().enumerate().map(|(oi, op)| {
            let kind = match op {
                Op::Reset(..) => 0,
                Op::G1(..) => 1,
                _ => 2,
            };
            (plan.loc_p[oi], (oi as u32, kind))
        }));
        let twos: Vec<(u32, u32)> = ops
            .iter()
            .enumerate()
            .filter(|(oi, op)| QtmPlan::op_qubits(op).1 != usize::MAX && !plan.quiet[*oi])
            .flat_map(|(oi, op)| {
                let (a, b) = QtmPlan::op_qubits(op);
                [(oi as u32, a as u32), (oi as u32, b as u32)]
            })
            .collect();
        let mean = faults.iter().map(|(p, v)| p * v.len() as f64).sum::<f64>()
            + (m.idle_after_2q_linear_p + m.idle_after_2q_sin2_p) * twos.len() as f64;
        Sources { faults, c1, out1, c2, out2, twos, mean }
    }
}

/// Stable counting sort of actions by op: keeps each shot's order inside an op.
fn by_op(acts: &[(u32, u32, Act)], n_ops: usize) -> Vec<(u32, u32, Act)> {
    let mut at = vec![0u32; n_ops + 1];
    for e in acts {
        at[e.0 as usize + 1] += 1;
    }
    for i in 0..n_ops {
        at[i + 1] += at[i];
    }
    let mut sorted = vec![(0u32, 0u32, Act::Pauli(0, 0)); acts.len()];
    for e in acts {
        let k = &mut at[e.0 as usize];
        sorted[*k as usize] = *e;
        *k += 1;
    }
    sorted
}

impl QtmPlan {
    /// Expected number of noise events per shot.
    pub(super) fn events_per_shot(&self) -> f64 {
        let m = &*self.m;
        let ms = self.circ.ops.iter().filter(|o| matches!(o, Op::Measure(..))).count();
        let meas = if m.xt_on { self.meas_pairs.len() as f64 } else { ms as f64 * self.circ.n_qubits as f64 };
        Sources::new(self).mean + m.meas_crosstalk_p * meas + m.prep_crosstalk_p * self.prep_pairs.len() as f64
    }

    /// All gate, preparation, idle and collapse events of a block, source by source; a source is ascending in op, and the
    /// sources come in the order in which events of one op act on a shot. Returns the number of sources.
    #[inline(always)]
    fn events(&self, sc: &Sources, shots: usize, rng: &mut Fast, f: &mut impl FnMut(Gen, &mut Fast)) -> usize {
        let m = &*self.m;
        let mut sources = 0;
        for (p, locs) in &sc.faults {
            sources += 1;
            hits(*p, locs.len(), shots, rng, |i, s, rng| {
                let (oi, kind) = locs[i];
                let (em, pa, pb) = match kind {
                    0 => {
                        let leak = rng.occurs(m.prep_leak_ratio);
                        (leak, if leak { 4 } else { 1 }, 0)
                    }
                    1 => sc.out1[sc.c1.draw(rng.word()) as usize],
                    _ => sc.out2[sc.c2.draw(rng.word()) as usize],
                };
                f(Gen { op: oi, shot: s, q: u32::MAX, order: 0, em, pa, pb }, rng);
            });
        }
        // idle after 2Q gates (both operands): linear family, then sin^2 family per axis
        let twos = &sc.twos;
        let idle = |i: usize, s: u32, order: u8, c: u8| Gen { op: twos[i].0, shot: s, q: twos[i].1, order, em: false, pa: c, pb: 0 };
        if m.general_idle() {
            sources += 5;
            let lin = Choice::new(&m.idle_lin_w);
            hits(m.idle_after_2q_linear_p, twos.len(), shots, rng, |i, s, rng| {
                let c = lin.draw(rng.word()) + 1;
                f(idle(i, s, 1, c), rng);
            });
            if m.idle_after_2q_sin2_p > 0.0 {
                for ax in 0..4u8 {
                    let pa = (m.idle_sin_w[ax as usize] * m.idle_sin_theta).sin().powi(2);
                    hits(pa, twos.len(), shots, rng, |i, s, rng| f(idle(i, s, 2 + ax, ax + 1), rng));
                }
            }
        } else {
            for (o, p) in [(1, m.idle_after_2q_linear_p), (2, m.idle_after_2q_sin2_p)] {
                sources += (p > 0.0) as usize;
                hits(p, twos.len(), shots, rng, |i, s, rng| f(idle(i, s, o, 3), rng));
            }
        }
        if m.xt_on && m.meas_crosstalk_p > 0.0 {
            sources += 1;
            let v = &self.meas_pairs;
            hits(m.meas_crosstalk_p, v.len(), shots, rng, |i, s, rng| {
                f(Gen { op: v[i].0, shot: s, q: v[i].1, order: 7, em: false, pa: 9, pb: 0 }, rng)
            });
        }
        sources
    }

    #[inline(always)]
    fn sample_actions(
        &self,
        rt: &Router,
        shots: usize,
        rng: &mut Fast,
        mut direct: Option<(&Parity, &mut [u64], usize)>,
        want_log: bool,
    ) -> Sampled {
        let m = &*self.m;
        let ops = &self.circ.ops;
        // Events in ascending op order per source. Shots with an emission, a leak or a crosstalk collapse are "special": their
        // events are collected first and resolved shot by shot; all other events are Paulis and go straight to `acts`.
        let sc = &rt.src;
        let removes = m.p1_emission_ratio > 0.0 || m.p2_emission_ratio > 0.0; // a gate can be removed (and a leak can seep)
        let collapses = m.xt_on && m.meas_crosstalk_p > 0.0;
        let covered = |special: &[u64]| special.iter().map(|v| v.count_ones() as usize).sum::<usize>();
        if !want_log
            && !removes
            && !collapses
            && !m.has_leak()
            && let Some((par, d, w)) = direct.as_mut()
        {
            // Pauli events only: straight to the parities
            self.events(sc, shots, rng, &mut |e, _| {
                if e.q == u32::MAX { par.fail(d, *w, e.op, e.pa, e.pb, e.shot) } else { par.fail_on(d, *w, ops, e.op, e.q, e.pa, e.shot) }
            });
            let stats = Stats { covered: 0, pattern: 0, tableau: 0 };
            return Sampled {
                acts: vec![],
                keys: vec![],
                shifts: vec![],
                slow: Default::default(),
                stats,
                special: vec![0; shots.div_ceil(64)],
                log: vec![],
            };
        }
        // a leak without a removed gate: idle leak of one qubit, or a leaked preparation
        let leaks = |e: &Gen, rng: &mut Fast| {
            let q = match ops[e.op as usize] {
                Op::Reset(a) if e.q == u32::MAX => a as u32,
                _ => e.q,
            };
            let leak = m.leakage_scale >= 1.0 || rng.occurs(m.leakage_scale);
            if leak { Act::Leak(q) } else { Act::Pauli(q, (rng.word() >> 62) as u8) }
        };
        let mean = 256 + (sc.mean * shots as f64 * 1.2) as usize;
        // shots with an event that is not a Pauli
        let mut special = vec![0u64; shots.div_ceil(64)];
        // with a certificate a leak alone needs no shot-by-shot resolution: the frame loop knows who is leaked when it
        // reaches an event, and what happens to a leaked qubit's own frame never matters
        let lazy = rt.cert.is_some();
        if lazy && !removes && !collapses && direct.is_none() {
            let mut acts: Vec<(u32, u32, Act)> = Vec::with_capacity(mean);
            let any = m.has_leak();
            let sources = self.events(sc, shots, rng, &mut |e, rng| {
                let act = if e.pa == 4 {
                    special[(e.shot >> 6) as usize] |= 1u64 << (e.shot & 63);
                    leaks(&e, rng)
                } else if e.q != u32::MAX {
                    Act::Pauli(e.q, e.pa)
                } else if any {
                    Act::Open(e.pa, e.pb)
                } else {
                    Act::Pair(e.pa, e.pb)
                };
                acts.push((e.op, e.shot, act));
            });
            if sources > 1 {
                acts = by_op(&acts, ops.len());
            }
            let stats = Stats { covered: covered(&special), pattern: 0, tableau: 0 };
            return Sampled { acts, keys: vec![], shifts: vec![], slow: Default::default(), stats, special, log: vec![] };
        }
        // shots that are resolved one by one below
        let mut hard = vec![0u64; shots.div_ceil(64)];
        let mut slow_shot = std::collections::BTreeSet::new();
        let mut evl: Vec<Gen> = Vec::with_capacity(mean);
        let sources = self.events(sc, shots, rng, &mut |e, _| {
            let (i, b) = ((e.shot >> 6) as usize, e.shot & 63);
            special[i] |= ((e.em || e.pa == 4 || e.pb == 4 || e.pa == 9) as u64) << b;
            hard[i] |= ((e.em && !matches!(ops[e.op as usize], Op::Reset(_)) || e.pa == 9) as u64) << b;
            if e.pa == 9 {
                slow_shot.insert(e.shot);
            }
            evl.push(e);
        });
        let mut acts: Vec<(u32, u32, Act)> = Vec::with_capacity(evl.len() + 64);
        let mut log = vec![];
        let mut raw: Vec<(u32, u32, u32, Ev, u32)> = vec![]; // special shots: (shot, op, order, event, idle qubit or u32::MAX)
        if !lazy {
            hard.copy_from_slice(&special);
        }
        for e in &evl {
            let (i, b) = ((e.shot >> 6) as usize, e.shot & 63);
            if (special[i] & !hard[i]) >> b & 1 == 1 {
                if e.pa != 4 && e.pb != 4 {
                    acts.push((e.op, e.shot, if e.q == u32::MAX { Act::Open(e.pa, e.pb) } else { Act::Pauli(e.q, e.pa) }));
                    continue;
                }
                // a leak without a removed gate: idle leak of one qubit, or a leaked preparation
                acts.push((e.op, e.shot, leaks(e, rng)));
            } else if (special[i] >> b) & 1 == 1 {
                raw.push((e.shot, e.op, e.order as u32, Ev { shot: e.shot, emission: e.em, pa: e.pa, pb: e.pb }, e.q));
            } else if let Some((par, d, w)) = direct.as_mut() {
                if e.q == u32::MAX {
                    par.fail(d, *w, e.op, e.pa, e.pb, e.shot)
                } else {
                    par.fail_on(d, *w, ops, e.op, e.q, e.pa, e.shot)
                }
                if want_log {
                    log.push((e.op, e.shot, if e.q == u32::MAX { Act::Pair(e.pa, e.pb) } else { Act::Pauli(e.q, e.pa) }));
                }
            } else {
                acts.push((e.op, e.shot, if e.q == u32::MAX { Act::Pair(e.pa, e.pb) } else { Act::Pauli(e.q, e.pa) }));
            }
        }
        let sorted_already = sources <= 1 && raw.is_empty();
        raw.sort_by_key(|e| (e.0, e.1, e.2));
        let mut keys = vec![];
        let mut shifts = vec![];
        let mut slow: std::collections::BTreeMap<u32, (Vec<(usize, usize, Ev)>, Vec<(usize, usize, u8)>)> = Default::default();
        let mut stats = Stats { covered: covered(&special) - covered(&hard), pattern: 0, tableau: 0 };
        let mut i = 0;
        let mut until: Vec<(u32, u32)> = vec![]; // leaked qubits: (qubit, op of the reset that unleaks it)
        while i < raw.len() {
            let s = raw[i].0;
            let mut j = i;
            while j < raw.len() && raw[j].0 == s {
                j += 1;
            }
            let evs = &raw[i..j];
            i = j;
            if slow_shot.contains(&s) {
                stats.tableau += 1;
                let e = slow.entry(s).or_default();
                for &(_, oi, _, ev, q) in evs {
                    if q == u32::MAX { e.0.push((s as usize, oi as usize, ev)) } else { e.1.push((oi as usize, q as usize, ev.pa)) }
                }
                continue;
            }
            // resolve the shot: follow its leaked qubits through its events, in the order of the per-shot tableau path
            until.clear();
            let a0 = acts.len();
            let mut key: Key = vec![];
            let mut need_ref = rt.cert.is_none();
            let mut dropped_1q: Vec<u32> = vec![];
            let quiet_leaks: std::cell::RefCell<Vec<(u32, u32)>> = Default::default();
            for &(_, oi, _, ev, iq) in evs {
                until.retain(|e| e.1 > oi);
                let leaked = |u: &Vec<(u32, u32)>, q: u32| u.iter().any(|e| e.0 == q);
                let o = oi as usize;
                let leak = |until: &mut Vec<(u32, u32)>, acts: &mut Vec<(u32, u32, Act)>, key: &mut Key, q: u32, rng: &mut Fast| {
                    if m.leakage_scale >= 1.0 || rng.occurs(m.leakage_scale) {
                        let rs = &rt.resets[q as usize];
                        let nx = rs.get(rs.partition_point(|&r| r <= oi)).copied().unwrap_or(u32::MAX);
                        until.retain(|e| e.0 != q);
                        until.push((q, nx));
                        // an isolated qubit (no reset, no gate to another qubit) reads 1 from here on whatever its state;
                        // its leak only matters for the reference if it seeps back
                        if self.isolated[q as usize] {
                            quiet_leaks.borrow_mut().push((q, oi));
                        } else {
                            key.push((oi as u64) << 33 | q as u64);
                        }
                        acts.push((oi, s, Act::Leak(q)));
                    } else {
                        acts.push((oi, s, Act::Pauli(q, (rng.word() >> 62) as u8)));
                    }
                };
                if iq != u32::MAX {
                    if leaked(&until, iq) {
                    } else if ev.pa == 4 {
                        leak(&mut until, &mut acts, &mut key, iq, rng);
                    } else {
                        acts.push((oi, s, Act::Pauli(iq, ev.pa)));
                    }
                    continue;
                }
                if let Op::Reset(q) = ops[o] {
                    if ev.pa == 4 {
                        leak(&mut until, &mut acts, &mut key, q as u32, rng);
                    } else {
                        acts.push((oi, s, Act::Pauli(q as u32, 1)));
                    }
                    continue;
                }
                let (a, b) = Self::op_qubits(&ops[o]);
                let two = b != usize::MAX;
                let legs = [(a as u32, ev.pa), (if two { b as u32 } else { u32::MAX }, ev.pb)];
                let lk = leaked(&until, a as u32) || (two && leaked(&until, b as u32));
                if lk {
                    if ev.emission {
                        let sp = if two { m.p2_seepage_prob } else { m.p1_seepage_prob };
                        for (l, &(q, _)) in legs.iter().enumerate() {
                            if q != u32::MAX && leaked(&until, q) && rng.occurs(sp) {
                                until.retain(|e| e.0 != q);
                                if let Some(i) = quiet_leaks.borrow().iter().rposition(|e| e.0 == q) {
                                    let lo = quiet_leaks.borrow()[i].1;
                                    key.push((lo as u64) << 33 | q as u64);
                                }
                                quiet_leaks.borrow_mut().retain(|e| e.0 != q);
                                key.push(((oi as u64) << 1 | 1) << 32 | q as u64);
                                let sign = rt.cert.as_ref().map(|c| c.pz[o][l]);
                                need_ref |= sign == Some(None);
                                acts.push((oi, s, Act::Seep(q, sign.flatten().unwrap_or(false))));
                                acts.push((oi, s, Act::Pauli(q, (rng.word() >> 62) as u8)));
                            }
                        }
                    }
                    continue;
                }
                if ev.emission {
                    if let Some((ra, rb)) = self.em_pauli[o] {
                        acts.push((oi, s, Act::Drop(ra, rb)));
                    } else {
                        key.push((oi as u64) << 33 | u32::MAX as u64);
                        let mut r = rt.cert.as_ref().map(|c| c.drop[o]).unwrap_or(UNCOVERED);
                        if !two {
                            if dropped_1q.contains(&rt.run_id[o]) {
                                r = UNCOVERED;
                            }
                            dropped_1q.push(rt.run_id[o]);
                        }
                        need_ref |= r == UNCOVERED;
                        acts.push((oi, s, if r == UNCOVERED { Act::Drop(0, 0) } else { Act::Drop(r.0, r.1) }));
                    }
                    for (q, l) in legs {
                        if q != u32::MAX && l == 4 {
                            leak(&mut until, &mut acts, &mut key, q, rng);
                        }
                    }
                }
                for (q, l) in legs {
                    if q != u32::MAX && (1..4).contains(&l) {
                        acts.push((oi, s, Act::Pauli(q, l)));
                    }
                }
            }
            if key.is_empty() {
                continue;
            }
            if need_ref {
                key.sort_by_key(|&e| e >> 33);
                if let Some(d) = self.algebraic(rt, &key, &mut acts[a0..]) {
                    stats.covered += 1;
                    shifts.push((s, d));
                    continue;
                }
                stats.pattern += 1;
                // the pattern run applies the removed gates and resets itself: no certificate Paulis
                for e in &mut acts[a0..] {
                    match &mut e.2 {
                        Act::Drop(x, y) if self.em_pauli[e.0 as usize].is_none() => (*x, *y) = (0, 0),
                        Act::Seep(_, f) => *f = false,
                        _ => {}
                    }
                }
                keys.push((s, key));
            } else {
                stats.covered += 1;
            }
        }
        // stable counting sort by op: keeps each shot's order inside an op
        if !sorted_already {
            acts = by_op(&acts, ops.len());
        }
        Sampled { acts, keys, shifts, slow, stats, special, log }
    }

    /// Algebraic tier for one shot (`key` ascending in op): the record difference to add to kappa, and the frame Paulis of the
    /// removed 1Q gates written into `acts`. None: use the pattern tier.
    fn algebraic(&self, rt: &Router, key: &[u64], acts: &mut [(u32, u32, Act)]) -> Option<Vec<u64>> {
        let ga = rt.gauss.as_ref()?;
        if key.iter().any(|&e| (e >> 32) & 1 == 1) {
            return None; // seep
        }
        let mut gone: Vec<u32> = vec![];
        for &e in key {
            let (oi, q) = ((e >> 33) as u32, e as u32);
            if q == u32::MAX {
                gone.push(oi);
                continue;
            }
            let rs = &rt.resets[q as usize];
            let end = rs.get(rs.partition_point(|&r| r <= oi)).copied().unwrap_or(u32::MAX);
            let tw = &ga.twos[q as usize];
            for &g in &tw[tw.partition_point(|&g| g <= oi)..] {
                if g > end {
                    break;
                }
                match self.em_pauli[g as usize] {
                    None => gone.push(g),
                    Some((0, 0)) => {}
                    Some(_) => return None, // the skipped gate is a Pauli that the frame would have to undo
                }
            }
        }
        gone.sort_unstable();
        gone.dedup();
        let mut gates = Vec::with_capacity(gone.len());
        for &g in &gone {
            gates.push(ga.removed(self, rt.two[g as usize], g as usize)?);
        }
        let d = match ga.judge(self, &gates, &rt.kappa) {
            Verdict::Same => vec![],
            Verdict::Shift(d) => d,
            Verdict::Unknown => return None,
        };
        for e in acts {
            match &mut e.2 {
                Act::Drop(x, y) if self.em_pauli[e.0 as usize].is_none() => {
                    (*x, *y) = (gates[gone.binary_search(&e.0).unwrap()].r, 0);
                }
                _ => {}
            }
        }
        Some(d)
    }

    /// Records of a block straight into their rows; false when this circuit and model need the column form.
    pub(super) fn block_rows(&self, rt: &Router, rng: &mut Rng, packed: bool, out: &mut [u8]) -> bool {
        let (Some(r), Some(p)) = (&rt.rows, &rt.parity) else { return false };
        r.run(self, rt, p, rng, packed, true, out);
        true
    }

    /// Bit-packed records: rec[c * words + (s >> 6)] bit (s & 63).
    pub(super) fn block_frame(&self, rt: &Router, shots: usize, rng: &mut Rng) -> (Vec<u64>, Stats) {
        let (rec, sm) = self.block_inner(rt, shots, rng, Ask { readout: true, parity: true, log: false });
        (rec, sm.stats)
    }

    fn block_inner(&self, rt: &Router, shots: usize, rng: &mut Rng, ask: Ask) -> (Vec<u64>, Sampled) {
        #[cfg(target_arch = "x86_64")]
        if crate::fast_cpu() {
            // SAFETY: the features were just detected
            return unsafe { self.block_avx2(rt, shots, rng, ask) };
        }
        self.block_any::<false>(rt, shots, rng, ask)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,bmi1,bmi2,popcnt")]
    unsafe fn block_avx2(&self, rt: &Router, shots: usize, rng: &mut Rng, ask: Ask) -> (Vec<u64>, Sampled) {
        self.block_any::<true>(rt, shots, rng, ask)
    }

    /// Events that are not tied to a gate: readout and preparation flips, idle and crosstalk Z.
    #[inline(always)]
    fn sides(&self, shots: usize, fast: &mut Fast, readout: bool) -> Side {
        let (n, m, ops) = (self.circ.n_qubits, &*self.m, &self.circ.ops);
        let nm = ops.iter().filter(|o| matches!(o, Op::Measure(..))).count();
        // sparse readout and preparation flips, idle Z before ops: (op, shot, kind)
        let mut fl0: Vec<(u32, u32)> = vec![];
        let mut fl1: Vec<(u32, u32)> = vec![];
        if readout {
            for (p, v) in [(m.p_meas_0, &mut fl0), (m.p_meas_1, &mut fl1)] {
                hits(p, nm, shots, fast, |i, s, _| v.push((i as u32, s)));
            }
        }
        let mut prep: Vec<(u32, u32)> = vec![];
        if m.prep_leak_ratio <= 0.0 && m.p_prep > 0.0 {
            let rs: Vec<u32> = (0..ops.len()).filter(|&o| matches!(ops[o], Op::Reset(..))).map(|o| o as u32).collect();
            hits(m.p_prep, rs.len(), shots, fast, |i, s, _| prep.push((rs[i], s)));
        }
        let mut zev: Vec<(u32, u32, u32)> = vec![]; // Z before the op: (op, qubit, shot)
        for (p, v) in group((0..ops.len()).flat_map(|o| self.idle_before[o].iter().map(move |&(q, p)| (p, (o as u32, q as u32))))) {
            hits(p, v.len(), shots, fast, |i, s, _| zev.push((v[i].0, v[i].1, s)));
        }
        if m.meas_crosstalk_p > 0.0 && !m.xt_on {
            // before the readout of q: Z on every other qubit
            let ms: Vec<(u32, usize)> =
                ops.iter().enumerate().filter_map(|(o, op)| if let Op::Measure(q, _) = *op { Some((o as u32, q)) } else { None }).collect();
            hits(m.meas_crosstalk_p * 0.5, ms.len() * n, shots, fast, |i, s, _| {
                let ((o, q), v) = (ms[i / n], i % n);
                if v != q {
                    zev.push((o, v as u32, s));
                }
            });
        }
        zev.sort_unstable();
        let mut zaf: Vec<(u32, u32, u32)> = vec![]; // Z after a reset
        if m.prep_crosstalk_p > 0.0 {
            let v = &self.prep_pairs;
            hits(m.prep_crosstalk_p * 0.5, v.len(), shots, fast, |i, s, _| zaf.push((v[i].0, v[i].1, s)));
        }
        Side { fl0, fl1, prep, zev, zaf }
    }

    /// The result does not depend on the instruction set: only integer operations on whole words.
    #[inline(always)]
    fn block_any<const BMI: bool>(&self, rt: &Router, shots: usize, rng: &mut Rng, ask: Ask) -> (Vec<u64>, Sampled) {
        let w = shots.div_ceil(64);
        let nm = rt.kappa.len();
        let mut fast = Fast::new(rng);
        let par = if ask.parity && (ask.log || !rt.dense) { rt.parity.as_ref() } else { None };
        let mut d = vec![];
        if par.is_some() {
            d = RECORDS.with(|c| c.take());
            d.clear();
            d.resize((nm + 1) * w, 0); // one more column: the target of the padding in the lists of failing parities
        }
        let sm = self.sample_actions(rt, shots, &mut fast, par.map(|p| (p, &mut d[..], w)), ask.log);
        let Side { fl0, fl1, prep, zev, zaf } = self.sides(shots, &mut fast, ask.readout);

        let mut rec = if let Some(par) = par {
            // shots with a non-Pauli event run in a small frame block of their own
            let mut before = vec![0u32; w + 1];
            for i in 0..w {
                before[i + 1] = before[i] + sm.special[i].count_ones();
            }
            let k = before[w] as usize;
            let on = |s: u32| (sm.special[(s >> 6) as usize] >> (s & 63)) & 1 == 1;
            let small = |s: u32| before[(s >> 6) as usize] + (sm.special[(s >> 6) as usize] & ((1u64 << (s & 63)) - 1)).count_ones();
            let mut side = Side::default();
            for &(o, s) in &prep {
                if on(s) { side.prep.push((o, small(s))) } else { par.fail(&mut d, w, o, 1, 0, s) }
            }
            for &(o, q, s) in &zev {
                if on(s) { side.zev.push((o, q, small(s))) } else { par.fail_z_before(&mut d, w, o, q, s) }
            }
            for &(o, q, s) in &zaf {
                if on(s) { side.zaf.push((o, q, small(s))) } else { par.fail_z_before(&mut d, w, o + 1, q, s) }
            }
            let mut gr = Gauge::new(rng);
            par.solve(&mut d, w, &mut gr);
            if !par.identity {
                let mut e = vec![0u64; nm * w];
                for (mi, &c) in par.cbit.iter().enumerate() {
                    e[c as usize * w..(c as usize + 1) * w].copy_from_slice(&d[mi * w..(mi + 1) * w]);
                }
                d = e;
            }
            if k > 0 {
                let acts: Vec<(u32, u32, Act)> = sm.acts.iter().map(|e| (e.0, small(e.1), e.2)).collect();
                let keys: Vec<(u32, Key)> = sm.keys.iter().map(|e| (small(e.0), e.1.clone())).collect();
                let shifts: Vec<(u32, Vec<u64>)> = sm.shifts.iter().map(|e| (small(e.0), e.1.clone())).collect();
                let wk = k.div_ceil(64);
                let sub = self.frame(rt, k, rng, &mut fast, &acts, &keys, &shifts, &side);
                for c in 0..nm {
                    let (col, from) = (&mut d[c * w..(c + 1) * w], &sub[c * wk..(c + 1) * wk]);
                    for i in 0..w {
                        let mask = sm.special[i];
                        if mask == 0 {
                            continue;
                        }
                        let (o, sh) = ((before[i] >> 6) as usize, before[i] & 63);
                        let mut v = from[o] >> sh;
                        if sh > 0 && o + 1 < wk {
                            v |= from[o + 1] << (64 - sh);
                        }
                        col[i] = (col[i] & !mask) | deposit::<BMI>(v, mask);
                    }
                }
            }
            // flips act on the true bit, at most once per shot
            let mut todo = Vec::with_capacity(fl0.len() + fl1.len());
            for (list, was) in [(&fl0, false), (&fl1, true)] {
                for &(mi, s) in list {
                    let v = &d[par.cbit[mi as usize] as usize * w + (s >> 6) as usize];
                    todo.push(((*v >> (s & 63)) & 1 == 1) == was);
                }
            }
            for (&(mi, s), &t) in fl0.iter().chain(&fl1).zip(&todo) {
                if t {
                    d[par.cbit[mi as usize] as usize * w + (s >> 6) as usize] ^= 1u64 << (s & 63);
                }
            }
            d
        } else {
            self.frame(rt, shots, rng, &mut fast, &sm.acts, &sm.keys, &sm.shifts, &Side { fl0, fl1, prep, zev, zaf })
        };
        for (&s, (evs, idle)) in &sm.slow {
            let row = self.exact_shot(evs, idle, rng);
            let (sw, bm) = ((s >> 6) as usize, 1u64 << (s & 63));
            for (c, &v) in row.iter().enumerate() {
                let r = &mut rec[c * w + sw];
                *r = if v == 1 { *r | bm } else { *r & !bm };
            }
        }
        (rec, sm)
    }

    /// Frame run of a block with resolved actions (sorted by op).
    #[inline(always)]
    fn frame(
        &self,
        rt: &Router,
        shots: usize,
        rng: &mut Rng,
        fast: &mut Fast,
        acts: &[(u32, u32, Act)],
        keys: &[(u32, Key)],
        shifts: &[(u32, Vec<u64>)],
        side: &Side,
    ) -> Vec<u64> {
        let (n, nc, m) = (self.circ.n_qubits, self.circ.n_cbits, &*self.m);
        let ops = &self.circ.ops;
        let w = shots.div_ceil(64);
        let nm = rt.kappa.len();
        let Side { fl0, fl1, prep, zev, zaf } = side;
        // per-shot references of pattern shots, as differences from kappa
        let mut delta = vec![0u64; if keys.is_empty() && shifts.iter().all(|e| e.1.is_empty()) { 0 } else { nm * w }];
        for (s, key) in keys {
            let r = if key.len() == 1 {
                let hit = rt.single.lock().unwrap().get(&key[0]).cloned();
                hit.unwrap_or_else(|| {
                    let r = Arc::new(rt.refs.get_or_init(|| Refs::new(self, true)).run(self, key));
                    rt.single.lock().unwrap().insert(key[0], r.clone());
                    r
                })
            } else {
                Arc::new(rt.refs.get_or_init(|| Refs::new(self, true)).run(self, key))
            };
            let (sw, sb) = ((*s >> 6) as usize, s & 63);
            for mi in 0..nm {
                delta[mi * w + sw] |= ((r[mi] ^ rt.kappa[mi]) as u64) << sb;
            }
        }
        for (s, d) in shifts {
            let (sw, sb) = ((*s >> 6) as usize, s & 63);
            for (i, &v) in d.iter().enumerate() {
                let mut v = v;
                while v != 0 {
                    delta[(i * 64 + v.trailing_zeros() as usize) * w + sw] |= 1u64 << sb;
                    v &= v - 1;
                }
            }
        }
        // shots whose reference is their own: kappa's Pauli bookkeeping does not apply to them
        let mut own = vec![0u64; w];
        for s in keys.iter().map(|e| &e.0).chain(shifts.iter().map(|e| &e.0)) {
            own[(s >> 6) as usize] |= 1u64 << (s & 63);
        }
        let mut sc = SCRATCH.with(|c| c.take());
        let Scratch { x, z, lk } = &mut sc;
        x.clear();
        x.resize(n * w, 0);
        z.resize(n * w, 0);
        lk.clear();
        lk.resize(if m.has_leak() { n * w } else { 0 }, 0);
        let (x, z, lk) = (&mut x[..], &mut z[..], &mut lk[..]);
        let mut gr = Gauge::new(rng);
        gr.fill(z);
        let mut any_lk = vec![false; n];
        let mut open = vec![0u64; w];
        let mut rec = RECORDS.with(|c| c.take());
        rec.clear();
        rec.resize(nc * w, 0);
        let (mut ia, mut i0, mut i1, mut ip, mut iz, mut iw, mut mi) = (0, 0, 0, 0, 0, 0, 0usize);
        let mut saved: Vec<(usize, u64, [bool; 4])> = vec![];
        let flip = |v: &mut [u64], q: usize, s: u32| v[q * w + (s >> 6) as usize] ^= 1u64 << (s & 63);
        for (oi, op) in ops.iter().enumerate() {
            while iz < zev.len() && zev[iz].0 as usize == oi {
                flip(z, zev[iz].1 as usize, zev[iz].2);
                iz += 1;
            }
            let a1 = ia + acts[ia..].iter().take_while(|e| e.0 as usize == oi).count();
            match *op {
                Op::Barrier => {}
                Op::Measure(q, c) => {
                    let k = if rt.kappa[mi] { !0u64 } else { 0 };
                    let out = &mut rec[c * w..(c + 1) * w];
                    for i in 0..w {
                        out[i] = x[q * w + i] ^ k;
                    }
                    if !delta.is_empty() {
                        for i in 0..w {
                            out[i] ^= delta[mi * w + i];
                        }
                    }
                    if any_lk[q] {
                        for i in 0..w {
                            out[i] |= lk[q * w + i];
                        }
                    }
                    // flips act on the true bit, at most once per shot
                    let (s0, s1) = (i0, i1);
                    while i0 < fl0.len() && fl0[i0].0 as usize == mi {
                        i0 += 1;
                    }
                    while i1 < fl1.len() && fl1[i1].0 as usize == mi {
                        i1 += 1;
                    }
                    let t = |out: &[u64], s: u32| (out[(s >> 6) as usize] >> (s & 63)) & 1 == 1;
                    let todo: Vec<u32> = fl0[s0..i0]
                        .iter()
                        .filter(|e| !t(out, e.1))
                        .chain(fl1[s1..i1].iter().filter(|e| t(out, e.1)))
                        .map(|e| e.1)
                        .collect();
                    for s in todo {
                        out[(s >> 6) as usize] ^= 1u64 << (s & 63);
                    }
                    mi += 1;
                    if !rt.last_use[oi] {
                        gr.fill(&mut z[q * w..(q + 1) * w]);
                    }
                }
                Op::Reset(q) => {
                    x[q * w..(q + 1) * w].iter_mut().for_each(|v| *v = 0);
                    gr.fill(&mut z[q * w..(q + 1) * w]);
                    if any_lk[q] {
                        lk[q * w..(q + 1) * w].iter_mut().for_each(|v| *v = 0);
                        any_lk[q] = false;
                    }
                    while ip < prep.len() && prep[ip].0 as usize == oi {
                        flip(x, q, prep[ip].1);
                        ip += 1;
                    }
                    while iw < zaf.len() && zaf[iw].0 as usize == oi {
                        flip(z, zaf[iw].1 as usize, zaf[iw].2);
                        iw += 1;
                    }
                }
                _ => {
                    let (a, b) = Self::op_qubits(op);
                    let qs = [a, if b == usize::MAX { a } else { b }];
                    saved.clear();
                    let get = |v: &[u64], q: usize, i: usize, b: u64| v[q * w + i] & b != 0;
                    for e in &acts[ia..a1] {
                        if let Act::Drop(..) = e.2 {
                            let (i, bm) = ((e.1 >> 6) as usize, 1u64 << (e.1 & 63));
                            saved.push((i, bm, [get(x, qs[0], i, bm), get(z, qs[0], i, bm), get(x, qs[1], i, bm), get(z, qs[1], i, bm)]));
                        }
                    }
                    let prog = &self.simple[oi];
                    // a leaked operand: the partner keeps its frame (a leaked qubit's own frame is never used again)
                    if b != usize::MAX && !prog.is_empty() && (any_lk[a] || any_lk[b]) {
                        for i in 0..w {
                            open[i] = !(lk[a * w + i] | lk[b * w + i]);
                        }
                        if let [g @ (FG::Cx(..) | FG::Szz(..))] = prog[..] {
                            gate_masked(x, z, w, g, &open);
                        } else {
                            let old: Vec<u64> =
                                [&x[a * w..(a + 1) * w], &z[a * w..(a + 1) * w], &x[b * w..(b + 1) * w], &z[b * w..(b + 1) * w]].concat();
                            for &p in prog {
                                gate(x, z, w, p);
                            }
                            for (k, q) in [a, b].into_iter().enumerate() {
                                for i in 0..w {
                                    x[q * w + i] = (x[q * w + i] & open[i]) | (old[2 * k * w + i] & !open[i]);
                                    z[q * w + i] = (z[q * w + i] & open[i]) | (old[(2 * k + 1) * w + i] & !open[i]);
                                }
                            }
                        }
                    } else {
                        for &p in prog {
                            gate(x, z, w, p);
                        }
                    }
                    for &(i, bm, v) in &saved {
                        for (k, &q) in qs.iter().enumerate() {
                            let j = q * w + i;
                            x[j] = if v[2 * k] { x[j] | bm } else { x[j] & !bm };
                            z[j] = if v[2 * k + 1] { z[j] | bm } else { z[j] & !bm };
                        }
                    }
                    // a 2Q gate skipped because of a leaked operand also loses its Pauli part (matters for the partner)
                    if let (Some(ct), true) = (&rt.cert, b != usize::MAX && (any_lk[a] || any_lk[b])) {
                        for (q, p) in [(a, ct.drop[oi].0), (b, ct.drop[oi].1)] {
                            if p == 0 {
                                continue;
                            }
                            for i in 0..w {
                                let l = (lk[a * w + i] | lk[b * w + i]) & !own[i];
                                if p != 3 {
                                    x[q * w + i] ^= l;
                                }
                                if p != 1 {
                                    z[q * w + i] ^= l;
                                }
                            }
                        }
                    }
                }
            }
            for &(_, s, act) in &acts[ia..a1] {
                let act = match act {
                    Act::Open(pa, pb) => {
                        let (a, b) = match *op {
                            Op::Reset(q) => (q, usize::MAX),
                            _ => Self::op_qubits(op),
                        };
                        let on = |q: usize| q != usize::MAX && any_lk[q] && (lk[q * w + (s >> 6) as usize] >> (s & 63)) & 1 == 1;
                        if on(a) || on(b) {
                            continue;
                        }
                        Act::Pair(pa, pb)
                    }
                    a => a,
                };
                let mut pauli = |q: usize, p: u8| {
                    if p == 1 || p == 2 {
                        flip(x, q, s);
                    }
                    if p == 2 || p == 3 {
                        flip(z, q, s);
                    }
                };
                match act {
                    Act::Pauli(q, p) => pauli(q as usize, p),
                    Act::Drop(pa, pb) | Act::Pair(pa, pb) => {
                        let (a, b) = match *op {
                            Op::Reset(q) => (q, usize::MAX),
                            _ => Self::op_qubits(op),
                        };
                        pauli(a, pa);
                        if b != usize::MAX {
                            pauli(b, pb);
                        }
                    }
                    Act::Open(..) => {}
                    Act::Leak(q) | Act::Seep(q, _) => {
                        let j = q as usize * w + (s >> 6) as usize;
                        let bm = 1u64 << (s & 63);
                        x[j] &= !bm;
                        z[j] = (z[j] & !bm) | if fast.word() >> 63 == 1 { bm } else { 0 };
                        if let Act::Seep(_, f) = act {
                            lk[j] &= !bm;
                            if f {
                                x[j] |= bm;
                            }
                        } else {
                            lk[j] |= bm;
                            any_lk[q as usize] = true;
                        }
                    }
                }
            }
            ia = a1;
        }
        SCRATCH.with(|c| c.set(sc));
        rec
    }

    /// Replay every frame-route shot (readout flips off, dense channels must be off) in a tableau with the same removed
    /// gates, leaks, seeps and Paulis, forcing the recorded outcomes. Returns (shots with a non-Pauli event, deterministic
    /// outcomes checked, mismatches).
    pub(super) fn replay(&self, rt: &Router, shots: usize, rng: &mut Rng, parity: bool) -> Result<(usize, usize, usize), String> {
        let m = &*self.m;
        if m.p_prep > 0.0 && m.prep_leak_ratio <= 0.0 || m.idle_round_p > 0.0 || m.meas_crosstalk_p > 0.0 || m.prep_crosstalk_p > 0.0 {
            return Err("replay check: set p_prep, idle rounds and crosstalk to 0".into());
        }
        // the record keeps only the last value of a classical bit
        let mut seen = vec![false; self.circ.n_cbits];
        if self.circ.ops.iter().any(|o| matches!(*o, Op::Measure(_, c) if std::mem::replace(&mut seen[c], true))) {
            return Err("replay check: a classical bit is measured into more than once; give every measurement its own bit".into());
        }
        let (n, w) = (self.circ.n_qubits, shots.div_ceil(64));
        let (rec, mut sm) = self.block_inner(rt, shots, rng, Ask { readout: false, parity, log: parity });
        let logged = std::mem::take(&mut sm.log);
        sm.acts.extend(logged);
        sm.acts.sort_by_key(|e| e.0);
        let mut by: Vec<Vec<(u32, Act)>> = vec![vec![]; shots];
        for &(o, s, a) in &sm.acts {
            by[s as usize].push((o, a));
        }
        let n_resets = self.circ.ops.iter().filter(|o| matches!(o, Op::Reset(_))).count();
        let (mut used, mut det, mut bad) = (0, 0, 0);
        for (s, acts) in by.iter().enumerate() {
            if !parity && !acts.iter().any(|a| !matches!(a.1, Act::Pauli(..) | Act::Pair(..) | Act::Open(..))) {
                continue;
            }
            used += 1;
            // A reset or leak discards the qubit: its slot is swapped for a fresh |0> one, so no unrecorded outcome is kept.
            let n_new = n_resets + acts.iter().filter(|a| matches!(a.1, Act::Leak(_) | Act::Seep(..))).count();
            let mut t = WTab::new(n + n_new);
            let mut at: Vec<usize> = (0..n).collect();
            let mut free = n;
            let map = |p: Prim, at: &[usize]| match p {
                Prim::H(q) => Prim::H(at[q]),
                Prim::S(q) => Prim::S(at[q]),
                Prim::Cx(q, r) => Prim::Cx(at[q], at[r]),
            };
            let mut leaked = vec![false; n];
            let mut k = 0;
            let mut buf = vec![];
            for (oi, op) in self.circ.ops.iter().enumerate() {
                let k0 = k;
                while k < acts.len() && acts[k].0 as usize == oi {
                    k += 1;
                }
                match *op {
                    Op::Barrier => {}
                    Op::Measure(q, c) => {
                        let want = (rec[c * w + (s >> 6)] >> (s & 63)) & 1 == 1;
                        if leaked[q] {
                            det += 1;
                            bad += !want as usize;
                        } else {
                            let (o, d) = t.measure_with(at[q], want);
                            det += d as usize;
                            bad += (o != want) as usize;
                        }
                    }
                    Op::Reset(q) => {
                        leaked[q] = false;
                        at[q] = free;
                        free += 1;
                    }
                    _ => {
                        let (a, b) = Self::op_qubits(op);
                        let skip = leaked[a] || (b != usize::MAX && leaked[b]) || acts[k0..k].iter().any(|e| matches!(e.1, Act::Drop(..)));
                        if !skip {
                            self.lowered[oi].iter().for_each(|&p| t.apply(map(p, &at)));
                        }
                    }
                }
                for &(_, act) in &acts[k0..k] {
                    match act {
                        Act::Drop(..) => {}
                        Act::Pair(pa, pb) | Act::Open(pa, pb) => {
                            let (a, b) = match *op {
                                Op::Reset(q) => (q, 0),
                                _ => Self::op_qubits(op),
                            };
                            if matches!(act, Act::Open(..)) && !matches!(op, Op::Reset(_)) && (leaked[a] || (b != usize::MAX && leaked[b]))
                            {
                                continue;
                            }
                            buf.clear();
                            pauli_prims(a, pa, &mut buf);
                            if pb > 0 {
                                pauli_prims(b, pb, &mut buf);
                            }
                            buf.iter().for_each(|&p| t.apply(map(p, &at)));
                        }
                        Act::Pauli(q, p) => {
                            buf.clear();
                            pauli_prims(q as usize, p, &mut buf);
                            buf.iter().for_each(|&p| t.apply(map(p, &at)));
                        }
                        Act::Leak(q) | Act::Seep(q, _) => {
                            leaked[q as usize] = matches!(act, Act::Leak(_));
                            at[q as usize] = free;
                            free += 1;
                        }
                    }
                }
            }
        }
        Ok((used, det, bad))
    }
}

/// Random words for the Z gauge: four xoshiro256++ generators side by side, seeded from the block's stream.
struct Gauge([[u64; 4]; 4]);

impl Gauge {
    fn new(rng: &mut Rng) -> Gauge {
        let mut s = [[0u64; 4]; 4];
        s.iter_mut().flatten().for_each(|v| *v = rng.next_u64());
        s[0].iter_mut().for_each(|v| *v |= 1); // no all-zero state
        Gauge(s)
    }
    #[inline(always)]
    fn next(&mut self) -> [u64; 4] {
        let s = &mut self.0;
        let mut out = [0u64; 4];
        for k in 0..4 {
            out[k] = s[0][k].wrapping_add(s[3][k]).rotate_left(23).wrapping_add(s[0][k]);
        }
        for k in 0..4 {
            let t = s[1][k] << 17;
            s[2][k] ^= s[0][k];
            s[3][k] ^= s[1][k];
            s[1][k] ^= s[2][k];
            s[0][k] ^= s[3][k];
            s[2][k] ^= t;
            s[3][k] = s[3][k].rotate_left(45);
        }
        out
    }
    #[inline(always)]
    fn fill(&mut self, v: &mut [u64]) {
        let mut it = v.chunks_exact_mut(4);
        for c in &mut it {
            c.copy_from_slice(&self.next());
        }
        let r = it.into_remainder();
        if !r.is_empty() {
            let x = self.next();
            r.copy_from_slice(&x[..r.len()]);
        }
    }
}

/// Shot words transposed side by side.
const LANES: usize = 4;

/// In-place transpose of LANES 64 x 64 bit matrices (bit j of word i <-> bit i of word j).
#[inline(always)]
fn transpose64(a: &mut [[u64; LANES]; 64]) {
    let mut j = 32;
    let mut m = 0x0000_0000_FFFF_FFFFu64;
    while j != 0 {
        let mut k = 0;
        while k < 64 {
            for i in k..k + j {
                let (mut u, mut v) = (a[i], a[i + j]);
                for l in 0..LANES {
                    let t = ((u[l] >> j) ^ v[l]) & m;
                    u[l] ^= t << j;
                    v[l] ^= t;
                }
                (a[i], a[i + j]) = (u, v);
            }
            k += 2 * j;
        }
        j >>= 1;
        m ^= m << j;
    }
}

/// Column-packed records -> one row per shot: bit-packed little-endian (`packed`) or one byte per bit.
pub(super) fn write_rows(rec: &[u64], nc: usize, w: usize, packed: bool, out: &mut [u8]) {
    #[cfg(target_arch = "x86_64")]
    if crate::fast_cpu() {
        // SAFETY: avx2 was just detected
        return unsafe { write_rows_avx2(rec, nc, w, packed, out) };
    }
    write_rows_any(rec, nc, w, packed, out)
}

/// `write_rows_any` with whole rows written in order, 32 bytes at a time.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn write_rows_avx2(rec: &[u64], nc: usize, w: usize, packed: bool, out: &mut [u8]) {
    use std::arch::x86_64::*;
    let stride = if packed { nc.div_ceil(8) } else { nc };
    let groups = nc.div_ceil(64);
    // LANES * 64 shots, `groups` words each
    let mut buf = vec![0u64; LANES * 64 * groups];
    let mut m = [[0u64; LANES]; 64];
    let spread_to = _mm256_setr_epi8(0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3);
    let bit = _mm256_set1_epi64x(0x8040_2010_0804_0201u64 as i64);
    let one = _mm256_set1_epi8(1);
    for (part, s0) in out.chunks_mut(LANES * 64 * stride).zip((0..w).step_by(LANES)) {
        let sn = (w - s0).min(LANES);
        for g in 0..groups {
            for (k, v) in m.iter_mut().enumerate() {
                let c = g * 64 + k;
                *v = [0; LANES];
                if c >= nc {
                    continue;
                }
                let col = &rec[c * w + s0..c * w + s0 + sn];
                if let Ok(col) = <&[u64; LANES]>::try_from(col) {
                    *v = *col;
                } else {
                    v[..sn].copy_from_slice(col);
                }
            }
            transpose64(&mut m);
            for (b, v) in m.iter().enumerate() {
                for (l, &x) in v.iter().enumerate() {
                    buf[(l * 64 + b) * groups + g] = x;
                }
            }
        }
        for (row, words) in part.chunks_exact_mut(stride).zip(buf.chunks_exact(groups)) {
            if packed {
                let mut it = row.chunks_exact_mut(8);
                for (d, v) in (&mut it).zip(words) {
                    d.copy_from_slice(&v.to_le_bytes());
                }
                let tail = it.into_remainder();
                if !tail.is_empty() {
                    let v = words[groups - 1].to_le_bytes();
                    tail.iter_mut().zip(v).for_each(|(d, x)| *d = x);
                }
                continue;
            }
            for (i, d) in row.chunks_mut(32).enumerate() {
                let v = (words[i / 2] >> (32 * (i & 1))) as u32;
                let bytes = _mm256_min_epu8(_mm256_and_si256(_mm256_shuffle_epi8(_mm256_set1_epi32(v as i32), spread_to), bit), one);
                if d.len() == 32 {
                    // SAFETY: d has 32 bytes
                    unsafe { _mm256_storeu_si256(d.as_mut_ptr().cast(), bytes) };
                } else {
                    let mut t = [0u8; 32];
                    // SAFETY: t has 32 bytes
                    unsafe { _mm256_storeu_si256(t.as_mut_ptr().cast(), bytes) };
                    d.iter_mut().zip(t).for_each(|(d, x)| *d = x);
                }
            }
        }
    }
}

#[inline(always)]
fn write_rows_any(rec: &[u64], nc: usize, w: usize, packed: bool, out: &mut [u8]) {
    let stride = if packed { nc.div_ceil(8) } else { nc };
    let shots = out.len() / stride;
    let mut m = [[0u64; LANES]; 64];
    for s0 in (0..w).step_by(LANES) {
        let sn = (w - s0).min(LANES);
        for c0 in (0..nc).step_by(64) {
            let cn = (nc - c0).min(64);
            for (k, v) in m.iter_mut().enumerate() {
                *v = [0; LANES];
                if k < cn {
                    v[..sn].copy_from_slice(&rec[(c0 + k) * w + s0..(c0 + k) * w + s0 + sn]);
                }
            }
            transpose64(&mut m);
            let n = if packed { (stride - c0 / 8).min(8) } else { cn };
            for l in 0..sn {
                let base = (s0 + l) * 64;
                for (b, row) in m.iter().enumerate().take(shots.saturating_sub(base).min(64)) {
                    let v = row[l];
                    let at = (base + b) * stride;
                    if packed {
                        let to = &mut out[at + c0 / 8..at + c0 / 8 + n];
                        if let Ok(to) = <&mut [u8; 8]>::try_from(&mut *to) {
                            *to = v.to_le_bytes();
                        } else {
                            to.copy_from_slice(&v.to_le_bytes()[..n]);
                        }
                        continue;
                    }
                    for (i, d) in out[at + c0..at + c0 + n].chunks_mut(8).enumerate() {
                        // spread 8 bits to 8 bytes
                        let y = (v >> (8 * i)) & 0xFF;
                        let y = (y | (y << 28)) & 0x0000_000F_0000_000F;
                        let y = (y | (y << 14)) & 0x0003_0003_0003_0003;
                        let y = (y | (y << 7)) & 0x0101_0101_0101_0101;
                        d.copy_from_slice(&y.to_le_bytes()[..d.len()]);
                    }
                }
            }
        }
    }
}

/// Sparse events of a block besides the resolved actions: readout flips (readout, shot), preparation flips (reset op, shot),
/// Z before an op and Z after a reset (op, qubit, shot). Ascending in the first entry.
#[derive(Default)]
struct Side {
    fl0: Vec<(u32, u32)>,
    fl1: Vec<(u32, u32)>,
    prep: Vec<(u32, u32)>,
    zev: Vec<(u32, u32, u32)>,
    zaf: Vec<(u32, u32, u32)>,
}

/// The low bits of `v` spread to the set bits of `mask`.
#[inline(always)]
fn deposit<const BMI: bool>(v: u64, mask: u64) -> u64 {
    #[cfg(target_arch = "x86_64")]
    if BMI {
        // SAFETY: BMI is true only in the caller that detected bmi2
        return unsafe { std::arch::x86_64::_pdep_u64(v, mask) };
    }
    let (mut m, mut k, mut o) = (mask, 0, 0);
    while m != 0 {
        o |= ((v >> k) & 1) << m.trailing_zeros();
        m &= m - 1;
        k += 1;
    }
    o
}

/// Work arrays kept per thread, so a block does not pay for fresh memory.
#[derive(Default)]
struct Scratch {
    x: Vec<u64>,
    z: Vec<u64>,
    lk: Vec<u64>,
}

thread_local! {
    static SCRATCH: std::cell::Cell<Scratch> = Default::default();
    static RECORDS: std::cell::Cell<Vec<u64>> = const { std::cell::Cell::new(vec![]) };
}

/// Give a record buffer back for the next block of this thread.
pub(super) fn recycle(rec: Vec<u64>) {
    RECORDS.with(|c| c.set(rec));
}

/// Frame action of an op without its Pauli part.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum FG {
    H(usize),
    /// z ^= x
    S(usize),
    /// x ^= z
    V(usize),
    Cx(usize, usize),
    /// z_a, z_b ^= x_a ^ x_b
    Szz(usize, usize),
}

/// Short frame program for an op: Pauli-equal gates vanish, 1Q Cliffords take at most 2 steps, SZZ is one step.
pub(super) fn simplify(op: &Op, lowered: &[Prim]) -> Vec<FG> {
    let (a, b) = QtmPlan::op_qubits(op);
    if a == usize::MAX {
        return vec![];
    }
    let act = |f: &[FG]| {
        // images of the 4 unit frames (xa, za, xb, zb)
        let mut x = vec![0b0001u64, 0b0100];
        let mut z = vec![0b0010u64, 0b1000];
        for &g in f {
            gate(&mut x, &mut z, 1, g);
        }
        (x, z)
    };
    let loc = |q: usize| (q != a) as usize;
    let want: Vec<FG> = lowered
        .iter()
        .map(|p| match *p {
            Prim::H(q) => FG::H(loc(q)),
            Prim::S(q) => FG::S(loc(q)),
            Prim::Cx(q, r) => FG::Cx(loc(q), loc(r)),
        })
        .collect();
    let target = act(&want);
    let cands: Vec<Vec<FG>> = vec![
        vec![],
        vec![FG::H(0)],
        vec![FG::S(0)],
        vec![FG::V(0)],
        vec![FG::S(0), FG::V(0)],
        vec![FG::V(0), FG::S(0)],
        vec![FG::Cx(0, 1)],
        vec![FG::Szz(0, 1)],
    ];
    let g = |q: usize| if q == 0 { a } else { b };
    let pick = cands.into_iter().find(|c| act(c) == target).unwrap_or(want);
    pick.iter()
        .map(|f| match *f {
            FG::H(q) => FG::H(g(q)),
            FG::S(q) => FG::S(g(q)),
            FG::V(q) => FG::V(g(q)),
            FG::Cx(q, r) => FG::Cx(g(q), g(r)),
            FG::Szz(q, r) => FG::Szz(g(q), g(r)),
        })
        .collect()
}

#[inline(always)]
fn two_mut(v: &mut [u64], w: usize, a: usize, b: usize) -> (&mut [u64], &mut [u64]) {
    if a < b {
        let (l, r) = v.split_at_mut(b * w);
        (&mut l[a * w..(a + 1) * w], &mut r[..w])
    } else {
        let (l, r) = v.split_at_mut(a * w);
        (&mut r[..w], &mut l[b * w..(b + 1) * w])
    }
}

/// Two-qubit step only in the shots of `open`.
#[inline(always)]
fn gate_masked(x: &mut [u64], z: &mut [u64], w: usize, g: FG, open: &[u64]) {
    match g {
        FG::Cx(a, b) => {
            let (xa, xb) = two_mut(x, w, a, b);
            xb.iter_mut().zip(xa.iter()).zip(open).for_each(|((t, c), o)| *t ^= c & o);
            let (za, zb) = two_mut(z, w, a, b);
            za.iter_mut().zip(zb.iter()).zip(open).for_each(|((c, t), o)| *c ^= t & o);
        }
        FG::Szz(a, b) => {
            let (za, zb) = two_mut(z, w, a, b);
            let (xa, xb) = (&x[a * w..(a + 1) * w], &x[b * w..(b + 1) * w]);
            for i in 0..w {
                let t = (xa[i] ^ xb[i]) & open[i];
                za[i] ^= t;
                zb[i] ^= t;
            }
        }
        _ => unreachable!(),
    }
}

#[inline(always)]
fn gate(x: &mut [u64], z: &mut [u64], w: usize, g: FG) {
    match g {
        FG::H(q) => x[q * w..(q + 1) * w].swap_with_slice(&mut z[q * w..(q + 1) * w]),
        FG::S(q) => z[q * w..(q + 1) * w].iter_mut().zip(&x[q * w..(q + 1) * w]).for_each(|(a, b)| *a ^= b),
        FG::V(q) => x[q * w..(q + 1) * w].iter_mut().zip(&z[q * w..(q + 1) * w]).for_each(|(a, b)| *a ^= b),
        FG::Cx(a, b) => {
            let (xa, xb) = two_mut(x, w, a, b);
            xb.iter_mut().zip(xa.iter()).for_each(|(t, c)| *t ^= c);
            let (za, zb) = two_mut(z, w, a, b);
            za.iter_mut().zip(zb.iter()).for_each(|(c, t)| *c ^= t);
        }
        FG::Szz(a, b) => {
            let (za, zb) = two_mut(z, w, a, b);
            let (xa, xb) = (&x[a * w..(a + 1) * w], &x[b * w..(b + 1) * w]);
            for i in 0..w {
                let t = xa[i] ^ xb[i];
                za[i] ^= t;
                zb[i] ^= t;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::Rng as _;

    /// The local-basis run must give the record of the plain tableau (random outcomes 0), also for patterns.
    #[test]
    fn run_equals_tableau() {
        use crate::circuit::parse_qasm;
        let mut g = rng::stream(44, 0, 0);
        for case in 0..400 {
            let n = 2 + case % 6;
            let mut q = format!("OPENQASM 2.0;\nqreg q[{n}];\ncreg c[200];\n");
            let mut nc = 0;
            for _ in 0..60 {
                let a = g.random_range(0..n);
                let b = (a + 1 + g.random_range(0..n - 1)) % n;
                let names = ["h", "s", "sdg", "x", "y", "z", "rx(pi/2)", "ry(pi/2)", "ry(-pi/2)", "rz(pi)"];
                match g.random_range(0..10) {
                    0..4 => q += &format!("{} q[{a}];\n", names[g.random_range(0..names.len())]),
                    4 | 5 => q += &format!("cx q[{a}],q[{b}];\n"),
                    6 | 7 => q += &format!("rzz({}*pi/2) q[{a}],q[{b}];\n", g.random_range(0..4)),
                    8 => {
                        q += &format!("measure q[{a}] -> c[{nc}];\n");
                        nc += 1;
                    }
                    _ => q += &format!("reset q[{a}];\n"),
                }
            }
            for a in 0..n {
                q += &format!("measure q[{a}] -> c[{}];\n", nc + a);
            }
            let c = parse_qasm(&q).unwrap();
            let m = QtmModel::default();
            let plan = QtmPlan::new(&c, &m).unwrap();
            let rf = Refs::new(&plan, true);
            // both are valid records but may differ in the choice of random branch only if the choice rule differs: it does not
            assert_eq!(rf.base, plan.refbits, "case {case}\n{q}");
            // a removed gate = the circuit without that gate
            let gates: Vec<usize> =
                (0..c.ops.len()).filter(|&o| !matches!(c.ops[o], Op::Measure(..) | Op::Reset(_) | Op::Barrier)).collect();
            let o = gates[g.random_range(0..gates.len())];
            let mut c2 = c.clone();
            c2.ops.remove(o);
            assert_eq!(
                rf.run(&plan, &[(o as u64) << 33 | u32::MAX as u64]),
                crate::frame::reference_sample(&c2).unwrap(),
                "case {case} op {o}"
            );
        }
    }

    /// Rows against columns with the same errors: every parity is equal; without a free readout the records are equal bit for bit,
    /// readout flips included. 1 to 9 blocks of 64 readouts; wrong rows (another seed) are told apart.
    #[test]
    fn rows_equal_columns() {
        use crate::circuit::parse_qasm;
        let mut g = rng::stream(48, 0, 0);
        let (mut whole, mut partly, mut told, mut wide) = (0, 0, 0, [0; 5]);
        for case in 0..240 {
            let n = 2 + case % 7;
            let len = [30, 500, 1200, 3500][case / 7 % 4];
            let (mut ops, mut nc, mut back) = (String::new(), 0, vec![]);
            // every third circuit is run forwards and backwards, so nothing in it is random
            let mirror = case % 3 == 0;
            for _ in 0..len {
                let a = g.random_range(0..n);
                let b = (a + 1 + g.random_range(0..n - 1)) % n;
                let (names, inv) = (["h", "s", "sdg", "x", "ry(pi/2)", "ry(-pi/2)"], ["h", "sdg", "s", "x", "ry(-pi/2)", "ry(pi/2)"]);
                match g.random_range(0..10) {
                    0..4 => {
                        let k = g.random_range(0..names.len());
                        ops += &format!("{} q[{a}];\n", names[k]);
                        back.push(format!("{} q[{a}];\n", inv[k]));
                    }
                    4 | 5 => {
                        ops += &format!("cx q[{a}],q[{b}];\n");
                        back.push(format!("cx q[{a}],q[{b}];\n"));
                    }
                    6 => {
                        ops += &format!("rzz(pi/2) q[{a}],q[{b}];\n");
                        back.push(format!("rzz(-pi/2) q[{a}],q[{b}];\n"));
                    }
                    7 | 8 if !mirror => {
                        ops += &format!("measure q[{a}] -> c[{nc}];\n");
                        nc += 1;
                    }
                    9 if !mirror => ops += &format!("reset q[{a}];\n"),
                    _ => {}
                }
            }
            if mirror {
                back.iter().rev().for_each(|l| ops += l);
            }
            // classical bits in another order than the readouts
            for a in 0..n {
                ops += &format!("measure q[{a}] -> c[{}];\n", nc + n - 1 - a);
            }
            nc += n;
            let c = parse_qasm(&format!("OPENQASM 2.0;\nqreg q[{n}];\ncreg c[{nc}];\n{ops}")).unwrap();
            let m = QtmModel::from_json(r#"{"p1":0.01,"p2":0.03,"p1_emission_ratio":0,"p2_emission_ratio":0,"p_meas_0":0.02,"p_meas_1":0.05,"p_prep":0.02,"idle_after_2q_linear_p":0.01,"idle_round_p":0.01,"prep_crosstalk_p":0.01}"#).unwrap();
            let plan = QtmPlan::new(&c, &m).unwrap();
            let rt = Router::new(&plan, true, true, true);
            let Some(par) = &rt.parity else { continue };
            let Some(rows) = &rt.rows else {
                assert!(nc > 512, "case {case}");
                wide[4] += 1;
                continue;
            };
            wide[[1, 2, 4, 8].iter().position(|&k| nc <= 64 * k).unwrap()] += 1;
            let shots = [4096, 777, 64, 1][case % 4];
            let none_free = par.rel.iter().all(|r| r.is_some());
            for readout in [false, true] {
                let run = |seed: u64| {
                    let mut u = vec![9u8; shots * nc];
                    rows.run(&plan, &rt, par, &mut rng::stream(seed, 1, 11), false, readout, &mut u);
                    u
                };
                let u = run(5);
                let mut pk = vec![9u8; shots * nc.div_ceil(8)];
                rows.run(&plan, &rt, par, &mut rng::stream(5, 1, 11), true, readout, &mut pk);
                let (rec, _) = plan.block_inner(&rt, shots, &mut rng::stream(5, 1, 11), Ask { readout, parity: true, log: false });
                let w = shots.div_ceil(64);
                let col = |s: usize, c: usize| ((rec[c * w + (s >> 6)] >> (s & 63)) & 1) as u8;
                for s in 0..shots {
                    for c in 0..nc {
                        assert_eq!((pk[s * nc.div_ceil(8) + c / 8] >> (c % 8)) & 1, u[s * nc + c]);
                    }
                    for c in nc..nc.next_multiple_of(8) {
                        assert_eq!((pk[s * nc.div_ceil(8) + c / 8] >> (c % 8)) & 1, 0);
                    }
                }
                if none_free {
                    whole += 1;
                    (0..shots).for_each(|s| (0..nc).for_each(|c| assert_eq!(u[s * nc + c], col(s, c), "case {case} shot {s} bit {c}")));
                } else if !readout {
                    partly += 1;
                    let other = run(6);
                    let mut differs = false;
                    for (k, r) in par.rel.iter().enumerate() {
                        let Some((_, deps)) = r else { continue };
                        let all: Vec<usize> = deps.iter().map(|&j| j as usize).chain([k]).map(|j| par.cbit[j] as usize).collect();
                        for s in 0..shots {
                            let v = |f: &dyn Fn(usize) -> u8| all.iter().fold(0, |a, &c| a ^ f(c));
                            assert_eq!(v(&|c| u[s * nc + c]), v(&|c| col(s, c)), "case {case} shot {s} parity {k}");
                            differs |= v(&|c| other[s * nc + c]) != v(&|c| col(s, c));
                        }
                    }
                    told += differs as usize;
                }
            }
        }
        println!("whole {whole} partly {partly} told apart {told} widths {wide:?}");
        assert!(whole > 60 && partly > 60 && told * 2 > partly && wide.iter().all(|&v| v > 5), "{whole} {partly} {told} {wide:?}");
    }

    /// Parity route: free readouts are those the tableau calls random, replay finds no mismatch, and a damaged table is caught.
    #[test]
    fn parity_route_replay_and_control() {
        use crate::circuit::parse_qasm;
        let mut g = rng::stream(47, 0, 0);
        let (mut routed, mut checked, mut caught, mut hidden) = (0, 0, 0, 0);
        for case in 0..300 {
            let n = 2 + case % 6;
            let (mut ops, mut nc) = (String::new(), 0);
            for _ in 0..60 {
                let a = g.random_range(0..n);
                let b = (a + 1 + g.random_range(0..n - 1)) % n;
                let names = ["h", "s", "sdg", "x", "y", "z", "rx(pi/2)", "ry(pi/2)", "ry(-pi/2)", "rz(pi)"];
                match g.random_range(0..10) {
                    0..4 => ops += &format!("{} q[{a}];\n", names[g.random_range(0..names.len())]),
                    4 | 5 => ops += &format!("cx q[{a}],q[{b}];\n"),
                    6 | 7 => ops += &format!("rzz({}*pi/2) q[{a}],q[{b}];\n", g.random_range(0..4)),
                    8 => {
                        ops += &format!("measure q[{a}] -> c[{nc}];\n");
                        nc += 1;
                    }
                    _ => ops += &format!("reset q[{a}];\n"),
                }
            }
            for a in 0..n {
                ops += &format!("measure q[{a}] -> c[{}];\n", nc + a);
            }
            let c = parse_qasm(&format!("OPENQASM 2.0;\nqreg q[{n}];\ncreg c[{}];\n{ops}", nc + n)).unwrap();
            let m = QtmModel::from_json(r#"{"p1":0.05,"p2":0.05,"p1_emission_ratio":0.0,"p2_emission_ratio":0.0}"#).unwrap();
            let plan = QtmPlan::new(&c, &m).unwrap();
            let mut rt = Router::new(&plan, true, true, true);
            let Some(p) = &rt.parity else { continue };
            routed += 1;
            let free: Vec<bool> = p.rel.iter().map(|r| r.is_none()).collect();
            let random: Vec<bool> = crate::frame::reference_with_determinism(&c).unwrap().iter().map(|e| !e.1).collect();
            // the helper fixes the hidden outcome of a reset to 0, so with resets it may call a random readout fixed, never the reverse
            assert!(free.iter().zip(&random).all(|(&f, &r)| f || !r), "case {case}");
            if !ops.contains("reset") {
                assert_eq!(free, random, "case {case}");
            }
            // number of independent random bits in noiseless frame-route records (affine rank over 1024 shots)
            let m0 = QtmModel::from_json(r#"{"p1":0.0,"p2":0.0}"#).unwrap();
            let p0 = QtmPlan::new(&c, &m0).unwrap();
            let r0 = Router::new(&p0, true, true, false);
            let (rec, _) = p0.block_frame(&r0, 1024, &mut g);
            let mut rows: Vec<Vec<u64>> = std::iter::once(vec![u64::MAX; 16]).chain(rec.chunks(16).map(|c| c.to_vec())).collect();
            let mut rank = 0;
            for bit in 0..1024 {
                let Some(k) = (rank..rows.len()).find(|&k| (rows[k][bit / 64] >> (bit % 64)) & 1 == 1) else { continue };
                rows.swap(rank, k);
                let piv = rows[rank].clone();
                for r in rows.iter_mut().skip(rank + 1).filter(|r| (r[bit / 64] >> (bit % 64)) & 1 == 1) {
                    r.iter_mut().zip(&piv).for_each(|(x, y)| *x ^= y);
                }
                rank += 1;
            }
            assert_eq!(rank, 1 + free.iter().filter(|&&f| f).count(), "case {case}");
            if free != random {
                hidden += 1;
            }
            let r = plan.replay(&rt, 256, &mut g, true).unwrap();
            assert_eq!(r.2, 0, "case {case}");
            checked += r.1;
            rt.parity.as_mut().unwrap().spoil();
            caught += (plan.replay(&rt, 256, &mut g, true).unwrap().2 > 0) as usize;
        }
        assert!(routed > 290 && checked > 100_000 && caught > 250 && hidden > 0, "{routed} {checked} {caught} {hidden}");
        println!("{routed} circuits, {checked} outcomes, damaged table caught {caught}, reset cases {hidden}");
    }

    #[test]
    fn ln_and_choice_tables() {
        let mut g = rng::stream(46, 0, 0);
        for k in 0..200_000u64 {
            let u = if k < 60 {
                (1u64 << k.min(53)) as f64 / (1u64 << 53) as f64
            } else {
                ((g.next_u64() >> (11 + k % 40)) + 1) as f64 / (1u64 << 53) as f64
            };
            let (a, b) = (ln01(u), u.ln());
            assert!((a - b).abs() <= 1e-13 * b.abs().max(1e-3), "{u} {a} {b}");
        }
        // alias table: exact outcome probabilities
        for w in [vec![1.0], vec![0.2, 0.3, 0.5], vec![0.0, 1.0, 0.0, 0.0, 3.0], (1..40).map(|i| (i % 5) as f64).collect::<Vec<_>>()] {
            let c = Choice::new(&w);
            let n = c.t.len();
            let mut p = vec![0.0; n];
            for &(th, a, b) in &c.t {
                let f = th as f64 / (1u64 << 58) as f64;
                p[a as usize] += f / n as f64;
                p[b as usize] += (1.0 - f) / n as f64;
            }
            let sum: f64 = w.iter().sum();
            for (i, &x) in p.iter().enumerate() {
                let want = w.get(i).map_or(0.0, |v| v / sum);
                assert!((x - want).abs() < 1e-12 && (want > 0.0 || x == 0.0), "{w:?} {i} {x} {want}");
            }
        }
    }

    #[test]
    fn rows_match_columns() {
        let mut g = rng::stream(45, 0, 0);
        for (nc, shots) in
            [(1, 1), (7, 65), (8, 64), (56, 130), (64, 64), (65, 200), (385, 100), (70, 500), (131, 333), (33, 4096), (97, 257)]
        {
            let w = usize::div_ceil(shots, 64);
            let rec: Vec<u64> = (0..nc * w).map(|_| g.next_u64()).collect();
            let mut u = vec![0u8; shots * nc];
            let mut p = vec![0u8; shots * usize::div_ceil(nc, 8)];
            write_rows(&rec, nc, w, false, &mut u);
            write_rows(&rec, nc, w, true, &mut p);
            let (mut u2, mut p2) = (vec![7u8; u.len()], vec![7u8; p.len()]);
            write_rows_any(&rec, nc, w, false, &mut u2);
            write_rows_any(&rec, nc, w, true, &mut p2);
            assert!(u == u2 && p == p2);
            for s in 0..shots {
                for c in 0..nc {
                    let b = (rec[c * w + (s >> 6)] >> (s & 63)) & 1;
                    assert_eq!(u[s * nc + c] as u64, b);
                    assert_eq!((p[s * usize::div_ceil(nc, 8) + c / 8] >> (c % 8)) as u64 & 1, b);
                }
            }
        }
    }

    #[test]
    fn wtab_equals_tableau() {
        let mut g = rng::stream(43, 0, 0);
        for case in 0..200 {
            let n = 1 + (case * 7) % 90;
            let mut a = Tableau::new(n);
            let mut b = WTab::new(n);
            for _ in 0..(12 * n) {
                let q = g.random_range(0..n);
                if g.random_range(0..10) < 7 {
                    let t = g.random_range(0..n);
                    let p = match g.random_range(0..3) {
                        0 => Prim::H(q),
                        1 => Prim::S(q),
                        _ if t != q => Prim::Cx(q, t),
                        _ => Prim::H(q),
                    };
                    a.apply(p);
                    b.apply(p);
                } else {
                    let rb = g.random_range(0..2) == 1;
                    assert_eq!(a.measure_with(q, rb), b.measure_with(q, rb), "case {case} n {n}");
                }
            }
        }
    }
}
