// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! Algebraic test of the shared reference record for a pattern of removed gates and leaks (no tableau run per shot).
//!
//! A removed Clifford gate g is g followed by g^-1 = R * product of quarter turns (1 + i s P)/sqrt(2), with Paulis R, P. R goes
//! to the frame. Write the circuit with deferred measurement (every readout copies to its own record slot, every reset swaps in a
//! fresh slot) and push every P to the end: E_k. The amplitude of record r in the modified circuit is then
//!     sum over subsets S of the turns of  prod_{k in S} (i s_k)  <r| prod E_k |psi>.
//! With psi the final stabilizer state (group G), <r| E_S |psi> is either orthogonal to <r|psi> or a multiple i^c of it; the latter
//! iff E_S is in (Z's on records) * G. These S form a GF(2) space N on which the terms are v(S) = i^q(S), q a Z4-valued quadratic
//! form, so |sum|^2 = |N| * sum of v over the radical, and v is a +-1 character there. Hence:
//!   * r stays possible iff v = +1 on the radical (always true when the signatures of the E_k are independent);
//!   * otherwise r + d works for every d in the record differences of the original circuit with d . a(y) = [v(y) = -1], where a(y)
//!     are the record Z's of radical element y.
//!
//! A leaked qubit is discarded: its later 2Q gates are removed, and the record is a sum of non-negative terms over the Paulis
//! that discard it, so the identity term alone is a sufficient condition. Seeps are left to the pattern tier.

use super::*;
use std::sync::OnceLock;

/// i^ph * tensor product of X, Y, Z (Y where both bits are set).
#[derive(Clone)]
struct Pauli {
    x: Vec<u64>,
    z: Vec<u64>,
    ph: u8,
}

impl Pauli {
    fn one(w: usize) -> Pauli {
        Pauli { x: vec![0; w], z: vec![0; w], ph: 0 }
    }
    /// self = l * self
    fn lmul(&mut self, l: &Pauli) {
        let mut e = (self.ph + l.ph) as i64;
        for i in 0..self.x.len() {
            let (x1, z1, x2, z2) = (l.x[i], l.z[i], self.x[i], self.z[i]);
            let (yy, xx, zz) = (x1 & z1, x1 & !z1, z1 & !x1);
            let pl = (yy & z2 & !x2) | (xx & z2 & x2) | (zz & x2 & !z2);
            let mi = (yy & x2 & !z2) | (xx & z2 & !x2) | (zz & x2 & z2);
            e += pl.count_ones() as i64 - mi.count_ones() as i64;
            self.x[i] = x1 ^ x2;
            self.z[i] = z1 ^ z2;
        }
        self.ph = e.rem_euclid(4) as u8;
    }
    fn anti(&self, o: &Pauli) -> bool {
        let mut p = 0u64;
        for i in 0..self.x.len() {
            p ^= (self.x[i] & o.z[i]) ^ (self.z[i] & o.x[i]);
        }
        p.count_ones() & 1 == 1
    }
    fn conj(&mut self, p: Prim) {
        let bit = |v: &[u64], q: usize| (v[q >> 6] >> (q & 63)) & 1;
        match p {
            Prim::H(q) => {
                let (x, z) = (bit(&self.x, q), bit(&self.z, q));
                self.ph ^= ((x & z) << 1) as u8;
                self.x[q >> 6] ^= (x ^ z) << (q & 63);
                self.z[q >> 6] ^= (x ^ z) << (q & 63);
            }
            Prim::S(q) => {
                let (x, z) = (bit(&self.x, q), bit(&self.z, q));
                self.ph ^= ((x & z) << 1) as u8;
                self.z[q >> 6] ^= x << (q & 63);
            }
            Prim::Cx(a, b) => {
                let (xa, za, xb, zb) = (bit(&self.x, a), bit(&self.z, a), bit(&self.x, b), bit(&self.z, b));
                self.ph ^= ((xa & zb & (xb ^ za ^ 1)) << 1) as u8;
                self.x[b >> 6] ^= xa << (b & 63);
                self.z[a >> 6] ^= zb << (a & 63);
            }
        }
    }
}

struct Turn {
    e: Pauli,
    /// product of stabilizers of the final state that reduces e
    g: Pauli,
    /// coefficient -i instead of +i
    neg: bool,
    /// linear hash of the reduced e without its record Z's: independent hashes prove independent signatures
    sig: u128,
}

/// One removed gate: Pauli for the frame and the quarter turns.
pub(super) struct Removed {
    pub(super) r: u8,
    turns: Vec<Turn>,
}

struct Final {
    w: usize,
    n: usize,
    nm: usize,
    flat: Vec<Prim>,
    /// per op: position in `flat` after it, slots of its operands
    pos: Vec<(usize, [usize; 2])>,
    /// echelon form of the stabilizers of the final state, record Z columns ignored: (row, pivot is a z column, pivot slot)
    rows: Vec<(Pauli, bool, usize)>,
    hash: Vec<[u128; 2]>,
}

pub(super) struct Gauss {
    fin: OnceLock<Option<Final>>,
    removed: Vec<OnceLock<Removed>>,
    /// per qubit: its 2Q ops
    pub(super) twos: Vec<Vec<u32>>,
}

/// Quarter turns (Pauli code, coefficient -i) and the Pauli R with R * turns * g = 1 up to phase, for a 1Q Clifford g.
fn undo(g: &[Prim]) -> (Vec<(u8, bool)>, u8) {
    // images of X and Z under conjugation by g
    let image = |code: u8| -> SP {
        let mut p = Pauli { x: vec![(code != 3) as u64], z: vec![(code != 1) as u64], ph: 0 };
        for &q in g {
            p.conj(match q {
                Prim::H(_) => Prim::H(0),
                Prim::S(_) => Prim::S(0),
                Prim::Cx(..) => unreachable!(),
            });
        }
        (
            if p.z[0] == 0 {
                1
            } else if p.x[0] == 0 {
                3
            } else {
                2
            },
            p.ph == 2,
        )
    };
    let turn = |a: SP, t: (u8, bool)| if a.0 == t.0 { a } else { i_mul(t, a) };
    let (ix, iz) = (image(1), image(3));
    let single: Vec<(u8, bool)> = (1..=3).flat_map(|c| [(c, false), (c, true)]).collect();
    let mut tries: Vec<Vec<(u8, bool)>> = vec![vec![]];
    tries.extend(single.iter().map(|&t| vec![t]));
    tries.extend(single.iter().flat_map(|&t| single.iter().map(move |&u| vec![t, u])));
    for ts in tries {
        let (x, z) = ts.iter().fold((ix, iz), |(x, z), &t| (turn(x, t), turn(z, t)));
        if x.0 == 1 && z.0 == 3 {
            // the Pauli that flips the wrong signs
            let r = match (x.1, z.1) {
                (false, false) => 0,
                (false, true) => 1,
                (true, true) => 2,
                (true, false) => 3,
            };
            return (ts, r);
        }
    }
    unreachable!("every 1Q Clifford is a Pauli times at most two quarter turns")
}

/// Largest deferred-measurement circuit handled (slots); beyond it the pattern tier is used.
const MAX_SLOTS: usize = 4096;

impl Final {
    fn new(plan: &QtmPlan) -> Option<Final> {
        let ops = &plan.circ.ops;
        let n = plan.circ.n_qubits;
        let nm = ops.iter().filter(|o| matches!(o, Op::Measure(..))).count();
        let slots = n + nm + ops.iter().filter(|o| matches!(o, Op::Reset(_))).count();
        if slots > MAX_SLOTS {
            return None;
        }
        let mut at: Vec<usize> = (0..n).collect();
        let (mut rec, mut fresh) = (n, n + nm);
        let mut flat = vec![];
        let mut pos = vec![];
        for (oi, op) in ops.iter().enumerate() {
            let mut sl = [0; 2];
            match *op {
                Op::Barrier => {}
                Op::Measure(q, _) => {
                    flat.push(Prim::Cx(at[q], rec));
                    rec += 1;
                }
                Op::Reset(q) => {
                    at[q] = fresh;
                    fresh += 1;
                }
                _ => {
                    let (a, b) = QtmPlan::op_qubits(op);
                    sl = [at[a], if b == usize::MAX { 0 } else { at[b] }];
                    flat.extend(plan.lowered[oi].iter().map(|&p| match p {
                        Prim::H(q) => Prim::H(at[q]),
                        Prim::S(q) => Prim::S(at[q]),
                        Prim::Cx(q, r) => Prim::Cx(at[q], at[r]),
                    }));
                }
            }
            pos.push((flat.len(), sl));
        }
        let mut t = WTab::new(slots);
        flat.iter().for_each(|&p| t.apply(p));
        let w = slots.div_ceil(64);
        // fixed odd-looking column hashes (splitmix64)
        let mut st = 0x1234_5678_9abc_def0u64;
        let mut word = || {
            st = st.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut v = st;
            v = (v ^ (v >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            v = (v ^ (v >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            v ^ (v >> 31)
        };
        let mut col = || (word() as u128) << 64 | word() as u128;
        let hash = (0..slots).map(|_| [col(), col()]).collect();
        let mut fin = Final { w, n, nm, flat, pos, rows: vec![], hash };
        for i in slots..2 * slots {
            let (iw, ib) = (i >> 6, i & 63);
            let mut p = Pauli::one(w);
            for j in 0..slots {
                p.x[j >> 6] |= ((t.d[2 * j * t.w + iw] >> ib) & 1) << (j & 63);
                p.z[j >> 6] |= ((t.d[(2 * j + 1) * t.w + iw] >> ib) & 1) << (j & 63);
            }
            p.ph = (((t.r[iw] >> ib) & 1) << 1) as u8;
            fin.reduce(&mut p, None);
            if let Some((isz, k)) = fin.pivot(&p) {
                fin.rows.push((p, isz, k));
            }
        }
        Some(fin)
    }
    fn z_mask(&self, i: usize) -> u64 {
        // ones on slots that are not records
        let mut m = !0u64;
        let (a, b) = (self.n.max(i * 64), (self.n + self.nm).min(i * 64 + 64));
        if a < b {
            let len = b - a;
            let ones = if len == 64 { !0 } else { (1u64 << len) - 1 };
            m &= !(ones << (a - i * 64));
        }
        m
    }
    fn pivot(&self, p: &Pauli) -> Option<(bool, usize)> {
        for i in 0..self.w {
            if p.x[i] != 0 {
                return Some((false, i * 64 + p.x[i].trailing_zeros() as usize));
            }
        }
        for i in 0..self.w {
            let v = p.z[i] & self.z_mask(i);
            if v != 0 {
                return Some((true, i * 64 + v.trailing_zeros() as usize));
            }
        }
        None
    }
    fn reduce(&self, p: &mut Pauli, mut used: Option<&mut Pauli>) {
        for (row, isz, k) in &self.rows {
            let v = if *isz { &p.z } else { &p.x };
            if (v[k >> 6] >> (k & 63)) & 1 == 1 {
                p.lmul(row);
                if let Some(u) = used.as_deref_mut() {
                    u.lmul(row);
                }
            }
        }
    }
    fn turn(&self, oi: usize, legs: &[(usize, u8)], neg: bool) -> Turn {
        let mut e = Pauli::one(self.w);
        for &(q, c) in legs {
            e.x[q >> 6] |= ((c != 3) as u64) << (q & 63);
            e.z[q >> 6] |= ((c != 1) as u64) << (q & 63);
        }
        for &p in &self.flat[self.pos[oi].0..] {
            e.conj(p);
        }
        let (mut r, mut g) = (e.clone(), Pauli::one(self.w));
        self.reduce(&mut r, Some(&mut g));
        let mut sig = 0;
        for i in 0..self.w {
            for (mut v, k) in [(r.x[i], 0), (r.z[i] & self.z_mask(i), 1)] {
                while v != 0 {
                    sig ^= self.hash[i * 64 + v.trailing_zeros() as usize][k];
                    v &= v - 1;
                }
            }
        }
        Turn { e, g, neg, sig }
    }
}

fn bits(mut m: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if m == 0 {
            return None;
        }
        let k = m.trailing_zeros() as usize;
        m &= m - 1;
        Some(k)
    })
}

/// Adds `v` (made of the inputs `ids`) to an echelon basis; returns the dependent combination if it reduces to zero.
fn insert(basis: &mut Vec<(u128, u128)>, mut v: u128, mut ids: u128) -> Option<u128> {
    for &(b, i) in basis.iter() {
        if v & (b & b.wrapping_neg()) != 0 {
            v ^= b;
            ids ^= i;
        }
    }
    if v == 0 {
        return Some(ids);
    }
    basis.push((v, ids));
    None
}

pub(super) enum Verdict {
    /// the shared reference is possible
    Same,
    /// add this record difference (bit per Measure op)
    Shift(Vec<u64>),
    Unknown,
}

impl Gauss {
    pub(super) fn new(plan: &QtmPlan) -> Gauss {
        let ops = &plan.circ.ops;
        let mut twos = vec![vec![]; plan.circ.n_qubits];
        for (oi, op) in ops.iter().enumerate() {
            if let Op::Cx(a, b) | Op::Zz(a, b) | Op::Rzz(_, a, b) = *op {
                twos[a].push(oi as u32);
                twos[b].push(oi as u32);
            }
        }
        Gauss { fin: OnceLock::new(), removed: (0..ops.len()).map(|_| OnceLock::new()).collect(), twos }
    }
    fn fin(&self, plan: &QtmPlan) -> Option<&Final> {
        self.fin.get_or_init(|| Final::new(plan)).as_ref()
    }
    /// None: circuit too large for this tier.
    pub(super) fn removed(&self, plan: &QtmPlan, two: Two, oi: usize) -> Option<&Removed> {
        let fin = self.fin(plan)?;
        Some(self.removed[oi].get_or_init(|| {
            let [a, b] = fin.pos[oi].1;
            let (list, r): (Vec<(Vec<(usize, u8)>, bool)>, u8) = match (&plan.circ.ops[oi], two) {
                (Op::G1(..), _) => {
                    let (ts, r) = undo(&plan.lowered[oi]);
                    (ts.into_iter().map(|(c, neg)| (vec![(a, c)], neg)).collect(), r)
                }
                // inverse of S_a sqrt(X)_b exp(+i pi/4 Z_a X_b)
                (_, Two::Cx) => (vec![(vec![(a, 3)], false), (vec![(b, 1)], false), (vec![(a, 3), (b, 1)], true)], 0),
                (_, Two::Szz(plus)) => (vec![(vec![(a, 3), (b, 3)], plus)], 0),
                _ => (vec![], 0),
            };
            Removed { r, turns: list.iter().map(|(l, neg)| fin.turn(oi, l, *neg)).collect() }
        }))
    }
    /// `gates`: the removed gates, ascending op order, no duplicates. `r`: a possible record of the full circuit.
    pub(super) fn judge(&self, plan: &QtmPlan, gates: &[&Removed], r: &[bool]) -> Verdict {
        let Some(fin) = self.fin(plan) else { return Verdict::Unknown };
        let t: Vec<&Turn> = gates.iter().flat_map(|g| g.turns.iter()).collect();
        if t.len() > 128 {
            return Verdict::Unknown;
        }
        let mut basis = Vec::with_capacity(t.len());
        let null: Vec<u128> = t.iter().enumerate().filter_map(|(k, u)| insert(&mut basis, u.sig, 1 << k)).collect();
        if null.is_empty() {
            return Verdict::Same;
        }
        // (exponent of v(S), Q = E_S G_S (record Z's only), G_S)
        let eval = |s: u128| -> Option<(u8, Pauli, Pauli)> {
            let mut g = Pauli::one(fin.w);
            bits(s).for_each(|k| g.lmul(&t[k].g));
            let mut q = g.clone();
            let mut e = 0u8;
            for k in bits(s) {
                q.lmul(&t[k].e);
                e = (e + if t[k].neg { 3 } else { 1 }) & 3;
            }
            if fin.pivot(&q).is_some() {
                return None; // hash collision
            }
            e += q.ph;
            for (i, &v) in q.z.iter().enumerate() {
                for b in bits(v as u128) {
                    e += 2 * r[i * 64 + b - fin.n] as u8;
                }
                e &= 3;
            }
            Some((e & 3, q, g))
        };
        let Some(ev) = null.iter().map(|&s| eval(s)).collect::<Option<Vec<_>>>() else { return Verdict::Unknown };
        // e(S, S'): v(S + S') = v(S) v(S') (-1)^e
        let mut later = vec![0u128; t.len()];
        for k in 0..t.len() {
            for j in k + 1..t.len() {
                later[k] |= (t[k].e.anti(&t[j].e) as u128) << j;
            }
        }
        let form = |i: usize, j: usize| {
            let mut c = (null[i] & null[j]).count_ones() + ev[i].2.anti(&ev[j].1) as u32;
            for k in bits(null[i]) {
                c += (later[k] & null[j]).count_ones();
            }
            c & 1 == 1
        };
        let mut basis = vec![];
        let mut bad = vec![];
        let mut good = vec![];
        for i in 0..null.len() {
            let row = (0..null.len()).fold(0u128, |a, j| a | (form(i, j) as u128) << j);
            if let Some(y) = insert(&mut basis, row, 1 << i) {
                let s = bits(y).fold(0, |a, j| a ^ null[j]);
                match eval(s) {
                    Some((0, q, _)) => good.push(q.z),
                    Some((2, q, _)) => bad.push(q.z),
                    _ => return Verdict::Unknown,
                }
            }
        }
        if bad.is_empty() {
            return Verdict::Same;
        }
        // record difference d in the span of the X parts of the stabilizers with d.a = 1 on `bad`, 0 on `good`
        let nb = bad.len();
        let mut d = vec![0u64; fin.w];
        let mut basis: Vec<(u128, Vec<u64>)> = vec![];
        let eqs: Vec<&Vec<u64>> = bad.iter().chain(&good).collect();
        for (row, ..) in &fin.rows {
            let mut c = eqs.iter().enumerate().fold(0u128, |m, (i, a)| {
                let p = a.iter().zip(&row.x).fold(0u64, |s, (u, v)| s ^ (u & v));
                m | ((p.count_ones() & 1) as u128) << i
            });
            if c == 0 {
                continue;
            }
            let mut x = row.x.clone();
            for (b, y) in &basis {
                if c & (b & b.wrapping_neg()) != 0 {
                    c ^= b;
                    x.iter_mut().zip(y).for_each(|(u, v)| *u ^= v);
                }
            }
            if c != 0 {
                basis.push((c, x));
            }
            if basis.len() == eqs.len() {
                break;
            }
        }
        let mut want = if nb == 128 { !0 } else { (1u128 << nb) - 1 };
        for (b, y) in &basis {
            if want & (b & b.wrapping_neg()) != 0 {
                want ^= b;
                d.iter_mut().zip(y).for_each(|(u, v)| *u ^= v);
            }
        }
        if want != 0 {
            return Verdict::Unknown;
        }
        let mut out = vec![0u64; fin.nm.div_ceil(64)];
        for mi in 0..fin.nm {
            let k = fin.n + mi;
            out[mi >> 6] |= ((d[k >> 6] >> (k & 63)) & 1) << (mi & 63);
        }
        Verdict::Shift(out)
    }
}
