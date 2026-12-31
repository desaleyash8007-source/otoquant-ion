// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! Pauli-only shots written row by row, for circuits with at most 512 readouts (beyond that the masks are wide and columns are faster).
//!
//! The parity relations are linear, so a record is: constant ^ (one mask per free readout whose fair bit is 1) ^ (one mask per
//! Pauli error). All masks are whole rows and are computed once. A block draws its errors exactly as the column form does; with no
//! free readout the records are the same bit for bit, otherwise every parity is the same and only the fair bits differ.

use super::*;

/// Free readouts per table; a table has one row per value of its bits.
const TB: usize = 4;

pub(super) struct Rows<const W: usize> {
    base: [u64; W],
    free: usize,
    tables: Vec<[[u64; W]; 1 << TB]>,
    /// parity key -> index in `masks`
    id: Vec<u32>,
    masks: Vec<[u64; W]>,
}

pub(super) enum AnyRows {
    W1(Rows<1>),
    W2(Rows<2>),
    W4(Rows<4>),
    W8(Rows<8>),
}

#[inline(always)]
fn xor<const W: usize>(a: &mut [u64; W], b: &[u64; W]) {
    a.iter_mut().zip(b).for_each(|(x, y)| *x ^= y);
}

impl<const W: usize> Rows<W> {
    fn new(p: &Parity) -> Rows<W> {
        let nm = p.rel.len();
        let bit = |i: usize| {
            let mut v = [0u64; W];
            v[i >> 6] = 1 << (i & 63);
            v
        };
        // readout m = constant ^ the sum of its support: fair bits and failures by measurement index
        let mut sup: Vec<([u64; W], bool)> = Vec::with_capacity(nm);
        for (m, r) in p.rel.iter().enumerate() {
            let mut s = (bit(m), false);
            if let Some((c, deps)) = r {
                s.1 = *c;
                for &j in deps {
                    xor(&mut s.0, &sup[j as usize].0);
                    s.1 ^= sup[j as usize].1;
                }
            }
            sup.push(s);
        }
        let mut base = [0u64; W];
        let mut flips = vec![[0u64; W]; nm]; // classical bits that change with fair bit / failure j
        for (m, (s, c)) in sup.iter().enumerate() {
            let out = bit(p.cbit[m] as usize);
            if *c {
                xor(&mut base, &out);
            }
            for (j, f) in flips.iter_mut().enumerate() {
                if (s[j >> 6] >> (j & 63)) & 1 == 1 {
                    xor(f, &out);
                }
            }
        }
        let free: Vec<usize> = (0..nm).filter(|&m| p.rel[m].is_none()).collect();
        let tables = free
            .chunks(TB)
            .map(|c| {
                std::array::from_fn(|v| {
                    let mut t = [0u64; W];
                    c.iter().enumerate().filter(|(i, _)| (v >> i) & 1 == 1).for_each(|(_, &j)| xor(&mut t, &flips[j]));
                    t
                })
            })
            .collect();
        let mut masks: Vec<[u64; W]> = vec![];
        let mut known: HashMap<[u64; W], u32> = HashMap::new();
        let id = (0..p.keys())
            .map(|k| {
                let mut t = [0u64; W];
                p.failing(k).iter().filter(|&&j| p.rel[j as usize].is_some()).for_each(|&j| xor(&mut t, &flips[j as usize]));
                *known.entry(t).or_insert_with(|| {
                    masks.push(t);
                    masks.len() as u32 - 1
                })
            })
            .collect();
        Rows { base, free: free.len(), tables, id, masks }
    }
    #[inline(always)]
    fn fail(&self, d: &mut [[u64; W]], key: usize, s: u32) {
        xor(&mut d[s as usize], &self.masks[self.id[key] as usize]);
    }
    /// The noiseless records.
    #[inline(always)]
    fn start(&self, d: &mut [[u64; W]], g: &mut Gauge) {
        d.fill(self.base);
        if self.free == 0 {
            return;
        }
        let mut buf = [0u64; 64];
        let mut at = 64;
        let mut word = |g: &mut Gauge| {
            if at == 64 {
                g.fill(&mut buf);
                at = 0;
            }
            at += 1;
            buf[at - 1]
        };
        if self.free <= 64 {
            for c in d.chunks_mut(64 / self.free) {
                let mut x = word(g);
                for r in c {
                    let mut y = x;
                    for t in &self.tables {
                        xor(r, &t[y as usize & ((1 << TB) - 1)]);
                        y >>= TB;
                    }
                    x = x.checked_shr(self.free as u32).unwrap_or(0);
                }
            }
            return;
        }
        for r in d {
            for c in self.tables.chunks(64 / TB) {
                let mut y = word(g);
                for t in c {
                    xor(r, &t[y as usize & ((1 << TB) - 1)]);
                    y >>= TB;
                }
            }
        }
    }
    #[inline(always)]
    fn block(&self, plan: &QtmPlan, rt: &Router, p: &Parity, rng: &mut Rng, packed: bool, readout: bool, out: &mut [u8]) {
        let nc = p.rel.len();
        let stride = if packed { nc.div_ceil(8) } else { nc };
        let shots = out.len() / stride;
        let mut fast = Fast::new(rng);
        let mut d = SHOTS.with(|c| c.take());
        d.clear();
        d.resize(shots * W, 0);
        let (rows, _) = d.as_chunks_mut::<W>();
        self.start(rows, &mut Gauge::new(rng));
        let ops = &plan.circ.ops;
        plan.events(&rt.src, shots, &mut fast, &mut |e, _| {
            let key = if e.q == u32::MAX { Parity::key(e.op, e.pa, e.pb) } else { Parity::key_on(ops, e.op, e.q, e.pa) };
            self.fail(rows, key, e.shot);
        });
        let side = plan.sides(shots, &mut fast, readout);
        side.prep.iter().for_each(|&(o, s)| self.fail(rows, Parity::key(o, 1, 0), s));
        for (list, later) in [(&side.zev, 0), (&side.zaf, 1)] {
            for &(o, q, s) in list {
                if let Some(k) = p.key_z_before(o + later, q) {
                    self.fail(rows, k, s);
                }
            }
        }
        // flips act on the true bit, at most once per shot
        let place = |mi: u32, s: u32| (s as usize, p.cbit[mi as usize] as usize >> 6, p.cbit[mi as usize] & 63);
        let mut todo = Vec::with_capacity(side.fl0.len() + side.fl1.len());
        for (list, was) in [(&side.fl0, 0), (&side.fl1, 1)] {
            for &(mi, s) in list {
                let (r, i, b) = place(mi, s);
                todo.push((((rows[r][i] >> b) & 1) ^ was ^ 1) << b);
            }
        }
        for (&(mi, s), &t) in side.fl0.iter().chain(&side.fl1).zip(&todo) {
            let (r, i, _) = place(mi, s);
            rows[r][i] ^= t;
        }
        // whole words while they fit; the next row overwrites what is too much
        let width = if packed { 8 * W } else { nc.div_ceil(32) * 32 };
        for (s, r) in rows.iter().enumerate() {
            let at = s * stride;
            let mut end = [0u8; 512];
            let whole = at + width <= out.len();
            let to = if whole { &mut out[at..at + width] } else { &mut end[..width] };
            if packed {
                to.as_chunks_mut::<8>().0.iter_mut().zip(r).for_each(|(o, v)| *o = v.to_le_bytes());
            } else {
                for (i, o) in to.as_chunks_mut::<32>().0.iter_mut().enumerate() {
                    *o = spread((r[i / 2] >> (32 * (i & 1))) as u32);
                }
            }
            if !whole {
                out[at..at + stride].copy_from_slice(&end[..stride]);
            }
        }
        SHOTS.with(|c| c.set(d));
    }
}

/// 32 bits -> 32 bytes of 0 and 1.
#[inline(always)]
fn spread(v: u32) -> [u8; 32] {
    let b = v.to_le_bytes();
    std::array::from_fn(|i| ((b[i / 8] & (1u8 << (i & 7))) != 0) as u8)
}

thread_local! {
    static SHOTS: std::cell::Cell<Vec<u64>> = const { std::cell::Cell::new(vec![]) };
}

impl AnyRows {
    pub(super) fn new(p: &Parity) -> Option<AnyRows> {
        Some(match p.rel.len().div_ceil(64) {
            1 => AnyRows::W1(Rows::new(p)),
            2 => AnyRows::W2(Rows::new(p)),
            3 | 4 => AnyRows::W4(Rows::new(p)),
            5..=8 => AnyRows::W8(Rows::new(p)),
            _ => return None,
        })
    }
    #[inline(always)]
    fn any(&self, plan: &QtmPlan, rt: &Router, p: &Parity, rng: &mut Rng, packed: bool, readout: bool, out: &mut [u8]) {
        match self {
            AnyRows::W1(r) => r.block(plan, rt, p, rng, packed, readout, out),
            AnyRows::W2(r) => r.block(plan, rt, p, rng, packed, readout, out),
            AnyRows::W4(r) => r.block(plan, rt, p, rng, packed, readout, out),
            AnyRows::W8(r) => r.block(plan, rt, p, rng, packed, readout, out),
        }
    }
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,bmi1,bmi2,popcnt")]
    unsafe fn avx2(&self, plan: &QtmPlan, rt: &Router, p: &Parity, rng: &mut Rng, packed: bool, readout: bool, out: &mut [u8]) {
        self.any(plan, rt, p, rng, packed, readout, out)
    }
    /// Fill `out` (whole rows). The result does not depend on the instruction set.
    pub(super) fn run(&self, plan: &QtmPlan, rt: &Router, p: &Parity, rng: &mut Rng, packed: bool, readout: bool, out: &mut [u8]) {
        #[cfg(target_arch = "x86_64")]
        if crate::fast_cpu() {
            // SAFETY: the features were just detected
            return unsafe { self.avx2(plan, rt, p, rng, packed, readout, out) };
        }
        self.any(plan, rt, p, rng, packed, readout, out)
    }
}
