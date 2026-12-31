// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! Pauli-only shots without a gate-by-gate frame.
//!
//! In the noiseless circuit every readout is either free (a fresh fair bit) or a fixed parity of earlier readouts and a constant.
//! A Pauli error only changes which of these parities fail. For every operation and every Pauli after it the list of failing
//! parities is computed once (backward sweep, as in detector error models: Stim, arXiv 2103.02202); a shot is then: fair bits,
//! failed parities of its few errors, one forward pass over the readouts. The relations are found by propagating the Z gauges
//! (Z on |0> after start, readout or reset does nothing) and are verified in the sweep: every gauge must fail no parity.

use super::*;

const PAD: usize = 4;

pub(super) struct Parity {
    /// per Measure op: None = free, Some(constant, earlier readouts)
    pub(super) rel: Vec<Option<(bool, Vec<u32>)>>,
    /// per Measure op: classical bit
    pub(super) cbit: Vec<u32>,
    pub(super) identity: bool,
    /// [16 * op + 4 * first Pauli + second Pauli] -> index of its list of failing parities; equal lists are kept once
    at: Vec<u32>,
    /// the first PAD entries of a list, filled up with the spare column, and the range of the others in `list`
    head: Vec<([u32; PAD], u32, u32)>,
    list: Vec<u32>,
    /// per qubit: (op, second operand)
    touch: Vec<Vec<(u32, bool)>>,
}

fn sym(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (mut i, mut j, mut v) = (0, 0, Vec::with_capacity(a.len() + b.len()));
    while i < a.len() || j < b.len() {
        if j == b.len() || (i < a.len() && a[i] < b[j]) {
            v.push(a[i]);
            i += 1;
        } else if i == a.len() || b[j] < a[i] {
            v.push(b[j]);
            j += 1;
        } else {
            i += 1;
            j += 1;
        }
    }
    v
}

fn xor(a: &mut [u64], b: &[u64]) {
    a.iter_mut().zip(b).for_each(|(x, y)| *x ^= y);
}

impl Parity {
    /// `kappa`: a possible noiseless record. None when the circuit does not suit this route.
    pub(super) fn new(plan: &QtmPlan, kappa: &[bool]) -> Option<Parity> {
        let ops = &plan.circ.ops;
        let (n, nm) = (plan.circ.n_qubits, kappa.len());
        let cbit: Vec<u32> = ops.iter().filter_map(|o| if let Op::Measure(_, c) = *o { Some(c as u32) } else { None }).collect();
        let mut seen = vec![false; plan.circ.n_cbits];
        if cbit.len() != seen.len() || cbit.iter().any(|&c| std::mem::replace(&mut seen[c as usize], true)) {
            return None; // a classical bit is written twice or never
        }
        let gauges = n + nm + ops.iter().filter(|o| matches!(o, Op::Reset(_))).count();
        let w = gauges.div_ceil(64);
        if (nm * nm + ops.len()).saturating_mul(w) > 2_000_000_000 {
            return None;
        }
        // forward: gauge content of x and z per qubit; readout m flips with the gauges in x[q]
        let mut x = vec![vec![0u64; w]; n];
        let mut z = vec![vec![0u64; w]; n];
        (0..n).for_each(|q| z[q][q >> 6] |= 1 << (q & 63));
        let mut next = n;
        let mut flips: Vec<Vec<u64>> = vec![];
        let mut last: Vec<Vec<u32>> = vec![vec![]; n];
        let mut same: HashMap<Vec<u64>, u32> = HashMap::new();
        let mut basis: Vec<(Vec<u64>, usize, Vec<u32>)> = vec![]; // (vector, pivot, readouts it is made of)
        let mut rel = Vec::with_capacity(nm);
        for (oi, op) in ops.iter().enumerate() {
            match *op {
                Op::Barrier => {}
                Op::Measure(q, _) => {
                    let m = flips.len() as u32;
                    let f = x[q].clone();
                    let near = last[q].iter().rev().take(2).copied().find(|&j| flips[j as usize] == f);
                    let deps = if near.is_some() {
                        near.map(|j| vec![j])
                    } else if f.iter().all(|&v| v == 0) {
                        Some(vec![])
                    } else if let Some(&j) = same.get(&f) {
                        Some(vec![j])
                    } else {
                        let (mut v, mut ids) = (f.clone(), vec![]);
                        for (b, p, i) in &basis {
                            if (v[p >> 6] >> (p & 63)) & 1 == 1 {
                                xor(&mut v, b);
                                ids = sym(&ids, i);
                            }
                        }
                        match v.iter().position(|&t| t != 0) {
                            None => Some(ids),
                            Some(k) => {
                                let p = k * 64 + v[k].trailing_zeros() as usize;
                                basis.push((v, p, sym(&ids, &[m])));
                                None
                            }
                        }
                    };
                    rel.push(deps.map(|d| (d.iter().fold(kappa[m as usize], |a, &j| a ^ kappa[j as usize]), d)));
                    same.insert(f.clone(), m);
                    flips.push(f);
                    last[q].push(m);
                    z[q][next >> 6] ^= 1 << (next & 63);
                    next += 1;
                }
                Op::Reset(q) => {
                    x[q].fill(0);
                    z[q].fill(0);
                    z[q][next >> 6] |= 1 << (next & 63);
                    next += 1;
                }
                _ => {
                    for g in &plan.simple[oi] {
                        match *g {
                            FG::H(q) => std::mem::swap(&mut x[q], &mut z[q]),
                            FG::S(q) => xor(&mut z[q], &x[q]),
                            FG::V(q) => xor(&mut x[q], &z[q]),
                            FG::Cx(a, b) => {
                                let t = x[a].clone();
                                xor(&mut x[b], &t);
                                let t = z[b].clone();
                                xor(&mut z[a], &t);
                            }
                            FG::Szz(a, b) => {
                                let mut t = x[a].clone();
                                xor(&mut t, &x[b]);
                                xor(&mut z[a], &t);
                                xor(&mut z[b], &t);
                            }
                        }
                    }
                }
            }
        }
        drop((x, z, flips, same, basis, last));
        // parities that fail when readout m is flipped
        let mut hit: Vec<Vec<u32>> = vec![vec![]; nm];
        for (m, r) in rel.iter().enumerate() {
            if let Some((_, d)) = r {
                hit[m].push(m as u32);
                d.iter().for_each(|&j| hit[j as usize].push(m as u32));
            }
        }
        // backward: failing parities of X and Z on every qubit
        let mut sx: Vec<Vec<u32>> = vec![vec![]; n];
        let mut sz: Vec<Vec<u32>> = vec![vec![]; n];
        // list 0 is empty
        let mut at = vec![0u32; 16 * ops.len()];
        let mut head = vec![([nm as u32; PAD], 0, 0)];
        let mut known: HashMap<Vec<u32>, u32> = HashMap::from([(vec![], 0)]);
        let mut list: Vec<u32> = vec![];
        let mut touch: Vec<Vec<(u32, bool)>> = vec![vec![]; n];
        let mut m = nm;
        for (oi, op) in ops.iter().enumerate().rev() {
            let (a, b) = match *op {
                Op::Barrier => continue,
                Op::Measure(q, _) | Op::Reset(q) => (q, usize::MAX),
                _ => QtmPlan::op_qubits(op),
            };
            let legs = |q: usize| {
                if q == usize::MAX { [vec![], vec![], vec![], vec![]] } else { [vec![], sx[q].clone(), sym(&sx[q], &sz[q]), sz[q].clone()] }
            };
            let (la, lb) = (legs(a), legs(b));
            for (i, u) in la.iter().enumerate() {
                for (j, v) in lb.iter().enumerate() {
                    if j > 0 && b == usize::MAX {
                        continue;
                    }
                    let s = sym(u, v);
                    at[16 * oi + 4 * i + j] = *known.entry(s).or_insert_with_key(|s| {
                        let mut h = [nm as u32; PAD];
                        h.iter_mut().zip(s).for_each(|(h, &m)| *h = m);
                        let from = list.len() as u32;
                        list.extend(s.iter().skip(PAD));
                        head.push((h, from, list.len() as u32));
                        head.len() as u32 - 1
                    });
                }
            }
            if list.len() > 64 * 16 * ops.len() + 1_000_000 {
                return None; // long lists: the frame is faster
            }
            touch[a].push((oi as u32, false));
            if b != usize::MAX {
                touch[b].push((oi as u32, true));
            }
            match *op {
                Op::Measure(q, _) => {
                    if !sz[q].is_empty() {
                        return None;
                    }
                    m -= 1;
                    sx[q] = sym(&sx[q], &hit[m]);
                }
                Op::Reset(q) => {
                    if !sz[q].is_empty() {
                        return None;
                    }
                    sx[q].clear();
                }
                _ => {
                    for g in plan.simple[oi].iter().rev() {
                        match *g {
                            FG::H(q) => std::mem::swap(&mut sx[q], &mut sz[q]),
                            FG::S(q) => sx[q] = sym(&sx[q], &sz[q]),
                            FG::V(q) => sz[q] = sym(&sz[q], &sx[q]),
                            FG::Cx(a, b) => {
                                sx[a] = sym(&sx[a], &sx[b]);
                                sz[b] = sym(&sz[b], &sz[a]);
                            }
                            FG::Szz(a, b) => {
                                let t = sym(&sz[a], &sz[b]);
                                sx[a] = sym(&sx[a], &t);
                                sx[b] = sym(&sx[b], &t);
                            }
                        }
                    }
                }
            }
        }
        if sz.iter().any(|v| !v.is_empty()) {
            return None;
        }
        touch.iter_mut().for_each(|v| v.reverse());
        let identity = cbit.iter().enumerate().all(|(i, &c)| i == c as usize);
        Some(Parity { rel, cbit, identity, at, head, list, touch })
    }
    /// Positive control of the replay check: drop the last failing parity of every list.
    #[cfg(test)]
    pub(super) fn spoil(&mut self) {
        let spare = self.rel.len() as u32;
        for (h, from, to) in &mut self.head {
            if to > from {
                *to -= 1;
            } else if let Some(e) = h.iter_mut().rev().find(|e| **e != spare) {
                *e = spare;
            }
        }
    }
    /// Pauli pair right after an op, on its operands.
    #[inline(always)]
    pub(super) fn key(op: u32, pa: u8, pb: u8) -> usize {
        16 * op as usize + 4 * pa as usize + pb as usize
    }
    pub(super) fn keys(&self) -> usize {
        self.at.len()
    }
    pub(super) fn failing(&self, key: usize) -> Vec<u32> {
        let (h, from, to) = &self.head[self.at[key] as usize];
        h.iter().chain(&self.list[*from as usize..*to as usize]).copied().filter(|&m| (m as usize) < self.rel.len()).collect()
    }
    #[inline(always)]
    pub(super) fn fail(&self, d: &mut [u64], w: usize, op: u32, pa: u8, pb: u8, s: u32) {
        self.fail_key(d, w, Self::key(op, pa, pb), s)
    }
    #[inline(always)]
    fn fail_key(&self, d: &mut [u64], w: usize, key: usize, s: u32) {
        let (sw, bm) = ((s >> 6) as usize, 1u64 << (s & 63));
        let (h, from, to) = &self.head[self.at[key] as usize];
        for &m in h {
            d[m as usize * w + sw] ^= bm;
        }
        if to > from {
            for &m in &self.list[*from as usize..*to as usize] {
                d[m as usize * w + sw] ^= bm;
            }
        }
    }
    /// Pauli `p` on one operand `q` right after `op`.
    #[inline(always)]
    pub(super) fn fail_on(&self, d: &mut [u64], w: usize, ops: &[Op], op: u32, q: u32, p: u8, s: u32) {
        self.fail_key(d, w, Self::key_on(ops, op, q, p), s)
    }
    #[inline(always)]
    pub(super) fn key_on(ops: &[Op], op: u32, q: u32, p: u8) -> usize {
        let second = match ops[op as usize] {
            Op::Cx(_, b) | Op::Zz(_, b) | Op::Rzz(_, _, b) => b == q as usize,
            _ => false,
        };
        Self::key(op, if second { 0 } else { p }, if second { p } else { 0 })
    }
    /// Z on qubit `q` just before `op`.
    pub(super) fn fail_z_before(&self, d: &mut [u64], w: usize, op: u32, q: u32, s: u32) {
        if let Some(k) = self.key_z_before(op, q) {
            self.fail_key(d, w, k, s);
        }
    }
    pub(super) fn key_z_before(&self, op: u32, q: u32) -> Option<usize> {
        let t = &self.touch[q as usize];
        let k = t.partition_point(|e| e.0 < op);
        let (o, second) = *t.get(k.checked_sub(1)?)?;
        Some(Self::key(o, if second { 0 } else { 3 }, if second { 3 } else { 0 }))
    }
    /// Failed parities -> readouts, in place, columns in readout order.
    #[inline(always)]
    pub(super) fn solve(&self, d: &mut [u64], w: usize, g: &mut Gauge) {
        for (m, r) in self.rel.iter().enumerate() {
            let (done, rest) = d.split_at_mut(m * w);
            let col = &mut rest[..w];
            match r {
                None => g.fill(col),
                Some((c, deps)) => {
                    for &j in deps {
                        let o = &done[j as usize * w..(j as usize + 1) * w];
                        col.iter_mut().zip(o).for_each(|(x, y)| *x ^= y);
                    }
                    if *c {
                        col.iter_mut().for_each(|x| *x = !*x);
                    }
                }
            }
        }
    }
}
