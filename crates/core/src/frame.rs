// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! Pauli frame (bit-packed, 64 shots per u64 word) and the reference sample from an
//! Aaronson-Gottesman stabilizer tableau. Clifford circuits + Pauli noise only.
//!
//! Frame method (as in Stim): shot outcome = reference outcome XOR frame.x[q]; after a Z measurement or
//! reset the frame z component of that qubit is randomised, and the initial frame z is randomised
//! (Z is a gauge on |0>), which is what produces the random outcomes of the noiseless circuit.

use crate::circuit::{Circuit, G1, Op};
use crate::rng::{self, Rng};
use rand::RngCore;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
pub enum Prim {
    H(usize),
    S(usize),
    Cx(usize, usize),
}

fn quarter_turns(theta: f64, what: &str) -> Result<i64, String> {
    let k = (theta / (PI / 2.0)).round();
    if (theta - k * PI / 2.0).abs() > 1e-9 {
        return Err(format!("non-Clifford {what} angle {theta} (not a multiple of pi/2)"));
    }
    Ok((k as i64).rem_euclid(4))
}

fn push_x(v: &mut Vec<Prim>, q: usize) {
    v.extend([Prim::H(q), Prim::S(q), Prim::S(q), Prim::H(q)]);
}
fn push_z(v: &mut Vec<Prim>, q: usize) {
    v.extend([Prim::S(q), Prim::S(q)]);
}
fn push_rz(v: &mut Vec<Prim>, q: usize, k: i64) {
    for _ in 0..k {
        v.push(Prim::S(q));
    }
}
fn push_zz(v: &mut Vec<Prim>, a: usize, b: usize) {
    // exp(-i pi/4 ZZ) = phase * S_a S_b CZ(a,b),  CZ = H_b CX(a,b) H_b
    v.extend([Prim::H(b), Prim::Cx(a, b), Prim::H(b), Prim::S(a), Prim::S(b)]);
}

pub fn lower(op: &Op) -> Result<Vec<Prim>, String> {
    let mut v = vec![];
    match *op {
        Op::G1(g, q) => match g {
            G1::H => v.push(Prim::H(q)),
            G1::S => v.push(Prim::S(q)),
            G1::Sdg => push_rz(&mut v, q, 3),
            G1::X => push_x(&mut v, q),
            G1::Z => push_z(&mut v, q),
            G1::Y => {
                push_z(&mut v, q);
                push_x(&mut v, q);
            }
            G1::Rz(t) => push_rz(&mut v, q, quarter_turns(t, "rz")?),
            G1::Rx(t) => {
                let k = quarter_turns(t, "rx")?;
                v.push(Prim::H(q));
                push_rz(&mut v, q, k);
                v.push(Prim::H(q));
            }
            G1::Ry(t) => {
                let k = quarter_turns(t, "ry")?;
                push_rz(&mut v, q, 3);
                v.push(Prim::H(q));
                push_rz(&mut v, q, k);
                v.push(Prim::H(q));
                push_rz(&mut v, q, 1);
            }
        },
        Op::Cx(a, b) => v.push(Prim::Cx(a, b)),
        Op::Zz(a, b) => push_zz(&mut v, a, b),
        Op::Rzz(t, a, b) => {
            for _ in 0..quarter_turns(t, "rzz")? {
                push_zz(&mut v, a, b);
            }
        }
        _ => {}
    }
    Ok(v)
}

// ---------------- tableau ----------------
pub struct Tableau {
    n: usize,
    x: Vec<bool>,
    z: Vec<bool>,
    r: Vec<bool>,
}

impl Tableau {
    pub fn new(n: usize) -> Self {
        let rows = 2 * n + 1;
        let mut t = Tableau { n, x: vec![false; rows * n], z: vec![false; rows * n], r: vec![false; rows] };
        for i in 0..n {
            t.x[i * n + i] = true; // destabilizer X_i
            t.z[(n + i) * n + i] = true; // stabilizer Z_i
        }
        t
    }
    pub fn apply(&mut self, p: Prim) {
        let n = self.n;
        match p {
            Prim::H(a) => {
                for i in 0..2 * n {
                    let (xi, zi) = (self.x[i * n + a], self.z[i * n + a]);
                    self.r[i] ^= xi & zi;
                    self.x[i * n + a] = zi;
                    self.z[i * n + a] = xi;
                }
            }
            Prim::S(a) => {
                for i in 0..2 * n {
                    let (xi, zi) = (self.x[i * n + a], self.z[i * n + a]);
                    self.r[i] ^= xi & zi;
                    self.z[i * n + a] = zi ^ xi;
                }
            }
            Prim::Cx(a, b) => {
                for i in 0..2 * n {
                    let (xa, za, xb, zb) = (self.x[i * n + a], self.z[i * n + a], self.x[i * n + b], self.z[i * n + b]);
                    self.r[i] ^= xa & zb & (xb ^ za ^ true);
                    self.x[i * n + b] = xb ^ xa;
                    self.z[i * n + a] = za ^ zb;
                }
            }
        }
    }
    fn rowsum(&mut self, h: usize, i: usize) {
        let n = self.n;
        let mut e: i32 = 2 * (self.r[h] as i32) + 2 * (self.r[i] as i32);
        for j in 0..n {
            let (x1, z1, x2, z2) = (self.x[i * n + j] as i32, self.z[i * n + j] as i32, self.x[h * n + j] as i32, self.z[h * n + j] as i32);
            e += match (x1, z1) {
                (0, 0) => 0,
                (1, 1) => z2 - x2,
                (1, 0) => z2 * (2 * x2 - 1),
                _ => x2 * (1 - 2 * z2),
            };
        }
        self.r[h] = e.rem_euclid(4) == 2;
        for j in 0..n {
            self.x[h * n + j] ^= self.x[i * n + j];
            self.z[h * n + j] ^= self.z[i * n + j];
        }
    }
    /// Z-measure; random outcomes are resolved to 0 (a valid reference sample).
    pub fn measure(&mut self, a: usize) -> (bool, bool) {
        self.measure_with(a, false)
    }
    /// Z-measure; a random outcome is set to `rnd` (caller supplies an unbiased bit).
    pub fn measure_with(&mut self, a: usize, rnd: bool) -> (bool, bool) {
        let n = self.n;
        if let Some(p) = (n..2 * n).find(|&p| self.x[p * n + a]) {
            for i in 0..2 * n {
                if i != p && self.x[i * n + a] {
                    self.rowsum(i, p);
                }
            }
            for j in 0..n {
                self.x[(p - n) * n + j] = self.x[p * n + j];
                self.z[(p - n) * n + j] = self.z[p * n + j];
            }
            self.r[p - n] = self.r[p];
            for j in 0..n {
                self.x[p * n + j] = false;
                self.z[p * n + j] = j == a;
            }
            self.r[p] = rnd;
            (rnd, false)
        } else {
            let s = 2 * n;
            for j in 0..n {
                self.x[s * n + j] = false;
                self.z[s * n + j] = false;
            }
            self.r[s] = false;
            for i in 0..n {
                if self.x[i * n + a] {
                    self.rowsum(s, i + n);
                }
            }
            (self.r[s], true)
        }
    }
    pub fn reset(&mut self, a: usize) {
        let (o, _) = self.measure(a);
        if o {
            for p in lower(&Op::G1(G1::X, a)).unwrap() {
                self.apply(p);
            }
        }
    }
}

/// Reference measurement bits (one per Measure op, in order) from a noiseless tableau run.
pub fn reference_sample(circ: &Circuit) -> Result<Vec<bool>, String> {
    let mut t = Tableau::new(circ.n_qubits);
    let mut out = vec![];
    for op in &circ.ops {
        match *op {
            Op::Measure(q, _) => out.push(t.measure(q).0),
            Op::Reset(q) => t.reset(q),
            Op::Barrier => {}
            _ => {
                for p in lower(op)? {
                    t.apply(p);
                }
            }
        }
    }
    Ok(out)
}

/// For tests: (outcome, deterministic) for each Measure op in a noiseless run, with the actual state
/// collapsing to the reference choice.
pub fn reference_with_determinism(circ: &Circuit) -> Result<Vec<(bool, bool)>, String> {
    let mut t = Tableau::new(circ.n_qubits);
    let mut out = vec![];
    for op in &circ.ops {
        match *op {
            Op::Measure(q, _) => out.push(t.measure(q)),
            Op::Reset(q) => t.reset(q),
            Op::Barrier => {}
            _ => {
                for p in lower(op)? {
                    t.apply(p);
                }
            }
        }
    }
    Ok(out)
}

// ---------------- bit-packed Bernoulli ----------------
pub(crate) fn bern_mask(p: f64, out: &mut [u64], rng: &mut Rng) {
    out.iter_mut().for_each(|w| *w = 0);
    if p <= 0.0 {
        return;
    }
    let nbits = out.len() * 64;
    if p >= 1.0 {
        out.iter_mut().for_each(|w| *w = !0);
        return;
    }
    if p == 0.5 {
        out.iter_mut().for_each(|w| *w = rng.next_u64());
        return;
    }
    if p < 0.1 {
        // 1 - p is exactly 1 for a tiny p: its logarithm would be 0 and the loop would never end
        let lq = if p < 1e-12 { (-p).ln_1p() } else { (1.0 - p).ln() };
        let mut pos: f64 = 0.0;
        loop {
            let u = 1.0 - rng::uni(rng);
            pos += (u.ln() / lq).floor();
            if pos >= nbits as f64 {
                break;
            }
            let k = pos as usize;
            out[k >> 6] |= 1u64 << (k & 63);
            pos += 1.0;
        }
    } else {
        for k in 0..nbits {
            if rng::uni(rng) < p {
                out[k >> 6] |= 1u64 << (k & 63);
            }
        }
    }
}

pub(crate) struct Frame {
    pub(crate) w: usize,
    pub(crate) x: Vec<Vec<u64>>,
    pub(crate) z: Vec<Vec<u64>>,
}

impl Frame {
    fn flip_x(&mut self, q: usize, s: usize) {
        self.x[q][s >> 6] ^= 1u64 << (s & 63);
    }
    fn flip_z(&mut self, q: usize, s: usize) {
        self.z[q][s >> 6] ^= 1u64 << (s & 63);
    }
    pub(crate) fn pauli(&mut self, q: usize, p: usize, s: usize) {
        if p == 1 || p == 2 {
            self.flip_x(q, s);
        }
        if p == 2 || p == 3 {
            self.flip_z(q, s);
        }
    }
    pub(crate) fn prim(&mut self, p: Prim) {
        match p {
            Prim::H(a) => std::mem::swap(&mut self.x[a], &mut self.z[a]),
            Prim::S(a) => {
                for i in 0..self.w {
                    let xv = self.x[a][i];
                    self.z[a][i] ^= xv;
                }
            }
            Prim::Cx(a, b) => {
                for i in 0..self.w {
                    let xa = self.x[a][i];
                    let zb = self.z[b][i];
                    self.x[b][i] ^= xa;
                    self.z[a][i] ^= zb;
                }
            }
        }
    }
}
