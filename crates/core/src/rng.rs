// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! Seeded RNG helpers. Every stream is a ChaCha8 generator seeded from (seed, a, b) via splitmix64,
//! so results depend only on the seed (and fixed chunking), never on thread scheduling.

use rand::{Rng as _, SeedableRng};
use rand_chacha::ChaCha8Rng;

pub type Rng = ChaCha8Rng;

fn splitmix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

pub fn stream(seed: u64, a: u64, b: u64) -> Rng {
    let s = splitmix(splitmix(splitmix(seed) ^ a.wrapping_mul(0xD6E8_FEB8_6659_FD93)) ^ b.wrapping_mul(0xA076_1D64_78BD_642F));
    ChaCha8Rng::seed_from_u64(s)
}

#[inline]
pub fn uni(r: &mut Rng) -> f64 {
    r.random::<f64>()
}

#[inline]
pub fn occurs(r: &mut Rng, p: f64) -> bool {
    p > 0.0 && (p >= 1.0 || uni(r) < p)
}

/// sample an index from normalised weights
#[inline]
pub fn pick(r: &mut Rng, w: &[f64]) -> usize {
    let u = uni(r);
    let mut acc = 0.0;
    for (i, &x) in w.iter().enumerate() {
        acc += x;
        if u < acc {
            return i;
        }
    }
    // numerical tail: last index with positive weight
    w.iter().rposition(|&x| x > 0.0).unwrap_or(w.len() - 1)
}
