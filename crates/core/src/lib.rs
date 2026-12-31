// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! OtoQuant Ion: fast sampling of Clifford circuits with trapped-ion style noise (gate removal, leakage, crosstalk).
pub mod circuit;
pub mod frame;
pub mod qtm;
pub mod rng;

pub use circuit::{Circuit, Op, parse_qasm};
pub use qtm::{QtmModel, Sampler};

/// The processor has everything the fast code paths use. Cargo feature "portable" turns them off, to test the other path.
#[cfg(target_arch = "x86_64")]
pub(crate) fn fast_cpu() -> bool {
    use std::arch::is_x86_feature_detected as has;
    !cfg!(feature = "portable") && has!("avx2") && has!("bmi1") && has!("bmi2") && has!("popcnt")
}
