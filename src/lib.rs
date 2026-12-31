//! BRUNT — open-source crash and impact simulation core.
//!
//! Stage 1 is verification: every limit lives in `BENCHMARKS.md` and as a
//! `cargo test` assertion. Nothing is tuned on a sealed case.

pub mod analytic;
pub mod bar1d;
pub mod hex8;
pub mod linalg3;
pub mod plastic1d;
pub mod plastic_bar;
pub mod shell_q4;
pub mod solid_checks;
