//! AXN — open-source crash and impact simulation core.
//!
//! Stage 1 checkpoint 1 lives here: a 1D two-node bar element with lumped mass,
//! explicit central-difference stepping, exact element stiffness and closed-form
//! verification cases.
//!
//! Everything is `f64`. The CPU path is the reference every GPU kernel will be
//! checked against, and the data is flat and structure-of-arrays so the port
//! does not need a redesign.

pub mod analytic;
pub mod bar1d;
pub mod plastic1d;
pub mod plastic_bar;
