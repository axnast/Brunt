//! One-dimensional plasticity: small-strain J2 with linear isotropic hardening.
//!
//! In 1D the only non-zero stress component is axial, so J2 flow reduces to
//! classical rate-independent 1D plasticity and the return map is a scalar
//! radial return.
//!
//! # Constitutive law
//!
//! ```text
//! sigma = E (eps - eps_p)
//! f     = |sigma| - (sigma_y0 + H alpha)        alpha = accumulated |d eps_p|
//! ```
//!
//! Consistency (`f = 0`) during flow gives the plastic multiplier
//! `d gamma = (|sigma_tr| - (sigma_y0 + H alpha)) / (E + H)`, where `sigma_tr`
//! is the trial (elastic predictor) stress. The hardening modulus `H` is the
//! slope of the plastic branch of a bilinear `sigma`–`eps` curve, so the plastic
//! tangent is `E H / (E + H)`.
//!
//! # State
//!
//! The signed plastic strain `eps_p` is stored alongside `alpha`. `alpha` alone
//! cannot be converted back to `eps_p` once the loading reverses, because
//! `alpha = integral |d eps_p|` loses the sign of each increment.

/// Linear isotropic hardening, small strain, J2 in 1D.
#[derive(Clone, Copy, Debug)]
pub struct J2Linear1D {
    /// Elastic modulus (Pa).
    pub e_mod: f64,
    /// Initial yield stress (Pa).
    pub yield_stress: f64,
    /// Isotropic hardening modulus (Pa). Zero gives perfectly plastic.
    pub hardening: f64,
}

/// Per-integration-point plastic state.
#[derive(Clone, Copy, Debug, Default)]
pub struct PlasticState {
    /// Accumulated equivalent plastic strain (dimensionless, >= 0).
    pub alpha: f64,
    /// Signed plastic strain (dimensionless).
    pub eps_p: f64,
    /// Current axial stress (Pa).
    pub stress: f64,
}

impl J2Linear1D {
    /// Current yield stress `sigma_y0 + H alpha` (Pa).
    pub fn yield_now(&self, alpha: f64) -> f64 {
        self.yield_stress + self.hardening * alpha
    }

    /// Plastic tangent modulus `E H / (E + H)` (Pa).
    pub fn plastic_tangent(&self) -> f64 {
        self.e_mod * self.hardening / (self.e_mod + self.hardening)
    }

    /// Elastic predictor stress for a total strain, given the previous state.
    pub fn trial_stress(&self, eps: f64, state: &PlasticState) -> f64 {
        self.e_mod * (eps - state.eps_p)
    }

    /// Radial return. `eps` is the total axial strain at the *end* of the
    /// increment; `state` is the state at the start.
    pub fn update(&self, eps: f64, state: &PlasticState) -> PlasticState {
        let sigma_trial = self.trial_stress(eps, state);
        let abs_trial = sigma_trial.abs();
        let sigma_y = self.yield_now(state.alpha);

        if abs_trial <= sigma_y {
            return PlasticState {
                alpha: state.alpha,
                eps_p: state.eps_p,
                stress: sigma_trial,
            };
        }

        // |sigma_trial| - E dgamma = sigma_y0 + H (alpha + dgamma)
        let d_gamma = (abs_trial - sigma_y) / (self.e_mod + self.hardening);
        let alpha = state.alpha + d_gamma;
        let magnitude = self.yield_now(alpha);
        let sign = if sigma_trial >= 0.0 { 1.0 } else { -1.0 };
        let stress = sign * magnitude;
        // eps_p follows from eps and the corrected stress.
        let eps_p = eps - stress / self.e_mod;
        PlasticState {
            alpha,
            eps_p,
            stress,
        }
    }
}
