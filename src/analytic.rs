//! Closed-form solutions used as verification ground truth.

/// First longitudinal mode of a bar fixed at `x = 0` and free at `x = length`.
///
/// `u(x, t) = u0 sin(pi x / 2L) cos(pi c t / 2L)`
///
/// The half-wavelength is `2L`, so this is the fundamental mode of the
/// fixed-free bar and its period is `4L / c`.
#[derive(Clone, Copy, Debug)]
pub struct FixedFreeMode1 {
    /// Initial amplitude (m).
    pub u0: f64,
    /// Bar length (m).
    pub length: f64,
    /// Wave speed (m/s).
    pub c: f64,
}

impl FixedFreeMode1 {
    /// Wavenumber `pi / 2L`.
    pub fn k(&self) -> f64 {
        std::f64::consts::PI / (2.0 * self.length)
    }

    /// Angular frequency `k c`.
    pub fn omega(&self) -> f64 {
        self.k() * self.c
    }

    /// Mode period `2 pi / omega = 4L / c` (s).
    pub fn period(&self) -> f64 {
        2.0 * std::f64::consts::PI / self.omega()
    }

    /// Exact displacement at `(x, t)`.
    pub fn displacement(&self, x: f64, t: f64) -> f64 {
        self.u0 * (self.k() * x).sin() * (self.omega() * t).cos()
    }

    /// Exact velocity at `(x, t)`.
    pub fn velocity(&self, x: f64, t: f64) -> f64 {
        -self.u0 * self.omega() * (self.k() * x).sin() * (self.omega() * t).sin()
    }
}
