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

/// A uniform elastic bar of length `L` travelling at `-v0` that strikes an
/// immovable rigid wall at `x = 0` at `t = 0`.
///
/// The continuum solution is piecewise constant in the wave frame.
/// For `0 <= t <= 2L/c`:
///
/// - `0 < x < c t`: material is at rest, axial strain `-v0 / c`.
/// - `c t < x < L`: material still travels at `-v0`, zero strain.
///
/// The wall therefore feels a **constant** force `rho c A v0` for exactly
/// `2L / c`, absorbing the impulse `2 rho A L v0` the bar carries. After
/// `2L / c` the whole bar moves at `+v0` with zero strain and leaves the wall.
#[derive(Clone, Copy, Debug)]
pub struct WallImpact {
    /// Initial approach speed (m/s), positive.
    pub v0: f64,
    /// Bar length (m).
    pub length: f64,
    /// Wave speed (m/s).
    pub c: f64,
    /// `rho c A` (kg / (m s)).
    pub impedance: f64,
}

impl WallImpact {
    /// Contact duration `2L / c` (s).
    pub fn contact_duration(&self) -> f64 {
        2.0 * self.length / self.c
    }

    /// Exact wall force (N): `rho c A v0` while in contact, zero otherwise.
    pub fn force(&self, t: f64) -> f64 {
        if t >= 0.0 && t <= self.contact_duration() {
            self.impedance * self.v0
        } else {
            0.0
        }
    }

    /// Exact centre-of-mass velocity (m/s): `-v0` before, `+v0` after.
    pub fn com_velocity(&self, t: f64) -> f64 {
        if t < self.contact_duration() {
            -self.v0
        } else {
            self.v0
        }
    }

    /// Exact force impulse over the whole contact (N s), `2 rho A L v0`.
    pub fn impulse(&self) -> f64 {
        self.force(0.0) * self.contact_duration()
    }
}
