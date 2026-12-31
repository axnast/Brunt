//! One-dimensional two-node bar element with lumped mass, explicit
//! central-difference time stepping and penalty contact.
//!
//! # Element force
//!
//! Linear interpolation over an element of length `h` gives a constant axial
//! strain `du/dx = (u_R - u_L) / h`, so the internal nodal forces are
//!
//! ```text
//! f_L = -(EA/h) (u_R - u_L)      f_R = +(EA/h) (u_R - u_L)
//! ```
//!
//! That is the consistent (exact) element stiffness. The common shortcut of
//! taking the strain rate from nodal velocities inside the element is only
//! first-order and will not pass the convergence check in `BENCHMARKS.md`.
//!
//! # Mass
//!
//! Row-sum lumping of the consistent mass matrix `(rho A h / 6)[[2,1],[1,2]]`
//! puts `rho A h / 2` on each element end, so interior nodes carry `rho A h`
//! and the two end nodes carry `rho A h / 2`. This is what an explicit
//! production solver uses, and it keeps the scheme matrix-free: every nodal
//! update divides by a scalar mass.
//!
//! # Time stepping
//!
//! Symplectic Euler, second-order accurate in the staggered sense leapfrog
//! enjoys:
//!
//! ```text
//! v^(n+1/2) = v^(n-1/2) - dt * M^-1 f_int(u^n)
//! u^(n+1)   = u^n       + dt * v^(n+1/2)
//! ```
//!
//! Positions and velocities are offset by half a step. Energy evaluated from
//! raw `(u, v)` therefore oscillates even in a perfectly conservative run; use
//! [`Bar1D::total_energy`] (mid-step, same time level for both fields) whenever
//! the number matters.
//!
//! # Contact
//!
//! [`Bar1D::wall`] puts a penalty spring at the left end against an immovable
//! wall at `x = 0`. The spring is conservative, so it adds to the energy budget
//! rather than dissipating, and it obeys its own stability limit:
//! `dt < 2 / sqrt(k_pen / m_end)`.

/// Constraint at the left end (`x = 0`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LeftEnd {
    /// Ideal rigid support: the node never moves and its reaction is not tracked.
    Fixed,
    /// Nothing attached.
    Free,
}

/// Uniform bar mesh and explicit solver state.
#[derive(Clone, Debug)]
pub struct Bar1D {
    /// Elastic modulus (Pa).
    pub e_mod: f64,
    /// Density (kg/m^3).
    pub density: f64,
    /// Cross-sectional area (m^2).
    pub area: f64,
    /// Total length (m).
    pub length: f64,
    /// Element length (m).
    pub h: f64,
    /// Number of elements. There are `nel + 1` nodes.
    pub nel: usize,

    /// Nodal displacements (m).
    pub u: Vec<f64>,
    /// Nodal velocities (m/s), live at `t - dt/2`.
    pub v: Vec<f64>,
    /// Nodal masses (kg), row-sum lumped.
    pub mass: Vec<f64>,
    /// Internal nodal forces (N). Scratch, rebuilt by `assemble_internal_forces`.
    pub f_int: Vec<f64>,

    /// `EA / h` (N/m).
    pub k_axial: f64,
    /// Time step (s).
    pub dt: f64,
    /// Steps taken so far.
    pub step: usize,
    /// Left-end constraint.
    pub left: LeftEnd,

    /// Penalty stiffness (N/m) of a rigid wall at `x = 0`. `None` disables contact.
    pub wall: Option<f64>,
    /// Contact force magnitude on node 0 at the last step (N).
    pub contact_force: f64,
}

impl Bar1D {
    /// Build a uniform mesh in a zero initial state.
    ///
    /// The time step is intentionally not chosen here; call
    /// [`Bar1D::stability_dt`] and scale it.
    pub fn new(e_mod: f64, density: f64, area: f64, length: f64, nel: usize) -> Self {
        assert!(nel >= 1, "need at least one element");
        assert!(e_mod > 0.0, "E must be positive");
        assert!(density > 0.0, "density must be positive");
        assert!(area > 0.0, "area must be positive");
        assert!(length > 0.0, "length must be positive");

        let h = length / nel as f64;
        let nnodes = nel + 1;
        let node_mass = density * area * h;

        let mut mass = vec![node_mass; nnodes];
        // Row-sum lumping leaves half an element of mass at each free end.
        mass[0] = node_mass * 0.5;
        mass[nnodes - 1] = node_mass * 0.5;

        Self {
            e_mod,
            density,
            area,
            length,
            h,
            nel,
            u: vec![0.0; nnodes],
            v: vec![0.0; nnodes],
            mass,
            f_int: vec![0.0; nnodes],
            k_axial: e_mod * area / h,
            dt: 0.0,
            step: 0,
            left: LeftEnd::Fixed,
            wall: None,
            contact_force: 0.0,
        }
    }

    /// Number of nodes.
    pub fn nnodes(&self) -> usize {
        self.nel + 1
    }

    /// Node coordinate `i * h`.
    pub fn node_x(&self, i: usize) -> f64 {
        i as f64 * self.h
    }

    /// Stress wave speed `c = sqrt(E / rho)` (m/s).
    pub fn wave_speed(&self) -> f64 {
        (self.e_mod / self.density).sqrt()
    }

    /// Median density `rho c A` (kg/m^2 s), the impedance the wall sees.
    pub fn impedance(&self) -> f64 {
        self.density * self.wave_speed() * self.area
    }

    /// Stability limit `h / c` for the highest mode of the uniform mesh.
    ///
    /// The stiffest mode of a row of two-node bar elements with lumped mass sits
    /// at `omega = 2c/h` (complex conjugate pair at the Brillouin-zone edge), and
    /// symplectic Euler is stable for `dt * omega < 2`, so the bound is `h/c`.
    pub fn stability_dt(&self) -> f64 {
        self.h / self.wave_speed()
    }

    /// Stability limit imposed by the penalty spring, `2 / sqrt(k_pen / m_end)`.
    ///
    /// The end node carries the smallest lumped mass, so it governs.
    pub fn contact_stability_dt(&self) -> Option<f64> {
        self.wall.map(|k| {
            let omega = (k / self.mass[0]).sqrt();
            2.0 / omega
        })
    }

    /// Time step that satisfies both the bar and the contact limit, at
    /// `safety` times each bound.
    pub fn safe_dt(&self, safety: f64) -> f64 {
        let bar = safety * self.stability_dt();
        match self.contact_stability_dt() {
            Some(c) => bar.min(safety * c),
            None => bar,
        }
    }

    /// Set the time step (s).
    pub fn set_dt(&mut self, dt: f64) {
        assert!(dt > 0.0, "dt must be positive");
        self.dt = dt;
    }

    /// Sample a displacement field onto the nodes.
    pub fn set_initial_displacement(&mut self, f: impl Fn(f64) -> f64) {
        assert_eq!(self.step, 0, "initialise before stepping");
        for i in 0..self.nnodes() {
            self.u[i] = f(self.node_x(i));
        }
    }

    /// Sample a velocity field onto the nodes.
    pub fn set_initial_velocity(&mut self, f: impl Fn(f64) -> f64) {
        assert_eq!(self.step, 0, "initialise before stepping");
        for i in 0..self.nnodes() {
            self.v[i] = f(self.node_x(i));
        }
    }

    /// Add deterministic broadband noise, used to excite every mode in the
    /// stability check. Amplitude is relative to `scale`.
    pub fn perturb_with_noise(&mut self, scale: f64, seed: u64) {
        let mut rng = XorShift64::new(seed);
        for x in self.u.iter_mut() {
            *x += (rng.next_unit() - 0.5) * scale;
        }
    }

    /// Assemble internal nodal forces from the current displacements, including
    /// the penalty wall if one is active.
    pub fn assemble_internal_forces(&mut self) {
        self.f_int.fill(0.0);
        let k = self.k_axial;
        for e in 0..self.nel {
            let f = k * (self.u[e + 1] - self.u[e]);
            self.f_int[e] -= f;
            self.f_int[e + 1] += f;
        }

        self.contact_force = 0.0;
        if let Some(k_pen) = self.wall {
            let penetration = (-self.u[0]).max(0.0);
            self.contact_force = k_pen * penetration;
            // Push node 0 in +x, away from the wall. Internal forces are
            // subtracted from the update, so a negative entry accelerates +x.
            self.f_int[0] -= self.contact_force;
        }
    }

    /// Advance one step.
    pub fn step(&mut self) {
        assert!(self.dt > 0.0, "call set_dt first");
        self.assemble_internal_forces();

        let n = self.nnodes();
        for i in 0..n {
            self.v[i] -= self.dt * self.f_int[i] / self.mass[i];
        }

        if self.left == LeftEnd::Fixed {
            self.v[0] = 0.0;
        }

        for i in 0..n {
            self.u[i] += self.dt * self.v[i];
        }

        if self.left == LeftEnd::Fixed {
            self.u[0] = 0.0;
        }

        self.step += 1;
    }

    /// Advance `steps` steps.
    pub fn advance(&mut self, steps: usize) {
        for _ in 0..steps {
            self.step();
        }
    }

    /// Advance `steps` steps, pushing mid-step energy into `history` after each.
    pub fn advance_recording(&mut self, steps: usize, history: &mut EnergyHistory) {
        for _ in 0..steps {
            self.step();
            history.push(self.time(), self.total_energy());
        }
    }

    /// Current time (s).
    pub fn time(&self) -> f64 {
        self.step as f64 * self.dt
    }

    /// Displacement at the half step, `u^(n+1/2) = u^(n+1) - dt/2 * v^(n+1/2)`.
    ///
    /// Velocities live at `n+1/2`, so this is the displacement field at the same
    /// time level in a staggered scheme. Energy must be built from these, not
    /// from the raw `u`.
    pub fn u_mid(&self, i: usize) -> f64 {
        self.u[i] - 0.5 * self.dt * self.v[i]
    }

    /// Kinetic energy from the staggered velocities (J).
    pub fn kinetic_energy(&self) -> f64 {
        0.5 * self
            .mass
            .iter()
            .zip(&self.v)
            .map(|(m, v)| m * v * v)
            .sum::<f64>()
    }

    /// Elastic strain energy at the mid-step positions (J).
    pub fn strain_energy(&self) -> f64 {
        let mut se = 0.0;
        for e in 0..self.nel {
            let du = self.u_mid(e + 1) - self.u_mid(e);
            se += 0.5 * self.k_axial * du * du;
        }
        se
    }

    /// Energy stored in the penalty spring at the mid-step position (J).
    pub fn contact_energy(&self) -> f64 {
        match self.wall {
            Some(k) => {
                let p = (-self.u_mid(0)).max(0.0);
                0.5 * k * p * p
            }
            None => 0.0,
        }
    }

    /// Total energy (J) with velocities and displacements at the same time level.
    ///
    /// Kinetic energy uses `v^(n+1/2)`; strain and contact energy use
    /// `u^(n+1/2)`. Mixing the raw `u^(n+1)` with `v^(n+1/2)` produces a spurious
    /// `O(dt)` offset that looks like drift.
    pub fn total_energy(&self) -> f64 {
        self.kinetic_energy() + self.strain_energy() + self.contact_energy()
    }

    /// Largest nodal displacement magnitude (m).
    pub fn max_displacement(&self) -> f64 {
        self.u.iter().fold(0.0f64, |acc, u| acc.max(u.abs()))
    }

    /// Total axial momentum (kg m/s).
    pub fn momentum(&self) -> f64 {
        self.mass.iter().zip(&self.v).map(|(m, v)| m * v).sum()
    }

    /// Centre-of-mass velocity (m/s).
    pub fn com_velocity(&self) -> f64 {
        self.momentum() / self.mass.iter().sum::<f64>()
    }
}

/// Tracks total energy so the scoreboard can report bounded oscillation and
/// genuine drift separately.
#[derive(Clone, Debug, Default)]
pub struct EnergyHistory {
    initial: f64,
    min: f64,
    max: f64,
    last: f64,
    /// Samples for the least-squares trend, as `(t, E)`.
    samples: Vec<(f64, f64)>,
}

impl EnergyHistory {
    /// Start recording.
    pub fn new(initial_energy: f64) -> Self {
        Self {
            initial: initial_energy,
            min: initial_energy,
            max: initial_energy,
            last: initial_energy,
            samples: vec![(0.0, initial_energy)],
        }
    }

    /// Record a sample at time `t`.
    pub fn push(&mut self, t: f64, e: f64) {
        self.min = self.min.min(e);
        self.max = self.max.max(e);
        self.last = e;
        self.samples.push((t, e));
    }

    /// Initial energy.
    pub fn initial(&self) -> f64 {
        self.initial
    }

    /// Half the peak-to-peak swing relative to the initial energy.
    pub fn oscillation(&self) -> f64 {
        if self.initial == 0.0 {
            return 0.0;
        }
        0.5 * (self.max - self.min) / self.initial.abs()
    }

    /// Largest absolute deviation from the initial energy, relative.
    pub fn max_deviation(&self) -> f64 {
        if self.initial == 0.0 {
            return 0.0;
        }
        let lo = (self.min - self.initial).abs();
        let hi = (self.max - self.initial).abs();
        lo.max(hi) / self.initial.abs()
    }

    /// Difference between the last and first sample, relative to the first.
    pub fn end_to_end_drift(&self) -> f64 {
        if self.initial == 0.0 {
            return 0.0;
        }
        (self.last - self.initial).abs() / self.initial.abs()
    }

    /// Least-squares slope of energy against time, scaled to the whole run and
    /// relative to the initial energy. This is phase-independent and is the
    /// honest measure of "drift".
    pub fn trend_drift(&self) -> f64 {
        let n = self.samples.len();
        if n < 2 || self.initial == 0.0 {
            return 0.0;
        }
        let nf = n as f64;
        let mean_t = self.samples.iter().map(|s| s.0).sum::<f64>() / nf;
        let mean_e = self.samples.iter().map(|s| s.1).sum::<f64>() / nf;
        let mut num = 0.0;
        let mut den = 0.0;
        for (t, e) in &self.samples {
            num += (t - mean_t) * (e - mean_e);
            den += (t - mean_t) * (t - mean_t);
        }
        if den == 0.0 {
            return 0.0;
        }
        let slope = num / den;
        let t_end = self.samples[n - 1].0;
        (slope * t_end).abs() / self.initial.abs()
    }

    /// Maximum energy over the samples taken in `[t0, t1]` (inclusive).
    pub fn max_in(&self, t0: f64, t1: f64) -> Option<f64> {
        self.samples
            .iter()
            .filter(|(t, _)| *t >= t0 && *t <= t1)
            .map(|(_, e)| *e)
            .reduce(f64::max)
    }
}

/// Small deterministic xorshift RNG, so noise-perturbed runs reproduce exactly.
struct XorShift64 {
    state: u64,
}

impl XorShift64 {
    fn new(seed: u64) -> Self {
        Self {
            state: seed.max(1),
        }
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.state = x;
        x
    }

    /// Uniform in [0, 1).
    fn next_unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}
