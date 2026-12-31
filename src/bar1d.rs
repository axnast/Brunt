//! One-dimensional two-node bar element with lumped mass and explicit
//! central-difference time stepping.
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
//! first-order and will not pass the convergence check in `docs/BENCHMARKS.md`.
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
//! Positions and velocities are offset by half a step, which is why the raw
//! total energy oscillates even with no external work. The scheme is symplectic
//! so the oscillation is bounded and the mean does not drift; see
//! [`Bar1D::total_energy`] for how the scoreboard separates the two.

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

    /// Stability limit `h / c` for the highest mode of the uniform mesh.
    ///
    /// The stiffest mode of a row of two-node bar elements with lumped mass sits
    /// at `omega = 2c/h` (complex conjugate pair at the Brillouin-zone edge), and
    /// symplectic Euler is stable for `dt * omega < 2`, so the bound is `h/c`.
    /// The verification case steps at half of this.
    pub fn stability_dt(&self) -> f64 {
        self.h / self.wave_speed()
    }

    /// Set the time step (s). Stepping before this is called is a no-op clock.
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

    /// Assemble internal nodal forces from the current displacements.
    pub fn assemble_internal_forces(&mut self) {
        self.f_int.fill(0.0);
        let k = self.k_axial;
        for e in 0..self.nel {
            let f = k * (self.u[e + 1] - self.u[e]);
            self.f_int[e] -= f;
            self.f_int[e + 1] += f;
        }
    }

    /// Advance `steps` steps, pushing total energy into `history` after each.
    pub fn advance_recording(&mut self, steps: usize, history: &mut EnergyHistory) {
        for _ in 0..steps {
            self.step();
            history.push(self.time(), self.total_energy());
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

    /// Current time (s).
    pub fn time(&self) -> f64 {
        self.step as f64 * self.dt
    }

    /// End of the interval currently being stepped. With staggered positions
    /// and velocities, energy recorded during `advance_recording` is best
    /// compared at this time.
    pub fn time_end(&self) -> f64 {
        (self.step as f64 + 0.5) * self.dt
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

    /// Elastic strain energy (J).
    pub fn strain_energy(&self) -> f64 {
        let mut se = 0.0;
        for e in 0..self.nel {
            let du = self.u[e + 1] - self.u[e];
            se += 0.5 * self.k_axial * du * du;
        }
        se
    }

    /// Total energy (J).
    ///
    /// Positions and velocities are half a step apart, so this quantity
    /// oscillates at `O(omega * dt)` even in a perfectly conservative run. Use
    /// [`EnergyHistory`] to separate that bounded oscillation from real drift.
    pub fn total_energy(&self) -> f64 {
        self.kinetic_energy() + self.strain_energy()
    }

    /// Largest nodal displacement magnitude (m).
    pub fn max_displacement(&self) -> f64 {
        self.u.iter().fold(0.0f64, |acc, u| acc.max(u.abs()))
    }

    /// Total axial momentum (kg m/s).
    pub fn momentum(&self) -> f64 {
        self.mass.iter().zip(&self.v).map(|(m, v)| m * v).sum()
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

    /// Half the peak-to-peak swing relative to the initial energy.
    pub fn oscillation(&self) -> f64 {
        if self.initial == 0.0 {
            return 0.0;
        }
        0.5 * (self.max - self.min) / self.initial.abs()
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
