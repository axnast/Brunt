//! Two-node bar element with 1D J2 plasticity and lumped mass, explicit
//! central differences.
//!
//! # Internal force
//!
//! The axial strain in element `e` is `(u_R - u_L) / h`. The element carries a
//! single integration point (a two-node linear element cannot represent more),
//! so the stress is constant over the element. Internal nodal forces are
//! `+/- sigma A`.
//!
//! The plastic state is updated inside the force evaluation, from the total
//! strain at the *current* displacement, so the return map sees the increment
//! since the last update. This is the rate form; for a monotonic load it reduces
//! exactly to the closed-form bilinear response.

use crate::plastic1d::{J2Linear1D, PlasticState};

/// Bar mesh with 1D plasticity.
#[derive(Clone, Debug)]
pub struct PlasticBar {
    pub material: J2Linear1D,
    /// Density (kg/m^3).
    pub density: f64,
    /// Cross-sectional area (m^2).
    pub area: f64,
    /// Total length (m).
    pub length: f64,
    /// Element length (m).
    pub h: f64,
    /// Number of elements.
    pub nel: usize,

    pub u: Vec<f64>,
    pub v: Vec<f64>,
    /// Row-sum lumped masses.
    pub mass: Vec<f64>,
    pub f_int: Vec<f64>,
    /// Per-element stress (Pa).
    pub stress: Vec<f64>,
    /// Per-element plastic state.
    pub state: Vec<PlasticState>,

    pub dt: f64,
    pub step: usize,
}

impl PlasticBar {
    /// Build a uniform mesh in a zero initial state.
    pub fn new(material: J2Linear1D, density: f64, area: f64, length: f64, nel: usize) -> Self {
        assert!(nel >= 1);
        let h = length / nel as f64;
        let nnodes = nel + 1;
        let node_mass = density * area * h;
        let mut mass = vec![node_mass; nnodes];
        mass[0] = node_mass * 0.5;
        mass[nnodes - 1] = node_mass * 0.5;

        Self {
            material,
            density,
            area,
            length,
            h,
            nel,
            u: vec![0.0; nnodes],
            v: vec![0.0; nnodes],
            mass,
            f_int: vec![0.0; nnodes],
            stress: vec![0.0; nel],
            state: vec![PlasticState::default(); nel],
            dt: 0.0,
            step: 0,
        }
    }

    pub fn nnodes(&self) -> usize {
        self.nel + 1
    }

    pub fn node_x(&self, i: usize) -> f64 {
        i as f64 * self.h
    }

    /// Wave speed in the elastic regime.
    pub fn wave_speed(&self) -> f64 {
        (self.material.e_mod / self.density).sqrt()
    }

    /// Stability limit for the elastic modulus. Plasticity lowers the tangent
    /// modulus, so the elastic limit is the conservative one.
    pub fn stability_dt(&self) -> f64 {
        self.h / self.wave_speed()
    }

    pub fn set_dt(&mut self, dt: f64) {
        assert!(dt > 0.0);
        self.dt = dt;
    }

    /// Set the displacement field, and initialise the plastic state so it is
    /// consistent with that field (elastic predictor, no prior plasticity).
    pub fn set_initial_displacement(&mut self, f: impl Fn(f64) -> f64) {
        assert_eq!(self.step, 0, "initialise before stepping");
        for i in 0..self.nnodes() {
            self.u[i] = f(self.node_x(i));
        }
        for e in 0..self.nel {
            let eps = (self.u[e + 1] - self.u[e]) / self.h;
            let st = self.material.update(eps, &PlasticState::default());
            self.state[e] = st;
            self.stress[e] = st.stress;
        }
    }

    pub fn set_initial_velocity(&mut self, f: impl Fn(f64) -> f64) {
        assert_eq!(self.step, 0, "initialise before stepping");
        for i in 0..self.nnodes() {
            self.v[i] = f(self.node_x(i));
        }
    }

    /// Assemble internal forces and advance the plastic state.
    pub fn assemble_internal_forces(&mut self) {
        self.f_int.fill(0.0);
        for e in 0..self.nel {
            let eps = (self.u[e + 1] - self.u[e]) / self.h;
            let st = self.material.update(eps, &self.state[e]);
            self.state[e] = st;
            self.stress[e] = st.stress;
            let f = st.stress * self.area;
            self.f_int[e] -= f;
            self.f_int[e + 1] += f;
        }
    }

    /// Advance one step. Node 0 is held fixed; use `set_initial_displacement`
    /// with a zero at `x = 0` so that condition is consistent from the start.
    pub fn step(&mut self) {
        assert!(self.dt > 0.0, "call set_dt first");
        self.assemble_internal_forces();
        let n = self.nnodes();
        for i in 1..n {
            self.v[i] -= self.dt * self.f_int[i] / self.mass[i];
        }
        for i in 1..n {
            self.u[i] += self.dt * self.v[i];
        }
        self.step += 1;
    }

    pub fn advance(&mut self, steps: usize) {
        for _ in 0..steps {
            self.step();
        }
    }

    pub fn time(&self) -> f64 {
        self.step as f64 * self.dt
    }

    /// Uniform axial strain in element `e`.
    pub fn strain(&self, e: usize) -> f64 {
        (self.u[e + 1] - self.u[e]) / self.h
    }

    /// Total plastic dissipation (J).
    ///
    /// `integral sigma_y d alpha` summed over the volume. With
    /// `sigma_y = sigma_y0 + H alpha`, that integrates to
    /// `sigma_y0 alpha + 0.5 H alpha^2` — note the half, which is easy to miss.
    pub fn plastic_dissipation(&self) -> f64 {
        let vol = self.area * self.h;
        let mut w = 0.0;
        for st in &self.state {
            w += (self.material.yield_stress * st.alpha
                + 0.5 * self.material.hardening * st.alpha * st.alpha)
                * vol;
        }
        w
    }

    /// Elastic strain energy (J).
    pub fn strain_energy(&self) -> f64 {
        let vol = self.area * self.h;
        0.5 * self.stress.iter().map(|s| s * s / self.material.e_mod).sum::<f64>() * vol
    }

    pub fn kinetic_energy(&self) -> f64 {
        0.5 * self
            .mass
            .iter()
            .zip(&self.v)
            .map(|(m, v)| m * v * v)
            .sum::<f64>()
    }
}
