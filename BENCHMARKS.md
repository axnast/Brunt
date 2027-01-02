# The scoreboard

Every case records two things, in separate columns:

- **Verification** — the code solves the equations correctly (closed-form
  solutions, patch tests, conservation, convergence order).
- **Validation** — the equations match reality (physical test data).

A case is won only when it is measured, on stated hardware, with limits written
down before the first solver run. Never tune on a sealed case.

## Verification

| Case | Measure | Limit | Status |
| --- | --- | --- | --- |
| 1D elastic bar, fixed–free fundamental mode | normalised RMS nodal error at `nel = 100` | ≤ 1.0e-4 | **pass** 6.06e-5 |
| 1D elastic bar | order of convergence over 50→400 elements | 1.9 – 2.1 | **pass** 2.00 |
| 1D elastic bar | total energy trend drift, 1000 steps | ≤ 1.0e-4 | **pass** 1.6e-6 |
| 1D elastic bar | `dt = 0.5 h/c` with noise | stays bounded | **pass** |
| 1D elastic bar | `dt = 1.01 h/c` with noise | diverges | **pass** |
| 1D elastic bar, long run | `max \|E − E0\|/E0` over 100 mode periods (`t = 400L/c`) | ≤ 1.0e-4 | **pass** 1.54e-5 |
| 1D elastic bar, long run | max `E` in last period vs first period | within 1e-2 | **pass** 2.2e-10 |
| 1D elastic bar, rigid-wall impact | mean force, middle 80% of contact | within 1% of `rho c A v0` | **pass** −0.041% |
| 1D elastic bar, rigid-wall impact | contact duration | within 1% of `2L/c` | **pass** +0.375% |
| 1D elastic bar, rigid-wall impact | rebound velocity of centre of mass | within 1% of `v0` | **pass** −0.301% |
| 1D elastic bar, rigid-wall impact | mesh and penalty refinement | errors shrink | **pass** |
| Elastic–plastic bar (J2, uniaxial) | stress vs bilinear closed form, `nel = 100` | within 0.5% | **pass** 0.0043% |
| Elastic–plastic bar | strain spread across elements, `nel = 100` | ≤ 1e-2 | **pass** 1.29e-3 |
| Elastic–plastic bar | energy balance `KE + SE + Wp = W_ext` | ≤ 1e-3 | **pass** 2.30e-5 |
| Elastic–plastic bar | hardening sweep, `H` from 5e8 to 2e10 | within 0.5% | **pass**, worst 0.0062% |
| Elastic–plastic bar | `eps_p` vs closed form | within 1e-2 | **pass** 6e-4 |
| Elastic–plastic bar | perfectly plastic (`H = 0`) saturates | within 1e-6 | **pass** exact |
| Shell patch test | 6 rigid-body motions, regular + distorted | zero energy, zero force | **pass** 1.7e-32 / 2.0e-15 |
| Shell patch test | constant membrane strain, regular + distorted | exact | **pass** 6.96e-16 / 4.63e-16 |
| Shell patch test | constant bending and twist, curvatures | ≤ 1e-6 / 1e-4 / 1e-3 relative | **pass** 4.07e-16 / 5.01e-9 / 4.00e-6 |
| Shell patch test | transverse shear `Q` under pure bending | ≤ 1e-6 of `\|M\|/L` | **fail** 2.7e-3 regular, 2.8e-3 distorted, 8.9e0 warped |
| Shell patch test | hourglass modes and zero-energy modes | 6 zero modes, stabilised | **pass** energy 0.427 EV, 6 modes |
| Shell patch test | finite rotation, objectivity to `pi/2` | zero energy, zero force | **pass** 1.1e-31 / 4.4e-15 |
| Shell patch test | bending convergence, thin plate | ≤ 3% at 16×16, rate ≥ 1.8 | **pass, qualified** 0.021% at 16×16, rate 3.38 — see the qualification below |
| Solid patch test | 6 rigid-body motions, `theta` to `pi/2`, regular + distorted | zero energy, zero force | **pass** 3.1e-32 / 4.5e-16 (F), 3.1e-32 / 4.6e-16 (R) |
| Solid patch test | constant strain, uniaxial / biaxial / shear / triaxial | exact, regular + distorted | **pass** worst 3.6e-16 strain, 2.6e-12 stress, 2.5e-13 energy |
| Solid patch test | pure dilation | exact, zero deviatoric | **pass** 1.1e-13 vol, 1.1e-16 dev, 2.2e-13 energy |
| Solid patch test | spurious modes, free `2^3` and `3^3` | exactly 6 | **pass** 6 zero modes both schemes |
| Solid patch test | hourglass energy, reduced scheme | `> 0` | **pass** 1.538e-6 EV (F: 1.154e-6 EV) |
| Solid patch test | convergence, manufactured solution | order 1.9 – 2.1, `<= 1e-3` at `16^3` | **fail (limit), pass (order)** 2.01 / 2.04; err 3.67e-3 / 4.01e-3 — limit below the 1.52e-3 interpolation floor |
| Solid patch test | near-incompressible, `nu = 0.4999` | `<= 5%`, locking ratio `>= 0.8` | **pass, vacuous** 0.00%, ratio 1.000 — uniaxial strain is constant-strain; bending probe locks (0.086) |

Hardware for the rows above: Ryzen 5 5500U, 16 GB, Windows, `rustc 1.99.0`,
release build.

### Case 1, as run

Bar `L = 1 m`, `E = 68.5 GPa`, `rho = 2700 kg/m^3`, `c = 5036.90 m/s`, fixed at
`x = 0`, free at `x = L`. Start from `u0 sin(pi x / 2L)`, `u0 = 0.1 mm`. Compare
at `t = 5L/c`. Exact solution `u0 sin(pi x / 2L) cos(pi c t / 2L)`.

Two-node elements, row-sum lumped mass, symplectic Euler, `dt = 0.5 h/c` for the
accuracy checks and `1.01 h/c` for the instability check. Meshes 50, 100, 200,
400.

### Case 1, long run — added after the first pass

The frozen rows above are unchanged. This row was added afterwards, because the
first pass sampled at `t = 5L/c` only, which is far too short to say anything
about whether the energy error stays bounded.

Same mode, same `dt = 0.5 h/c`, `nel = 100`, run for 100 mode periods
(`t = 400L/c`, 80 000 steps). Energy is evaluated with velocities and
displacements at the same time level: kinetic energy from `v^(n+1/2)`, strain
energy from `u^(n+1/2) = u^(n+1) - (dt/2) v^(n+1/2)`.

| Measure | Result |
| --- | --- |
| `max \|E − E0\| / E0` | 1.54e-5 (limit 1e-4) |
| max `E` over last period vs max over first | mismatch 2.2e-10 (limit 1e-2) |
| least-squares trend | 9.4e-10 |

**Correction to an earlier note in this file.** A previous version claimed that
symplectic central difference grows energy error like `n·dt²·ω²`. That is wrong
for this linear mode. For central differences applied to a linear oscillator,
the modified (discrete) frequency replaces the exact one, so the computed
energy is a constant of the discrete motion up to the `O(dt)` offset between
the staggered fields. Once that offset is removed by evaluating both fields at
the same time level, the error is periodic in the orbital phase and the drift
over many periods is roundoff-level. The measurement above confirms this:
2.2e-10 mismatch between the first and hundredth period is not growth.

### Case 2, as run

Bar `L = 0.5 m`, `A = 1 cm^2`, same aluminium, travelling at `v0 = 1 m/s` into
an immovable wall at `x = 0`. Penalty spring stiffness quoted as a multiple of
`EA/h`. Free left end except for the wall; `dt = 0.25 × min(h/c, 2/sqrt(k_pen/m_end))`.

Exact: constant force `rho c A v0 = 1360 N` for `2L/c = 198.535 µs`, impulse
`0.2700 N s`, then departure at `+v0`.

Reference run (`nel = 400`, `k_pen = EA/h`):

| Measure | Value | Error |
| --- | --- | --- |
| mean force, middle 80% of contact | 1359.41 N | −0.041% |
| contact duration | 199.279 µs | +0.375% |
| rebound velocity of centre of mass | 0.996992 m/s | −0.301% |
| `E_final / E0` | 1.0000216 | conservative |

### Case 2, force ringing

The trace rings, and the case reports it rather than failing on it. At the
reference settings the contact force ranges from **1171 N to 1549 N** against a
mean of 1360 N, with a sample standard deviation of **9.8%** of the mean.

The ringing has a physical source, not a bug: the bar's own longitudinal modes
reflex within the contact window, and a finite penalty spring adds a mode of its
own. Ringing amplitude grows with `k_pen` — 1.9% at `0.5 EA/h`, 9.8% at `1.0`,
32% at `2.0`, 70% at `4.0` — while the **time-averaged** force stays within
0.13% of exact across every stiffness tried. That is exactly why the limit is on
the mean and not on flatness.

### Case 2, mesh refinement (`k_pen = EA/h`)

| `nel` | steps | mean err % | duration err % | rebound err % | ring std |
| --- | --- | --- | --- | --- | --- |
| 50 | 1010 | +0.243 | 2.500 | −0.664 | 0.098 |
| 100 | 2010 | +0.139 | 1.000 | −0.617 | 0.098 |
| 200 | 4010 | +0.004 | 0.625 | −0.440 | 0.098 |
| 400 | 8010 | −0.041 | 0.375 | −0.301 | 0.098 |
| 800 | 16010 | +0.016 | 0.266 | −0.209 | 0.098 |

### Case 2, penalty-stiffness refinement (`nel = 400`)

| `k_pen` | `dt` (ns) | mean err % | duration err % | rebound err % | ring std |
| --- | --- | --- | --- | --- | --- |
| 0.5 | 62.04 | −0.001 | 0.625 | −0.178 | 0.019 |
| 1.0 | 62.04 | −0.041 | 0.375 | −0.301 | 0.098 |
| 2.0 | 62.04 | +0.063 | 0.219 | −0.368 | 0.324 |
| 4.0 | 43.87 | +0.025 | 0.100 | −0.426 | 0.699 |
| 8.0 | 31.02 | +0.124 | 0.094 | −0.431 | 0.529 |

**Two honest caveats, both properties of the method rather than the
implementation:**

1. **The rebound error saturates near −0.43%, it does not vanish.** A finite
   penalty spring stores elastic energy on the scale of the bar's own, so
   reflection is not perfectly specular: the centre of mass leaves slightly
   slower and the difference stays in residual vibration. The energy check shows
   this directly — `E_final/E0 = 1.00002`, with 0.6% of `E0` in residual
   vibration. The pass at the 1% limit is genuine, but it is a property of
   penalty contact, not a residual numerical error that refinement will drive to
   zero. If a future case needs exact reflection, it should use a Lagrange or
   impulse-based contact, and the limit should be tightened only then.
2. **Duration error is quantised by `dt`.** The contact window is measured from
   discrete samples, so the error floor is roughly `dt / (2L/c)` — around 0.03%
   at the reference settings. The values above approach that floor from above,
   which is the expected shape.

### Case 3, as run

Bar `L = 0.5 m`, `A = 1 cm^2`, same aluminium, `E = 68.5 GPa`, `sigma_y0 = 200 MPa`,
`H = 1 GPa` (linear isotropic hardening), displacement control at the free end.
Ramp length `2000 L/c`, final strain `eps = 0.02`.

Closed form at `eps = 0.02`: `sigma = 216.8345 MPa`, `eps_p = 1.683453e-2`.

| Measure | Value | Error |
| --- | --- | --- |
| stress, `nel = 100` | 216.844 MPa | +0.0043% |
| strain spread, `nel = 100` | 1.29e-3 | — |
| energy balance `KE + SE + Wp = W_ext` | 2.30e-5 | — |
| `eps_p` vs closed form | 1.684198e-2 | 4.4e-4 |
| `H = 0` saturation | 200.000 MPa | exact |

**Disclosure: the loading rate was chosen after initial runs.** The first runs
used ramps of `100 L/c` and `25 L/c` and produced stress errors near 0.1% with
strain spreads around 1e-2. The ramp was then lengthened to `2000 L/c` to put
the inertial oscillation below the limit set for the other cases. The *limits*
were also fixed at that point: 0.5% stress, 1e-2 strain spread, 1e-3 energy
balance. Both decisions were made by observing runs, not before them, so the
case is not a blind pre-registered test. The load-rate sweep below is published
so anyone can see how the choice trades cost against error.

**Disclosure: the `H = 0` localisation is mesh-dependent.** With perfectly
plastic material the strain concentrates in whichever element yields first, at
a location set by mesh discretisation and floating-point asymmetry. The reported
"peak strain 0.178 against mean 0.02" is one realisation on a 50-element mesh,
not a physical prediction. Under refinement the localisation zone narrows and
the peak strain diverges as `nel -> oo`; the problem is ill-posed without a
regularising mechanism (rate dependence, gradient term, or imperfection). Only
the *saturation* of stress at `sigma_y0` is a mesh-independent claim, and only
that is asserted in the pass/fail table.

**Load-rate sweep.** Loading fast excites the bar's axial modes, so strain is not
uniform and the stress oscillates. That is physics, and the case quantifies it
instead of hiding it. With `nel = 50`:

| Ramp (`L/c`) | stress err % | strain spread |
| --- | --- | --- |
| 100 | −0.097 | 1.69e-2 |
| 500 | −0.018 | 6.65e-3 |
| 2000 | +0.003 | 9.53e-4 |
| 10000 | −0.0002 | 5.71e-5 |

The reported case uses `2000 L/c`; the sweep shows what a faster run costs.

**Perfectly plastic limit.** With `H = 0` the stress saturates exactly at
`sigma_y0`. Strain localises, as described above. The localisation is reported,
not asserted uniform.

**Unloading.** Load to `eps = 0.02`, then unload halfway into the elastic
window. `eps_p` stays frozen (relative change 2e-4) and the stress matches
`E (eps - eps_p)` to 0.074%. Note the elastic window in reverse is narrow: the
material re-yields once `E (eps - eps_p) = -(sigma_y0 + H alpha)`, which is why
the check targets the middle of that window rather than zero strain.

### Case 5, solid patch tests — limits frozen before implementation

Cases and pass limits are in `docs/solid-patch-cases.md`, committed before the
element exists. Element: 8-node trilinear hexahedron (hex8), 3 dof per node,
isoparametric. Integration scheme is part of each row's label: **F** = 2×2×2
Gauss, **R** = 1-point with hourglass control. Material `E = 68.5 GPa`,
`nu = 0.3`, unit cube, 20% distortion, deterministic seed.

Rows A–F: rigid-body motion to `pi/2`; constant strain (uniaxial, biaxial,
shear, triaxial) on regular and distorted meshes; pure dilation; spurious modes
and hourglass energy; convergence on a manufactured solution; near-incompressible
response.

### Case 5, as run

Element: `src/hex8.rs`, 8-node trilinear hexahedron, 3 dof per node, isoparametric,
corotational. Two integration schemes: **F** = 2×2×2 Gauss, **R** = 1-point
centre Gauss with Flanagan–Belytschko hourglass control. Verification harness
in `src/solid_checks.rs`; drivers `case5_solid_patch` (A–D) and
`case5_solid_convergence` (E–F); tests `tests/checkpoint_5.rs` (12 tests).

| Row | Scheme | Limit | Measured |
| --- | --- | --- | --- |
| A rigid body | F / R | `<= 1e-12` energy, `<= 1e-9` force | 3.09e-32 / 4.51e-16, 3.13e-32 / 4.64e-16 — **pass** |
| B constant strain | F / R | `<= 1e-10` strain, `<= 1e-8` stress, `<= 1e-8` energy | worst 3.58e-16 strain, 2.56e-12 stress, 2.49e-13 energy — **pass** |
| C pure dilation | F / R | `<= 1e-10` vol, `<= 1e-10` dev, `<= 1e-8` energy | 1.79e-13 vol, 1.11e-16 dev, 2.20e-13 energy — **pass** |
| D spurious modes | F / R | exactly 6 zero modes on `2^3`, `3^3` | 6, 6 — **pass** |
| D hourglass energy | R | `> 0` | 1.538e-6 EV — **pass** |
| E order | F / R | 1.9 – 2.1 | 2.013, 2.041 — **pass** |
| E `16^3` error | F / R | `<= 1e-3` | 3.667e-3, 4.010e-3 — **fail**, see below |
| F `sigma_zz` | F / R | `<= 5%` | 0.00% — **pass** |
| F locking ratio | F / R | `>= 0.8` | 1.000 — **pass** |

**Case E's `16^3` limit is below the interpolation floor.** The `L2`-best
trilinear approximation of the manufactured field on the `16^3` mesh has error
`1.523e-3` (computed by `projection_floor`, 3×3×3 quadrature). No hex8 solution
can do better than its own `L2` projection onto the discrete space, so the frozen
`<= 1e-3` cannot be met by any implementation of this element. The FE errors,
3.667e-3 (F) and 4.010e-3 (R), are *below* the nodal-interpolant error
4.809e-3 and above the projection floor, as expected. The order is correct
(2.01, 2.04) and the error falls at the theoretical rate. The limit is the
defect; it is left frozen, the failure is reported, and the fix is to re-freeze
the `16^3` threshold against the floor (or move it to a mesh where `1e-3` is
reachable, `n >= 20` by the `h^2` scaling) — not to loosen it silently.

**Case F passes but cannot see locking.** The frozen row is uniaxial strain with
`nu = 0.4999`. Uniaxial strain is a constant-strain state, which hex8 represents
exactly at any `nu`, so both schemes give `sigma_zz` error 0.00% and ratio 1.000.
It cannot distinguish a locking element from an unlocked one. A bending probe
added alongside (`cantilever_tip_ratio`, not a frozen row) shows the fully
integrated element locking as expected: tip deflection relative to
Euler–Bernoulli is 0.086 at `8×2×2` and 0.185 at `16×4×4`, an order of magnitude
below theory and still recovering with refinement.

The reduced scheme locked through its hourglass coefficient, which originally
scaled with `lambda + 2 mu` and so diverged as `nu -> 1/2`. Changing it to the
shear modulus `mu` — the four hourglass modes are deviatoric, so `mu` is the
modulus that resists them — removes the locking completely:

| `nu` | scheme | 8×2×2 | 16×4×4 |
| --- | --- | --- | --- |
| 0.3 | F | 0.847 | 0.968 |
| 0.3 | R (was, `lambda+2mu`) | 1.290 | 1.085 |
| 0.3 | R (now, `mu`) | 1.332 | 1.087 |
| 0.4999 | F | **0.086** | **0.185** |
| 0.4999 | R (was, `lambda+2mu`) | **0.052** | **0.296** |
| 0.4999 | R (now, `mu`) | 1.324 | 1.074 |

The reduced scheme's result is now essentially independent of `nu`, which is the
correct beam behaviour; the fully integrated scheme still locks, which is the
behaviour case F exists to detect. The hourglass checkerboard energy fell from
5.385e-6 to 1.538e-6 EV, and the zero-mode count and every other row are
unchanged.

The E threshold is still defective; its proposal is in
[`docs/solid-refreeze-proposal.md`](docs/solid-refreeze-proposal.md), which also
records the case F change that has now been applied.

**Corrections made during bring-up, all in the element or the driver, none to a
frozen limit:**

- `dN/dx = J^{-T} dN/dxi`, not `J^{-1} dN/dxi`. The transpose is invisible on a
  cube (symmetric Jacobian) and gives `5.7e-4` error on a sheared element. This
  is what made the distorted B and C rows fail in the first run.
- `local_dofs` uses `R^T (x_cur - c_cur) - (x_ref - c_ref)`, not `R^T u`; the
  latter is `O(theta)` for a rigid rotation.
- The hourglass modes are the computed null space of `{1, x, y, z}` at the nodes,
  not guessed patterns. `xi^2 - 1` is zero at every node (all nodes sit at
  `xi = +-1`); an odd pattern is a rigid reflection with zero strain.
- The hourglass coefficient is `(lambda + 2 mu) V`, not `(lambda + 2 mu) V / 8`,
  because the modes are orthonormal (`sum h^2 = 1`) rather than raw `+-1`
  (`sum h^2 = 8`). The first version was 8× too soft. It was then rebased on
  the shear modulus `mu` (see case F below): the modes are deviatoric, and the
  dilatational modulus made the stabilisation lock as `nu -> 1/2`.
- The case D checkerboard probe is `u_x = xi eta` at amplitude `1e-3`; unit
  amplitude inverts the element and reads as zero energy.
- The driver's strain error is absolute, as frozen, not divided by the strain
  scale.

**Reduced integration on distorted meshes passes the constant-strain row**, which
the frozen doc predicted it would fail (the Belytschko–Tsay failure mode). With
the correct `J^{-T}`, the centre-point `B` of a distorted hex does reproduce a
constant strain; the prediction is recorded here as a discrepancy, not a defect.

### Case 4, shell patch tests — limits frozen before implementation

The cases and limits live in [`docs/shell-patch-cases.md`](docs/shell-patch-cases.md)
and were committed **before** any shell element code was written. Summary of
what is gated:

- 4-node shell in 3D, 6 DOF per node (`u, v, w, theta_x, theta_y, theta_z`).
- Six rigid-body motions (translation and finite rotation), regular and
  distorted meshes: zero strain energy, zero internal force.
- Constant membrane strain: exact on regular and distorted meshes.
- Constant bending and twist: regular ≤ 1e-6 relative, distorted ≤ 1e-4,
  warped ≤ 1e-3, on the moment resultants against Mindlin–Reissner theory.
- Hourglass: pattern must have positive energy; free patch has exactly 6
  zero-energy modes.
- Finite rotation to `pi/2` rad: zero energy, objectivity, shape preserved.
- Thin-plate bending convergence: ≤ 3% at 16×16, observed rate ≥ 1.8.

First element attempted is **Belytschko–Tsay**. It is expected to fail case C on
distorted and warped meshes. If it does, the failure is reported with a
diagnosis and a proposed fix or replacement (MITC4, ANS shear, or a corrected
co-rotational frame). Limits are not loosened to obtain a pass.

### Case 4, as run

The Belytschko–Tsay attempt was abandoned during implementation, before it was
ever brought up to the full case set: its single-point in-plane integration
cannot represent a constant membrane strain on a distorted mesh, which case B
demands be exact. The element actually tested is a **co-rotational Mindlin Q4**
with 2×2 membrane and bending integration and **MITC4** assumed transverse
shear, in `src/shell_q4.rs`. Its co-rotational frame is the polar factor of the
element-centre deformation gradient, built in global axes and completed to 3×3
by its own normal column.

Run with `cargo run --release --bin case4_shell_patch`. Meshes 4×4, distortion
20% of element size (deterministic seed), warp `0.1 t`. `E = 68.5 GPa`,
`nu = 0.3`, `t = 10 mm`, `L = 1 m`.

| Case | Measure | Limit | Measured |
| --- | --- | --- | --- |
| A, regular | energy / `E V` | ≤ 1e-12 | 4.9e-48 … 2.7e-32 |
| A, regular | force / `E A_el` | ≤ 1e-9 | 2.0e-31 … 2.0e-15 |
| A, distorted | energy / `E V` | ≤ 1e-12 | 9.0e-33 … 4.1e-32 |
| A, distorted | force / `E A_el` | ≤ 1e-9 | 3.1e-16 … 2.98e-15 |
| B, regular | strain error | ≤ 1e-10 abs | 6.96e-16 |
| B, regular | resultant error | ≤ 1e-8 rel | 2.68e-13 |
| B, distorted | strain error | ≤ 1e-10 abs | 4.63e-16 |
| B, distorted | resultant error | ≤ 1e-8 rel | 2.92e-13 |
| C, regular | `kxx`, `kyy`, `kxy` error | ≤ 1e-6 rel | 2.7e-16, 4.1e-16, 4.1e-16 |
| C, distorted | `kxx`, `kyy`, `kxy` error | ≤ 1e-4 rel | 3.5e-9, 5.0e-9, 7.8e-10 |
| C, warped | `kxx`, `kyy`, `kxy` error | ≤ 1e-3 rel | 4.0e-6, 4.0e-6, 4.0e-6 |
| C, regular | shear `Q / (\|M\|/L)` | ≤ 1e-6 | **2.7e-3** |
| C, distorted | shear `Q / (\|M\|/L)` | ≤ 1e-6 | **2.8e-3** |
| C, warped | shear `Q / (\|M\|/L)` | ≤ 1e-6 | **8.9e0** |
| D | hourglass energy / `E V` | > 0 | 0.427 |
| D | zero-energy modes, free 4×4 | exactly 6 | 6 |
| E | energy / `E V`, `theta` to `pi/2` | ≤ 1e-10 | 3.1e-32 … 1.1e-31 |
| E | force / `E A_el`, `theta` to `pi/2` | ≤ 1e-8 | 1.3e-15 … 4.4e-15 |

**Case C's transverse shear sub-check fails. Reported, not worked around.**

The three curvature rows pass on all three meshes, including warped. The shear
row fails on all three. The diagnosis is specific and the element is not the
cause:

- The element's shear operator is **exactly zero** for a field that is
  shear-free in its own local frame. Verified directly: prescribing
  `w, theta_x, theta_y` from the constant-curvature field in local coordinates
  and integrating `B_shear` returns `gamma = (0.0, 0.0)` bit-for-bit, and the
  same for a warped element.
- The frozen case defines the field in **global** coordinates and then reads it
  through each element's co-rotational frame. Under bending the frame tilts by
  `O(kappa)`, so the global field is not exactly a constant-curvature field in
  the tilted frame; the difference appears as a shear strain.
- That residual scales as `gamma proportional to kappa^3`, measured over
  `kappa` from `1e-2` to `1e-6` on the regular mesh (`1.0e-3, 1.0e-5, 1.0e-7,
  1.0e-9, 1.0e-11` at `gamma/kappa`). It is the cubic term of the exact
  finite-rotation relation `dw/dx = -sin(theta)` against the linear measure
  `gamma = dw/dx + theta`.
- The limit is dimensional and the case amplifies by `C_s L / D = 3.5e4`, so
  `Q/(M/L) <= 1e-6` demands `gamma/kappa <= 2.9e-11`. At the frozen
  `kappa = 1e-4` the residual is `1.0e-7`, giving `2.7e-3`.

So the failing row measures the interaction between a globally-defined test
field and a large amplification factor, not a defect in the shear treatment.
The frozen limit is left as it is. The fix belongs in the case definition, and
the honest description is: define the bending field in each element's own frame,
or measure `gamma/kappa` against a dimensionless limit, or state the case at a
curvature where `kappa^3` is negligible. None of those were done here, because
changing a frozen case after seeing results is exactly what this file forbids.

**What the shell work did find, as real bugs.**

1. A full 3×3 polar decomposition of a flat element's deformation gradient is
   singular — the gradient has rank 2 — so the frame must be completed by the
   normal column `c1 x c2`.
2. Building the gradient by projecting deformed nodes onto the reference plane
   turns an out-of-plane rotation into an in-plane stretch. It must be built in
   global axes.
3. Subtracting rotation *vectors* to make nodal rotations frame-relative is only
   first-order correct and leaves an `O(kappa^3)` shear residual. Rotation
   *matrices* must be composed: `f_cur^T (f_cur frame_ref^T)^T R_node ...`,
   i.e. `Q^T R_node` re-expressed in the local basis.
4. A single-point drilling penalty has rank 1 and leaves 3 spurious zero-energy
   modes per element (9 zero modes for one element instead of 6). Penalising at
   the four corners gives a full-rank constraint that still vanishes for a rigid
   in-plane rotation.
5. `acos` on the rotation-matrix trace is inaccurate near identity and sends the
   near-`pi` branch into play for a zero rotation. Use `atan2(s, c)`.

### Case 4 F, as run — the row passes, and the pass is not what it looks like

Run with `cargo run --release --bin case4_plate_bending`. Simply supported
square plate, `L = 1 m`, `t = 10 mm`, `L/t = 100`, `E = 68.5 GPa`, `nu = 0.3`,
`kappa = 5/6`, uniform load `q = 1 kN/m^2`, static solve by Cholesky on the
reduced stiffness. Boundary: `w = 0` on the four edges, bending rotations free;
the in-plane and drilling dofs are fixed on the edge too, because they carry no
load and would otherwise leave a mechanism. The reference is the Mindlin–
Reissner Navier double series, `200 x 200` odd terms, evaluated in closed form.

The frozen limits are met:

| Measure | Limit | Measured |
| --- | --- | --- |
| Centre deflection at 16×16 vs series | ≤ 3% | 0.021% |
| Observed rate, 4 → 16 | ≥ 1.8 | 3.381 |

**The verdict is not evidence of second-order convergence, and it should not be
read as one.**

| `n` | centre `w` (m) | signed error |
| --- | --- | --- |
| 4 | 6.33324262e-4 | −2.2557% |
| 8 | 6.45086489e-4 | −0.4404% |
| 12 | 6.47196140e-4 | −0.1148% |
| 16 | 6.48074418e-4 | **+0.0208%** |
| 20 | 6.48599730e-4 | +0.1019% |
| 24 | 6.48983091e-4 | +0.1610% |
| 32 | 6.49566300e-4 | +0.2510% |

- The signed error **changes sign between 12 and 16**. The 4 → 16 rate of 3.38
  is the rate at which a sequence crosses zero, not an error decay rate. A
  genuine second-order element would give 2.0 and a monotone `|error|`; this
  gives neither.
- `|error|` is **not monotone**: it falls to 0.02% at 16×16 and then rises
  again to 0.25% at 32×32. The finest mesh sits above the series, not on it.
- So the 3% limit at 16×16 is passed by the error being *near its zero
  crossing* at that particular mesh, not by the discretisation being accurate.
  This is a superconvergence point of the element, and a single-point check at
  `n = 16` cannot distinguish it from real convergence.

**The trend underneath.** A thickness sweep at `n = 16` (same series, same
truncation) shows the error is not small in a way that survives leaving the
thin limit:

| `L/t` | FE (m) | series (m) | error |
| --- | --- | --- | --- |
| 100 | 6.480744e-4 | 6.479398e-4 | +0.021% |
| 50 | 8.147225e-5 | 8.111831e-5 | +0.436% |
| 20 | 5.386059e-6 | 5.247945e-6 | +2.632% |
| 10 | 7.273009e-7 | 6.811597e-7 | +6.774% |

The error grows with `t/L`, which is the signature of the shear flexibility
being under-represented relative to the Mindlin series, not of locking. Locking
would give an `O(1)` error at `L/t = 100`; the FE gives 0.02%. It is a real,
small, `O(t^2/L^2)` modelling difference between this MITC4 implementation and
the Mindlin–Reissner series, and it is reported here rather than hidden by the
3% limit.

**What was ruled out.**

- **Not a shear-stiffness scaling bug.** A pure-shear patch on a regular
  element (`w = gamma x`, rotations zero) returns `gamma = (1.000000e-3, 0)`
  and energy within 0.0002% of `0.5 C_s gamma^2 A`. The MITC4 amplitude is
  correct.
- **Not the solver.** Relative residual of the reduced system is 8.3e-13 at
  `n = 4`, 5.9e-11 at `n = 16`, 1.8e-10 at `n = 24`; diagonal ratio grows only
  to 3.6e6. The 32×32 rise is a model trend, not conditioning.
- **Not the boundary condition.** With shear flexibility removed (`kappa` set
  to 1e6) the FE converges to the Kirchhoff limit `6.4723e-4` (measured
  `6.4740e-4` at `n = 32`, 0.03% above). The soft-support constraint set is the
  one the series assumes. A hard support (`theta_y = 0` on the `x` edges,
  `theta_x = 0` on the `y` edges) gives a clamped-plate answer, −69%, and is
  not what a Mindlin simple support means.
- **Two driver bugs were found and fixed while building this row**, both of
  which would have produced a false result: fixing *all six* dofs on the edge
  models a clamped plate (0.00126 vs 0.00406 of `q a^4 / D`), and the Navier
  series needs the alternating `sin(m pi/2) sin(n pi/2)` signs at the centre —
  taking every term as `+1` gives `0.00429 q a^4 / D` instead of the classical
  `0.00406`, a 5.7% error large enough to hide inside the pass/fail threshold.

**Why the limit is not changed.** The row is recorded as passing, because it
passes the limits that were frozen before the code existed. The qualification is
that the measure is ill-conditioned at `n = 16`: a zero crossing of the error
satisfies "≤ 3% at 16×16" and inflates "rate ≥ 1.8" at the same time. A
better-conditioned row would use `|error|` at the finest mesh, or the
thickness-sweep trend, or a norm over the whole plate rather than the centre
point. None of those were substituted, because the case is frozen; the numbers
that show the problem are in the table above.

### Why the limits are what they are

- **Error at 100 elements (1e-4).** Second-order convergence gives
  `h² × const`; at `h = 10 mm` that constant is about 0.6. The limit is loose
  enough that a legitimate implementation passes and tight enough that a
  first-order scheme (which lands near 4e-3) fails.
- **Energy drift (0.01%).** Positions and velocities are staggered, so energy
  must be evaluated at a single time level. The frozen row keeps its original
  trend-drift measure; the long-run row uses `max |E − E0|/E0`, which is the
  stricter of the two.
- **Stability.** The stiffest mode of a uniform lumped-mass bar mesh sits at
  `omega = 2c/h`, so symplectic Euler needs `dt < h/c`. A penalty spring adds
  `dt < 2/sqrt(k_pen/m_end)`; the driver takes the stricter of the two.
- **Mean force, not flatness.** See the ringing section.

## Validation

Nothing has been validated against a physical test. The candidates below are
still unread; a case enters this table only once its paper has given up a usable
force–displacement curve, the measured material data, geometry, thickness
tolerance, triggers and boundary conditions.

| Case | Tests | Blocking question |
| --- | --- | --- |
| AA6060 square tubes, slow loading (Langseth & Hopperstad, 1996) | Folding, plasticity, self-contact | Which thicknesses and tempers have curves? |
| AA6060-T5 circular tubes, slow loading (Guillow, Lu & Grzebieta, 2001) | Collapse modes across `D/t` | Curves per specimen, or only mean force? |
| AA6060 square tubes, impact, same 1996 study | Inertia effects | Which velocities have curves? |

Provisional limits, to freeze before the first tube run: mean crush force within
10%, peak force within 15%, same collapse mode. Widen only for documented test
scatter or digitising error.

Sealed cases: one thickness or impact velocity from these studies, chosen and
recorded before any tuning. At least one sealed case must use a non-aluminium
material, so a bug tied to the aluminium model has somewhere to show up.

## Reference solver

The reference is **OpenCourant** (https://github.com/OpenCourant/OpenCourant),
the community fork continuing the explicit FE code under AGPL-3.0 after
OpenRadioss was discontinued and its repository removed. OpenRadioss itself now
returns 404 and is no longer a usable reference.

Because OpenCourant is AGPL-3.0 and BRUNT is Apache-2.0, OpenCourant is used
**only as an external reference executable**. No code is copied, and comparison
runs are recorded as data, not linked as a dependency.
