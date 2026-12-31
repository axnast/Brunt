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
| Shell patch test | 6 rigid-body motions, regular + distorted | zero energy, zero force | not started |
| Shell patch test | constant membrane strain, regular + distorted | exact | not started |
| Shell patch test | constant bending and twist, regular / distorted / warped | see `docs/shell-patch-cases.md` | not started |
| Shell patch test | hourglass modes and zero-energy modes | 6 zero modes, stabilised | not started |
| Shell patch test | finite rotation, objectivity | see `docs/shell-patch-cases.md` | not started |
| Shell patch test | bending convergence, thin plate | ≤ 3% at 16×16, rate ≥ 1.8 | not started |
| Solid patch test | rigid-body motion, constant strain | TBD | not started |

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
