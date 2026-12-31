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
| 1D elastic bar, rigid-wall impact | mean force over middle 80% of contact | within 1% of `rho c A v0` | not started |
| 1D elastic bar, rigid-wall impact | contact duration | within 1% of `2L/c` | not started |
| 1D elastic bar, rigid-wall impact | rebound velocity of centre of mass | within 1% of `v0` | not started |
| 1D elastic bar, rigid-wall impact | mesh and penalty refinement | errors shrink | not started |
| Elastic–plastic bar (J2, uniaxial) | vs. closed form | TBD | not started |
| Shell patch test | rigid-body motion, constant strain | TBD | not started |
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

### Why the limits are what they are

- **Error at 100 elements (1e-4).** Second-order convergence gives
  `h^2 * const`; at `h = 10 mm` that constant is about 0.6. The limit is loose
  enough that a legitimate implementation passes and tight enough that a
  first-order scheme (which lands near 4e-3) fails.
- **Energy drift (0.01%).** Positions and velocities are staggered, so total
  energy oscillates at about `4e-3` in this case. That oscillation is bounded
  and phase-dependent, so it is reported, not limited. The limit applies to the
  least-squares trend of energy against time, which is what would actually
  accumulate.
- **Stability.** The stiffest mode of a uniform lumped-mass bar mesh sits at
  `omega = 2c/h`, so symplectic Euler needs `dt < h/c`. `0.5 h/c` must be
  stable; `1.01 h/c` must blow up, or the time-step logic is not doing what it
  claims.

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

## Open question: energy drift versus the stability argument

The energy check passes comfortably (1.6e-6 against a 1e-4 limit), but the
reported oscillation is 3.9e-3 relative, and in a 1D symplectic run the energy
error of a single mode can grow like `n * dt^2 * omega^2`, which does not stay
bounded forever.

This case samples at `t = 5L/c` (about 10 mesh steps per element), so it never
sees the long-time regime. `docs/` should get a long-run check: the same mode,
100 mode periods, same drift limit, so the claim "the oscillation is bounded"
is measured rather than assumed.
