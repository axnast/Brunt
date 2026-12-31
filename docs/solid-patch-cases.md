# Solid patch tests — cases and pass limits, frozen before implementation

These are the case definitions for the 8-node hexahedral solid element. They are
committed **before** the element is written. Nothing here may be changed after a
result is seen; a case that fails is published in `BENCHMARKS.md` with the same
prominence as a case that passes.

The plan's Stage 1 gate names "shell and solid patch tests". This file is the
solid half. The shell half is `docs/shell-patch-cases.md`.

## Element under test

**8-node trilinear hexahedron (hex8), 3 dof per node, isoparametric.**

The reference element is the one a crash code actually ships: hex8, because it
fills volumes cheaply and every mesh generator produces it. The question these
cases answer is whether a given *integration and hourglass scheme* on that
element is complete, consistent and free of spurious modes.

Integration is part of the case, not an implementation detail: rows are labelled
with the scheme they were measured under, and the same row is run under both
candidate schemes where that is meaningful.

- **F, full integration** — 2×2×2 Gauss.
- **R, reduced integration** — 1-point Gauss at the element centre, with
  hourglass control.

## Material and geometry

Isotropic linear elastic, `E = 68.5 GPa`, `nu = 0.3` (the shell cases' aluminium,
so numbers are comparable across checkpoints). The unit cube `[0, L]^3`,
`L = 1 m`. Distortion is 20% of element size at interior nodes, deterministic
seed — the same generator and the same seed as the shell cases.

Scales, so every limit is dimensionless:

- energy: `E V`, with `V = L^3`.
- force: `E A`, with `A = (L/n)^2` the element face area for an `n^3` mesh.
- stress: `E`.

## A. Rigid-body motion

Six motions: three translations and three rotations. Rotations are taken to
finite angle, up to `pi/2`, with the exact rigid displacement and the exact
rigid rotation vector at every node. Node rotations do not exist here — a solid
has only translations — so the objectivity check is stricter than the shell's:
there is nowhere to hide a rotation error.

| Measure | Pass limit |
| --- | --- |
| Strain energy / `E V`, regular and distorted, `theta` up to `pi/2` | `<= 1e-12` |
| Internal force / `E A`, regular and distorted, `theta` up to `pi/2` | `<= 1e-9` |

A small-strain element with a linear strain measure will **not** pass this at
`theta = 1` — the Green–Lagrange strain of a rigid rotation is `O(theta^2)`.
That is the point of the row: it separates elements that carry a rotation into
their strain measure from elements that do not. If the element fails here, the
failure and the reason are published, and the fix is a corotational or
total-Lagrangian formulation, not a looser limit.

## B. Constant strain (the first-order patch test)

Uniform strain field applied to every node, `u = F x` with `F` a constant
matrix. On a distorted mesh this is the standard Irons first-order patch test:
the element must reproduce the field exactly, which requires the element's
`B` operator integrated over a distorted geometry to give back the constant
strain.

| Measure | Pass limit |
| --- | --- |
| Strain error, regular mesh | `<= 1e-10` absolute |
| Strain error, distorted mesh | `<= 1e-10` absolute |
| Stress error, regular and distorted | `<= 1e-8` relative |
| Strain energy vs `0.5 V sigma : eps` | `<= 1e-8` relative |

Cases in the suite: uniaxial stretch, equal biaxial stretch, pure shear, and a
general triaxial strain with all six components nonzero.

This row is where reduced integration is expected to fail on distorted meshes:
the centre-point `B` of a distorted hex is not the volume-averaged `B`, so the
single-point scheme cannot reproduce a constant strain on a non-parallelepiped
element. That is the same failure mode that eliminated Belytschko–Tsay for
shells, and it is expected to reappear here. It is measured under both schemes
and reported separately.

## C. Pure dilation

`u = eps I x`, a uniform expansion. Checks that the volumetric part alone is
reproduced, with zero deviatoric stress.

| Measure | Pass limit |
| --- | --- |
| Volumetric strain vs `3 eps` | `<= 1e-10` relative |
| Deviatoric stress / `E` | `<= 1e-10` |
| Energy vs `(9/2) K eps^2 V` | `<= 1e-8` relative |

## D. Spurious modes

A free `n^3` mesh, no boundary conditions, stiffness assembled and its
eigenvalues counted. A correct hex8 has exactly the 6 rigid-body modes and
nothing else. Any extra zero eigenvalue is a spurious mode — hourglass in the
reduced scheme, or a rank deficiency in the full scheme.

| Measure | Pass limit |
| --- | --- |
| Zero modes, free `2^3` mesh | exactly 6 |
| Zero modes, free `3^3` mesh | exactly 6 |
| Hourglass energy / `E V` for the 1-point scheme on the checkerboard mode | `> 0` |

The hourglass row exists only if the reduced scheme is reported. If it is
reported, a checkerboard nodal pattern must cost energy; if it costs nothing,
the scheme is rank-deficient and the row fails.

## E. Convergence, smooth solution

A manufactured solution, so the rate is measured against an exact answer rather
than another discretisation. Take `u` a smooth field on `[0,L]^3`, compute the
exact strain, stress and the body force `f = -div(sigma)`, and apply the exact
consistent nodal loads. Then the discrete solution must converge to the
manufactured `u` at the element's order.

Field: a quadratic in each coordinate, so the exact solution is inside
`C^0` hex8's ability to represent it only in the limit, and the rate is
meaningful:

```text
u_x = a sin(pi x) cos(pi y/2) cos(pi z/2)
u_y = b cos(pi x/2) sin(pi y) cos(pi z/2)
u_z = c cos(pi x/2) cos(pi y/2) sin(pi z)
```

with `a = b = c = 1e-4 m`. The body force is formed by numerical
differentiation of `sigma(u)` at quadrature points, so no hand-derived exact
`f` is needed and the reference cannot drift from the implementation.

| Measure | Pass limit |
| --- | --- |
| `L2` relative displacement error, order over 4→8→16 | `>= 1.9` and `<= 2.1` |
| `L2` relative displacement error at `16^3` | `<= 1e-3` |

Order 2 is the theoretical rate for hex8 in this norm; the window is
`1.9 – 2.1` as for the 1D bar, tight enough to catch a first-order element and
wide enough to accept the usual pre-asymptotic wobble.

## F. Near-incompressible response

Locking is not a patch test, but it is the failure that matters for existing
hex8 formulations. Uniaxial strain with `nu = 0.4999` on a `4^3` mesh: the
exact answer is `sigma_zz = (lambda + 2 mu) eps` and `sigma_xx = sigma_yy =
lambda eps`.

| Measure | Pass limit |
| --- | --- |
| `sigma_zz` error vs exact | `<= 5%` |
| Locking indicator: ratio of computed to exact axial stress | `>= 0.8` |

These are frozen at values a displacement-based fully-integrated hex8 is
expected to **fail**; the row is in the suite so that the failure is a
measurement rather than an assumption, and so that a mixed or B-bar formulation
added later can be scored against the same number.

## Reporting

Every case reports the measured value next to the limit, pass or fail, and the
scheme (F or R) it was measured under. Failures are published in
`BENCHMARKS.md`. If an element fails a row, the fix is a different formulation
or a corrected `B` operator — never a looser limit.

Hardware and toolchain as for cases 1–4: Ryzen 5 5500U, Windows, `rustc` release
build.
