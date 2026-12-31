# Shell patch tests — cases and pass limits, frozen before implementation

Committed **before** any shell element code exists. The numbers below are the
gate; they are not adjusted after seeing results. If the element cannot meet
them, that is recorded as a failure with the diagnosis, not met by widening the
limits.

Case 4 in [`BENCHMARKS.md`](BENCHMARKS.md).

## The element

A 4-node quadrilateral shell in **3D**, with **6 degrees of freedom per node**:

```
u_i = (u, v, w, theta_x, theta_y, theta_z)_i      i = 1..4
```

Translations and rotations about the three global axes. No drilling
stabilisation is added to satisfy these tests; if the element needs it, that is
part of what is being measured.

Element type for the first attempt: **Belytschko–Tsay (BT)**, the standard
4-node explicit shell: co-rotational local frame, single in-plane integration
point for membrane and transverse shear, 2×2 for bending, and hourglass control
by the standard stiffness-based scheme.

Belytschko–Tsay is expected to have trouble with bending on distorted and
warped meshes. That is the point of running these tests. A failure is reported
with the diagnosis and a proposed fix or replacement element. **Limits are not
loosened to obtain a pass.**

## Geometry

- Square plate, side `L = 1 m`, thickness `t = 10 mm`, in the `x`–`y` plane.
- `E = 68.5 GPa`, `nu = 0.3`, `rho = 2700 kg/m^3` (same aluminium as cases 1–3).
- Meshes, each used in regular and distorted form:

| Mesh | `N x N` | Nodes | Elements | Element size |
| --- | --- | --- | --- | --- |
| coarse | 4 × 4 | 25 | 16 | 250 mm |
| medium | 8 × 8 | 81 | 64 | 125 mm |
| fine | 16 × 16 | 289 | 256 | 62.5 mm |

- **Distorted** means each interior node is displaced from its regular position
  by a fixed pseudo-random offset of up to **20% of the element size**, using a
  deterministic seed so the mesh is reproducible. Boundary nodes stay on the
  boundary.
- **Warped** (a separate variant, for the bending tests only): interior nodes
  are given an out-of-plane offset `z = 0.1 t * sin(2 pi x / L) sin(2 pi y / L)`.

## Reference quantities

For every case the reference is computed from **3D elasticity or plate theory in
closed form**, not from another finite element code, so the test does not depend
on a second implementation agreeing with the first.

Plate bending uses the **Mindlin–Reissner** solution with shear correction
`kappa = 5/6`, since a BT shell is a Mindlin-type element. Both the thin
(`L/t = 100`) and thick (`L/t = 10`) regimes are tested, because locking and
shear-flexibility errors pull in opposite directions.

## The cases

All displacement units mm, rotation units rad, stress units MPa, strain
dimensionless. "Nodal" quantities are at nodes; `||.||_inf` is the maximum over
all nodes and all components.

### A. Six rigid-body motions — on regular and distorted meshes

Applied as prescribed nodal displacements/rotations; the element must produce
**zero strain energy** and **zero internal force**.

| # | Motion | Prescribed field |
| --- | --- | --- |
| A1 | Translation `x` | `u = delta` |
| A2 | Translation `y` | `v = delta` |
| A3 | Translation `z` | `w = delta` |
| A4 | Rotation about `x` | `v = -theta z`, `w = theta y`, `theta_x = theta` |
| A5 | Rotation about `y` | `u = theta z`, `w = -theta x`, `theta_y = theta` |
| A6 | Rotation about `z` | `u = -theta y`, `v = theta x`, `theta_z = theta` |

| Measure | Pass limit |
| --- | --- |
| Strain energy, all six motions | `<= 1e-12` of the corresponding `E * V` scale |
| Internal force `||f||_inf` | `<= 1e-9` of `E * A_element` scale |
| Translation exactness | displacement reproduced | `<= 1e-14` relative |

Applied with `delta = 1e-3 m` and `theta = 1e-3 rad`. A4–A6 are applied as
**finite** rotations (see case E).

### B. Constant membrane strain — regular and distorted

Prescribed displacement field giving uniform in-plane strain:

```text
u = eps_x * x + gamma_xy/2 * y
v = gamma_xy/2 * x + eps_y * y
w = 0
theta = 0
```

with `eps_x = eps_y = 1e-3` and `gamma_xy = 2e-3` (engineering shear).

| Measure | Pass limit |
| --- | --- |
| In-plane strain at every element, vs exact | `<= 1e-10` absolute |
| `N_xx`, `N_yy`, `N_xy` at every element, vs `C * eps` | `<= 1e-8` relative |
| Out-of-plane components `N_xz`, `N_yz`, `M` | `<= 1e-8` of `|N|_inf` |

This one has **no approximation in it**: a constant-strain field must be
reproduced exactly, on any mesh, by any conforming element. Distortion must not
change the answer at all.

### C. Constant bending and twist — regular, distorted, warped

Prescribed rotation field giving uniform curvature:

```text
theta_x =  kappa_yy * y
theta_y = -kappa_xx * x
theta_z =  kappa_xy * x            (twist)
w       = -0.5 * (kappa_xx x^2 + 2 kappa_xy x y + kappa_yy y^2)
```

with `kappa_xx = kappa_yy = kappa_xy = 1e-4 1/m` (applied separately, then
together).

Reference moment resultants from Mindlin–Reissner plate theory:

```text
M_xx = D (kappa_xx + nu kappa_yy)
M_yy = D (kappa_yy + nu kappa_xx)
M_xy = D (1 - nu) kappa_xy
D    = E t^3 / (12 (1 - nu^2))
```

| Measure | Pass limit |
| --- | --- |
| `M_xx`, `M_yy`, `M_xy` at every element, regular mesh | `<= 1e-6` relative |
| Same, distorted mesh | `<= 1e-4` relative |
| Same, warped mesh | `<= 1e-3` relative |
| Transverse shear `Q_x`, `Q_y` | `<= 1e-6` of `|M|_inf / L` |

**The distorted and warped limits are the ones a BT element is expected to
miss.** They are set here, before the code, at values that are meaningful
(1e-4 and 1e-3 relative on the moment resultants) rather than at whatever the
element happens to deliver.

### D. Hourglass / spurious mode check

A single element and a `4 x 4` patch, with **no boundary constraints** and no
applied load, given a perturbation in the hourglass pattern:

```text
w_i = -1, +1, +1, -1   (alternating in both directions)
```

| Measure | Pass limit |
| --- | --- |
| Strain energy of the pure hourglass pattern | `>= 1e-6` of the membrane energy scale |
| Hourglass mode in a free vibration, `nel = 16` | not among the lowest 4 modes |
| Zero-energy modes, free-floating patch | exactly **6** (the rigid-body modes) |

The first row asserts hourglass control **exists**; the third asserts there are
no *uncontrolled* zero-energy modes beyond the 6 rigid-body ones. Both matter:
too little stabilisation gives spurious mechanisms, too much gives locking in
case C.

### E. Finite rotation — rigid-body, regular and distorted

Rigid rotation by `theta` about a fixed axis, applied to the nodes as the exact
finite rotation, with the corresponding nodal rotations. `theta` from
`1e-3` to `pi/2` rad in steps, on the distorted mesh.

| Measure | Pass limit |
| --- | --- |
| Strain energy at `theta = pi/2` | `<= 1e-10` of `E * V` |
| Internal force | `<= 1e-8` of `E * A_element` |
| Shape preservation: max nodal position error vs exact rotation | `<= 1e-10 * L` |
| Objectivity: energy at `theta` equals energy at `0` for all `theta` | `<= 1e-10` relative |

Also: a *deformed* configuration (case B strain plus case E rotation) must give
the same energy as the strain alone. That is the objectivity test that catches
a non-co-rotational formulation.

### F. Convergence — bending, regular mesh

Uniform load and a square simply supported plate, thin (`L/t = 100`).

| Measure | Pass limit |
| --- | --- |
| Centre deflection, `16 x 16`, vs Mindlin–Reissner series | `<= 3%` |
| Observed convergence rate, 4→8→16 | `>= 1.8` |

Rate `>= 1.8` rather than 2.0 because the shear correction and the thin limit
slow convergence for Mindlin elements; below 1.8 indicates locking.

**As run, this measure is ill-conditioned and the limits above are unchanged.**
The element's signed error changes sign between `n = 12` and `n = 16`
(`-0.115%` to `+0.021%`), so the 4→16 rate measures a zero crossing rather than
a decay. `|error|` then rises again (`+0.101%` at 20, `+0.251%` at 32). The row
is recorded as passing because it passes the frozen limits; the evidence that
the pass is not second-order convergence is in `BENCHMARKS.md`, "Case 4 F, as
run". The frozen definition was not changed after seeing the result.

## Hardware and reporting

Same machine as cases 1–3 (Ryzen 5 5500U, Windows, `rustc` release). Every case
reports the measured value next to the limit, pass or fail, and the failure mode
when it fails. Cases that fail are published in `BENCHMARKS.md` with the same
prominence as cases that pass.

## If Belytschko–Tsay fails

Expected failure locations, in order of likelihood:

1. **Case C on the warped mesh** — a flat-projected local frame cannot represent
   a warped element; the membrane-bending coupling is spurious.
2. **Case C on the distorted mesh** — the single-point in-plane integration
   makes the bending stiffness mesh-distortion dependent.
3. **Case D** — hourglass control tuned for regular meshes over- or
   under-stiffens distorted ones.

The candidate fixes, to be evaluated and reported rather than assumed:

- **MITC4** (mixed interpolated tensorial components) for transverse shear,
  which removes shear locking by construction and is the standard replacement
  for BT when bending accuracy on distorted meshes matters.
- **Assumed natural strain (ANS)** for the transverse shear, combined with a
  full 2×2 in-plane integration.
- **Co-rotational update with a proper warping correction** for the local frame.

Whichever is adopted, these same limits apply unchanged.
