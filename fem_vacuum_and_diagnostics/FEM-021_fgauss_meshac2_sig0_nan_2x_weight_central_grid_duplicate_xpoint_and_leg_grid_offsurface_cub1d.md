# FEM-021: `fgauss.f90` & `meshac2.f90` `SIG = 0` `NaN` Poisoning & `2–3×` Mis-Weighted Grading, `define_central_grid` Duplicate `DOUBLE_NULL` X-Point Node, `define_leg_grid` Off-Surface `CUB1D`, & `high_resolution_wall` Crash

| Field | Value |
|---|---|
| **Bug ID** | `FEM-021` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`fgauss.f90` Divides by `SIG == 0` [`0/0 = NaN` Poisoning `100%` of Radial Mesh Knots `SG(2:NR-1)`] & Divides `(F1 + FACT*F2)/FACT` Instead of `/(1 + FACT)` [`2–3×` Density Error]; `meshac2.f90` Overwrites `SG(1) = 0` After Integrating `[SG(1), 1]`; `define_central_grid.f90` Creates an Orphaned Duplicate X-Point Node on Every `DOUBLE_NULL` Grid & Skips Ray `n_tht_mid`; `define_leg_grid.f90` Evaluates `0 /= 0` Dead Check & Euclidean Off-Surface `CUB1D`; & `high_resolution_wall.f90` Crashes on 2nd Call)** |
| **Category** | Radial Mesh Grading & Divertor Central/Leg Grid Utilities (`grids/grid_utils/{fgauss,meshac2,define_central_grid,define_leg_grid,high_resolution_wall}.f90`) |
| **Affected File(s)** | [grids/grid_utils/fgauss.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/fgauss.f90#L12-L61); [grids/grid_utils/meshac2.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/meshac2.f90#L4-L120); [grids/grid_utils/define_central_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_central_grid.f90#L405-L492), [L758-L845](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_central_grid.f90#L758-L845); [grids/grid_utils/define_leg_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_leg_grid.f90#L1090-L1200); [grids/grid_utils/high_resolution_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/high_resolution_wall.f90#L45-L70) |
| **Affected Models** | All tokamak models (`199`–`750`) using Gaussian radial mesh accumulation (`meshac2` / `fgauss`), `DOUBLE_NULL` wall-aligned grids (`define_central_grid`, `define_leg_grid`), or `high_resolution_wall` |
| **Trigger Conditions** | **Bug 1:** `meshac2` / `fgauss` with unused 2nd Gaussian width `SIG(2) == 0` (standard single-accumulation radial grading!) or `SG(1) > 0`; **Bug 2:** Every `DOUBLE_NULL` wall-aligned grid (`define_central_grid`); **Bug 3:** Curved divertor legs (`define_leg_grid`); **Bug 4:** Regridding / 2nd call or closed-limiter wall in `high_resolution_wall` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [FEM-006](FEM-006_polar_flux_and_square_polar_grid_builder_bugs.md) and [FEM-011](FEM-011_update_boundary_types_and_central_leg_final_grid_bugs.md))* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `fgauss.f90` Divides by Unused `SIG == 0` (`NaN` Mesh Poisoning) & Mis-Normalizes `(F1 + FACT*F2)/FACT` (`2–3×`), Plus `meshac2.f90` `SG(1) = 0` Clobber

1. **`0/0 = NaN` / `0 * Inf = NaN` When `SIG2 == 0` (`fgauss.f90:12-61`):** Users specifying a single radial accumulation zone (e.g. pedestal `W1 > 0, SIG1 > 0`, unused second zone `W2 = 0, SIG2 = 0`) call `meshac2` $\to$ `fgauss`. `fgauss` unconditionally evaluates `((X - POS2) / SIG2)**2` and `W2 / (SIG2 * sqrt(2*pi)) * exp(...)`! When `SIG2 == 0` (and `W2 == 0`), `0.0d0 / 0.0d0 = NaN` (at `X == POS2`) or `0.0d0 / 0.0d0` prefactor **`NaN` poisons 100% of integrated radial mesh knots `SG(2:NR-1)`**!
2. **Wrong Convex-Weight Denominator (`fgauss.f90:40-58`):** Combines baseline density `F1 = 1` with Gaussian bump `F2` via `(F1 + FACT * F2) / FACT = F1/FACT + F2` instead of `(F1 + FACT * F2) / (1.d0 + FACT)` (changing baseline weight by $1/\text{FACT}$ — a **`2×–3×` distortion** for `FACT = 0.3–0.5`!).
3. **`meshac2.f90:89-120` Overwrites Non-Zero Lower Bound `SG(1) = 0.d0`:** `meshac2` integrates `fgauss` over `[SG(1), 1.0d0]`, and then unconditionally overwrites `SG(1) = 0.d0` at the end, creating a discontinuous gap $[0, \text{SG}_{\text{in}}(1)]$ in the first radial element whenever `SG_in(1) > 0`!

### 1.2 `define_central_grid.f90` Creates an Orphaned Duplicate X-Point Node on Every `DOUBLE_NULL` Mesh & Skips Ray `j == n_tht_mid` (`L408-L490, L761, L797, L840`)

In [grids/grid_utils/define_central_grid.f90:L408-L490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_central_grid.f90#L408-L490), the node-allocation loop iterates up to `j < n_tmp` whereas the element-connectivity loop iterates up to `j < n_loop` (`n_tmp == n_loop + 1` in `DOUBLE_NULL`), **allocating an orphaned duplicate X-point node that is never referenced by any element** (leaving zero rows/columns in the global FEM matrix unless pruned!) while the inboard/outboard split conditions `< n_tht_mid` and `> n_tht_mid` (`L458-L466`) **skip ray `j == n_tht_mid`**.

### 1.3 `define_leg_grid.f90` Tautological `0 /= 0` Error Check & Off-Surface Euclidean `CUB1D`, Plus `high_resolution_wall.f90` Double-Alloc Crash & Dropped Final Segment

- **`define_leg_grid.f90:1097, 1181-1197`:** Resets `ifail = 0` immediately before checking `if (ifail /= 0)` (`0 /= 0` is **always `.FALSE.`**, silently ignoring failed flux-surface intersections!), and interpolates intermediate leg points using `CUB1D` in straight Euclidean `(R, Z)` chords instead of arc-length along the curved $\psi = \text{const}$ contour (pulling nodes off their target $\psi$ surface!).
- **`high_resolution_wall.f90:47-65`:** Allocates module arrays without `if (allocated(...)) deallocate(...)` (crashing with `Attempting to allocate already allocated variable` on regrid/2nd call) and loops `1..n_wall - 1` without closing the final segment `(n_wall -> 1)` on closed limiter contours.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_021`).

---

## 3. Fix Proposals

1. In `grids/grid_utils/fgauss.f90`: guard each Gaussian term with `if (W(k) > 0.d0 .and. SIG(k) > 0.d0)` and normalize by `(1.d0 + FACT)`; preserve caller `SG(1)` in `meshac2.f90`.
2. Unify `n_tmp` and `n_loop` and include `j == n_tht_mid` in `define_central_grid.f90`.
3. Remove the premature `ifail = 0` reset before `if (ifail /= 0)` and evaluate points along the $\psi$-contour spline in `define_leg_grid.f90`; guard `allocated(...)` and close segment `n_wall -> 1` in `high_resolution_wall.f90`.
