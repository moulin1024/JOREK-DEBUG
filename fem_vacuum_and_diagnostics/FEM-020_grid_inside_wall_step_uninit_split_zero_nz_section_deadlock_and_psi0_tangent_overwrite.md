# FEM-020: `grid_inside_wall.f90` STEP `leg_split_location_step` Uninitialized Outputs Below `0.5992 * z_limit`, `nZ_lower_outer == 0` State-Machine Deadlock, & $\psi = 0$ Contour Bezier Tangent Overwrite

| Field | Value |
|---|---|
| **Bug ID** | `FEM-020` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (STEP Divertor `leg_split_location_step` Starts Scan at `i = 300` [`0.5992 * z_limit`], Leaving `intent(out) :: common_z, inner_r, outer_r` Uninitialized Whenever Split Lies Below `0.5992 * z_limit`; `nZ_lower_outer == 0` Traps `in_section == 0` Because `double_intersection_polygon` Only Transitions From `1` or `3`; `psi /= 0` Sentinel at `L203` Overwrites Bezier Tangents on the $\psi = 0$ Contour; & `grid_initial` Is Exported With `n_dof = 0` While Leaking `psi_eqdsk`)** |
| **Category** | Wall-Bounded $(R, Z)$ Initial Grid Builder (`grids/grid_inside_wall.f90`) |
| **Affected File(s)** | [grids/grid_inside_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L70), [L177-L241](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L177-L241), [L320-L330](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L320-L330), [L1220-L1380](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1220-L1380), [L1520-L1685](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1520-L1685), [L1770-L1785](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1770-L1785) |
| **Affected Models** | All tokamak models (`199`–`750`) using `RZ_grid_inside_wall = .true.` (especially `STEP`, `MASTU`, and single-branch wall contours) |
| **Trigger Conditions** | **Bug 1:** `STEP` divertor wall geometry with leg bifurcation $|Z| < 0.5992\,|Z_{\text{limit}}|$; **Bug 2:** Wall contours without a separate lower-outer pocket (`nZ_lower_outer == 0`); **Bug 3:** Any EQDSK/analytical equilibrium whose $\psi = 0$ contour crosses the wall-bounded mesh |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [FEM-007](FEM-007_grid_inside_wall_negative_jacobian_step_zlines_and_oob.md), which covers `xjac < 0` element vertex ordering, `determine_zlines_step` `total_height`, and `R_wall(0)`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `leg_split_location_step` Hardcodes `do i = 300, 500`, Leaving `intent(out)` Outputs Uninitialized (`L1543-L1685`)

In [grids/grid_inside_wall.f90:L1543-L1628](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1543-L1628), `leg_split_location_step` discretizes $[0, z_{\text{limit}}]$ into `500` steps (`z = z_limit * dble(i-1)/499.d0`) and searches **only `do i = 300, 500`** ($|z| \ge \frac{299}{499}|z_{\text{limit}}| = \mathbf{0.5992\,|z_{\text{limit}}|}$) for the transition from 2 to 4 wall intersections! Whenever a STEP-style double-leg wall bifurcates below `0.5992 * z_limit` (or has $> 2$ intersections already at `i = 300`), the `if` branch never fires and **`intent(out) :: common_z, inner_r, outer_r` return completely uninitialized** (`sNaN` crash under `DEBUG=1` or garbage mesh coordinates!).

### 1.2 `nZ_lower_outer == 0` Deadlocks the `in_section` Polygon-Section State Machine (`L1282-L1378`)

In `grid_inside_wall.f90:1282-1378`, `in_section` is initialized to `0` when `nZ_lower_outer == 0` (otherwise `1`). However, the multi-branch transition block (`double_intersection_polygon`) only transitions `in_section` **from `1 -> 2` or from `3 -> 4`**, never handling `in_section == 0`! Thus any contour with `nZ_lower_outer == 0` remains permanently stuck in `in_section == 0`, misclassifying all subsequent core and upper-divertor $Z$-slices!

### 1.3 `psi /= 0` Sentinel (`L203-L241`) Treats Valid Physical $\psi = 0.0$ Nodes as Uninitialized + `n_dof = 0` Export & `psi_eqdsk` Leak (`L70, L323, L1524, L1777`)

1. **Physical $\psi = 0$ Used as "Unvisited" Sentinel (`L177-L241`):** `grid_inside_wall` tests `if (node%values(1,1,1) /= 0.d0)` (`L203`) to detect whether a node has already been populated! Because physical poloidal magnetic flux $\psi(R, Z)$ routinely crosses **`0.0` Webers** inside the plasma or SOL (every EQDSK equilibrium with $\psi_{\text{axis}} < 0 < \psi_{\text{wall}}$!), any node lying on the $\psi = 0$ contour is misclassified as uninitialized and has its Bezier geometric tangents/values overwritten!
2. **`grid_initial` Exported Before DOF Indexing (`L323`) & Leaked `psi_eqdsk` (`L70, L1777-L1778`):** Exports `grid_initial` while `node_list%n_dof` is still `0`, and allocates `psi_eqdsk` without deallocating it on return.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_020`).

---

## 3. Fix Proposals

1. Start `leg_split_location_step` from `i = 2` (tracking the previous slice's intersection count `n_prev`) and initialize `common_z, inner_r, outer_r` with an explicit error abort if no `2 -> 4` bifurcation is found.
2. Initialize `in_section = 2` (core single-chord state) when `nZ_lower_outer == 0` at `L1285`.
3. Replace the `values(1,1,1) /= 0.d0` sentinel (`L203`) with an explicit `logical :: node_initialized(n_nodes)` mask, set `n_dof` before exporting `grid_initial`, and deallocate `psi_eqdsk` before returning.
