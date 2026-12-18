# FEM-019: `reorder_and_clean_flux_surfaces.f90` `UPPER_XPOINT` Private-Contour Wipeout, 8 Zero-Stride `DO`-Loop Aborts, Single-Null MAST/MAST-U Uninitialized `i_surf_wall` OOB, & 22 Unguarded `element(0)` Fallthroughs

| Field | Value |
|---|---|
| **Bug ID** | `FEM-019` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Single-Null `UPPER_XPOINT` Copies Uninitialized `R_up_priv_contour(1:0)` & Wipes `n_private_contour = 0`; 8 `do i_part = i_part_1, i_part_2, i_part_2 - i_part_1` Loops Crash on Zero Stride `i_part_1 == i_part_2` or `parts_index(0)` OOB; Single-Null MAST/MAST-U Passes Uninitialized `i_surf_wall_low/up` Into `find_Z_surface` OOB; & 22 Unguarded `find_RZ` Fallthroughs Index `element(0)`)** |
| **Category** | Wall-Aligned & Divertor Flux-Surface Grid Construction (`grids/grid_utils/{reorder_and_clean_flux_surfaces,find_strategic_points,define_new_grid_points}.f90`, `grids/grid_xpoint_data.f90`, `grids/grid_*xpoint_wall.f90`) |
| **Affected File(s)** | [grids/grid_utils/reorder_and_clean_flux_surfaces.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L1320-L1332), [L1472-L1484](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L1472-L1484), [L1625-L1635](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L1625-L1635), [L2065-L2095](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2065-L2095), [L2185-L2225](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2185-L2225), [L2430-L2490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2430-L2490), [L2590-L2635](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2590-L2635); [grids/grid_xpoint_data.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_data.f90#L23-L26); [grids/grid_utils/find_strategic_points.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_strategic_points.f90#L90-L98), [L490-L498](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_strategic_points.f90#L490-L498), [L610-L622](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_strategic_points.f90#L610-L622); [grids/grid_utils/define_new_grid_points.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_new_grid_points.f90#L595-L642); [grids/grid_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L600-L760); [grids/grid_upper_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L580-L740) |
| **Affected Models** | All diverted tokamak models (`199`–`750`) using wall-aligned X-point / upper-X-point / MAST-U / double-null grid builders |
| **Trigger Conditions** | **Bug 1:** Any single-null `UPPER_XPOINT` wall-aligned grid; **Bug 2:** Multi-part flux contours hitting the same part (`i_part_1 == i_part_2`) or `i_part == 0`; **Bug 3:** Single-null MAST/MAST-U (`R_axis < 1.2d0`); **Bug 4:** Any `find_RZ` / `find_*_surface` failure (`i_elm == 0`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [FEM-010](FEM-010_reorder_clean_flux_surfaces_and_extension_patch_bugs.md), which covers `clean_surfaces` `n_pieces` updates and `close_contour_with_wall` `/(K+1)`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Single-Null `UPPER_XPOINT` Overwrites Valid `R_private_contour` With Uninitialized `R_up_priv_contour` & Zeroes `n_private_contour = 0` (`reorder_and_clean_flux_surfaces.f90:2593-2603`)

In single-null `UPPER_XPOINT` equilibria, the sole private-flux separatrix contour is populated into **`R_private_contour(1:n_private_contour)` / `Z_private_contour(1:n_private_contour)`**, while the double-null secondary arrays `R_up_priv_contour`, `Z_up_priv_contour`, and `n_up_priv_contour = 0` ([grids/grid_xpoint_data.f90:L23-L26](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_data.f90#L23-L26)) are never populated! Yet at [grids/grid_utils/reorder_and_clean_flux_surfaces.f90:L2593-L2603](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2593-L2603):
```fortran
if (xcase == UPPER_XPOINT) then
  n_private_contour = n_up_priv_contour
  R_private_contour(1:n_private_contour) = R_up_priv_contour(1:n_private_contour)
  Z_private_contour(1:n_private_contour) = Z_up_priv_contour(1:n_private_contour)
endif
```
This unconditionally **wipes `n_private_contour` to `0`** (or copies uninitialized stack/module garbage if `n_up_priv_contour` was stale), destroying the upper X-point private-flux contour!

### 1.2 Eight Illegal Zero-Stride `DO` Loops (`step = i_part_2 - i_part_1 == 0`) & `parts_index(0)` OOB (`L1326, L1478, L1630, L2067, L2088, L2189, L2221, L2434, L2455, L2487, L2629`)

Across 8 contour-stitching blocks in `reorder_and_clean_flux_surfaces.f90`, JOREK iterates from `i_part_1` to `i_part_2` using stride `i_part_2 - i_part_1`:
```fortran
do i_part = i_part_1, i_part_2, i_part_2 - i_part_1
```
1. **ISO Fortran Illegal Zero Stride:** Whenever both endpoints lie on the **same contour part** (`i_part_1 == i_part_2`), the `DO`-loop increment is **`0`** — prohibited by ISO Fortran (aborting at runtime under `-fcheck=do` or looping infinitely under optimizing compilers!).
2. **Non-Unit Stride Skips Intermediate Parts (`|i_part_2 - i_part_1| >= 2`):** When `i_part_1 = 1` and `i_part_2 = 3`, stride `3 - 1 = 2` skips part `2` instead of stepping by `sign(1, i_part_2 - i_part_1)`!
3. **Unchecked `i_part_1 == 0` / `i_part_2 == 0`:** When a wall intersection is not found, `parts_index(0)` reads out-of-bounds below index 1.

### 1.3 Single-Null MAST / MAST-U (`R_axis < 1.2`) Uninitialized `i_surf_wall_low` / `i_surf_wall_up` OOB (`find_strategic_points.f90:93-95, 493, 613-619`)

In [grids/grid_utils/find_strategic_points.f90:L493, L613-L619](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_strategic_points.f90#L610-L622), the spherical-tokamak branch (`if (R_axis < 1.2d0)`, active for MAST, MAST-U, NSTX-U, SMART!) calls `find_Z_surface` on **both** `i_surf_wall_low` and `i_surf_wall_up` without checking `xcase == DOUBLE_NULL`. In single-null MAST/MAST-U runs, the opposite X-point's `i_surf_wall_up` (or `i_surf_wall_low`) is **completely uninitialized**, indexing `flux_surfaces(i_surf_wall_up)` out-of-bounds (`SIGSEGV`)!

### 1.4 22 Unguarded `find_RZ` / `find_*_surface` Failure Fallthroughs Indexing `element(0)` (`define_new_grid_points.f90`, `grid_xpoint_wall.f90`, `grid_upper_xpoint_wall.f90`)

In `define_new_grid_points.f90:595-642`, `grid_xpoint_wall.f90:600-760`, and `grid_upper_xpoint_wall.f90:580-740`, 22 `call find_RZ(..., i_elm, s, t)` / `find_*_surface` calls do not abort or `cycle` when `i_elm == 0` (point outside $(R,Z)$ mesh), falling straight into `element_list%element(i_elm)` $\equiv$ **`element(0)`** (`SIGSEGV` / bounds abort).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_019`).

---

## 3. Fix Proposals

1. Guard `if ((xcase == UPPER_XPOINT) .and. (n_up_priv_contour > 0))` at `reorder_and_clean_flux_surfaces.f90:2593`.
2. Replace all 8 `do i_part = i_part_1, i_part_2, i_part_2 - i_part_1` loops with `step = merge(1, -1, i_part_2 >= i_part_1); do i_part = i_part_1, i_part_2, step` after validating `i_part_1 >= 1 .and. i_part_2 >= 1`.
3. Guard `i_surf_wall_low` on `(xcase == LOWER_XPOINT .or. xcase == DOUBLE_NULL)` and `i_surf_wall_up` on `(xcase == UPPER_XPOINT .or. xcase == DOUBLE_NULL)` in `find_strategic_points.f90:613-619`, and check `if (i_elm <= 0)` after all `find_RZ` calls.
