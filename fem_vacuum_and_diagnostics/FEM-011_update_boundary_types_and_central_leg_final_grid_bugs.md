# FEM-011: `update_boundary_types` Asymmetric Tangent/Hole/Simple-Type Corruption, `create_new_node_polar` Wrong Slice, & Central/Leg/Final Grid Assembly OOB/NaN/Orphan-DOF Bugs

| Field | Value |
|---|---|
| **Bug ID** | `FEM-011` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Dirichlet Wall Misclassified as Mach-1 Bohm Target Under `use_simple_bnd_types` & Bent-Wall $\mathbf{B}_p \to -\mathbf{B}_p$ Asymmetry, Missed Boundary Holes, Unconditional `interp_RZ(0)` OOB, `0/0` NaN in `segment_surface_length`, Wrong Node-Tangent Slice, & Stale/Orphan-Node Corruption in `define_final_grid`)** |
| **Category** | Wall-Aligned Boundary Classification & Central/Leg/Final Grid Assembly (`grids/grid_utils/`) |
| **Affected File(s)** | [grids/grid_utils/update_boundary_types.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/update_boundary_types.f90#L63-L104), [L482-L494](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/update_boundary_types.f90#L482-L494), [L525-L540](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/update_boundary_types.f90#L525-L540), [L571-L606](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/update_boundary_types.f90#L571-L606), [L665-L675](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/update_boundary_types.f90#L665-L675); [grids/grid_utils/create_new_node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/create_new_node.f90#L94-L117); [grids/grid_utils/define_central_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_central_grid.f90#L158-L221), [L637-L656](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_central_grid.f90#L637-L656); [grids/grid_utils/define_leg_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_leg_grid.f90#L441-L471), [L607-L667](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_leg_grid.f90#L607-L667), [L761](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_leg_grid.f90#L761), [L1114-L1188](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_leg_grid.f90#L1114-L1188); [grids/grid_utils/define_new_grid_points.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_new_grid_points.f90#L182-L458), [L773-L774](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_new_grid_points.f90#L773-L774), [L1213-L1592](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_new_grid_points.f90#L1213-L1592); [grids/grid_utils/define_final_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_final_grid.f90#L1097), [L1290-L1309](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_final_grid.f90#L1290-L1309); [grids/grid_utils/py_plots_grids.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/py_plots_grids.f90#L23-L28), [L249-L271](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/py_plots_grids.f90#L249-L271); [grids/grid_utils/find_wall_crossings_with_flux_surface.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_wall_crossings_with_flux_surface.f90#L105-L110), [L508-L544](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_wall_crossings_with_flux_surface.f90#L508-L544) |
| **Affected Models** | **All JOREK models** using wall-aligned / double-null X-point grids (`grid_double_xpoint_inside_wall`, `grid_xpoint_inside_wall`, `define_central_grid`, `define_leg_grid`, `define_final_grid`, `finish_grid`) *(distinct from [FEM-002](FEM-002_exchange_indices_bijection_find_rz_nearby_and_grid_bugs.md) `finish_grid:565` & `define_final_grid:1190`)* |
| **Trigger Conditions** | **Live Opt-In:** Every wall-aligned grid calling `update_boundary_types` (especially with interior holes, bent walls, or `use_simple_bnd_types=.true.`), `create_new_node_polar` on boundary edges `i1=0`/`i2=0`, `define_central_grid`/`define_leg_grid`/`define_new_grid_points` on failed `find_crossing` or zero-length segment, `define_final_grid` with `write_ps=.true.` or `SYMMETRIC_XPOINT` orphan removal, and `py_plots_grids` |
| **Git Provenance** | [`a91eb5588`](https://github.com/iterorganization/JOREK/commit/a91eb558869d6942912462278147b74a587d0c70) (2021-07-21, `update_boundary_types.f90`), [`1cf85f3af`](https://github.com/iterorganization/JOREK/commit/1cf85f3af9181da6c71f14976865ccda26d9d118) (2021-01-12, `create_new_node.f90`), [`0b6397e34`](https://github.com/iterorganization/JOREK/commit/0b6397e343e182bcdb0ebc8d02f85697eeb48eac) (2026-04-04, `define_central_grid.f90`, `define_leg_grid.f90`), [`34066c118`](https://github.com/iterorganization/JOREK/commit/34066c118ef19bc4dc48e0565daef7c846baee3a) (2026-04-07, `define_new_grid_points.f90`), [`4f154ca53`](https://github.com/iterorganization/JOREK/commit/4f154ca538dcab9a9c74b170f72fa264cae9b2fb) (2024-11-25, `define_final_grid.f90`), [`8e48eb346`](https://github.com/iterorganization/JOREK/commit/8e48eb3462eff9208032d7c8ba3dfdf35bf98484) (2019-12-12, `py_plots_grids.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `grids/grid_utils/update_boundary_types.f90` *(distinct from `FEM-002` `finish_grid:565`)*
1. **Hole-finder never checks `boundary == 0` (`L63-104`):** For `i_times > 1` (searching for interior boundary holes), the loop searches for `elm_sum == 2` without skipping nodes already tagged `node_list%node(i_node)%boundary /= 0`. It therefore picks and re-traces the **exact same** inverted corner on every pass `i_times = 2..n_times`, leaving all genuine interior holes untagged (`boundary = 0`)!
2. **`surface_is_tangent` breaks $\mathbf{B}_p \to -\mathbf{B}_p$ symmetry on bent walls (`L525-540`):**
   ```fortran
   if (abs(alpha_Bp-alpha_tang      ) .lt. tol_tangent*2*PI) surface_is_tangent = .true.
   if (abs(alpha_Bp-alpha_tang -2*PI) .lt. tol_tangent*2*PI) surface_is_tangent = .true.
   if (abs(alpha_Bp-alpha_tang2     ) .lt. tol_tangent*2*PI) surface_is_tangent = .true.
   if (abs(alpha_Bp-alpha_tang2-2*PI) .lt. tol_tangent*2*PI) surface_is_tangent = .true.
   ```
   The tolerance checks omit the antiparallel directions `alpha_tang + pi` and `alpha_tang2 - pi`! On a wall bent by $20^\circ$ ($\alpha_{\text{tang}} = 0^\circ$, $\alpha_{\text{tang2}} = 200^\circ$, `tol_tangent = 0.01`, $3.6^\circ$ tolerance):
   - A grazing field at $\alpha_{B_p} = 359^\circ$ ($1^\circ$ from the wall) satisfies $|\alpha_{B_p} - \alpha_{\text{tang}} - 2\pi| = 1^\circ < 3.6^\circ \implies$ **`surface_is_tangent = .true.`** (Dirichlet wall).
   - Reversing the field to $\alpha_{B_p} = 179^\circ$ ($1^\circ$ from the exact same wall!) fails all four checks AND lies outside `[20 deg, 0 deg]` (after swap `[0 deg, 20 deg]`, shifted by $\pi$ only covers `[180 deg, 200 deg]`), returning **`surface_is_tangent = .false.`** — misclassifying a $1^\circ$ grazing flux-surface wall as a **Mach-1 Bohm divertor target**!
3. **`use_simple_bnd_types = .true.` maps Dirichlet wall `12` to Mach-1 Bohm target `4` & fixed corners `20, 21` to free Bohm `9` (`L665-675`):**
   ```fortran
   if (node_list%node(i_node)%boundary .eq. 12) node_list%node(i_node)%boundary = 4
   if (node_list%node(i_node)%boundary .eq. 20) node_list%node(i_node)%boundary = 9
   if (node_list%node(i_node)%boundary .eq. 21) node_list%node(i_node)%boundary = 9
   ```
   In standard JOREK boundary conventions, type `4` is an **open-field-line Bohm target** (NOT a tangent Dirichlet wall), and type `9` is a **free Bohm corner** (re-introducing the exact $v_\parallel = +c_s$ vs $-c_s$ corner contradiction that `L571-620` explicitly promoted to Dirichlet `20` to prevent!).
4. **Order-dependent in-place mutation of adjacent corners (`L595-606`) & 1-element-thick strip failure (`L482-494`):** Changing `node(i_node)%boundary` from `9`/`19` to `20` inside the sequential `i_node` loop means the second adjacent corner only sees `20` (not `9`/`19`/`21`) and stays `9`/`19`! Meanwhile `L482-494` checks `%boundary == 0` to locate the interior side, which fails when a boundary element spans a 1-element-thick strip whose opposite node is also on the boundary.

### 1.2 `grids/grid_utils/create_new_node.f90:94-117`: `create_new_node_polar` Reads Wrong Slice & Swaps Endpoints
```fortran
if (i1 .eq. 0) then
  j1 = 1; ss1 = -1.d0
else
  j1 = i1; ss1 = 1.d0
endif
...
call from_polar_to_cubic(R_polar1(j2,1:4,j1+1), R_cub1d1)
call from_polar_to_cubic(R_polar2(j1,1:4,j2+1), R_cub1d2)
```
When `i1 = 0` (the first radial edge), `j1 = 1` selects slice **`j1 + 1 = 2`** instead of slice `1` (evaluating the tangent of the *next* curve rather than the boundary curve `i1 = 0`, and symmetrically for `i2 = 0`), while `CUB1D` evaluates `R_cub1d1` (varying along `j2`) at `ss1` and `R_cub1d2` (varying along `j1`) at `ss2` — **swapping the two curve endpoint parameters** `ss1` and `ss2` whenever one edge is `0` and the other is `> 0`!

### 1.3 `define_central_grid`, `define_leg_grid`, `define_new_grid_points`, & `define_final_grid`
1. **10 unguarded `interp_RZ(ielm_flux = 0)` OOB calls before `if (ifail == 0)`:** Across `define_central_grid.f90:637-656`, `define_leg_grid.f90:615-667`, and `define_new_grid_points.f90:1213-1520`, every `find_crossing` loop passes `ielm_flux` directly into `interp_RZ(node_list, element_list, ielm_flux, ...)` **before** checking `if (ifail == 0)`, indexing `element_list%element(0)` out of bounds whenever `find_crossing` fails!
2. **`define_central_grid.f90:158-168, 193-221`:** Passes uninitialized `s_tmp(1)` / `s_tmp2(1)` into `MESHAC2` (`SIGFPE` under `DEBUG=1`).
3. **`define_leg_grid.f90:441-471, 607-667, 761, 1114-1188`:**
   - **Shared `nwpts%R_polar(:,:,j)` overwrite (`L607-642, L761`):** Reuses the same `j` slot across surfaces `i`, overwriting earlier leg curves.
   - **`count >= 3` drops last endpoint & overflows `R_tmp(4)` (`L441-471`).**
   - **`segment_surface_length` computes `0.0/0.0 = NaN` & ignores `st_end` when `i_start == i_stop` (`L1114-1188`):** At `i_seg = 1`, `seg(1) = 0.0` $\implies$ `length_seg = 0.0`; if the first piece has `length = 0.0`, `length_sum + length >= length_seg` (`0 >= 0`) triggers immediately and executes `st = length_seg / length = 0.0 / 0.0 = NaN`! Furthermore, when `i_start == i_stop`, `if (i_piece .eq. i_start)` takes precedence over `elseif (i_piece .eq. i_stop)`, setting `st2 = real(increment)` (`±1.0`) and **completely ignoring `st_end`**!
4. **`define_new_grid_points.f90:182-458, 773-774, 1312-1592`:** Unguarded `i_find < 1` / `< 2` array underflows (`L182-446`); dead `j == 1`/`n_tht` (`L364-374`) and `n_tht_2` (`L448-458`) branches; `xcase == UPPER_XPOINT` typo (`L773-774`); uninitialized `R_polar(4,:,j)` (`L1312-1495`) and `R_min`/`RR_new` (`L1560-1592`).
5. **`define_final_grid.f90:1097, 1290-1309` *(distinct from `FEM-002` `L1190`)*:**
   - `L1097` writes `element_list%element(Index)%sons(:) = 0` instead of `newelement_list%element(k)%sons(:) = 0` — using a stale `Index` (old node count!) to mutate the input equilibrium `element_list` (OOB crash when `Index > element_list%n_elements` or corrupting `element_list` when `write_ps = .true.`).
   - `L1290` loops `do i = 1, newnode_list%n_nodes` instead of `node_list%n_nodes` right after orphan-node compaction (`L1288`), writing DOF indices past the compacted `node_list%n_nodes` into deleted orphan slots (especially on `SYMMETRIC_XPOINT`)!

### 1.4 `py_plots_grids.f90` & Latent `find_wall_crossings_with_flux_surface.f90`
- **`py_plots_grids.f90:23-28, 249-271`:** Emits a Python script allocating `np.zeros((..., n_pieces_max))` while the inner write loop writes up to `2*n_pieces_max` entries (`IndexError` on execution), and passes `intent(in) :: surface_list` to `intent(inout)` `respline_flux_surfaces` (Fortran standard violation).
- **`find_wall_crossings_with_flux_surface.f90:105-110, 508-544` (latent):** Uninitialized/out-of-bounds wall-crossing indexing and stale `ifail` handling.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_011`), which proves:
1. `update_boundary_types`: on a $20^\circ$ bent wall (`alpha_tang = 0 deg`, `alpha_tang2 = 200 deg`), $\alpha_{B_p} = 359^\circ$ gives `surface_is_tangent = True` while the reversed field $\alpha_{B_p} = 179^\circ$ gives `surface_is_tangent = False` (Mach-1 Bohm target!).
2. `define_leg_grid` (`segment_surface_length`): `length = 0.0` at `i_seg = 1` (`seg(1) = 0`) produces `0.0 / 0.0 = NaN`, and `i_start == i_stop` overwrites `st2 = +1.0` ignoring `st_end`.
3. `create_new_node_polar`: on edge `i1 = 0, i2 = 3`, selects `j1 + 1 = 2` instead of `1` and evaluates curve 1 at `ss1 = -1` instead of `ss2 = +1`.

---

## 3. Fix Proposals

1. **`update_boundary_types.f90`:** Skip already-tagged nodes (`if (node_list%node(i_node)%boundary /= 0) cycle`) in the `i_times > 1` hole-finder; add the `alpha_tang + PI` and `alpha_tang2 - PI` tolerance checks in `surface_is_tangent`; map `12 -> 2` (tangent Dirichlet) and `20, 21 -> 3` (fixed Dirichlet corner) under `use_simple_bnd_types`; snapshot boundary types before the corner-fix pass so adjacent corners update symmetrically.
2. **`create_new_node.f90:94-117`:** Index slice `i1 + 1` (so `i1 = 0` reads slice `1`) and pass `ss2` to `R_cub1d1`/`Z_cub1d1` and `ss1` to `R_cub1d2`/`Z_cub1d2`.
3. **`define_{central,leg}_grid.f90` & `define_new_grid_points.f90`:** Guard every `interp_RZ(ielm_flux, ...)` with `if (ifail == 0)`; handle `i_piece == i_start` and `i_piece == i_stop` as two independent `if` statements (not `elseif`) and guard `length == 0.d0` in `segment_surface_length`; initialize `s_tmp(1)` and guard `i_find >= 2`.
4. **`define_final_grid.f90`:** Fix `L1097` to `newelement_list%element(k)%sons(:) = 0` and `L1290` to `do i = 1, node_list%n_nodes`.
