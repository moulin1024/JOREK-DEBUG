# FEM-007: `grid_inside_wall` Negative-Jacobian (`xjac < 0`) Elements (`usual` & `MASTU`), `determine_zlines_step` Wrong `total_height`, & Uninitialized/OOB `elm_node_index` / `R_wall(0)`

| Field | Value |
|---|---|
| **Bug ID** | `FEM-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Negative-Jacobian Elements Destroying Grad–Shafranov Definiteness & Inverting Normals, Negative `nZ_core` / Divide-by-Zero on STEP Divertors, & OOB Node/Wall Accesses)** |
| **Category** | Wall-Bounded Initial Grid Builder (`grids/grid_inside_wall.f90`) |
| **Affected File(s)** | [grids/grid_inside_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L762-L824), [L945-L960](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L945-L960), [L1059-L1061](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1059-L1061), [L1112-L1114](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1112-L1114), [L1150-L1165](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1150-L1165), [L1665-L1698](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_inside_wall.f90#L1665-L1698) |
| **Affected Models** | All tokamak models built with wall-bounded initial grids (`RZ_grid_inside_wall = .true.` via `core/mod_initial_grid.f90:50`, including MAST-U & STEP) |
| **Trigger Conditions** | **Live Opt-In:** `RZ_grid_inside_wall = .true.` (Bug 1a on upper 2-branch walls; Bug 1b unconditionally on `MASTU`; Bug 2 unconditionally on `STEP`; Bug 3 on width/corner transitions or vertical MASTU wall segments) |
| **Git Provenance** | [`f89b434e7`](https://github.com/iterorganization/JOREK/commit/f89b434e76f3d54b00773fd032ae1261f8193d38) (2025-10-06, `grid_inside_wall.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Inverted (Negative-Jacobian, `xjac < 0`) Elements (`L947-L960` & `L1150-L1165`)
1. **Mixed-sign Jacobians in `create_grid_inside_wall_usual` (`L947-960`, upper `width2 > 0`):**
   Row index increases as $Z$ **decreases** (row `1` is $Z_{\max} > 0$, row `nZ` is $Z_{\min} < 0$). Lower `width1` (`L700-708`), lower `width2` (`L767-775`), and upper `width1` (`L884-892`) all place vertices `(1,2)` on the lower-$Z$ row and `(3,4)` on the higher-$Z$ row ($\text{xjac} = +\Delta R\,\Delta Z > 0$). By contrast, upper `width2` (`L955-958`) sets:
   ```fortran
   node_index(elm_count,1:2,2) = n_off - i     ! higher Z
   node_index(elm_count,3:4,2) = n_off - i + 1 ! lower Z  => y_t = -Delta Z < 0!
   ```
   yielding **`xjac = -Delta R * Delta Z < 0`**. Because JOREK FEM assembly (`models/element_matrix_GS.f90:97, 114, 126`) integrates with **signed** `xjac`, adjacent positive- and negative-Jacobian elements cancel/reverse stiffness entries across the shared interface, destroying Grad–Shafranov matrix definiteness and flipping wall normals inward!
2. **All-negative Jacobians in `create_grid_inside_wall_MASTU` (`L1150-1165`):**
   Rows run top-to-bottom ($Z_i > Z_{i+1}$ everywhere), yet `L1160-1163` puts `(1,2)` on row `i` and `(3,4)` on row `i+1`, giving **`xjac < 0` on 100% of elements** — negating signed volume/energy integrals (`mod_integrals3D.f90:725`), flipping `wall_normal_vector`, and inverting interior FEM integrals relative to boundary terms!

### 1.2 `determine_zlines_step`: Wrong `total_height` Causes `nZ_core <= 0` / Divide-by-Zero (`L1665-L1698`)
```fortran
total_height = abs(lower_outer_z) + abs(upper_split_z)   ! BUG: should be abs(upper_outer_z)!
fraction_lower_outer = (abs(lower_outer_z) - abs(lower_inner_z)) / total_height
fraction_lower_inner = (abs(lower_inner_z) - abs(lower_split_z)) / total_height
fraction_core        = (abs(lower_split_z) + abs(upper_split_z)) / total_height
fraction_upper_inner = (abs(upper_inner_z) - abs(upper_split_z)) / total_height
fraction_upper_outer = (abs(upper_outer_z) - abs(upper_inner_z)) / total_height
```
The 5 numerators telescope to $|z_{lo}| + |z_{uo}|$, so $\sum_{k=1}^5 \text{fraction}_k = \frac{|z_{lo}| + |z_{uo}|}{|z_{lo}| + |z_{us}|} > 1$ for every STEP wall with an upper divertor. `L1684-1685` subtracts the excess from `nZ_core`: for long Super-X divertors ($z_{lo}=-5, z_{li}=-3.5, z_{ls}=-1.5, z_{us}=1.5, z_{ui}=3.5, z_{uo}=5, n_Z=60$), `total_height = 6.5` (true `10.0`), the 4 divertor sections alone sum to `64 > 60`, forcing **`nZ_core = -4 <= 0`** $\implies$ divide-by-zero (`nZ_core == 0` at `L1695`) or negative `delta_core`, skipped `loop_core`, and uninitialized `Zlines`!

### 1.3 OOB / Uninitialized `elm_node_index` & Unguarded `R_wall(0)` (`L762, L782-L803, L815, L945, L1059-L1061, L1112-L1114`)
1. **Off-by-one `+1` clamp (`L762, L815, L945`):** `min(nR_grid(curr,2), M - i_start + 1)` permits `i_start + (nR_tmp - 1) + 1 = M + 1` (past the `M` populated nodes on the previous row), reading uninitialized `elm_node_index(M+1, prev)` and crashing `node_list%node(i_node)` at `L203`!
2. **Stale `i_start` in sharp-corner fallback (`L782-803`):** When `width1 == 0 .and. width2 == 0`, `i_start` retains its stale value from row `i - 1`, wiring branch 1 onto branch 2 or past `M`.
3. **Unguarded `inbetweenSegment == 0` (`L1059-1061, L1112-1114`):** On vertical MASTU wall segments (`rmin == rmax`), any nonzero bisection residual ($\pm 10^{-5}$) causes `inbetweenSegment` to return `0` $\implies$ OOB read `R_wall(0)` / `Z_wall(0)`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_007`).

---

## 3. Fix Proposals

1. In `create_grid_inside_wall_usual` (`L950-958`), match `L884-892` putting `(1,2)` on `n_off-i+1` and `(3,4)` on `n_off-i`; in `create_grid_inside_wall_MASTU` (`L1160-1163`), put `(1,2)` on `i+1` and `(3,4)` on `i`.
2. Change `L1666` to `total_height = abs(lower_outer_z) + abs(upper_outer_z)` (or `upper_outer_z - lower_outer_z`).
3. Remove `+1` at `L762, 815, 945`; set `i_start = 0` at `L784`; add segment tolerance / guard `i_seg > 0` before `R_wall(i_seg)` at `L1060, 1113`.
