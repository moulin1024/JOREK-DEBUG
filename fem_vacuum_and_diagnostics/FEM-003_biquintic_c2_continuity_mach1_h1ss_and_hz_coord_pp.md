# FEM-003: Bi-Quintic (`n_order >= 5`) FEM Bugs — Broken $C^2$/$G^2$ Continuity (`size(5:6)=1`), Unpenalized Axis DOFs `6..9` (Singular Matrix), & 12-Model Mach-1 `H1_ss(1,2) == 0`

| Field | Value |
|---|---|
| **Bug ID** | `FEM-003` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Compile-Time Opt-In `n_order >= 5`: Broken Bi-Quintic $C^2$/$G^2$ Continuity, Singular Axis Matrix, & Zeroed Quintic Mach-1 Terms Across 12 Models)** |
| **Category** | High-Order Bi-Quintic FEM Geometry & BCs (`grids/mod_grid_conversions.f90`, `grids/mod_fix_axis_nodes.f90`, `models/*/mod_boundary_conditions.f90`) |
| **Affected File(s)** | [grids/mod_grid_conversions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_grid_conversions.f90#L42-L68); [grids/mod_fix_axis_nodes.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_fix_axis_nodes.f90#L45-L68); [models/model303/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L387-L427); [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L393-L432) *(identical in `model305/306/307/401/500/502/710/711/712/750`)* |
| **Affected Models** | **All JOREK models** with `n_order >= 5` (Bug 3 spans 12 tokamak models) |
| **Trigger Conditions** | **Compile-Time Opt-In (`n_order >= 5`, default `n_order = 3` in `data_structure.f90:17`):** Every bi-quintic run on non-uniform grids (Bug 1), with `fix_axis_nodes = .true.` (Bug 2), or on open field lines (Bug 3) |
| **Git Provenance** | Bi-quintic FEM infrastructure & Mach-1 boundary conditions ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

*(Note: Symbolic `sympy` verification of all 2,367 lines of `elements/mod_basisfunctions.f90`, `elements/gauss.f90`, and `elements/hermite_elements.f90` confirmed the core Bézier basis polynomials and derivatives themselves are exact; for uninitialized `HZ_coord_pp(1,k)` in `elements/basis_at_gaussian.f90:78-83`, see [FEM-001](FEM-001_interp_derivatives_and_stellarator_open_bc.md).)*

1. **Broken Bi-Quintic $C^2$/$G^2$ Continuity on Non-Uniform Grids (`grids/mod_grid_conversions.f90:42-68`):**
   `set_high_order_sizes` sets `size(5) = 1.d0`, `size(6) = 1.d0`, `size(7) = size_v`, `size(8) = size_u`, `size(9) = 1.d0` on grids where `|size_u| = L_u/5` and `|size_v| = L_v/5` are physical edge lengths (called by `finish_grid`, `define_final_grid`, `grid_xpoint*`, `grid_bezier_square`, `grid_inside_wall`). For two adjacent 1D quintic elements of lengths $L_A, L_B$ sharing node $P$:
   $$\frac{d^2\psi}{dR^2} = \frac{\psi_{ss}R_s - \psi_s R_{ss}}{R_s^3} = \frac{4}{5 R_2^3}\frac{d_5}{d_u^2}(\psi_5 R_2 - \psi_2 R_5).$$
   Continuity of $d^2\psi/dR^2$ and geometric curvature $\kappa$ requires $d_5 \propto d_u^2$ (`size(5)=size_u**2`, `size(6)=size_v**2`, `size(7)=size_u**2*size_v`, `size(8)=size_u*size_v**2`, `size(9)=size_u**2*size_v**2`). Hardcoding `1.d0` creates a discontinuity $\Delta(d^2\psi/dR^2) = 20\psi_5(L_B^{-2} - L_A^{-2}) \neq 0$ across every non-uniform interface ($4\times$ jump at a $2:1$ element ratio!) and ill-conditions the stiffness matrix by $(L/5)^{-2}$ to $(L/5)^{-4}$.
2. **Singular Bi-Quintic MHD Matrix Under `fix_axis_nodes = .true.` (`grids/mod_fix_axis_nodes.f90:45-68`):**
   `set_high_order_sizes_on_axis` zeroes `element%size(:, 3,4,6,7,8,9)` on axis nodes (making all six DOF rows/columns identically zero), yet `fix_nodes_on_axis` penalizes ONLY `index(3)` and `index(4)` (contrast `mod_poiss.f90:604-615`), leaving DOFs `6..9` as exact zero rows/columns $\to$ singular matrix!
3. **12-Model Quintic Mach-1 BC Bug `H1_ss(1, 2) == 0` (`model{303,305,306,307,401,500,502,600,710,711,712,750}/mod_boundary_conditions.f90`):**
   For `n_order = 5` at $s = 0$ (`mod_basisfunctions.f90:113-124`), $H_{1,ss}(1, 1) = H_{1,ss}(1, 2) = H_{1,ss}(2, 1..3) = \mathbf{0}$, while $H_{1,ss}(1, 3) = \mathbf{+20}$ (and $+20$ at $s = 1$ with no sign flip). Using `H1_ss(1, 2)` for `element_size_3` (with an erroneous sign flip) and summing `ps0_bb`/`R_bb`/`Z_bb`/`A*_bb` only over `H1_ss(:, 1:2)` makes **`element_size_3 = ps0_bb = R_bb = Z_bb = dl_b = bn_b = factor_b = 0` identically** in all bi-quintic runs (and zeroes the `index_node3` diagonal under `include_2nd_derivatives = .true.`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_003`).

---

## 3. Fix Proposals

1. In `grids/mod_grid_conversions.f90:47-66`: set `size(i_vertex, node_indices(k,l)) = size_u**(k-1) * size_v**(l-1)` (and rescale `approximate_2nd_derivatives`).
2. In `grids/mod_fix_axis_nodes.f90`: penalize all `node%index(node_indices(k, l))` for `l = 2..(n_order+1)/2`.
3. Across all 12 `mod_boundary_conditions.f90` files: set `element_size_3 = element%size(iv, iv_dir+3) * H1_ss(1, 3)` (no sign flip) and include the `H1_ss(1, 3)` (`iv_dir+3`) term in `ps0_bb`, `R_bb`, `Z_bb`, `A3_bb`, `AR_bb`, `AZ_bb`.
