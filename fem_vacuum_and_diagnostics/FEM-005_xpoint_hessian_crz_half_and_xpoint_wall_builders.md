# FEM-005: `LIVE DEFAULT` X-Point Hessian Cross-Term `CRZ / 2` Tilting All Separatrix Tangents & Causing `NaN`, Horizontal Wall `Rw` Strike Bug, Quintic DOF Singularity, & Double-Null `n_open` Allocation

| Field | Value |
|---|---|
| **Bug ID** | `FEM-005` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` $9.7^\circ$ Separatrix Tangent Error & `NaN` Across Every X-Point Mesh Builder, Missed Horizontal Wall Strikes, Quintic Structural Singularity, & `keep` Heap Overflow)** |
| **Category** | X-Point & Wall-Aligned Mesh Builders (`grids/grid_xpoint*.f90`, `grids/grid_upper_xpoint_wall.f90`, `grids/grid_double_xpoint*.f90`, `grids/grid_utils/create_x_node.f90`, `grids/grid_utils/define_flux_values.f90`) |
| **Affected File(s)** | [grids/grid_xpoint.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint.f90#L842-L855), [L1071](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint.f90#L1071), [L1373-L1376](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint.f90#L1373-L1376); [grids/grid_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L364-L385), [L977-L985](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L977-L985), [L1895-L1910](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L1895-L1910), [L1970-L1982](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L1970-L1982); [grids/grid_upper_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L384-L386), [L902-L910](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L902-L910), [L1820-L1835](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L1820-L1835), [L1895-L1907](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L1895-L1907); [grids/grid_utils/create_x_node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/create_x_node.f90#L90-L98); [grids/grid_double_xpoint.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_double_xpoint.f90#L119-L138); [grids/grid_double_xpoint_inside_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_double_xpoint_inside_wall.f90#L163-L181), [L391-L396](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_double_xpoint_inside_wall.f90#L391-L396); [grids/grid_utils/define_flux_values.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_flux_values.f90#L103-L184) |
| **Affected Models** | **All diverted tokamak JOREK models** (shared X-point mesh generation called from `jorek2_main` $\to$ `core/mod_flux_grid.f90`) |
| **Trigger Conditions** | **Live Default (for X-point runs):** Every X-point mesh with $\psi_{RZ} \ne 0$ (Bug 1); large `n_leg` (Bug 4). **Live Opt-In:** Horizontal wall segment in `wall_file` (Bug 2); `n_order >= 5` with `grid_to_wall=.true.` (Bug 3); symmetric double-null `SYMMETRIC_XPOINT` with `n_open > 0` (Bug 5) |
| **Git Provenance** | [`1645a3eae`](https://github.com/iterorganization/JOREK/commit/1645a3eaea9564f93962ce1fb1aa457809afd65c) (2026-04-02, `grid_xpoint[_wall].f90`), [`34066c118`](https://github.com/iterorganization/JOREK/commit/34066c118ef19bc4dc48e0565daef7c846baee3a) (2026-04-07, `grid_upper_xpoint_wall.f90`), [`1cf85f3af`](https://github.com/iterorganization/JOREK/commit/1cf85f3af9181da6c71f14976865ccda26d9d118) (2021-01-12, `create_x_node.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT` Factor-of-2 Error in X-Point Hessian Cross-Term `CRZ` Across ALL 4 X-Point Mesh Builders (`grid_xpoint.f90:L842-L850`, `grid_xpoint_wall.f90:L977-L985`, `grid_upper_xpoint_wall.f90:L902-L910`, `create_x_node.f90:L90-L95`)
```fortran
CRR = (dPSg1_drr*RX*RX + 2.*dPSg1_drs*RX*SX + dPSg1_dss*SX*SX)/2.
CZZ = (dPSg1_drr*RY*RY + 2.*dPSg1_drs*RY*SY + dPSg1_dss*SY*SY)/2.
CRZ = (dPSg1_drr*RX*RY + dPSg1_drs*(RX*SY + RY*SX) + dPSg1_dss*SX*SY)/2.   ! BUG: spurious /2. !

alpha1 = root(CRR,CRZ,CZZ,CRZ*CRZ-4.d0*CRR*CZZ,+1.d0)
alpha2 = root(CRR,CRZ,CZZ,CRZ*CRZ-4.d0*CRR*CZZ,-1.d0)
```
**Mathematical Proof:** At an X-point ($\nabla\psi = 0$), the second-order Taylor expansion of the separatrix $\Delta\psi = 0$ with slope $\alpha = \Delta R / \Delta Z$ (matching `(/ alpha, 1.d0 /)` at `L859`) is:
$$\frac{1}{2}\psi_{RR}\,\Delta R^2 + \mathbf{1}\cdot\psi_{RZ}\,\Delta R\,\Delta Z + \frac{1}{2}\psi_{ZZ}\,\Delta Z^2 = 0 \iff \underbrace{\left(\tfrac{1}{2}\psi_{RR}\right)}_{A}\alpha^2 + \underbrace{\psi_{RZ}}_{B}\alpha + \underbrace{\left(\tfrac{1}{2}\psi_{ZZ}\right)}_{C} = 0.$$
Because `CRZ` erroneously divides $\psi_{RZ}$ by `2.`, `root` solves $\psi_{RR}\alpha^2 + \psi_{RZ}\alpha + \psi_{ZZ} = 0$ with discriminant $D_{\text{bug}} = \frac{1}{4}\psi_{RZ}^2 - \psi_{RR}\psi_{ZZ}$ instead of $D_{\text{exact}} = \psi_{RZ}^2 - \psi_{RR}\psi_{ZZ} = -\det(H) > 0$:
1. **Up to $9.74^\circ$ misalignment on tilted vacuum X-points:** For $\psi = \Delta R^2 + 3\Delta R\Delta Z - \Delta Z^2$ ($\psi_{RR} = 2, \psi_{RZ} = 3, \psi_{ZZ} = -2$), exact separatrix slopes are $\alpha = (-3\pm\sqrt{13})/2 = (+0.3028, -3.3028)$ ($\theta = 73.15^\circ, 163.15^\circ$), while the buggy code yields $\alpha = (+0.5, -2.0)$ ($\theta = 63.43^\circ, 153.43^\circ$) — a **$9.72^\circ$ angular error** on all four X-point nodal tangents `x(1,3,:)`!
2. **`SQRT(negative) = NaN` on valid non-vacuum saddles:** For $\psi = \Delta R^2 + 3\Delta R\Delta Z + \Delta Z^2$ ($\psi_{RR}=\psi_{ZZ}=2, \psi_{RZ}=3$, valid saddle since $\det H = 4 - 9 = -5 < 0$, true slopes $(-3\pm\sqrt{5})/2$), the buggy discriminant is $1.5^2 - 4(1)(1) = \mathbf{-1.75 < 0} \implies \texttt{SQRT(-1.75) = NaN}$ (FPE abort under `DEBUG=1`)!

### 1.2 Broken Horizontal Wall Strike-Point Detection (`grid_xpoint_wall.f90:L364-L385`, `grid_upper_xpoint_wall.f90:L384-L386`)
1. `grid_xpoint_wall.f90:370` passes **`Rw`** instead of **`Zw`** into `find_Z_surface(..., Rw, ...)` when `Z_wall(k) == Z_wall(k+1)` (fixed in `grid_upper_xpoint_wall.f90:371`, never backported), searching at height $Z = R_w$ instead of $Z = Z_w$!
2. Both `grid_xpoint_wall.f90:384` and `grid_upper_xpoint_wall.f90:385` test `(Z_wall(k)-ZZg1)*(Z_wall(k+1)-ZZg1) .le. 0.d0` **without** `.or. (Z_wall(k) .eq. Z_wall(k+1))` (unlike the vertical-wall check on `L382`). On any horizontal wall (`Z_wall(k) == Z_wall(k+1)`), any nonzero Newton residual $\epsilon = Z_w - ZZg1 \ne 0$ gives $\epsilon^2 > 0$, rejecting the strike point and leaving `R_strike = 1.d10` / `0.d0`!

### 1.3 Quintic (`n_order >= 5`) DOF Index Collision & Structural Matrix Singularity (`grid_xpoint_wall.f90:L1895-L1982`, `grid_upper_xpoint_wall.f90:L1820-L1907`)
1. `L1898` (`1823`) overwrites `newnode_list%node(1:node_list%n_nodes)%index` using the **old grid's** `node_list%n_nodes` instead of `newnode_list%n_nodes`, creating colliding global DOF indices whenever `node_list%n_nodes < newnode_list%n_nodes` AND **never restoring** the shared axis/X-point DOF aliasing afterwards!
2. When removing `boundary == 9` corner nodes (`extend=.true.`), `L1979` (`1904`) increments `skip_index` by hardcoded `index(4) - index(1) + 1 = 4` instead of `index(n_degrees) - index(1) + 1 = 9`, leaving **5 empty zero rows/columns** inside `1..maxval(node%index)` $\implies$ **exact structural singularity (zero pivot)**!

### 1.4 Under-Allocated `keep` Heap Overflow & Old-Grid Corruption (`grid_xpoint.f90:L1071, L1375`)
- `L1071` allocates `keep(2 * n_psi * n_tht, 4, 2)`, while `L1086-1228` write `(n_flux-1+n_open)*(n_tht-1) + (n_open+n_private)*(2*n_leg-2)` entries (e.g., `n_flux=10, n_tht=16, n_open=10, n_private=10, n_leg=30` allocates `960` and writes **`1445`** $\to$ 485 entries OOB!).
- `L1375` writes `element_list%element(Index)%sons(:) = 0` (corrupting the **old** `element_list` with stale `Index` instead of `newelement_list%element(k)%sons(:) = 0`).

### 1.5 Symmetric Double-Null Unpopulated `n_open` Flux Surfaces & `tr_register_mem` Leak (`grid_double_xpoint.f90:L119-L138`, `grid_double_xpoint_inside_wall.f90:L163-L181, L391-L396`, `define_flux_values.f90:L103-L184`)
- For `ES%active_xpoint == SYMMETRIC_XPOINT`, `n_grids(3) = 0` is zeroed while module `n_open` (`= 5` default) stays nonzero, so `flux_list%n_psi` allocates `n_open` trailing `psi = 0.d0` surfaces traced by `find_flux_surfaces` & `reorder_flux_surfaces`! Similarly, `models/equilibrium.f90:650` calls `define_flux_values` with `n_grids(3) = 2*n_open > 0`, leaving `flux_list%psi_values(n_flux+1 : n_flux+n_open)` **uninitialized** before `find_flux_surfaces` (`L184`)!
- `grid_double_xpoint_inside_wall.f90:392-396` calls `tr_register_mem` instead of `tr_unregister_mem` *after* `deallocate(...)` on 5 `element_list_*` pointers.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_005`).

---

## 3. Fix Proposals

1. Remove `/2.` from `CRZ` in `grid_xpoint.f90:844`, `grid_xpoint_wall.f90:979`, `grid_upper_xpoint_wall.f90:904`, and `create_x_node.f90:92`.
2. Pass `Zw` at `grid_xpoint_wall.f90:370` and add `.or. (Z_wall(k) .eq. Z_wall(k+1))` at `grid_xpoint_wall.f90:384` and `grid_upper_xpoint_wall.f90:385`.
3. Remove the temporary `%index` clobber loop (matching `grid_xpoint.f90:1496-1503`) and replace `index(4)` with `index(n_degrees)` at `grid_xpoint_wall.f90:1979` / `grid_upper_xpoint_wall.f90:1904`.
4. Size `keep` to the exact element count and fix `L1375` to `newelement_list%element(k)%sons(:) = 0` in `grid_xpoint.f90`.
5. Use `n_grids(3)` in `n_psi` (and zero `n_grids(3)` in `equilibrium.f90` for `SYMMETRIC_XPOINT`); replace `tr_register_mem` with `tr_unregister_mem` *before* `deallocate` in `grid_double_xpoint_inside_wall.f90:391-396`.
