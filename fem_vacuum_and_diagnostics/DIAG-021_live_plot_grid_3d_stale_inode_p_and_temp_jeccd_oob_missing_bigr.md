# DIAG-021: Live `plot_grid_3d` Stale `inode_p` Corrupting 100% of 3D Stellarator Toroidal Grid Curves, Linear-Element `x(1,2:4,:)` OOB, & `-DJECCD` `temp.f90` Stack OOB / Missing `BigR` Jacobian

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-021` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE` Grid Plotters & `-DJECCD` Volume Diagnostic: `plot_grid_3d.f90:104` Indexes Stale `inode_p` Instead of `inode_0`, Bending 100% of 3D Toroidal Mesh Curves by `5–20 cm`; `plot_grid.f90` & `plot_grid_3d.f90` Read `x(1,2:4,:)` Out of Bounds at `N_ORDER = 2`; & `diagnostics/temp.f90` Over-Reads Stack `eq_g(5:6)` for `n_var < 6`, Omits Cylindrical Jacobian `BigR` [`2–3×` Bias], Reads Wrong Full-MHD/2T Variables, & Never Accumulates Fallback `A_jec`)** |
| **Category** | Live 2D/3D Grid Plotting & `-DJECCD` Volume Integrals (`plots/plot_grid_3d.f90`, `plots/plot_grid.f90`, `diagnostics/temp.f90`) |
| **Affected File(s)** | [plots/plot_grid_3d.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid_3d.f90#L64-L72), [L90-L114](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid_3d.f90#L90-L114); [plots/plot_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid.f90#L65), [L84](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid.f90#L84), [L119-L126](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid.f90#L119-L126), [L211-L214](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid.f90#L211-L214); [diagnostics/temp.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/temp.f90#L22), [L40](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/temp.f90#L40), [L98-L133](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/temp.f90#L98-L133) |
| **Affected Models** | `model180`/`183` (`plot_grid_3d.f90`), all models (`plot_grid.f90` at `N_ORDER = 2` and `temp.f90` under `-DJECCD`) |
| **Trigger Conditions** | **Bug 1:** Every `plot_grid_3d` execution (`models/model180/initialise_equilibrium.f90:53`, default `n_order = 3`). **Bug 2:** Linear-element builds (`N_ORDER = 2`, `n_degrees = 1`). **Bug 3:** Every timestep of any `-DJECCD` build (`jorek2_main.f90:834`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

*(Strictly distinct from [FEM-014](FEM-014_bezier_1d_norder_oob_and_amr_refinement_suite_oob_and_real4_bugs.md) §1.1 item 3, which covers the `Bezier_1d` `xb` dimension mismatch at `n_order = 5`.)*

1. **Stale `inode_p` Corrupts 100% of 3D Toroidal Grid Curves at Default `n_order = 3` ([plots/plot_grid_3d.f90:L90-L110](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid_3d.f90#L90-L114)):**
   ```fortran
   do inode_0=1, node_list%n_nodes
     do i_plane=1, n_plane
       ...
       do i_tor=1,n_coord_tor
         xx_0 = node_list%node(inode_0)%x(i_tor,1,:) * HZ_coord(i_tor, i_plane)
         uv_0 = node_list%node(inode_0)%x(i_tor,1,:) * HZ_coord_p(i_tor, i_plane)
         xx_p = node_list%node(inode_0)%x(i_tor,1,:) * HZ_coord(i_tor, mod(i_plane, n_plane)+1)
         uv_p = node_list%node(inode_p)%x(i_tor,1,:) * HZ_coord_p(i_tor, mod(i_plane, n_plane)+1)
   ```
   `inode_p` is never assigned inside the `L90` node loop — it retains the last vertex of the last poloidal element from `L64` (or uninitialized OOB if `n_elements == 0`). Every toroidal Bézier segment across all `1..n_nodes` computes its end control point `xb(3,:) = xx_p - uv_p / 3.0 * phi_norm` using an unrelated boundary node's $\partial_\phi(R, Z)$, bending core and interior 3D grid lines by $\mathcal{O}(\Delta R_{\text{tor}}\Delta\phi/3) \sim 5\text{–}20\,\text{cm}$ in W7-X.
2. **Linear-Element (`N_ORDER = 2`, `n_degrees = 1`) Out-of-Bounds Reads (`plots/plot_grid.f90:65, 84, 119, 125, 211-213`; `plot_grid_3d.f90:68, 71`):**
   Both plotters unconditionally index Hermite derivative slots `node%x(1, 2:4, :)` when `size(x, 2) = n_degrees = 1`.
3. **Live `-DJECCD` `diagnostics/temp.f90` Stack OOB, Missing Cylindrical `BigR` Weight, Wrong Full-MHD/2T Slots, & Dead `A_jec` Fallback (`L22, L40, L98-L133`):**
   - Hardcodes `eq_g(5,ms,mt)` and `eq_g(6,ms,mt)` on `eq_g(n_var, n_gauss, n_gauss)`: **stack OOB over-read** for `model001` (`n_var = 2`) and `model002`–`004`/`180` (`n_var = 4`), reads `(A_Z, u_Z, u_phi)` in Full-MHD (`710`–`750`), and drops `var_Te` (`eq_g(7)`) in all 2T models.
   - Computes `BigR = x_g(ms,mt)` (`L98`) and **never multiplies any integral by `BigR`** (`L123-L133`), integrating planar $\iint dR\,dZ$ instead of cylindrical $\iint R\,dR\,dZ$ (`2–3×` LFS/HFS bias), takes `abs()` of signed $n > 0$ harmonics, skips AMR parent filtering (`element%n_sons /= 0`), and assigns `jec = p0` (`L121`) without ever accumulating `A_jec(in)` outside `model305`/`306` (`energies3(:,2,:) == 0`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_021`).

---

## 3. Fix Proposals

1. Change `node_list%node(inode_p)` to `node_list%node(inode_0)` at [plots/plot_grid_3d.f90:L104](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid_3d.f90#L104), and guard `n_degrees >= 4` (or sample via `interp_RZ` / `interp_RZP`) in `plot_grid.f90` and `plot_grid_3d.f90`.
2. In `diagnostics/temp.f90`, use symbolic `var_rho`, `var_T`/`var_Ti`+`var_Te`, `var_zj`, multiply all volume integrands by `BigR`, filter `refinement .and. element%n_sons /= 0`, drop `abs()` on `in > 1`, and accumulate `A_jec(in)` in the fallback branch.
