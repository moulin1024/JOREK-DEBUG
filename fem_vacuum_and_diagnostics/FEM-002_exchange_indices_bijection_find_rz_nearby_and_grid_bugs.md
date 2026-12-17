# FEM-002: `mod_exchange_indices` Broken Free-Boundary DOF Bijection, `mod_find_rz_nearby` Axis-Crossing Clobber, `mod_interp` Inverted `ddHZ`/`R_tphi`, `mod_eqdsk_tools` Row-Tail Overflow, `finish_grid` / `find_theta_psi` Bugs, & Latent AMR Defects

| Field | Value |
|---|---|
| **Bug ID** | `FEM-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Duplicate/Missing Matrix DOFs in Free-Boundary MPI, Axis-Crossing Particle Deletion/Corruption, Heap Overflow Reading EQDSK, & Inverted 2nd Toroidal Derivatives)** |
| **Category** | Grids, Coordinate Search, FEM Interpolation, & AMR (`grids/grid_utils/`, `elements/`, `refinement/`) |
| **Affected File(s)** | [grids/grid_utils/mod_exchange_indices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_exchange_indices.f90#L42-L58), [L114-L153](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_exchange_indices.f90#L114-L153), [L206-L218](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_exchange_indices.f90#L206-L218); [grids/grid_utils/mod_find_rz_nearby.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_find_rz_nearby.f90#L120-L159); [elements/mod_interp.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L221-L223), [L484-L490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L484-L490), [L553-L570](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L553-L570); [grids/grid_utils/mod_eqdsk_tools.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_eqdsk_tools.f90#L296-L304), [L828-L835](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_eqdsk_tools.f90#L828-L835); [grids/grid_utils/finish_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/finish_grid.f90#L251-L268), [L346-L398](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/finish_grid.f90#L346-L398), [L565](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/finish_grid.f90#L565); [grids/grid_utils/define_final_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_final_grid.f90#L1190); [grids/grid_utils/find_theta_psi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_theta_psi.f90#L69-L181); [refinement/Refine_Element.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Refine_Element.f90#L222-L229); [refinement/Ref_Active_Node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Active_Node.f90#L174); [refinement/Ref_Add_Elements.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Add_Elements.f90#L138-L146) |
| **Affected Models** | All free-boundary MPI models (`freeb_change_indices=.true.` default), all particle/field-line axis crossings, GEQDSK/wall-aligned/quintic grids, & `mod_interp` *(distinct from `FEM-001` & `NUM-004`)* |
| **Trigger Conditions** | **Live Opt-In:** `freeboundary=.true., n_mpi>1` (Bug 1); axis-crossing trajectories (Bug 2); EQDSK `mod(nr,5)/=4` (Bug 4); wall-aligned/quintic grids (Bug 5); `find_theta_psi` (Bug 6). **Latent:** `interp_PRZ_2`/`interp_PRZP_2` `*_phiphi` outputs (Bug 3, 0 in-tree consumers — see [FEM-001](FEM-001_interp_derivatives_and_stellarator_open_bc.md) §1.2); AMR `refinement/` (`n_to_be_refined = 0` hardcoded at `mod_flux_grid.f90:79`) |
| **Git Provenance** | Grid, FEM interpolation, & AMR infrastructure ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`mod_exchange_indices.f90` Breaks DOF Bijection (`L49-56, 117, 138-153, 206-218`):**
   `add_exchange_rules(ind1, ind2, num)` checks whether `ind2` is in `exchange_table(:, 1)` but **never checks `ind1`** (nor `ind1 == ind2`). When node `A` swaps `A <-> B` and later node `B` swaps `B <-> C`, `exchange_indices` maps `A -> B`, `B -> A`, `C -> B` — **fusing unrelated spatial nodes `A` and `C` onto identical matrix DOF `B` while leaving row `C` empty/singular!** On a $30\times 30$ rectangular grid with `n_mpi = 8`, 8 DOFs vanish (`3592/3600` unique); with `n_mpi = 32`, 20 DOFs vanish. Also hardcodes `first_index_usable = 999999` (breaks at $\ge 250\text{k}$ nodes) and `4` DOFs (breaks quintic `n_order = 5`).
2. **`mod_find_rz_nearby.f90` Axis-Crossing Fallback Clobbers Solution (`L120-159`):**
   When `coord_in_neighbour` returns `i_elm_new = -1` (every degenerate magnetic-axis crossing), `find_RZ`/`find_RZP` finds exact `(i_elm_new, s_new, t_new)` (`ifail = 0`), but the code **never returns nor sets `st_new = [s_new, t_new]`**. Execution falls through to `L140` evaluating the new element at the old element's degenerate-edge `st_new` and overwrites `s_new, t_new` at `L155-156` — **silently deleting the particle under `DEBUG`** (`L146`) or returning wrong local coordinates / `ifail = 3`!
3. **`elements/mod_interp.f90` Inverted `ddHZ`/`ddHZ_coord` & Wrong `H_s` for `R_tphi`/`Z_tphi` (`L221-223, 484-490, 553-570` — *Latent Companion to [FEM-001](FEM-001_interp_derivatives_and_stellarator_open_bc.md) §1.2*):**
   `interp_PRZ_2` and `interp_PRZP_2` compute `ddHZ(i) = +HZ(i)*(n_period*(i/2))**2` (missing minus sign: **200% sign error** in `P_phiphi`, `R_phiphi`, `Z_phiphi` for $n \ne 0$, currently latent as in-tree callers ignore those outputs), and `interp_PRZP_2` (`L554, 570`, latent) uses `H_s` instead of `H_t` for `R_tphi`/`Z_tphi`.
4. **`mod_eqdsk_tools.f90` Unconditional 4-Element Row-Tail Overflow (`L296-304, 828-835`):**
   `read(5,'(4e16.9)') psirz(j+1,k)..psirz(j+4,k)` with `j = nr - mod(nr, 5)` overflows `psirz(1:nr, k)` on every row whenever `mod(nr, 5) /= 4` (including standard `nr = 65, 101, 257` — heap overflow & file desync!).
5. **`finish_grid.f90` & `define_final_grid.f90` (3 Bugs):**
   - `finish_grid:565` passes `logical :: include_xpoint` to `integer :: across_xpoint` in `update_boundary_types.f90:23, 47`: on Intel Fortran (`ifort`/`ifx`), `.true. == -1` fails `across_xpoint > 0`, breaking X-point classification!
   - `finish_grid:268` & `define_final_grid:1190` (quintic `n_order >= 5`) loop `1..node_list%n_nodes` instead of `newnode_list%n_nodes` (OOB row `0` writes; also `finish_grid:251` reads `node_list%node(i)%boundary`).
   - `finish_grid:346-398` reads uncompacted `newelement_list` while updating compacted `element_list`, hitting `newnode_list%node(0)` OOB whenever any orphan element is removed.
6. **`find_theta_psi.f90` (`L69, 105, 155-160, 181`):** Unsigned `lambda = norm2/norm2` accepts negative $\lambda \in [-1, 0)$ behind `x1`, cubic Hermite omits `(u2 - u1)` on `psi_u1`/`psi_u2` ($\sim 50\times$ off), and `if (u < 0)` is dead (never catches `i_elm_out == 0`).
7. **Latent AMR `refinement/` (`n_to_be_refined = 0`):** `Refine_Element.f90:222-229` inverted side-4 boundary check leaves `ip41` uninitialized; `Ref_Active_Node.f90:174` writes `active_node(ap(iv)) = 0` outside loop (`iv = 6` OOB); `Ref_Add_Elements.f90:138-146` `abs()` + fixed `signe_hu/hv` flips child tangents and breaks $C^1$ continuity. *(Also dead grid utils: `high_resolution_wall.f90:50` `min(1, n_tmp)` vs `max`; `create_polar_lines.f90:208-225` wrong segment indices.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_002`).

---

## 3. Fix Proposals

1. In `mod_exchange_indices.f90`: reject `ind1 == ind2` or either `ind1`/`ind2` already in `exchange_table(:,1)`, check all `n_degrees` atomically, use `huge(1)` and `n_degrees`, and `stop` on mismatch.
2. In `mod_find_rz_nearby.f90:127`: when `ifail == 0`, set `st_new = [s_new, t_new]` and `return`.
3. In `elements/mod_interp.f90`: negate `ddHZ`/`ddHZ_coord` (`L222, 485, 489`) and use `H_t` (`L554, 570`).
4. In `mod_eqdsk_tools.f90:302, 834`: guard with `if (mod_lines .ne. 0) read(5,'(4e16.9)') (psirz(j,k), j=5*n_lines+1, nr)`.
5. In `finish_grid`/`define_final_grid`: pass `merge(1, 0, include_xpoint)`, loop `1..newnode_list%n_nodes`, and sync compacted `element_list` before remapping. In `find_theta_psi.f90`: signed `dot_product` `lambda`, scale `psi_u1/u2` by `(u2 - u1)`, and check `i_elm_out == 0`.
