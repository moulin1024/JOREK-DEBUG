# DIAG-008: Field-Line Connection-Length Postprocessor Bugs (`jorek2_connection2` Uninitialized `Zjac` `1/0`, `jorek2_connection_flux_aligned`, `jorek2_connection_stan`, & `jorek2_connection_fmhd`)

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-008` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **Critical — Tier 1 (Fatal Divide-by-Zero on Uninitialized `Zjac` on Every Reduced-MHD Step, `i_elm=0` OOB Crash, Empty R-Tree Built Before `import_restart`, 2× `real*4`/`MPI_DOUBLE_PRECISION` Heap Overflows, & Missing Core 50% of Mesh)** |
| **Category** | Field-Line Tracing & Connection-Length Postprocessors (`diagnostics/jorek2_connection*.f90`) |
| **Affected File(s)** | [diagnostics/jorek2_connection2.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection2.f90#L19-L40), [L150-L155](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection2.f90#L150-L155), [L236-L273](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection2.f90#L236-L273), [L445](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection2.f90#L445), [L754-L920](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection2.f90#L754-L920), [L958-L1060](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection2.f90#L958-L1060); [diagnostics/jorek2_connection_flux_aligned.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_flux_aligned.f90#L148), [L397-L406](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_flux_aligned.f90#L397-L406), [L478-L524](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_flux_aligned.f90#L478-L524), [L570-L677](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_flux_aligned.f90#L570-L677); [diagnostics/jorek2_connection_stan.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_stan.f90#L181-L191), [L847-L872](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_stan.f90#L847-L872); [diagnostics/jorek2_connection_fmhd.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_fmhd.f90#L86-L115), [L268-L270](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_fmhd.f90#L268-L270), [L287-L428](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_fmhd.f90#L287-L428), [L554-L604](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_connection_fmhd.f90#L554-L604) |
| **Affected Models** | `make most` & standalone field-line connection-length / strike-footprint postprocessors (`jorek2_connection2`, `jorek2_connection_flux_aligned`, `jorek2_connection_stan`, `jorek2_connection_fmhd`) |
| **Trigger Conditions** | **Postproc (Unconditional):** Every reduced-MHD run of `jorek2_connection2`, every run of `jorek2_connection_flux_aligned`, `jorek2_connection_stan`, and `jorek2_connection_fmhd` |
| **Git Provenance** | [`3d289048f`](https://github.com/iterorganization/JOREK/commit/3d289048fcc1383199c7e1adbf4ca07a25c96412) (2025-01-22, `jorek2_connection2.f90`), [`c4a86d563`](https://github.com/iterorganization/JOREK/commit/c4a86d563dc88a183e691cda61c99391fc5f1934) (2025-03-24, `jorek2_connection_flux_aligned/stan/fmhd.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `diagnostics/jorek2_connection2.f90` (`make most`): Fatal Uninitialized `Zjac` Divide-by-Zero, 2× `real*4` MPI Overflow, Missing `dl2` Cross-Term, & 2× Strike OOB
1. **Fatal divide-by-zero on uninitialized `Zjac` (`L958, L972, L1058-1059`):**
   ```fortran
   real*8 :: ..., Zjac
   ...
   xjac = (R_s * Z_t - R_t * Z_s)
   #else ! reduced-MHD
   delta_s =   psi_t * R / (Zjac * F0) * delta_p   ! BUG: Zjac is NEVER assigned!
   delta_t = - psi_s * R / (Zjac * F0) * delta_p   ! BUG: divides by 0 / garbage -> Inf/NaN!
   ```
   `step()` computes `xjac` at `L972` and then divides by uninitialized **`Zjac`** at `L1058-1059` on **every single reduced-MHD field-line step**, producing immediate `Inf`/`NaN`!
2. **2× heap buffer overflow in MPI (`L19, L39, L754-920`):** `RZkeep`, `scalars`, `R_strike`, `Z_strike`, and `P_strike` are declared **`real*4`**, yet every `MPI_Send`/`MPI_Recv` transfers `MPI_DOUBLE_PRECISION` (`8` bytes per 4-byte element $\to$ 2× heap corruption!).
3. **2× strike-array OOB (`L150-153, L236, L270`):** Allocates `R_strike(n_lines)`, `Z_strike(n_lines)`, etc. for `n_lines` starting points, yet increments `i_strike` inside `do i_dir = -1, 1, 2` (2 strikes per line $\to$ `2 * n_lines` writes on 1 rank!).
4. **Missing metric cross-term in `dl2` (`L445`):** `dl2 = (R_s^2 + Z_s^2)\Delta s^2 + (R_t^2 + Z_t^2)\Delta t^2 + R^2\Delta\phi^2` omits the non-orthogonal cross-term **$+2(R_s R_t + Z_s Z_t)\Delta s\,\Delta t$** (up to $41\%$ arc-length error on skewed X-point/divertor elements!). Plus `L811-812` open files `23, 24` on all ranks without `my_id == 0`, and `L877-878` loop `1..i_strike0` (rank 0's count) when printing worker `j`'s strikes!

### 1.2 `diagnostics/jorek2_connection_flux_aligned.f90` (`make most`): `i_elm = 0` OOB Crash, Overwritten `rcoord_min_all`, `i_var_n = 1`, & Wrong `t=0` Vertex
1. **`i_elm = 0` OOB crash (`L522-523`):**
   ```fortran
   call find_RZ(node_list,element_list,R_turn(i_turn,i_dir),Z_turn(i_turn,i_dir),R_tmp,Z_tmp,ielm_tmp,s_tmp,t_tmp,ifail)
   call get_rcoord(i_elm,s_tmp,t_tmp,ES%psi_axis,psi_bnd,rcoord_tmp)  ! BUG: passes i_elm (= 0!), not ielm_tmp!
   ```
   For every open field line that struck the boundary, `i_elm` is `0` on exit from the tracing loop, so `get_rcoord(0, ...)` immediately reads `element_list%element(0)` out of bounds!
2. **Overwritten `rcoord_min_all` (`L478-486`):** Both the `i_dir == -1` and `else` (`i_dir == +1`) branches execute `rcoord_min_all(i_line) = min(rcoord_all(i_line), rcoord_min)`, **discarding the `i_dir = -1` minimum** whenever `i_dir = +1` does not reach as deep!
3. **Wrong density index (`L148`) & wrong `t=0` edge vertex (`L397`):** Sets `i_var_n = 1` (**`var_psi`** instead of `var_rho = 5`!), and passes `v_s0_t0, v_s0_t1` (the `s=0` edge!) instead of `v_s0_t0, v_s1_t0` for the `t=0` boundary crossing at `L397`!
4. **Incomplete `dl2` (`L406`), wrong `ikeep0` loop (`L598-599`), & unguarded multi-rank file truncations (`L570, 574, 621, 677`).**

### 1.3 `diagnostics/jorek2_connection_stan.f90` (`make most`): `n_mpi = 1` Skips Entire Core 50% & Misaligned `C_all_4`
1. **Broken MPI partition (`L181-191`):**
   ```fortran
   i_elm_half = (elm_end - elm_start) / 2
   mpi_fraction = real(5)/real(6) * n_mpi
   ```
   When `n_mpi = 1`, integer truncation yields `mpi_fraction = 0`, sending rank 0 to the `else` branch starting at `i_elm_half + 1` — **skipping the entire inner 50% of the mesh!** For `n_mpi >= 2`, `elm_start + my_id*elm_delta + 1` skips `elm_start` and leaves integer-division gaps between ranks (plus `i_elm_half = (elm_end - elm_start)/2` lacks `+ elm_start`, so when `elm_start = N/4`, `i_elm_half = 3N/8`, leaving `elm_delta` undersized!).
2. **`C_all_4(i)` 2× index mismatch & missing MPI receive (`L847, L862`):** Indexes `C_all_4(i)` (size `n_lines`, 1 per line) with `i = 1..i_strike` (up to `2 * n_lines`!) and never sends/receives `C_all_4` from workers! Also inherits the `real*4`/`MPI_DOUBLE_PRECISION`, missing `dl2` cross-term, and 2× strike OOB bugs from `jorek2_connection2`.

### 1.4 `diagnostics/jorek2_connection_fmhd.f90`: Empty R-Tree Built Before `import_restart`, Phase-Lagged RK2, `cycle` vs `exit`, & `var_T=0` OOB
1. **R-tree built & broadcast BEFORE `import_restart` (`L109-115`):**
   ```fortran
   call broadcast_elements(my_id, element_list)
   call broadcast_nodes(my_id, node_list)
   call populate_element_rtree(node_list, element_list)   ! BUG: n_elements == 0!
   ...
   call import_restart(node_list, element_list, 'jorek_restart', rst_format, ierr, .true.)
   ```
   Populates an **empty R-tree** before loading the restart mesh, causing every subsequent `find_RZ` to fail (`ifail /= 0`)! (Also `L86-88` reads uninitialized `my_id` before `MPI_INIT` at `L98`.)
2. **Phase-lagged RK2 midpoint (`L287-406`) & 1-step-lagged arc length (`L409-416`):** The full-step evaluation at `(R_half, Z_half)` reuses `HHZ`/`HHZ_p` evaluated at `phi` instead of `phi + delta_phi/2`, degrading RK2 to $\mathcal{O}(\Delta\phi)$ for 3D fields; `xyz` at `L409-411` evaluates `R_line * cos(phi)` *before* `phi = phi + delta_phi` (`L416`), dropping the $R\Delta\phi$ step on turn 1 and lagging every segment by one step!
3. **`cycle` instead of `exit` (`L349, 405, 424`), `var_T=0`/`var_A3=0` OOB (`L268-269`), & `real*4`/`MPI_DOUBLE_PRECISION` (`L554, 594`):** Leaving the domain executes `cycle` instead of exiting the turn loop (stalling/corrupting open lines with unreset `C_turn`), and `var_T`/`var_A3` are `0` in 2T / reduced-MHD models!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_008`).

---

## 3. Fix Proposals

1. In `jorek2_connection2.f90`: replace `Zjac` with `xjac` at `L1058-1059`; use `MPI_REAL` for `real*4` arrays (or declare `real*8`); allocate `*_strike(2*n_lines)`; include `+ 2.d0*(Rmid_s*Rmid_t + Zmid_s*Zmid_t)*delta_s*delta_t` in `dl2`; guard file opens with `my_id == 0` and use `i_strike` at `L877-878`.
2. In `jorek2_connection_flux_aligned.f90`: pass `ielm_tmp` at `L523`; use `min(rcoord_min_all(i_line), rcoord_min)` at `L483`; use `var_rho` at `L148`; pass `v_s0_t0, v_s1_t0` at `L397`; fix `ikeep` at `L598-599` and guard `open(...)` with `my_id == 0`.
3. In `jorek2_connection_stan.f90`: partition `[elm_start, elm_end]` contiguously without dropping `elm_start` or core elements on `n_mpi = 1`; transmit `C_strike` (not `C_all_4`) per strike.
4. In `jorek2_connection_fmhd.f90`: move `import_restart` *before* `broadcast_*` and `populate_element_rtree`, move `my_id` banner after `MPI_COMM_RANK`, recompute `HHZ`/`HHZ_p` at `phi + 0.5d0*delta_phi`, advance `phi` before `xyz`, `exit` on `ifail /= 0`, and use `MPI_REAL` for `real*4` buffers.
