# VAC-007: `vacuum_min` + `ncoil == 0` Triple Crash, `CARIDDI_mode` Precedence Bug / Zeroed Coil Traces / Unguarded `s_ww` `SIGSEGV`, & Bi-Quintic (`n_order >= 5`) Vacuum `H(2,2)` Overflow and `25%` Sagitta Truncation

| Field | Value |
|---|---|
| **Bug ID** | `VAC-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`vacuum_min = .true.` With `sr%ncoil == 0` Deterministically Crashes With `MPI_ERR_ARG`, OOB, & `0/0` `SIGFPE`; `CARIDDI_mode = .true.` Mis-Parses `.and.`/`.or.` Precedence, Silently Zeroes `100%` of Live-Data & HDF5 Coil-Current Traces, & Segfaults in `reconstruct_*_potentials` / `mod_vacuum_fields` [While `vacuum_min` Over-Reads Heap `s_ww`]; & Bi-Quintic `n_order >= 5` Overflows `H(2,2)` by 48 B/Thread and Truncates Boundary Integrals to 2 DOFs, Dropping `25%` of Curved Sagitta [$O(h^6) \to O(h^2)$] & `-40%` of `export_boundary` Tangents)** |
| **Category** | CARIDDI / Minimal-Memory Vacuum Coupling & Higher-Order Boundary Green's Integrals (`vacuum/vacuum_response.f90`, `vacuum/mod_vacuum_fields.f90`, `vacuum/vacuum_equilibrium.f90`, `datatypes/data_structure.f90`, `grids/mod_boundary.f90`, `communication/export_boundary.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L443-L495), [L665-L684](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L665-L684), [L713-L725](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L713-L725), [L2023-L2055](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2023-L2055), [L2354-L2389](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2354-L2389), [L2607-L2649](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2607-L2649), [L2705-L2795](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2705-L2795); [vacuum/mod_vacuum_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/mod_vacuum_fields.f90#L150-L169), [L209-L229](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/mod_vacuum_fields.f90#L209-L229), [L625](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/mod_vacuum_fields.f90#L625), [L698-L715](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/mod_vacuum_fields.f90#L698-L715); [vacuum/vacuum_equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L253-L307); [datatypes/data_structure.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/data_structure.f90#L83-L99); [grids/mod_boundary.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_boundary.f90#L94-L95), [L154-L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_boundary.f90#L154-L168); [communication/export_boundary.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/export_boundary.f90#L28-L41) |
| **Affected Models** | All free-boundary tokamak & stellarator models using `vacuum_min = .true.`, `CARIDDI_mode = .true.`, or `N_ORDER >= 5` |
| **Trigger Conditions** | **Bug 1:** `vacuum_min = .true.` with passive wall (`sr%ncoil == 0`). **Bug 2:** `CARIDDI_mode = .true.` (or `vacuum_min = .true.` calling `reconstruct_triangle_potentials`). **Bug 3:** `N_ORDER >= 5` (`make most` vacuum postprocessors or `freeboundary_equil = .true., freeboundary = .false.`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

*(Strictly distinct from [VAC-001](VAC-001_ideal_wall_segfault_and_pf_coil_clamp.md) [which already covers `L432` `MPI_INTEGER` vs `MPI_OFFSET`], [VAC-005](VAC-005_vacuum_equil_gauss8_heap_overflow_vfb_coil_offset_eof_and_uninit.md) [unit `60` EOF & `GAUSS_ORDER=8`], and [VAC-006](VAC-006_vacuum_response_net_tor_wall_curr_oob_and_wgauss_stack_overflow.md).)*

1. **Triple Deterministic Crash Under `vacuum_min = .true.` With `sr%ncoil == 0` (`vacuum_response.f90:L443-L495, L715-L720`):**
   Passing `loc_len = sr%ncoil = 0` to `read_array_par` calls `MPI_TYPE_CREATE_SUBARRAY` with `loc_sizes = 0` (**`MPI_ERR_ARG`** per MPI-3.1 §4.1.3), indexes 0-extent `float2d%loc_mat(1, 1)` at `L479` (**bounds-check abort**), and divides by `loc_sizes(1) = 0` at `L483` (**`0/0` integer `SIGFPE`**).
2. **`CARIDDI_mode` Precedence Bug, Silent All-Zero Coil Traces, & `s_ww` `SIGSEGV`/Heap OOB (`vacuum_response.f90:L665, L2356-L2388, L2609-L2648, L2705-L2795`; `mod_vacuum_fields.f90:L150, L209`):**
   - `L665`: `if ((sr%ncoil .gt. 0) .and. sr%file_version .le. 3 .or. CARIDDI_mode)` binds `.and.` before `.or.`, entering coil-name reads even when `sr%ncoil == 0`.
   - `L2357-L2388` & `L2610-L2648`: `if (.not. CARIDDI_mode)` skips populating `tmp_coil_curr` while still copying `tmp_coil_curr = 0.d0` into `diag_coil_curr`, `rmp_coil_curr`, and `pf_coil_curr`, **silently writing `0.0` for 100% of coil-current histories** in `macroscopic_vars.dat` and HDF5 restarts even when `I_coils /= 0`.
   - Under `CARIDDI_mode`, unallocated `sr%s_ww%loc_mat`, `jpot_w`, `xyzpot_w`, `jtri_c`, `phi_coil` cause immediate **`SIGSEGV`** in `reconstruct_{triangle,coil}_potentials` and `mod_vacuum_fields.f90`; under `vacuum_min`, `reconstruct_triangle_potentials` (`L2706`) reads rows `ncoil+1 .. ncoil+npot_w` past `size(s_ww%loc_mat, 1) = ncoil` (**heap OOB**).
3. **Bi-Quintic (`n_order >= 5`) `mod_vacuum_fields.f90` `H(2,2)` Overflow & 2-DOF Boundary Sagitta Truncation ($O(h^6) \to O(h^2)$):**
   - `mod_vacuum_fields.f90:625, 698` passes 4-double `real*8 :: H(2,2), H_s(2,2), H_ss(2,2)` to `basisfunctions1` (`(2, (n_order+1)/2)` = 6 or 8 doubles at `n_order = 5, 7`), violating F2018 §15.5.2.11 (build break or **48 B / 96 B per-thread OpenMP stack overflow**).
   - `type_bnd_element` (`data_structure.f90:83, 86`) hardcodes `direction(2,2), size(2,2)`, omitting `k_dof = 3` ($H_{1,3}(s) = 10s^2(1-s)^3, H_{2,3}(s) = 10s^3(1-s)^2$) across `vacuum_equilibrium.f90:253-307` (reachable live under `freeboundary_equil = .true., freeboundary = .false., n_order = 5`), `mod_vacuum_fields.f90:703`, and `vacuum_response.f90:2023-2275`. On $f(s) = \frac{1}{2}\kappa h^2 s^2$, dropping `k_dof = 3` omits $\frac{1}{2}\kappa h^2 s^2(1-s)^2$ — **missing `25%` (`1/4`) of the midpoint sagitta** ($O(h^6) \to O(h^2)$) — while `export_boundary.f90:35-41` exports quintic `size = L/5` as cubic `L/3` (**`-40%` tangent shrinkage**).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_vac_007`).

---

## 3. Fix Proposals

1. Skip `read_array_par` when `vacuum_min .and. sr%ncoil == 0` (advancing `disp` by `48_8 + 8_8 * int(sr%n_w, 8)**2`), parenthesize `L665`, record `tmp_coil_curr = I_coils * mu_zero` under `CARIDDI_mode`, and guard `reconstruct_*_potentials` / `mod_vacuum_fields` when `CARIDDI_mode` or `vacuum_min` is active.
2. Dimension `H, H_s, H_ss` as `(2, n_degrees_1d)` in `mod_vacuum_fields.f90:625`, extend `type_bnd_element` / `mod_boundary` / vacuum integrals to `1..n_degrees_1d`, and rescale `export_boundary.f90` tangents by `n_order / 3.d0`.
