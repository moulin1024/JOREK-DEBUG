# SOLV-010: `LIVE DEFAULT` `xtime_P_ei` Heap Over-Read on HDF5 Restart (16/21 Default Models), Guaranteed `rst_hdf52bin` NULL Segfault, Binary-Restart Overflows/`n=0` Wipe, & `aux`/Vacuum Restart Bugs

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-010` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Heap Over-Read on Every HDF5 Restart Export Across 16/21 Default Models, 100% Guaranteed `rst_hdf52bin` `SIGSEGV`, Unallocated Binary-Restart `SIGSEGV` + 11-Array Heap Overflow + `n=0` Equilibrium Wipe, `import_hdf5_restart_aux` Triple Heap Overflow, & Free-Boundary `I_coils` Loss)** |
| **Category** | HDF5 & Binary Restart Serialization (`communication/mod_{import,export}_restart.f90`, `diagnostics/rst_{hdf52bin,bin2hdf5}.f90`, `vacuum/vacuum.f90`) |
| **Affected File(s)** | [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L159-L235), [L263-L540](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L263-L540), [L1135-L1168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1135-L1168), [L1251-L1254](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1251-L1254), [L1418-L1553](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1418-L1553), [L2032-L2079](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L2032-L2079), [L2584-L2696](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L2584-L2696); [communication/mod_export_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L21-L25), [L169-L174](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L169-L174), [L415](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L415), [L545-L547](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L545-L547), [L850-L858](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L850-L858); [diagnostics/rst_hdf52bin.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/rst_hdf52bin.f90#L60); [diagnostics/rst_bin2hdf5.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/rst_bin2hdf5.f90#L60-L81); [vacuum/vacuum.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L712-L713), [L786](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L786), [L819-L823](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L819-L823), [L941-L990](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L941-L990) |
| **Affected Models** | **All JOREK models** (`mod_import_restart`, `mod_export_restart`, `rst_hdf52bin`, `rst_bin2hdf5`, `vacuum`) *(strictly distinct from [SOLV-001](SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md) Gears `tstep_prev` & [SOLV-002](SOLV-002_mpi_broadcast_bss_overflow_restart_xpoint_and_intsize64.md) `R/Z/psi_xpoint_t` shift, `t_energies2/3/4` self-copy, & v2 bugs)* |
| **Trigger Conditions** | **Live Default:** Every HDF5 restart (`index_start >= 1`) of any model compiled without `-DWITH_Neutrals`/`-DWITH_Impurities` (Bug 1); 100% of `rst_hdf52bin` runs (Bug 2). **Live Opt-In:** Any binary restart `rst_hdf5 = 0` or `rst_bin2hdf5` (Bug 3); IMAS `jorek2_IDS` / `import_hdf5_restart_aux` with `n_order >= 5` or `n_var /= n_aux_var` (Bug 4); `export_aux_node_list`, `306 -> 401`, first-time SPI restart, or `freeboundary=.true., resistive_wall=.false.` (Bugs 4–5) |
| **Git Provenance** | [`3cc74de57`](https://github.com/iterorganization/JOREK/commit/3cc74de572d57a8b5935bb05e746e51745e83528) (2026-12-07, `mod_import_restart`), [`4e18ca76f`](https://github.com/iterorganization/JOREK/commit/4e18ca76f8c83ffb91448c508199e243b39493c7) (2026-08-18, `mod_export_restart`), [`18b0bc749`](https://github.com/iterorganization/JOREK/commit/18b0bc749a9d6510bbd4f49ee1af0befc35c75ff) (2025-01-23, `rst_hdf52bin`/`rst_bin2hdf5`), [`c11de5c50`](https://github.com/iterorganization/JOREK/commit/c11de5c505bbfd1533adf541cdc902997b206a29) (2026-11-04, `vacuum.f90`) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `LIVE DEFAULT` (16/21 Default Models; 17/21 Configurable): `xtime_P_ei` Never Reallocated on HDF5 Restart $\implies$ Guaranteed Heap Over-Read on Every Restart Export (`mod_import_restart.f90:2059-2068`, `mod_export_restart.f90:850-858`)
At startup (`index_start == 0`), `communication/live_data.f90:201-202` unconditionally allocates `xtime_P_ei(1:nstep)` for all models. On HDF5 restart (`index_start >= 1`), `mod_import_restart.f90:2059-2068` (`#else` branch for all builds without `-DWITH_Neutrals` / `-DWITH_Impurities`) reallocates **only `xtime_rad_power`** to `1:index_start+nstep` — leaving `xtime_P_ei` at size `nstep`!
- At export (`index_now = index_start + nstep > nstep`), `mod_export_restart.f90:857` executes:
  ```fortran
  if ( allocated(xtime_P_ei) ) call HDF5_array1D_saving(file_id,xtime_P_ei, index_now,'xtime_P_ei'//char(0))
  ```
- **Counterexample (`index_start = 500, nstep = 50`):** `xtime_P_ei` holds 50 doubles (400 bytes), yet `H5Dwrite_f` reads `550` doubles (**4,000 bytes past the heap buffer**!). With `use_imp_adas = .true., nimp_bg(1) > 0`, `xtime_radiation`, `xtime_rad_cooling_power`, `xtime_E_ion`, and `xtime_E_ion_power` suffer the exact same over-read (5 arrays!).

### 1.2 `LIVE DEFAULT` (`rst_hdf52bin.f90:60`): Guaranteed Instant `SIGSEGV` Passing Unassociated `NULL` Pointer `aux_node_list`
`models/nodes_elements.f90:12` declares `type(type_node_list), pointer :: aux_node_list => null()`. `rst_hdf52bin.f90:60` never allocates it, yet passes `aux_node_list=aux_node_list` into `import_hdf5_restart`. At `mod_import_restart.f90:1251-1254`:
```fortran
if (present(aux_node_list)) then       ! TRUE for a NULL pointer! Missing .and. associated(aux_node_list)!
  call init_node_list(aux_node_list, n_nodes_tmp, n_dof_tmp, n_aux_var)
```
Dereferencing `aux_node_list%n_nodes` inside `init_node_list` causes a **100% deterministic `SIGSEGV`** on every `rst_hdf52bin` invocation.

### 1.3 `LIVE OPT-IN` (All Binary Restarts `rst_hdf5 = 0` & `rst_bin2hdf5`): 4 New Fatal Bugs *(Distinct from `SOLV-002`)*
1. **Unallocated write `SIGSEGV` (`mod_export_restart.f90:169-174`):** Unconditionally executes `write(21) xtime_radiation(1:index_now)` (and `xtime_rad_cooling_power`, `xtime_E_ion`, `xtime_E_ion_power`) with **no `#if` guard and no `allocated()` check**, crashing immediately on every non-neutral/non-impurity binary export (and desyncing the binary stream before SPI records because `import_binary_restart:576` guards the reads with `#if`).
2. **11 un-reallocated history arrays (`mod_import_restart.f90:263-540`):** `import_binary_restart` never reallocates `density_tot_t`, `npart_tot_t`, `dnpart_tot_dt`, `part_flux_{Dpar,Dperp,vpar,vperp}_t`, `npart_flux_t`, `dpart_tot_dt` (plus `xtime_rad_power`, `xtime_P_ei`) from `1:nstep` to `1:index_start+nstep` $\implies$ guaranteed heap buffer overflow writes in `mod_integrals3D.f90:3056, 3103-3173` and instant `SIGSEGV` in `rst_bin2hdf5.f90:60-81`!
3. **Uninitialized `mode_tmp` $\implies$ `values(0,:,:)` OOB write & `n=0` equilibrium wipe (`mod_import_restart.f90:159-172, 221-235`):** When `format_rst == 0` and `n_tor_tmp > n_tor` (e.g. `5 -> 3`), `mode_tmp(n_tor+1:n_tor_tmp)` is never initialized. On zero-filled OS pages, `mode_tmp = [0, 1, 1, 0, 0]`: at `m = 5, k = 1`, `mode_tmp(5) == mode(1) == 0` is `.true.` while `(m==1 .and. k==1)` is `.false.`, entering `else` $\implies$ **OOB writes to `values(0,:,:)` and `deltas(0,:,:)`** AND **overwrites the entire `n = 0` equilibrium** with the dropped `n = 2` sine harmonic!
4. **`character*17 :: fileout` truncates `'jorek_equil_rz.rst'` to `'jorek_equil_rz.rs'` (`mod_export_restart.f90:21, 25`):** Breaks `regrid_from_rz = .true.` when `rst_hdf5 == 0` because `import_restart` looks for `'jorek_equil_rz.rst'`. *(Also `STELLARATOR_MODEL` binary restarts omit all 7 stellarator node arrays.)*

### 1.4 `import_hdf5_restart_aux` Triple Heap Overflow (`L2584-2696`) & 4 Additional HDF5 Restart Overflows
1. **`import_hdf5_restart_aux` (called live by `communication/IMAS/jorek2_IDS.f90:319`):**
   - `L2651-2652` allocates `t_x` and `t_values` with 3rd dimension **`n_order + 1`** instead of **`n_degrees`** (producer `mod_project_particles.f90:575-578` writes `n_degrees`). For bi-quintic (`n_order = 5, n_degrees = 9` vs `6`) or bi-septic (`n_order = 7, n_degrees = 16` vs `8`), `HDF5_array4D_reading` (`L2656-2657`) causes massive heap buffer overflows!
   - `L2585-2591` overwrites `n_var_tmp = n_var` (MHD var count!), overflowing `t_values` when `n_fields > n_var` and overflowing `aux_node_list%node(i)%values` (allocated with `n_aux_var` at `L2649`) at `L2688-2691` whenever `n_var > n_aux_var`!
2. **`export_hdf5_restart` `t_aux_values` overflow (`mod_export_restart.f90:415, 545-547`):** Allocates `1:node_list%n_nodes` but loops `1:aux_node_list%n_nodes` (overflowing when `aux_node_list%n_nodes = n_nodes_max > node_list%n_nodes` per `mod_jorek_timestepping.f90:271`).
3. **`import_3xx_4xx` (`306 -> 401`) OOB (`mod_import_restart.f90:1138, 1432-1438`):** Writes `1:9` (model 306) into model 401's `values(:,:,1:8)`.
4. **First-time SPI restart `SIGSEGV` (`L2078-2079, L2146-2147`):** Restarting a non-SPI file with `using_spi = .true., index_start >= 1` leaves `var_dims` unallocated $\implies$ dereferencing `var_dims(1)` crashes. Also `n_aux_var` (`L1135`) and `n_degrees_tmp /= n_degrees` (`L1464-1511`) overflow/mis-stride on mismatched restarts.

### 1.5 `vacuum/vacuum.f90` HDF5 Restart Asymmetries (`L712-713, L786, L819-823, L941-990`)
`import_HDF5_restart_vacuum` reads `"n_coils"` **inside** `if (resistive_wall .and. resistive_wall_rst)` (`L712`), whereas `"I_coils"` is read outside (`L819-823`, guarded by `if (n_coils /= 0)`). On free-boundary ideal-wall runs (`freeboundary = .true., resistive_wall = .false.`), `n_coils` remains `0` and **`I_coils` is never restored**! Also `L713` (`index_start > 1` vs `index_now > 0`) drops step-1 coil/wall history and `L786` (`n_coils > 1` vs `sr%ncoil > 0`) drops `pos_FB_response` for single-coil setups.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_010`), which verifies:
1. `xtime_P_ei` size `50` vs HDF5 export `index_now = 550` (`4,000` bytes heap over-read).
2. `import_binary_restart` `mode_tmp = [0, 1, 1, 0, 0]` (`n_tor_tmp=5 -> n_tor=3`): `m=5, k=1` triggers `k-1 = 0` OOB write & overwrites `n=0` equilibrium.
3. `import_hdf5_restart_aux`: `n_order = 5` allocates `6` DOFs instead of `n_degrees = 9` (`n_order = 7`: `8` vs `16`).
4. `export_binary_restart` `character*17` truncates `'jorek_equil_rz.rst'` (18 chars) to `'jorek_equil_rz.rs'`.

---

## 3. Fix Proposals

1. In `mod_import_restart.f90:2059-2068`: reallocate `xtime_P_ei` (and any allocated `xtime_radiation`/`xtime_rad_cooling_power`/`xtime_E_ion`/`xtime_E_ion_power`) to `1:index_start+nstep` in the `#else` branch, zero-initialize (`= 0.d0`), and read the existing HDF5 dataset (`1:index_start`) when `H5Lexists_f` is true (matching the `#if` branch at `L2038-2058`).
2. In `mod_import_restart.f90:1251`: guard with `if (present(aux_node_list)) then; if (associated(aux_node_list)) ...` (and only pass `aux_node_list` in `rst_hdf52bin.f90` when allocated).
3. In `mod_export_restart.f90`: guard `L169-174` with `#if` / `allocated()`, widen `fileout` to `character(len=256)`, and allocate `t_aux_values` with `aux_node_list%n_nodes`.
4. In `mod_import_restart.f90`: reallocate all 11 history arrays in `import_binary_restart`; initialize `mode_tmp = -1` (matching `import_hdf5_restart`); use `n_degrees` (not `n_order+1`) and separate `n_fields` vs `n_aux_var` in `import_hdf5_restart_aux`; check `allocated(var_dims)` before `L2079/2147`.
5. In `vacuum/vacuum.f90`: read `"n_coils"` unconditionally outside `if (resistive_wall)`, change `index_start > 1` to `index_start >= 1`, and change `n_coils > 1` to `n_coils >= 1`.
