# DIAG-010: `LIVE DEFAULT` `hdf5_io_module` Global Stack-Overflow Automatic Arrays, `H5Pclose_f`/`H5Dclose_f` Error Clobbering, 11-Routine `hid_t` Leaks, Collective MPIO Drop, & `matio`/`out_save` Bugs

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-010` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Intel Stack-Overflow `SIGSEGV` at ~117k–350k Particles & $O(P\cdot N_{\text{glob}})$ OOM Defeating Native MPIO Across All 6 `*_native_or_gatherv` Savers, Error-Code Clobbering, 30+ Leaked `hid_t` Handles per Restart, Unbounded String-Read Overflow, Absent-Optional `MPI_Abort` `SIGSEGV`, & `dim1`/`start(4)` OOB)** |
| **Category** | Core HDF5 I/O Wrapper & Diagnostic Output Modules (`diagnostics/hdf5_io_module.f90`, `diagnostics/out_save_module.f90`, `diagnostics/matio_module.f90`) |
| **Affected File(s)** | [diagnostics/hdf5_io_module.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L73-L76), [L128-L131](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L128-L131), [L224-L226](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L224-L226), [L270-L308](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L270-L308), [L368-L400](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L368-L400), [L462-L498](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L462-L498), [L773](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L773), [L956](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L956), [L1085](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L1085), [L1226](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L1226), [L1406-L1446](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L1406-L1446), [L1589](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L1589), [L1719](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L1719), [L1778-L1802](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L1778-L1802), [L2040-L2320](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L2040-L2320), [L2656-L2853](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L2656-L2853), [L3199-L3361](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L3199-L3361), [L3463](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/hdf5_io_module.f90#L3463); [diagnostics/out_save_module.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/out_save_module.f90#L108-L210); [diagnostics/matio_module.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/matio_module.f90#L32-L73), [L123-L148](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/matio_module.f90#L123-L148) |
| **Affected Models** | **All JOREK models & kinetic-particle runs** (`hdf5_io_module.f90` has 1,354 call sites across restarts, particles, vacuum, and diagnostics) |
| **Trigger Conditions** | **Live Default:** Every kinetic-particle checkpoint (`*_native_or_gatherv`, Bug 1) and every HDF5 restart/MPIO file open/read (Bugs 2, 6). **Live Opt-In:** `use_native_hdf5_mpio=.true.` (Bug 3); opening corrupt/non-HDF5 file without `mpi_comm_in` (Bug 4); parallel string saves & 5D/3D hyperslab reads (Bug 5); `timestamp` / `-DSAVEMATRIX` / `out_save_module` (Bug 7) |
| **Git Provenance** | [`434a71d90`](https://github.com/iterorganization/JOREK/commit/434a71d90e44783907e10ae6794c174152d1f70a) (2026-04-20, `hdf5_io_module.f90`), [`765b7ae59`](https://github.com/iterorganization/JOREK/commit/765b7ae5980a249f441dcc9b2c477f4799af92f9) (2016-11-17, `out_save_module.f90`), [`ee2aea24a`](https://github.com/iterorganization/JOREK/commit/ee2aea24a6e291585eaa8a3b58834c18b2ac9ecc) (2023-07-18, `matio_module.f90`) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `LIVE DEFAULT` (Particle I/O): Global-Sized Automatic Arrays on Every Rank Cause Intel Stack Overflow (`SIGSEGV`) & $O(P \cdot N_{\text{glob}})$ OOM (`hdf5_io_module.f90:773, 956, 1226, 1406, 1589, 1778`)
All 6 `*_native_or_gatherv` routines declare automatic arrays sized to the **global** dataset dimensions (`dim1_tot[, dim2_tot[, dim3_tot]]`):
```fortran
real*8, dimension(dim1_tot,dim2_tot,dim3_tot) :: array3D_tot   ! L1778
```
1. **Instant Intel `SIGSEGV` stack overflow:** None of JOREK's `Make.inc/*` files pass `-heap-arrays`. Under Intel Fortran (`ifort`/`ifx`) with the standard 8 MB Linux stack (`ulimit -s`), saving `dAstar_k_arr(3, 3, N)` overflows 8 MB at just **`N = 117,000` global particles** (`72 × 117,000 = 8.42 MB > 8.39 MB`), and `x_arr(3, N)` overflows at **`350,000` global particles** (`8.40 MB`)!
2. **$O(P \cdot N_{\text{glob}})$ RAM explosion defeating native MPIO:** Even on gfortran (heap-allocated automatic arrays), **every** MPI rank allocates `array*_tot` — including all non-root ranks AND even when `use_gatherv = .false.` (native parallel HDF5 MPIO) where `array*_tot` is never touched! For $10^8$ particles across $1{,}024$ ranks, `dAstar_k_arr` demands $7.2\,\text{GB} \times 1{,}024 = \mathbf{7.37\,\text{TB}}$ simultaneously!

### 1.2 `LIVE DEFAULT`: `H5Pclose_f` / `H5Dclose_f` Clobber Error Codes Back to `0` (`L73-76, L128-131, L3332-3361`)
```fortran
call H5Fcreate_f(trim(filename)//char(0), H5F_ACC_TRUNC_F,file_id,ierr_HDF5,access_prp=plist)
if(plist.ne.H5P_DEFAULT_F) call H5Pclose_f(plist,ierr_HDF5)   ! OVERWRITES ierr_HDF5 WITH 0!
if (present(ierr)) ierr = ierr_HDF5
```
Whenever `create_access_plist_in = .true.` (triggered on every `read_simulation_hdf5` via `kinetic_main` — see [PART-014](../particles_and_rng/PART-014_particle_io_actions_polarity_filename_and_experimental_dist_bugs.md) — and every parallel MPIO write) and `H5Fcreate_f`/`H5Fopen_f` fails (`ierr_HDF5 = -1, file_id = -1`), `H5Pclose_f(plist, ierr_HDF5)` succeeds and overwrites `ierr_HDF5 = 0`, returning `ierr = 0` with invalid `file_id = -1`! Identically, `HDF5_array4D_reading` (`L3332-3361`) leaves `intent(out) ierr` uninitialized on early returns (`L3335, L3339`) and clobbers `H5Dread_f` errors with `H5Dclose_f(dataset, error)`.

### 1.3 `LIVE OPT-IN` (Native Parallel MPIO): `HDF5_array1D_saving_native_or_gatherv` Drops `use_hdf5_parallel_in` (`L1444-1446`, `L1800-1802`)
At `L1444-1446`, the `use_gatherv_loc == .false.` branch calls `HDF5_array1D_saving(..., start=start, mpio_collective_in=mpio_collective)` **without `use_hdf5_parallel_in=use_hdf5_parallel`** — forcing `transfer_property = H5P_DEFAULT_F` (`L1323-1325`) and silently disabling collective MPI-IO for all 8 `real*8` 1D particle datasets (`weight`, `v`, `E`, `mu`, `Vpar`, `B_norm`, `Vpar_m`, `Bn_k`)! Similarly, `L1800-1802` omits `mpio_collective_in=mpio_collective`.

### 1.4 `LIVE OPT-IN`: `HDF5_open_or_create` Passes Absent Optional Arguments to `MPI_Abort` (`L270, L273, L308`)
When an existing file is non-HDF5/corrupt (`is_hdf5 == .false.`), `L308` executes `call MPI_Abort(mpi_comm_in, -1, ierr)` even though **both `mpi_comm_in` and `ierr` are `optional`** and omitted at 8+ live call sites (`mod_particle_io.f90:112`, `mod_particle_diagnostics.f90:112`, `mod_fast_camera_io.f90:48`, SOFT tools) $\implies$ instant `NULL`-dereference `SIGSEGV`!

### 1.5 Parallel String-Save `dim1` OOB Loop & `HDF5_array5D_reading` `start(4)` / Hyperslab Mismatches (`L368-400, L462-498, L1085, L1719, L2656, L3199, L3463`)
1. **`HDF5_array1D_saving_char` (`L463`):** Loops `do ii = 1, dim1` over local `array1D` even though `dim1` is the **global** size (e.g. `n_tasks_loc * n_char` in `mod_hdf5_io_module_mpi_test.f90:257`) $\implies$ OOB read on every multi-rank call! Also `L368-400` and `L466-498` pass the local short buffer directly to `H5Dwrite_f` with the cross-rank `MPI_MAX` `type_id` $\implies$ OOB stack/heap read into the HDF5 file!
2. **`HDF5_array5D_reading` (`L3463`):** Declares `integer(HSIZE_T), dimension(4), optional :: start` for a **5D** array $\implies$ `H5Sselect_hyperslab_f` reads 8 bytes OOB for the 5th offset!
3. **3D hyperslab & kind mismatches:** `L1085, L1719` pass global `dim` instead of local `shape(array3D)` on `start`; `L2656-2667, L3199-3210` mismatch `mem_space` `[in1,in2,in3]` vs `file_space` `shape(array3D)`; `L2853` casts `start` to `HID_T` instead of `HSIZE_T`; `L375, L2116, L2134` pass `HSIZE_T` instead of `SIZE_T`.

### 1.6 `LIVE DEFAULT`: Systemic `hid_t` Leaks Across 11 Routines, Unbounded String-Read Buffer Overflow, & `intent(out)` Early-Return UB (`L224-226, L374, L479, L549, L616, L1059, L2040-2320, L2694-2730`)
- **11 leaking routines:** `HDF5_integer_reading` (`L2311`) & `HDF5_real_reading` (`L2721`) leak `dataspace` on every call (30+ handles leaked per HDF5 restart!); `HDF5_char_reading` (`L2065, 2067`) & `HDF5_allocatable_char_reading` (`L2133, 2139`) leak both `type_id` and `dataspace`; `HDF5_array1D_reading_char` (`L2205`) & `HDF5_{char,array1D}_saving` (`L374, 479`) leak `type_id`; `HDF5_extract_dataset_rank_shape` (`L226`) leaks `dataspace_id`; `HDF5_{integer,real,array3D_int}_saving` (`L549, 616, 1059`) leak `transfer_property` in parallel mode.
- **Unbounded string-read overflow (`L2065-2084, L2205-2219`):** Passing the file's `type_id` as `mem_type_id` overflows caller memory whenever `file_len > len(charvar)` and leaves uninitialized garbage tail when `file_len < len(charvar)`.
- **`intent(out)` UB & uninit `dims(1)`:** `HDF5_{integer,real,char}_reading` leave `intent(out)` outputs undefined on missing datasets and evaluate `dims(1)` in non-short-circuiting `.and.` when `rank /= 1`.

### 1.7 `out_save_module.f90` (Latent) & `matio_module.f90` (`LIVE OPT-IN` for `timestamp`)
- **`out_save_module.f90:108-210`:** Never calls `HDF5_close(file_id)` (leaked/unflushed files); `Sindex_now == -1` indexes `energies(1:n_tor, {1,2}, -1)` OOB; unguarded `/energies(..., Sindex_now-1)`.
- **`matio_module.f90:32-73, 123-148`:** `save_mat_h5` writes `'ng'`/`'nl'` while `read_matrix_h5` reads `'n'` (leaving `n` uninitialized before `allocate(rhs(n))`); `character(len=10) :: fname` without `intent(in)` truncates >10 chars (`solvers/mod_sparse.f90` calls non-existent `save_mat_h5_ext` under `-DSAVEMATRIX`); `timestamp` opens `unit=1001` (`status='REPLACE'`) and re-opens already-connected `unit=1001` (`status='OLD'`) without closing, and `real :: t` loses millisecond precision past 04:39:37.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_010`), which proves:
1. `array3D_tot(3, 3, 117000)` = `8.424 MB > 8.389 MB` (8 MiB stack overflow); $10^8$ particles × 1,024 ranks = `7.37 TB` simultaneous RAM.
2. `H5Fcreate_f` error `-1` overwritten to `0` by `H5Pclose_f`; `HDF5_array5D_reading` `start(4)` missing 5th dimension; `HDF5_array1D_saving_char` loop `dim1 = 4*10 = 40 > size(array1D) = 10`.

---

## 3. Fix Proposals

1. Replace automatic `array*_tot` arrays in all 6 `*_native_or_gatherv` routines with `allocatable` arrays allocated **only** when `use_gatherv_loc .and. (mpi_rank == master_task)`.
2. Preserve `H5Fcreate_f`/`H5Fopen_f`/`H5Dread_f` error status in a separate local variable (`close_err`) before calling `H5Pclose_f`/`H5Dclose_f`; assign `ierr` on every early return.
3. Pass `use_hdf5_parallel_in=use_hdf5_parallel` at `L1444-1446` and `mpio_collective_in=mpio_collective` at `L1800-1802`.
4. In `HDF5_open_or_create:308`, use `mpi_comm_loc` (defaulting to `MPI_COMM_WORLD`) and local `ierr_mpi` instead of absent optional arguments.
5. In `HDF5_array1D_saving_char`, loop over `1:size(array1D)` and copy into a `character(len=max_len_char)` buffer; fix `start(5)` in `HDF5_array5D_reading`; close all leaked `dataspace`/`type_id`/`transfer_property` handles; create a `mem_type_id` sized to `len(charvar)` on string reads.
6. Close `file_id` in `out_save_module.f90`, align `'n'`/`'ng'` and close `unit=1001` before reopening (or branch `if/else`) in `matio_module.f90`.
