# SOLV-002: 156-Byte MPI `.bss` Overflow (`proj_collection_period`), HDF5 Restart 2nd X-Point Live-Data Corruption, `mod_export_restart` Self-Assignment, & `INTSIZE64` 32-Bit Overflow

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. Direct symbol-table inspection (`nm -n jorek_model600`) and repo-wide caller tracing show that neither default-path bug alters converged MHD physics in current builds, though both are severe memory-safety / live-diagnostic defects. In Bug 1a (`proj_collection_period` 156-byte `.bss` overflow), the adjacent 156 bytes in `phys_module` hold `produce_live_data` and `privparticlesource*` (already identical between rank 0 and workers) followed by `pressure_out_t` (`+0x38`) and `pressure_in_t` (`+0x78`), which are rank-0-only `allocatable` descriptors allocated in `init_live_data()`: unpacking rank 0's `.bss` plants wild rank-0 heap pointers into workers' descriptors (a severe memory-safety / ASan hazard), but workers never read or deallocate those arrays. In Bug 2 (`R/Z/psi_xpoint_t` column-2 `H5S_ALL` misread on HDF5 restart), column 2 is read only by `@Xpoint_up:` in `live_data.f90:L822` and `ES%Z_xpoint_init` in `equil_info.f90:L368`, which itself has zero physics readers. Bugs 1b, 3, 4, and 5 require ≥3 kinetic particle groups, `-DJECCD`, binary restarts, or `INTSIZE64` with `nnz > 2^31 − 1` (crash). |
| **Category** | MPI Communication, Restart I/O, & `INTSIZE64` Matrix Splits (`communication/`) |
| **Affected File(s)** | [communication/broadcast_phys.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_phys.f90#L948), [L959](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_phys.f90#L959), [L1968](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_phys.f90#L1968), [L1979](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_phys.f90#L1979); [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L197-L217), [L530-L538](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L530-L538), [L682-L694](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L682-L694), [L1309](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1309), [L1619-L1631](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1619-L1631); [communication/mod_export_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L476-L490); [communication/matrix_split_reduce.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_split_reduce.f90#L19), [L97-L133](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_split_reduce.f90#L97-L133); [communication/matrix_split_bcast.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_split_bcast.f90#L13-L53) |
| **Affected Models** | **100% of JOREK models** (`broadcast_phys` on every multi-rank run; `mod_import_restart` on every HDF5 restart!) |
| **Trigger Conditions** | **Default Multi-Rank / Restart Paths:** Any run with `n_mpi > 1` (Bug 1a `.bss` descriptor overwrite); any HDF5 restart with `index_start >= 1, nstep > 0` (Bug 2 `@Xpoint_up:` live-data corruption). **Opt-In / Crash Paths:** Kinetic `kin_bg_coll_type` with ≥3 groups (Bug 1b); `JECCD`/`JEC2DIAG` export (Bug 3); binary/v2 restarts (Bug 4); `INTSIZE64` with `nnz > 2^31 - 1` (Bug 5) |
| **Git Provenance** | Bug 1a: [`a9520e5a5`](https://github.com/iterorganization/JOREK/commit/a9520e5a508f4af3a8623f40b8b0b9e825121b14) (`proj_collection_period` scalar packed as `n_part_groups_max` `MPI_REAL8`). Bug 2: [`fea751a8e`](https://github.com/iterorganization/JOREK/commit/fea751a8eb76ce7f5cc9f836d85c51c4cdc4f837) / [`7b47106f9`](https://github.com/iterorganization/JOREK/commit/7b47106f9baf419e404a887294f8130a1585b765) (`R/Z/psi_xpoint_t` 2D restart read into `(index_start+nstep, 2)`). Still present at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). |

---

## 1. Detailed Bug Descriptions & Proofs

### 1.1 `LIVE DEFAULT` 156-Byte `.bss` Memory Overflow & 20/180-Byte Truncation in `broadcast_phys.f90` ([L948, L959, L1968, L1979](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_phys.f90#L948-L959))
```fortran
! models/phys_module.f90:1017: integer :: proj_collection_period  (4-byte scalar!)
! communication/broadcast_phys.f90:959 & 1979 (BUGGY!):
call MPI_PACK  (proj_collection_period, n_part_groups_max, MPI_REAL8, buffer, bufsize, position, MPI_COMM_WORLD, ierr)
call MPI_UNPACK(buffer, bufsize, position, proj_collection_period, n_part_groups_max, MPI_REAL8, MPI_COMM_WORLD, ierr)
```
1. **`proj_collection_period` (`LIVE DEFAULT`, every multi-rank run):** Copy-pasted from `L958`. On **every** MPI run with `n_mpi > 1`, rank 0 reads **160 bytes** (`20 * 8`) starting at a **4-byte scalar integer**, and every worker rank overwrites **156 bytes past `proj_collection_period`** in `phys_module`'s static `.bss` storage!
2. **`part_group_configs%kin_bg_coll_type` (`L948, 1968`):** `character(len=9)` across `n_part_groups_max = 20` groups is **180 bytes**, yet `MPI_PACK`/`MPI_UNPACK` pass count `n_part_groups_max = 20` (`MPI_CHARACTER`), truncating group 3 to 2 chars and leaving groups 4–20 uninitialized garbage on worker ranks!

### 1.2 `LIVE DEFAULT` Silent Corruption of 2nd X-Point Time History on Every HDF5 Restart ([mod_import_restart.f90:L1619-L1631](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1619-L1631))
```fortran
call tr_allocate(R_xpoint_t, 1, index_start+nstep, 1, 2, "R_xpoint_t", CAT_UNKNOWN)
R_xpoint_t = 0.d0
call HDF5_array2D_reading(file_id, R_xpoint_t, 'R_xpoint_t')  ! Same for Z_xpoint_t & psi_xpoint_t!
```
`mod_export_restart.f90:750-752` writes `(index_now, 2)` datasets, while `HDF5_array2D_reading` (`hdf5_io_module.f90:3068`) calls `H5Dread_f` with `H5S_ALL` (no hyperslab), streaming `2 * index_start` contiguous doubles linearly into column-major `R_xpoint_t(1:index_start+nstep, 1:2)`. Because the first dimension is `index_start + nstep > index_start`, column 2 (upper X-point history) is written into `R_xpoint_t(index_start+1 : 2*index_start, 1)` (column 1's future buffer)! Whenever `nstep >= index_start`, `R/Z/psi_xpoint_t(:, 2)` stays **100% zero** (and `Z_xpoint_t(1, :)` feeds `ES%Z_xpoint_init(:)` at `equil_info.f90:368`!).

### 1.3 `mod_export_restart` Self-Assignment & 4 Severe `mod_import_restart` Bugs
- **`mod_export_restart.f90:476-490` (`JECCD`/`JEC2DIAG`):** `t_energies{2,3,4}(:,:,:) = t_energies{2,3,4}(:,:,1:index_now)` copies freshly allocated uninitialized arrays onto **themselves** instead of from `energies{2,3,4}`!
- **`mod_import_restart.f90`:** (a) `L530-538` binary restart reads `n_tor_tmp` harmonics directly into `energies(1:n_tor, ...)` (heap overflow when reducing `n_tor < n_tor_tmp`); (b) `L682-694` binary SPI reads `n_spi_tot` and `n_inj` in swapped order vs `mod_export_restart:186-187` (guaranteed `stop` when `n_spi_tot /= n_inj`); (c) `L197-217` binary restart ignores `aux_node_list` records written by `mod_export_restart:97-103` (stream desync); (d) `L1309` stellarator HDF5 checks namelist `rst_hdf5_version` instead of file `rst_hdf5_version_tmp` (heap overflow reading 4D `x` into 3D slice!).

### 1.4 32-Bit Integer Overflow in `INTSIZE64` Split MPI Matrix Comms (`nnz > 2^31 - 1`) ([matrix_split_reduce.f90:L19, L97-L133](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_split_reduce.f90#L97-L133); [matrix_split_bcast.f90:L13-L53](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_split_bcast.f90#L13-L53))
- In `matrix_split_reduce.f90`, `index_target` is 32-bit `integer` and passed as MPI-3 32-bit `displs` to `MPI_AllgatherV`: once `nnz > 2,147,483,647`, `index_target` wraps negative, writing **before `ac_mat%irn/jcn/val`** (heap corruption / segfault!).
- In `matrix_split_bcast.f90:41-42, 49`, 32-bit `i * buff_max` (`buff_max = 250,000,000`) overflows signed 32-bit `integer` at **`i = 9` (`2.25e9 > 2^31 - 1`)** *before* assignment to 64-bit `ie`, producing negative slice bounds!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_002`).

---

## 3. Fix Proposals

1. In `broadcast_phys.f90`: change `L959, 1979` to count `1`, `MPI_INTEGER`; pack/unpack `kin_bg_coll_type` per group (`count = 9`) in `do i = 1, n_part_groups_max`.
2. In `mod_import_restart.f90:1619-1631`: read `R/Z/psi_xpoint_t` into temporary `(1:index_start, 1:2)` buffers and assign `R_xpoint_t(1:index_start, 1:2) = tmp`. Fix `L530-538` (read into `t_energies`), swap `L682-694`, handle `aux_node_list`, and check `rst_hdf5_version_tmp` at `L1309`.
3. In `mod_export_restart.f90:479, 483, 488`: copy from `energies2/3/4` (not `t_energies2/3/4`).
4. In `matrix_split_bcast.f90`: use 64-bit `int(i, int_all) * int(buff_max, int_all)`; in `matrix_split_reduce.f90`: gather into a chunk buffer (`<= INT_MAX`) using `displs_short` and scatter with 64-bit `index_target` offsets.
