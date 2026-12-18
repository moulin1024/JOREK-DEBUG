# DIAG-025: `hdf5_io_module.f90` Empty-Rank `reqdims_in = 0` Global Allocation/Hyperslab Failure, Non-Contiguous `H5S_ALL` Sub-Slice Write Corruption, Process-Wide `H5close_f` Teardown, & `char_len` Buffer Overflow

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-025` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Live `mpif90` + HDF5 Reproduced: `reqdims_in = 0` Allocates Full Global Dataset `(3, N_global)` on Empty MPI Ranks & Breaks `H5Sselect_hyperslab_f` / MPIO; All 6 `HDF5_array*D_saving[_int]` Pass `H5S_ALL` as `mem_space_id` [Silently Writing Column-1 Tail Into Column 2 With `error = 0`]; `HDF5_close` Calls `H5close_f` Tearing Down All Concurrent Open HDF5 Files [Including IMAS `'hdf5'` Backend]; & `char_len` String Reader Overflows Buffer)** |
| **Category** | Core HDF5 I/O Infrastructure (`diagnostics/hdf5_io_module.f90`, 1,354+ repository call sites) |
| **Affected File(s)** | [diagnostics/hdf5_io_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L180-L215), [L370-L435](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L370-L435), [L610-L675](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L610-L675), [L850-L925](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L850-L925), [L1310-L1570](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L1310-L1570), [L1810-L2020](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L1810-L2020), [L2560-L2890](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L2560-L2890) |
| **Affected Subsystem** | Core `hdf5_io_module` routines used across `jorek2_main`, `kinetic_main`, `mod_particle_io`, `jorek2_IDS` (IMAS), and postprocessors |
| **Trigger Conditions** | **Bug 1:** Multi-rank particle/field HDF5 reads or writes when any MPI rank holds `0` local particles (`reqdims_in(ii) == 0`); **Bug 2:** Calling any `HDF5_array{2,3}D_saving[_int]` with `dim1 < size(array, 1)` (leading-dimension sub-slice of a larger workspace); **Bug 3:** Closing any HDF5 file via `HDF5_close` while another HDF5 file or IMAS `'hdf5'` IDS pulse is open; **Bug 4:** `HDF5_array1D_reading_char_len` when `char_len /= len(array1D)` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [DIAG-010](DIAG-010_hdf5_io_module_stack_overflow_mpio_clobber_leaks_and_matio.md), which covers `*_native_or_gatherv` stack arrays, `H5Pclose_f` clobbering `ierr`, `hid_t` leaks, and `start(4)`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `reqdims_in = 0` Converts Zero-Count Reads Into Full `N_global` Allocations & Invalid Out-of-Bounds Hyperslabs (Live `mpif90` + HDF5 Reproduced)

In all `HDF5_allocatable_array{1,2,3}D_reading[_int]` routines ([diagnostics/hdf5_io_module.f90:L2560-L2890](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L2560-L2890)), negative values (`-1`) are used as a "read full dimension" sentinel via:
```fortran
if (reqdims_in(ii) < 1) then
  dims(ii) = maxdims(ii)
else
  dims(ii) = reqdims_in(ii)
endif
```
Because the guard tests `< 1` instead of `< 0`, **passing `reqdims_in(ii) = 0` on an empty MPI rank (`0` local particles!) silently expands `dims(ii)` to the entire global dataset `N_global`**!
- **Live Verification (`mpif90` + `libhdf5`):** Passing `reqdims_in = [2, 0], start = [0, 0]` on a `(2, 3)` dataset allocated shape **`(2, 3)` instead of `(2, 0)`** (`312 MB` per empty rank across 13 particle arrays at $N_{\text{global}} = 10^6$!). Worse, on any empty worker rank whose prefix-sum offset is `start = N_global > 0`, requesting `start = N_global, count = N_global` selects `[N_global, 2*N_global - 1]` past dataset bounds, failing inside `H5Sselect_hyperslab_f`! On the write side, empty rank $P-1$ passes `start = [N_tot], count = [0]` instead of `H5Sselect_none_f(dspace_id, error)`, failing collective MPIO bounds validation when `start == maxdims`.

### 1.2 All 6 `HDF5_array{1,2,3}D_saving[_int]` Routines Omit `mem_space_id` (`H5S_ALL`), Silently Corrupting Leading-Dimension Sub-Slices With `error = 0` (Live Reproduced)

In `HDF5_array2D_saving`, `HDF5_array3D_saving`, and their `_int` counterparts (`L610-L925, L1810-L2020`), JOREK creates a file dataspace `dspace_id` of shape `[dim1, dim2]` (`[dim1, dim2, dim3]`), then calls:
```fortran
call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, array2D, dims, error, xfer_prp=plist_id)
```
omitting both `mem_space_id` and `file_space_id` (so both default to `H5S_ALL_F`)! Because `array2D` is declared assumed-shape `real*8, dimension(:,:)` (or `array2D(1,1)` contiguous pointer), libhdf5 reads `dim1 * dim2` contiguous elements in column-major memory order ignoring `size(array2D, 1)` whenever `dim1 < size(array2D, 1)`.
- **Live Verification (`mpif90` + `libhdf5`):** Calling `HDF5_array2D_saving(fid, work, 2, 3, 'sub')` on a `(4, 3)` workspace `work` where `work(1:2, 2) = [12, 22]` and `work(3:4, 1) = [991, 992]` returned **`error = 0`** and wrote **`[991.0, 992.0]` into Column 2** of the HDF5 dataset!

### 1.3 `HDF5_close` Calls Process-Wide `H5close_f()` (`L195-L212`), Tearing Down All Concurrent Open HDF5 Files & IMAS `'hdf5'` Pulse Handles (Live Reproduced)

`HDF5_close` calls `H5Fclose_f(file_id, error)` followed immediately by **`call H5close_f(error)`**! In HDF5, `H5close_f` (`H5close()`) flushes and **invalidates every open `hid_t` handle across the entire OS process**.
- **Live Verification (`mpif90` + `libhdf5`):** Opening `fid1` and `fid2`, then calling `HDF5_close(fid1)`, caused the very next `H5Dcreate_f` on `fid2` to fail with **`err = -1`**! In `jorek2_IDS` (`communication/IMAS/jorek2_IDS.f90`, where IMAS AL5's default backend is `'hdf5'`), closing each JOREK timestep `jorek00*.h5` via `HDF5_close` tears down the active IMAS HDF5 pulse file underneath `ids_put_slice`!

### 1.4 `HDF5_array1D_reading_char_len` Buffer Overflow / Stride Scrambling (`L1510-L1565`)

`HDF5_array1D_reading_char_len(file_id, array1D, dim1, char_len, name, ...)` sets the HDF5 memory datatype size via `H5Tset_size_f(filetype, char_len, error)` instead of `len(array1D)`. In Fortran, `character(len=L) :: array1D(dim1)` has fixed stride `L` bytes per element in memory: when `char_len > len(array1D)`, `H5Dread_f` overflows `array1D` by `(char_len - L) * dim1` bytes; when `char_len < len(array1D)`, elements `2..dim1` are packed at stride `char_len` into the first `char_len * dim1` bytes of `array1D`, scrambling every element!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_025`).

---

## 3. Fix Proposals

1. In all `HDF5_allocatable_array*D_reading[_int]` routines, test `if (reqdims_in(ii) < 0)` (treating `0` as an exact zero-length allocation) and call `H5Sselect_none_f` on both memory and file dataspaces whenever `any(dims == 0)` in reads and collective writes.
2. In all `HDF5_array*D_saving[_int]` routines, pass an explicit `mem_space_id` matching `shape(array)` with hyperslab `count = [dim1, ...]` (or pass contiguous slice `array2D(1:dim1, 1:dim2)`).
3. Remove `call H5close_f(error)` from `HDF5_close` (`H5Fclose_f` suffices; libhdf5 cleans up at process exit).
4. Set the HDF5 memory datatype size to `int(len(array1D), SIZE_T)` in `HDF5_array1D_reading_char_len`.
