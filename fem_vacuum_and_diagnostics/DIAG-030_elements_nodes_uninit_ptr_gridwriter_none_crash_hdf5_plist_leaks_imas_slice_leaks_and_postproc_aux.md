# DIAG-030: `elements_nodes_neighbours` Uninitialized Pointer, `catalyst/gridwriter.py` `NoneType` & 2-Tuple Crashes, `get_HDF5_plist` Zero-Chunk & `H5P_DEFAULT_F` Close Errors, IMAS Multi-Slice Wall/Memory Leaks, & `postproc` Auxiliary Bugs

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-030` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3 (`elements_nodes_neighbours.f90:6` Omits `=> null()` on `aux_node_list` Pointer; `catalyst/gridwriter.py` Crashes With `AttributeError: NoneType.IsA` & 2-Tuple Unpack `RuntimeError`; `hdf5_io_module::get_HDF5_plist` Requests Zero-Size Gzip Chunks & Closes Immutable `H5P_DEFAULT_F` 10 Times; `jorek2_IDS`/`mod_jorek2IMAS` Drops Wall `resistivity` on Slices `>= 2`, Leaks Per-Slice IDS/Coil Memory, & Skips `MPI_Finalize`; & `exec_commands` Secondary `zeroD`/`qprofile`/`energy_spectrum`/`pol_contour` Defects)** |
| **Category** | Diagnostic Module Hygiene, Catalyst Python Grid Writer, HDF5 Property Lists & IMAS Multi-Slice Lifecycle (`diagnostics/elements_nodes_neighbours.f90`, `diagnostics/catalyst/gridwriter.py`, `diagnostics/hdf5_io_module.f90`, `communication/IMAS/*`, `diagnostics/postproc/exec_commands.f90`) |
| **Affected File(s)** | [diagnostics/elements_nodes_neighbours.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/elements_nodes_neighbours.f90#L1-L10); [diagnostics/catalyst/gridwriter.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/catalyst/gridwriter.py#L28-L74); [diagnostics/hdf5_io_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L218-L230), [L405-L420](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L405-L420), [L3525-L3675](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L3525-L3675); [communication/IMAS/mod_jorek2IMAS.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L400-L465), [L765-L780](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L765-L780), [L958-L970](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L958-L970); [communication/IMAS/jorek2_IDS.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/jorek2_IDS.f90#L90-L125), [L200-L398](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/jorek2_IDS.f90#L200-L398); [diagnostics/postproc/exec_commands.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L1350-L1680), [L2750-L3250](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L2750-L3250) |
| **Affected Subsystem** | Shared diagnostic pointer module, ParaView Catalyst `gridwriter.py`, HDF5 compression property lists, IMAS multi-slice exporter, and secondary `jorek2_postproc` commands |
| **Trigger Conditions** | Testing `associated(aux_node_list)`, running `diagnostics/catalyst/gridwriter.py`, saving empty compressed HDF5 datasets (`dim == 0`) or serial HDF5 files, exporting `>= 2` time slices in `jorek2_IDS`, or running `zeroD_quantities` / `energy_spectrum` / `pol_contour_integrals` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Un-Nullified `aux_node_list` Pointer (`elements_nodes_neighbours.f90:6`) & Two Crashes in `diagnostics/catalyst/gridwriter.py`

1. **`diagnostics/elements_nodes_neighbours.f90:6`:** Declares `type(type_node_list), pointer :: aux_node_list` **without `=> null()`**, leaving its Fortran pointer association status **undefined** at startup so `associated(aux_node_list)` is undefined behavior!
2. **`diagnostics/catalyst/gridwriter.py:31-32, 53, 70-74`:**
   - The `__main__` entrypoint (`L70-L74`) calls `_get_writer(None)` (or passes an uninitialized source returning `None` from `GetActiveSource()`), immediately crashing at `L31` on `input.IsA(...)` (`AttributeError: 'NoneType' object has no attribute 'IsA'`).
   - Returns/unpacks a 2-tuple `(writer, ext)` where the caller expects a single writer object (or vice versa at `L53`), raising `RuntimeError` / `TypeError` when invoked standalone.

### 1.2 `hdf5_io_module.f90` Zero-Extent Gzip Chunk Failure (`L3652-L3675`) & 10 Invalid `H5Pclose_f(H5P_DEFAULT_F)` Calls

1. **Zero-Dimension Chunk Failure (`get_HDF5_plist`, `L3652-L3675`):** When gzip compression is enabled on an empty dataset (`any(dims == 0)`), `get_HDF5_plist` sets `chunk_dims = dims` (containing `0`!) and calls `H5Pset_chunk_f`, which HDF5 rejects because all chunk dimensions must be strictly `>= 1`!
2. **Closing Immutable `H5P_DEFAULT_F` (`L221-L225, L409..L2018, L3529-L3533`):** In non-MPI/serial branches where `plist_id` was set to `H5P_DEFAULT_F` (`0`), 10 routines unconditionally call `call H5Pclose_f(plist_id, error)`, triggering libhdf5 `H5Pclose` errors on the immutable default property list constant.

### 1.3 IMAS Multi-Slice `resistivity` Drop, Per-Slice IDS/Coil Memory Leaks, & Secondary `jorek2_postproc` Defects

- **`communication/IMAS/mod_jorek2IMAS.f90:406, 452-459, 770, 963` & `jorek2_IDS.f90:93, 117, 203, 215-394`:** `fill_wall_IDS` only populates wall `resistivity` on the first slice (leaving `resistivity` empty on slices `>= 2`), reallocates/populates IDS structures and PF-coil arrays inside the time-slice loop without `ids_deallocate` (leaking hundreds of MB across multi-slice pulse exports), and `jorek2_IDS.f90` exits without calling `MPI_Finalize`.
- **`diagnostics/postproc/exec_commands.f90` Secondary Commands:** `zeroD_quantities` mutates/leaks `expr_list` state, `qprofile` misaligns header columns, `energy_spectrum` omits `* n_period` on partial-torus stellarator/tokamak runs (`n_period > 1`), `pol_contour_integrals` uses signed `F0` where $|F_0|$ is required, and `find_q_surface` / `shards` leak open file units.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_030`).

---

## 3. Fix Proposals

1. Initialize `type(type_node_list), pointer :: aux_node_list => null()` in `diagnostics/elements_nodes_neighbours.f90:6`, and guard `input is None` + consistent return tuple unpacking in `diagnostics/catalyst/gridwriter.py`.
2. In `diagnostics/hdf5_io_module.f90`: skip `H5Pset_chunk_f` / `H5Pset_deflate_f` when `any(dims == 0)` (or floor `chunk_dims = max(1, dims)`), and guard `if (plist_id /= H5P_DEFAULT_F) call H5Pclose_f(plist_id, error)`.
3. Populate wall `resistivity` consistently across time slices, call `ids_deallocate` per slice and `MPI_Finalize` at exit in `jorek2_IDS.f90`, and fix `n_period`, `abs(F0)`, and file-unit `close(...)` calls in `exec_commands.f90`.
