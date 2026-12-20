# DIAG-025: Empty particle slabs expand on HDF5 reads and file close disrupts shared Fortran datatypes

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-025` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Core HDF5 I/O Infrastructure (`diagnostics/hdf5_io_module.f90`, 1,354+ repository call sites) |
| **Affected File(s)** | [diagnostics/hdf5_io_module.f90:143-149](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L143-L149), [diagnostics/hdf5_io_module.f90:895-903](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L895-L903), [diagnostics/hdf5_io_module.f90:1081-1090](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L1081-L1090), [diagnostics/hdf5_io_module.f90:1527-1536](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L1527-L1536), [diagnostics/hdf5_io_module.f90:1715-1724](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L1715-L1724), [diagnostics/hdf5_io_module.f90:2226-2256](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L2226-L2256), [diagnostics/hdf5_io_module.f90:2581-2597](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L2581-L2597), [diagnostics/hdf5_io_module.f90:3125-3140](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L3125-L3140), [diagnostics/hdf5_io_module.f90:3271-3286](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L3271-L3286), [diagnostics/hdf5_io_module.f90:3414-3429](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L3414-L3429), [diagnostics/hdf5_io_module.f90:3594-3609](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L3594-L3609) |
| **Affected Models** | `USE_HDF5` particle restart, shared Fortran file and array helpers |
| **Trigger Conditions** | A particle restart with fewer slots than ranks, a mismatched write or string buffer, or overlapping Fortran file use can trigger these defects. |
| **Git Provenance** | [`190aa99621`](https://github.com/iterorganization/JOREK/commit/190aa9962176abe6420cd650b093b686e313b8dd) (2024-03-28), [`52812f1566`](https://github.com/iterorganization/JOREK/commit/52812f1566322d5e6ee63b903cd792feecefa8cf) (2012-04-10), [`f028f86206`](https://github.com/iterorganization/JOREK/commit/f028f86206a47cf15a38af5bda6c6638b28cc609) (2024-02-29), [`f1b059df07`](https://github.com/iterorganization/JOREK/commit/f1b059df073164a49163ffb279d49047b7dff805) (2024-12-17) |
| **Affected Subsystem** | Core `hdf5_io_module` routines used across `jorek2_main`, `kinetic_main`, `mod_particle_io`, `jorek2_IDS` (IMAS), and postprocessors |

---

## 1. Findings and controls

An isolated mpif90 driver exercised the pinned module with `USE_HDF5`, the `use mpi` branch, serial HDF5 1.14.6 and unused, fail-fast MPIO stubs. These results cover serial transfers only.

### 1.1 Empty reads

[Particle restart](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L631-L654) uses [quotient and remainder](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_allocation.f90#L96-L129) and passes [local counts and prefix offsets](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L680-L704). With three slots on four ranks the last requests zero at offset three. [Real rank 2](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L3125-L3140), real ranks 3–5 and integer rank 2 replace each count below one with the current extent when both optional arguments are supplied. [Rank 1 preserves zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L2445-L2456). The [MPI tests](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/tests/mod_hdf5_io_module_mpi_test.f90#L745-L760) exercise positive counts and a negative sentinel.

On a (2,3) dataset, request (2,0) allocated (2,3) and read everything at origin. At offset (0,3) the expanded selection call succeeded, validation failed and H5Dread reported an extent error. The wrapper loses that status. The actual zero-count selection validated there. Collective write failure is unproven. The [copy loop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L878-L892) takes zero iterations, so active particle loss and million-particle duplication do not follow from this split.

### 1.2 Leading dimensions

[Without start](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L1527-L1536) the numeric writers assume packed data. Saving a (4,3) workspace as (2,3) returned column two (991,992) instead of the explicitly packed control (12,22). This requires a stride mismatch across columns or planes. Rank 1 has no such stride. Offset writes supply both spaces. No production mismatch was established.

### 1.3 Shared lifetime

After [closing file one](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L143-L149), H5Iis_valid still accepted file two. Dataset creation with H5T_NATIVE_DOUBLE failed with “not a datatype” and succeeded on that same file after H5open_f. [IMAS opens a pulse](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/jorek2_IDS.f90#L182-L198) before [restart import](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/jorek2_IDS.f90#L231-L238), but this does not demonstrate backend handle loss.

### 1.4 String stride

The [explicit-length reader](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L2226-L2256) has no pinned caller. Reading AB and CD into length-four strings with `char_len=2` packed ABCD into entry one. Four preserved both entries. Larger widths risk overrunning storage.

## 2. Repair

Preserve zero, reserve −1 for full extents, use empty selections, propagate transfer errors, validate shapes or pack slices, use the actual character width and finalize Fortran HDF5 once after all users finish.

## 3. Git history

[`52812f1566`](https://github.com/iterorganization/JOREK/commit/52812f1566322d5e6ee63b903cd792feecefa8cf) added packed 2D saving on 2012-04-10. [`f028f86206`](https://github.com/iterorganization/JOREK/commit/f028f86206a47cf15a38af5bda6c6638b28cc609) added per-file H5close_f on 2024-02-29. [`190aa99621`](https://github.com/iterorganization/JOREK/commit/190aa9962176abe6420cd650b093b686e313b8dd) added the count substitution on 2024-03-28. [`f1b059df07`](https://github.com/iterorganization/JOREK/commit/f1b059df073164a49163ffb279d49047b7dff805) introduced the explicit string width on 2024-12-17.
