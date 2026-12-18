# PART-037: `kinetic_main` Calls `init_imp_adas` *After* `import_restart` (Wiping Radiation/Ionization Restart History & Overflowing Heap for `index_now > nstep`), Unallocated `-DWITH_Neutrals` Step-0 `SIGSEGV`, & Missing `@mag_energy_src` `live_data` Tags

| Field | Value |
|---|---|
| **Bug ID** | `PART-037` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`kinetic_main` Calls `init_imp_adas` *After* `import_restart`, Deallocating `1:index_start+nstep` History Arrays & Reallocating Them to Uninitialized `1:nstep` [Wiping Imported History & Causing Heap Buffer Overflow on Every Step `index_now > nstep`]; `-DWITH_Neutrals` Without `-DWITH_Impurities` From `index_start == 0` Leaves All 4 `xtime_*` Arrays Unallocated [`SIGSEGV` on Step 1]; & `live_data` `@mag_energy_src` Omits `@plottable` and SI Tags)** |
| **Category** | Coupled Kinetic–Fluid Driver Initialization, Restart Lifecycle & Live Diagnostics (`particles/kinetic_main.f90`, `models/mod_impurity.f90`, `core/mod_jorek_timestepping.f90`, `communication/live_data.f90`) |
| **Affected File(s)** | [particles/kinetic_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L115-L117), [L158-L165](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L158-L165); [models/mod_impurity.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L78-L85); [core/mod_jorek_timestepping.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L129-L134); [communication/live_data.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/live_data.f90#L30-L42), [L308-L314](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/live_data.f90#L308-L314), [L543-L548](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/live_data.f90#L543-L548), [L846](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/live_data.f90#L846), [L876](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/live_data.f90#L876) |
| **Affected Models** | **All coupled `kinetic_main` runs** (`model600`, `model750`, `model500`–`502`, `model712`) & **all `jorek2_main` / `kinetic_main` runs writing `macroscopic_vars.dat`** |
| **Trigger Conditions** | **Bug 1:** Every coupled `kinetic_main` restart with `-DWITH_Impurities` (`index_start > 0`, standard JOREK coupled workflow!); **Bug 2:** Starting `kinetic_main` from `index_start == 0` with `-DWITH_Neutrals` and without `-DWITH_Impurities` (`model500`, `model600`, `model712`, `model750`); **Bug 3:** Plotting `mag_energy_src` or `-si` in `macroscopic_vars.dat` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(distinct from [SOLV-010](../solvers_and_timestepping/SOLV-010_restart_xtime_pei_overread_binary_segfault_hdf52bin_and_aux_overflow.md) `xtime_P_ei`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `kinetic_main` Calls `init_imp_adas` *After* `import_restart`, Wiping Imported History & Shrinking Arrays From `index_start + nstep` to `nstep` (`kinetic_main.f90:115-165`, `mod_impurity.f90:78-85`)

Compare initialization order in `jorek2_main.f90` vs `particles/kinetic_main.f90`:
- `jorek2_main.f90` calls `init_imp_adas` **before** `import_restart`: `init_imp_adas` allocates `xtime_radiation(nstep)`, `xtime_rad_cooling_power(nstep)`, `xtime_E_ion(nstep)`, and `xtime_E_ion_power(nstep)`, and then `import_hdf5_restart` (`mod_import_restart.f90:1671-1695`) reallocates all four arrays to size **`index_start + nstep`** and populates indices `1:index_start` from the HDF5 checkpoint!
- [particles/kinetic_main.f90:L115-L117, L158-L165](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L115-L117) calls `import_restart` **first** (`L115`) and `init_imp_adas` **45 lines later** (`L160`)! Inside [models/mod_impurity.f90:L78-L85](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L78-L85):
  ```fortran
  if (allocated(xtime_radiation)) deallocate(xtime_radiation)
  ...
  allocate(xtime_radiation(nstep), xtime_rad_cooling_power(nstep), xtime_E_ion(nstep), xtime_E_ion_power(nstep))
  ```
  1. **100% History Wipeout:** All four imported arrays (`1:index_start`) are immediately deallocated and replaced with uninitialized buffers of length `nstep`!
  2. **Immediate Startup Heap Over-Read (`index_start > nstep + 1`):** Five lines later, `setup_solvers` ([core/mod_jorek_timestepping.f90:L129-L134](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L129-L134)) reads `xtime_radiation(index_start - 1)` and `xtime_E_ion(index_start - 1)` — **out-of-bounds past `nstep`** whenever a short coupled burst (`nstep = 20`) restarts from a relaxed fluid checkpoint (`index_start = 200`)!
  3. **Every-Step Heap Buffer Overflow (`index_now > nstep`):** During coupled time-stepping (`index_now = index_start + 1 .. index_start + nstep`), `diagnostics/mod_integrals3D.f90:3024-3180` writes `xtime_radiation(index_now)`, `xtime_rad_cooling_power(index_now)`, `xtime_E_ion(index_now)`, and `xtime_E_ion_power(index_now)` **`8 * index_start` bytes past the allocated `1:nstep` heap block on every single timestep**, and `export_hdf5_restart` saves `1:index_now` past the end of the heap buffer!

### 1.2 Unallocated `xtime_radiation` / `xtime_E_ion` `SIGSEGV` Under `-DWITH_Neutrals` Without `-DWITH_Impurities` (`kinetic_main.f90`)

In `jorek2_main.f90:597-604`, when `#if defined(WITH_Neutrals) && !defined(WITH_Impurities)` is active and `restart = .false.` (`index_start == 0`), `jorek2_main` explicitly allocates `xtime_radiation`, `xtime_rad_cooling_power`, `xtime_E_ion`, and `xtime_E_ion_power`. `particles/kinetic_main.f90` **omits that allocation block completely** (and `init_imp_adas` is compiled out when `WITH_Impurities` is undefined), leaving all four arrays **unallocated (`NULL`)** so Step 1 of `mod_integrals3D.f90` crashes deterministically with `SIGSEGV`!

### 1.3 Missing `@plottable` Entry & Missing `*_si` / `*2si` Metadata for `@mag_energy_src` (`communication/live_data.f90:30-42, 308-314, 543-548, 846, 876`)

`communication/live_data.f90` writes `@n_mag_energy_src: 1`, `@mag_energy_src_xlabel`, `@mag_energy_src_ylabel`, `@mag_energy_src_logy`, and per-step `@mag_energy_src:` rows (`L543-L548, L846, L876`), but:
1. Omits `mag_energy_src` from the master `@plottable:` header (`L30-L42`), hiding it from `util/plot_live_data.py --list`, and
2. Omits `@mag_energy_src_xlabel_si`, `@mag_energy_src_ylabel_si`, `@mag_energy_src_x2si`, and `@mag_energy_src_y2si`, causing `util/plot_live_data.py -q mag_energy_src -si` to crash with `KeyError`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_037`).

---

## 3. Fix Proposals

1. In [particles/kinetic_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L115-L165), move the `#ifdef WITH_Impurities` `init_imp_adas` block **before** `import_restart`, and add the `#if defined(WITH_Neutrals) && !defined(WITH_Impurities)` allocation of `xtime_radiation`, `xtime_rad_cooling_power`, `xtime_E_ion`, and `xtime_E_ion_power` when `.not. restart` (matching `jorek2_main.f90`).
2. Add `mag_energy_src` to `@plottable:` and emit `@mag_energy_src_xlabel_si`, `@mag_energy_src_ylabel_si`, `@mag_energy_src_x2si`, and `@mag_energy_src_y2si` in `communication/live_data.f90`.
