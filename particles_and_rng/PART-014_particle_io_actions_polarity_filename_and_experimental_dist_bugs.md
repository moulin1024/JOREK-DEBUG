# PART-014: `LIVE PRODUCTION` `mod_io_actions` `get_filename` Timestamp Carry-Over, `mod_import_experimental_dist` `particle_kinetic` `SIGSEGV` & 4D Interp OOB/Jump Bugs, & Double-Negated `use_hdf5_access_properties` Docstring

| Field | Value |
|---|---|
| **Bug ID** | `PART-014` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE PRODUCTION` `get_filename` Floating-Point Carry-Over Producing `part0011.00000000.h5` for `t = 2 s`, Guaranteed `particle_kinetic` `SIGSEGV`, `FourD_linear_interp` Strictly-Interior OOB Read + 1-Cell Jump, & Double-Negated `use_hdf5_access_properties` API Docstring Mismatch)** |
| **Category** | Kinetic Particle I/O Actions & Experimental Distribution Initializer (`particles/mod_io_actions.f90`, `particles/mod_particle_io.f90`, `particles/initialisers/mod_import_experimental_dist.f90`) |
| **Affected File(s)** | [particles/mod_io_actions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_io_actions.f90#L21), [L51-L66](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_io_actions.f90#L51-L66), [L104-L108](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_io_actions.f90#L104-L108), [L157-L163](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_io_actions.f90#L157-L163); [particles/mod_particle_io.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L32-L34), [L100-L102](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L100-L102), [L462-L464](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L462-L464), [L805](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L805); [particles/initialisers/mod_import_experimental_dist.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_import_experimental_dist.f90#L90-L147), [L230-L240](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_import_experimental_dist.f90#L230-L240), [L308-L339](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_import_experimental_dist.f90#L308-L339), [L359-L424](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_import_experimental_dist.f90#L359-L424) |
| **Affected Models** | All kinetic-particle simulations (`kinetic_main`, `mod_project_particles`, `init_function = 'experimental'`) *(strictly distinct from [PART-011](PART-011_group_config_misindexing_restart_wipe_and_puffing_mass_loss.md))* |
| **Trigger Conditions** | **Live Production (`get_filename`):** Any `read_action`/`write_action` in `kinetic_main.f90` & `mod_project_particles.f90` when accumulated `time` lands just below an integer. **Live Opt-In (`experimental`):** `init_function = 'experimental'` with `particle_kinetic`, any sample near an upper bin boundary or cell edge, `n_particles < n_mpi`, or `STELLARATOR_MODEL`. **API Docstring Trap:** Explicit callers setting `read_action%use_hdf5_access_properties = .true.` (e.g. `test_particle_io.f90:62`) |
| **Git Provenance** | [`afda80d0b`](https://github.com/iterorganization/JOREK/commit/afda80d0b7b666c58f8884ec96491a2032d82ea7) (2025-01-28, `mod_io_actions.f90`), [`f4be903ab`](https://github.com/iterorganization/JOREK/commit/f4be903ab40ceaddeceec55b847847ecfed75181) (2026-02-17, `mod_particle_io.f90`), [`9f3348695`](https://github.com/iterorganization/JOREK/commit/9f3348695d20474e3bbd27778c743e813f234d08) (2026-11-13, `mod_import_experimental_dist.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Double-Negated `use_hdf5_access_properties` API Docstring Mismatch (`mod_io_actions.f90:21` vs `mod_particle_io.f90:32-34, 101, 463, 805`)
- `particles/mod_particle_io.f90:32-34, 378-380` documents `use_hdf5_access_properties` with **inverted polarity** (*"must be set to `.false.` for parallel I/O, default: `.true.`"*) and negates it via `create_access_plist = .not. use_hdf5_access_properties` across all three routines (`L101`, `L463`, `L805`).
- Meanwhile, `particles/mod_io_actions.f90:21` defaults `use_hdf5_access_properties = .false.` while documenting the **opposite** meaning:
  ```fortran
  logical, public :: use_hdf5_access_properties = .false. !< if true a new hdf5 property list is created (required for MPIO), H5P_DEFAULT_F otherwise
  ```
- **Actual runtime behavior & API trap:** On writes (`L100-116`), `L102` overrides `create_access_plist = .true.` whenever `use_native_hdf5_mpio = .true.` (and ignores it when `.false.`), and `mod_project_particles.f90` only calls `get_filename`. In default `kinetic_main.f90:133` restart reads, the double negation (`.not. .false. = .true.`) **already enables collective MPIO** (`H5Pset_fapl_mpio_f`), whereas any caller following `mod_io_actions.f90:21`'s docstring and setting `use_hdf5_access_properties = .true.` to request MPIO (such as `particles/examples/test_particle_io.f90:62`) silently **disables** the MPIO access plist on reads!

### 1.2 `LIVE PRODUCTION`: `get_filename` Floating-Point Carry-Over Turns `t = 2 s` Into `part0011.00000000.h5` (`mod_io_actions.f90:51-66`)
```fortran
write(format,'(A,I0,A,I0,A,I0,A)') '(A,I', this%decimal_digits, '.', this%decimal_digits, &
    ',f0.', this%fractional_digits, ',A)'
write(filename,trim(format)) trim(this%basename), int(time), time-real(int(time)), this%extension
```
When accumulated floating-point time lands just below an integer (within $0.5 \times 10^{-8}$):
- **10 steps of `dt = 0.1d0`** (`t = 0.9999999999999999`): `int(t) = 0` (`'000'`), while `f0.8` rounds `0.9999999999999999` to `'1.00000000'`, concatenating to **`'part0001.00000000.h5'`**!
- **2,000 steps of `dt = 0.001d0`** (`t = 1.9999999999998905`): `int(t) = 1` (`'001'`), `f0.8` outputs `'1.00000000'`, concatenating to **`'part0011.00000000.h5'`** (11 s instead of 2 s, breaking chronological sorting and checkpoint matching!).
- Additionally, `real(int(time))` casts to single precision (`float32`, losing digits past $2^{24}$), and `fractional_digits == 0` (`L59`) uses `I<d>` without `.d` zero-padding, embedding spaces (`'part  5.h5'`).

### 1.3 `LIVE OPT-IN` (`init_function = 'experimental'`): `mod_import_experimental_dist.f90`
1. **Missing `exit(1)` / `return` for `particle_kinetic` (`L230-240`) $\implies$ instant `SIGSEGV`:** Prints `"ERROR: particle_kinetic not supported yet..."` and falls straight through with `particles_tmp` **unallocated**, dereferencing it at `L287` and `L306`!
2. **`FourD_linear_interp` (`L359-371`) — strictly-interior OOB read & 1-cell `floor`/`mod` jump:**
   ```fortran
   minimum_indices = floor((values - starts)/spacings)+1
   up_fractions    = mod(values-starts,spacings)/spacings
   ...
   index_tmp = minimum_indices+[i,j,k,l]
   value_out = value_out + F0_norm(index_tmp(1),index_tmp(2),index_tmp(3),index_tmp(4))*...
   ```
   - **OOB strictly inside `(starts, ends)`:** On `N = 10` over `[-1, 1]` (`h = 2/9`), `x = nextafter(1.0, -1.0) < 1.0` satisfies `L264` yet IEEE rounding gives `(x - (-1.0))/h = 9.0` $\implies$ `minimum_indices = 10` $\implies$ `index_tmp = 11 > 10` (**OOB read `F0_norm(..., 11)`**; occurs on 183 of 190 uniform grids $N = 10..199$, and `Pitch_tmp`/`E_tmp` lack upper checks altogether!).
   - **1-cell interpolation jump:** Combining rounded `floor(dx/h)` with exact IEEE `mod(dx, h)/h` disagrees whenever `fl(dx/h)` rounds up to `k` while exact `dx < k*h`. For `N = 49` on `[-1, 1]` (`h = 2/48 = 1/24`), `dx = nextafter(3*h, 0.0)` gives `minimum_indices = 4` AND `up_fractions = 0.9999999999999998`, evaluating `F0_norm` at **index `5` instead of `4`** (a full 1-cell jump!).
3. **Additional defects:** Division by `real(particles_to_do_local)` (`L308, 339`) yields `NaN` when `n_particles < n_mpi`; `calculate_B` (`L379-424`) omits `#if STELLARATOR_MODEL`; `L90-147` ignores `hdferr` on all HDF5 open/extent queries.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_014`), which proves:
1. `mod_io_actions` (`use_hdf5_access_properties = .false.`) flipped to `create_access_plist = .true.` in `mod_particle_io`.
2. `get_filename` on `t = sum([0.001]*2000) = 1.9999999999998905` produces `'part0011.00000000.h5'` instead of `'part002.00000000.h5'`.
3. `FourD_linear_interp`: `N = 10, x = nextafter(1.0, -1.0) < 1.0` reads `index_tmp = 11 > 10` OOB; `N = 49, dx = nextafter(3/24, 0.0)` evaluates at index `4 + 1.0 = 5` instead of `4`!

---

## 3. Fix Proposals

1. Either align `particles/mod_io_actions.f90:21`'s docstring (and `test_particle_io.f90:62`) with `mod_particle_io.f90`'s `.false. = MPIO` convention, **or** flip all three routines in `particles/mod_particle_io.f90` (`L101`, `L463`, **and `L805`** `get_simulation_hdf5_time`), `mod_io_actions.f90:21` default (`= .true.`), docstrings (`L32-34, 378-380`), and the MPI unit tests (`mod_particle_io_mpi_test.f90`, `mod_sim_hdf5_io_spec_mpi_test.f90`) **together** so `kinetic_main.f90:133` keeps collective MPIO enabled.
2. In `particles/mod_io_actions.f90:51-66`: round total `time` once at `10**(-fractional_digits)` before splitting integer and fractional parts (`scaled = nint(time * 10_int64**fractional_digits, int64)`), and use `I<d>.<d>` when `fractional_digits == 0`.
3. In `particles/initialisers/mod_import_experimental_dist.f90`: call `exit(1)` inside `type is (particle_kinetic)`; compute `u = (values - starts)/spacings`, clamp `minimum_indices = min(max(floor(u) + 1, 1), shape(F0_norm) - 1)`, and set `up_fractions = u - (minimum_indices - 1)`; guard `particles_to_do_local > 0`, add `#if STELLARATOR_MODEL` in `calculate_B`, and check `hdferr`.
