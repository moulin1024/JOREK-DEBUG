# PART-024: Shipped Fast-Camera Example Drivers Reset `n_part_groups=0` (0 Particles / Unallocated UB), Clobber `sim%time`, Leave `t_norm` Uninitialized, & Crash on Lost/`mu=0` Particles

| Field | Value |
|---|---|
| **Bug ID** | `PART-024` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC` Shipped Synthetic RE Camera Drivers: Both Examples Omit `num_groups=n_groups` in `sim%initialize`, Causing `preset_parameters` to Reset `n_part_groups=0` [Silent All-Zero Image in `camera_RE_example.f90` & Unallocated `groups(1)%particles` UB/Crash in `camera_RE_gyroaverage_synchrotron_example.f90`, Incl. Regtest `particle_camera_gyrosync_303`]; `with(sims(ii), field_reader)` Overwrites Snapshot `sim%time`; Uninitialized `t_norm` in `sims_gc` & `sims(2:n_times)`; Missing `i_elm<=0` Guard Causes `element(0)` OOB Segfault on Lost Particles; `0/0=NaN` at `mu=0`; `I2` Rank Filename Collision at `>=100` Ranks; Missing `#ifdef USE_HDF5` Guard Breaks Non-HDF5 Compile)** |
| **Category** | Synthetic Camera Example Drivers (`particles/postprocessors/examples/camera_RE_example.f90`, `camera_RE_gyroaverage_synchrotron_example.f90`) |
| **Affected File(s)** | [particles/postprocessors/examples/camera_RE_example.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/examples/camera_RE_example.f90#L86-L95); [particles/postprocessors/examples/camera_RE_gyroaverage_synchrotron_example.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/examples/camera_RE_gyroaverage_synchrotron_example.f90#L25-L28), [L67](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/examples/camera_RE_gyroaverage_synchrotron_example.f90#L67), [L101-L127](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/examples/camera_RE_gyroaverage_synchrotron_example.f90#L101-L127), [L213-L246](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/examples/camera_RE_gyroaverage_synchrotron_example.f90#L213-L246), [L277-L286](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/examples/camera_RE_gyroaverage_synchrotron_example.f90#L277-L286) |
| **Affected Models** | Shipped synthetic runaway-electron camera drivers & regtest `particle_camera_gyrosync_303` *(strictly distinct from library physics/optics bugs in [PART-021](PART-021_synchrotron_emission_wrong_gamma_and_gpar_prefactors_negative_radiance_and_cone_nan.md) and [PART-022](PART-022_fast_camera_near_field_drop_exposure_pixel_scaling_and_heap_oob_bugs.md))* |
| **Trigger Conditions** | Running either shipped example without `part_group_configs` in the namelist (as in `reg_tests/testcases/particle_camera_gyrosync_303/input`), multi-snapshot runs, lost particles (`i_elm <= 0`), purely parallel particles (`mu == 0`), `n_mpi >= 100`, or compiling without `-DUSE_HDF5` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) (regression from [`5e21f533`](https://github.com/iterorganization/JOREK/commit/5e21f533)) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `camera_RE_example.f90` (2 Bugs)
1. **Omitted `num_groups=n_groups` resets `n_part_groups = 0` and reads 0 particles (`L86, L92`)**: Sets `n_part_groups = n_groups`, then calls `sims(ii)%initialize(.true., my_id, n_mpis)` without `num_groups=n_groups`. Per `mod_particle_sim.f90:165`, `sim%hard_coded_init` remains `.false.`, so `initialize` runs `initialise_and_broadcast_parameters(..., .true.)` $\to$ `preset_parameters.f90:916` which **overwrites `n_part_groups = 0`** and recounts `part_groups_in_use /= 'non'`. Without `part_group_configs` in the namelist, `sims(ii)%groups` has size `0`, `read_simulation_hdf5` loops `1..0`, and the camera silently outputs an all-zero image!
2. **`with(sims(ii), field_reader)` clobbers snapshot `sims(ii)%time` (`L93-L95`)**: `read_jorek_fields_interp_linear%do_read` (`mod_fields_linear.f90:413`) unconditionally executes `sim%time = t_now * sim%t_norm`, overwriting the particle snapshot timestamp with the MHD equilibrium time (while `sim_times(ii)` read on `L94` is never restored). For `n_times > 1`, `exposure_time = t(n_times) - t(1)` collapses to `0 -> 1.0 s`.

### 1.2 `camera_RE_gyroaverage_synchrotron_example.f90` (8 Bugs)
1. **Same omitted `num_groups=n_groups` leaves `sims_gc(ii)%groups(1)%particles` UNALLOCATED (`L101, L112, L215-L246`)**: On namelists lacking `part_group_configs` (including `reg_tests/testcases/particle_camera_gyrosync_303/input`!), `sims(ii)%groups` has size `0`. `relativistic_kinetic_sim_to_relativistic_gc_sim` allocates `sim_gc%groups(1)` but runs `do jj = 1, 0` zero times, leaving `groups(1)%particles` **unallocated** — UB/crash when `init_lights_from_particles` calls `size(sim%groups(1)%particles)` (`mod_particle_sim.f90:299`).
2. **Uninitialized `t_norm` in `sims_gc(1:n_times)` and `sims(2:n_times)` (`L109-L119, L213`)**: `sims_gc(ii)` is never initialized before `L116` calls `with(sims_gc(ii), field_reader)`, so `mod_fields_linear.f90:410` computes `f%time_now = t_start * sim%t_norm` with uninitialized `t_norm`! For `ii >= 2`, `do_jorek_init = .false.` skips `sim%set_t_norm()`, leaving `sims(2:n_times)%t_norm` uninitialized too.
3. **Compile failure without `-DUSE_HDF5` (`L25-L28, L101`)**: `use phys_module` is wrapped inside `#ifdef USE_HDF5`, while `n_part_groups = n_groups` (`L101`) is unconditional.
4. **Wrong `fields_filename = 'jorek01610'` with `i = -1` (`L67, L110`)**: `mod_fields_linear.f90:396-397` appends `'_restart.h5'` whenever `i == -1`, looking for nonexistent `'jorek01610_restart.h5'` instead of `'jorek01610.h5'`.
5. **Missing `i_elm <= 0` guard causes `element(0)` OOB crash (`L225-L232, L277-L280`)**: Both helper routines pass `p_list(ii)%i_elm` directly to `calc_EBpsiU` without skipping lost/inactive particles (`i_elm <= 0`).
6. **`0.0 / 0.0 = NaN` for purely parallel particles (`L285`)**: `(p_list(ii)%p(2) / abs(p_list(ii)%p(2)))` produces `NaN` when magnetic moment $\mu = 0$.
7. **Broken `I2` MPI rank filename (`L127`)**: Inserts embedded spaces for ranks `0..9` (`_ 0.txt`) and overflows to `'**'` for all ranks `>= 100`, causing concurrent multi-rank write collisions on `jorek_relativistic_gc_data_**.txt`.
8. **Hardcoded `sim_gc%groups(n_groups)` count mismatch (`L215-L246`)**: OOB write if `sim_kin` has `> n_groups` relativistic groups, or unallocated trailing `%particles` if any group is non-relativistic.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_024`).

---

## 3. Fix Proposals

1. Pass `num_groups=n_groups` to `sims(ii)%initialize(...)` in both examples, and restore `sims(ii)%time = sim_times(ii)` after `call with(sims(ii), field_reader)` (or attach fields before reading particle HDF5).
2. In `camera_RE_gyroaverage_synchrotron_example.f90`: move `use phys_module` outside `#ifdef USE_HDF5`; initialize `sims(ii)%set_t_norm()` for every `ii` and copy `sims_gc(ii)%t_norm = sims(ii)%t_norm` **before** `with(sims_gc(ii), field_reader)`; pass `basename='jorek', i=1610`; skip `p_list(ii)%i_elm <= 0`; compute `atan2(sqrt(momentum_perp_2), p_list(ii)%p(1))` without dividing by `abs(mu)`; use `(A,I0,A)` for rank filenames; size `sim_gc%groups` from actual relativistic group count.
