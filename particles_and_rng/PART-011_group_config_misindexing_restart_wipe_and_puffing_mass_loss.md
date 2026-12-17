# PART-011: Systemic `part_group_configs(group_num)` Mis-Indexing (4 Live Files), Restart Resize Wiping 100% of Particles, Broken MPI Puffing Mass Conservation ($-84\%$), & Manual-Seed MPI RNG Clones

| Field | Value |
|---|---|
| **Bug ID** | `PART-011` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Wrong Element ADAS Data / Type Crash, 100% Silent Particle Wipe on Resize Restart, $-84\%$ Gas Puff Loss, & Identical MPI RNG Streams)** |
| **Category** | Kinetic Particle Setup, I/O, Puffing & RNG (`particles/`) |
| **Affected File(s)** | [particles/mod_particle_sim.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_sim.f90#L94-L124); [particles/kinetic_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L169-L176), [L207-L216](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L207-L216), [L425-L428](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L425-L428); [particles/mod_particle_allocation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_allocation.f90#L38); [particles/mod_coupling_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L36-L79); [particles/mod_particle_io.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L610-L655); [particles/mod_particle_puffing.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_puffing.f90#L428-L443), [L524](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_puffing.f90#L524) |
| **Affected Models** | All production kinetic-particle simulations (`kinetic_main.f90`: `ncs`, `ics`, `rep`, `epf`) |
| **Trigger Conditions** | **Live Production:** Non-sequential `part_groups_in_use` (Bug A); `restart_particles = .true.` with enlarged `config%n_particles` (Bug B); `use_kin_puffing = .true.` with `n_mpi > 1` (Bug C); `use_manual_random_seed = .true.` or default `nout_particles = 9999999` (Bug D) |
| **Git Provenance** | Multi-group refactor & HDF5/puffing modules ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 Systemic `part_group_configs(group_num)` vs `matching_part_config_indices(group_num)` Mis-Indexing (4 Production Files!)
Per `particles/mod_particle_group_id.f90:11-21`, active group `i` corresponds to `part_group_configs(matching_part_config_indices(i))`, NOT `part_group_configs(i)`. Four unconditionally executed live routines index `part_group_configs(i)` directly:
1. **`mod_particle_sim.f90:123`:** Loads `read_adf11(..., part_group_configs(i)%atom_data_suffix)` instead of `config%atom_data_suffix` — silently loading the **wrong element's OpenADAS atomic tables** (e.g., Deuterium rates for Tungsten!) whenever `part_groups_in_use` selects a subset/reordered group!
2. **`kinetic_main.f90:214-215`:** Computes `config_num = matching_part_config_indices(group_num)` on `L207`, then checks `part_group_configs(group_num)%puff_ctrl` instead of `config_num`.
3. **`mod_particle_allocation.f90:38`:** Allocates derived particle type from `part_group_configs(i)%type` (allocating the wrong particle class and crashing in `mod_particle_group_init.f90:103`).
4. **`mod_coupling_settings.f90:36-79`:** Sets `use_ncs/ics/rep/epf`, `n_ics`, `ics_group_idx`, `use_kin_recomb_global` from inactive/wrong config slots.

### 1.2 Restart Particle-Array Resizing Silently Wipes 100% of Restarted Particles ([mod_particle_io.f90:L610-L655](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L610-L655))
When enlarging `config%n_particles > n_particles_in_file` on restart (an explicitly supported feature printed at `L597`), `L613` overwrites `n_particles_tot(1) = config%n_particles` **before** computing the HDF5 read hyperslab `[offset, offset + n_particles_hsizet)` at `L632-654`. Because `offset + count > file_dims(1)`, HDF5 rejects `H5Sselect_hyperslab_f` / `H5Dread_f` (wrapper ignores the error!), leaving `i_elm = 0`, `x = 0`, `v = 0`, `weight = 0`: on `n_mpi = 1`, **100% of restarted particles are silently wiped**; on `n_mpi > 1`, trailing ranks lose all their particles! *(Also `L553, 560, 568, 591` call `stop` only on `master_task` $\to$ MPI deadlock.)*

### 1.3 Broken MPI Mass Conservation & `real()` Truncation in Kinetic Gas Puffing ([mod_particle_puffing.f90:L428-L443, L524](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_puffing.f90#L428-L443))
```fortran
puff_rate_local = puff_rate / sim%n_mpi
supers_to_puff_local = calc_n_particles_per_mpi(supers_to_puff, sim%n_mpi, sim%my_id)
to_puff = min(supers_to_puff_local, n_free)
pa(i_p)%weight = real(1.d0/to_puff) * tstep_fluid_si * puff_rate_local  ! BUG: missing MPI_Allreduce & missing ,8!
```
1. Whenever `supers_to_puff < sim%n_mpi` (or any rank has `n_free == 0`), ranks with `to_puff == 0` inject **0 atoms** while active ranks still only inject `puff_rate / n_mpi` each: puffing `10` superparticles on `64` ranks silently **destroys $54/64 = 84.4\%$ of the requested gas puff**!
2. When `mod(supers_to_puff, n_mpi) /= 0` (e.g., `65` superparticles on `64` ranks), rank 0 gets half the particle weight of ranks `1..63` (**$2\times$ weight distortion**).
3. `real(1.d0/to_puff)` omits `, 8`, truncating weights to `real*4` (~7 digits).

### 1.4 Identical MPI RNG Streams Under `use_manual_random_seed=.true.` & Missing Interim Restart Write ([kinetic_main.f90:L169-L176, L425-L428](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L169-L176))
1. `rng(i)%initialize(1, seed, n_stream, i)` omits `sim%my_id`: when `use_manual_random_seed = .true.`, `random_seed()` returns the identical `manual_seed` on all ranks, giving **100% identical RNG streams across all MPI ranks** for ionization, recombination, CX, and collisions!
2. Under default `nout_particles = 9999999`, `L425-428` logs `"Writing interim_part_restart.h5"` every `nout` fluid steps and **never calls `write_simulation_hdf5`**, silently losing interim particle checkpointing!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_011`).

---

## 3. Fix Proposals

1. Index via `matching_part_config_indices(i)` in `mod_particle_sim.f90:123` (`config%atom_data_suffix`), `kinetic_main.f90:214-215`, `mod_particle_allocation.f90:38`, and `mod_coupling_settings.f90:36-79`.
2. In `mod_particle_io.f90`: keep `n_particles_file = n_particles_tot(1)` separate from `n_particles_alloc = config%n_particles`, reading hyperslabs sized to `n_particles_file` into slots `1:n_read_local`.
3. In `mod_particle_puffing.f90`: `MPI_Allreduce(to_puff, all_to_puff, ..., MPI_SUM)` and set `pa(i_p)%weight = (tstep_fluid_si * puff_rate) / real(all_to_puff, 8)`.
4. In `kinetic_main.f90`: initialize `rng(i)%initialize(1, seed, sim%n_mpi*n_stream, sim%my_id*n_stream + i)` and call `write_simulation_hdf5(sim, 'interim_part_restart.h5')` at `L427`.
