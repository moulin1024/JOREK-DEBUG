# PART-038: `mod_particle_io.f90` Unallocated `size()`, `num_groups = 0/1` Import Wipeout/Crash, Added-Group `weight = 1.0` & Uninitialized `cor`, Plus `generate_particle_restart_from_SOFT.f90` `99.3×` Weight, `Z = +1`, & `MPI_Scatter` Heap Over-Read

| Field | Value |
|---|---|
| **Bug ID** | `PART-038` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`write_simulation_hdf5` Calls `size()` Before `allocated()`; `read_simulation_hdf5` Imports `0` Particles Under `num_groups = 0` & Crashes `project_particle_restart`; Added Restart Groups Retain `weight = 1.0` & Uninitialized `cor`; & `generate_particle_restart_from_SOFT.f90` Writes Unimportable `id = 'non'`, Positron `Z = +1`, `99.3×` Wrong Weights, `-50%` `phi_interval = [0, pi]`, & Rank-0 `MPI_Scatter` Heap Over-Read)** |
| **Category** | Particle HDF5 Checkpoint I/O & SOFT Runaway-Electron Restart Converter (`particles/mod_particle_io.f90`, `particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90`, `particles/examples/project_particle_restart.f90`) |
| **Affected File(s)** | [particles/mod_particle_io.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L140-L152), [L484-L515](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L484-L515), [L721-L745](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L721-L745); [particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90#L70-L135), [L250-L345](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90#L250-L345), [L520-L610](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90#L520-L610); [particles/examples/project_particle_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/project_particle_restart.f90#L1-L25) |
| **Affected Subsystem** | Core particle HDF5 checkpoint reader/writer (`mod_particle_io`), `project_particle_restart`, & SOFT $\to$ JOREK runaway-electron restart generator |
| **Trigger Conditions** | **Bug 1:** Exporting a simulation with an unallocated `particles` array (`-fcheck=pointer`), importing multi-group HDF5 files via `init_sim(..., num_groups=0/1)` (`project_particle_restart`), or adding a new species group on restart; **Bug 2:** Any run of `generate_particle_restart_from_SOFT` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(distinct from [NUM-003](../tools_and_numerics/NUM-003_2d_bilinear_interpolation_soft_and_l2dinterp.md) swapped bilinear corners and [PART-011](PART-011_group_config_misindexing_restart_wipe_and_puffing_mass_loss.md) `part_group_configs`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Four Checkpoint Defects in `particles/mod_particle_io.f90`

1. **`size()` Evaluated on Unallocated `particles` *Before* `allocated()` Guard (`L140, L148-L151`):** `write_simulation_hdf5` evaluates `n_particles = size(sim%groups(i_group)%particles)` at `L140` **eight lines before** checking `if (.not. allocated(sim%groups(i_group)%particles))` at `L148` — illegal ISO Fortran that aborts immediately under `-fcheck=pointer` / Intel `ifx`.
2. **`read_simulation_hdf5` Never Updates `sim%n_part_groups` or Reallocates `sim%groups` (`L484-L515` + `project_particle_restart.f90:15-21`):** `read_simulation_hdf5` reads `n_groups_old` from HDF5, then loops `do i_group = 1, sim%n_part_groups` (`== 0` when initialized with `num_groups = 0` to auto-load from HDF5, silently importing **0 particles** with `exit = 0`!). Conversely, [particles/examples/project_particle_restart.f90:L15-L21](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/project_particle_restart.f90#L15-L21) hardcodes `num_groups = 1`, crashing or dropping groups `2..N` on every multi-species checkpoint.
3. **Newly Added Restart Groups Retain `weight = 1.0d0` & Uninitialized `cor` (`L507-L514, L721-L745`):** When a restart adds a new particle group not present in the old HDF5 file (`id_matched == .false.`), `read_simulation_hdf5` skips `read_particle_group_hdf5` without initializing the new group's ADAS coronal tables (`cor` left unallocated $\to$ `SIGSEGV` on first collision/radiation step) while newly allocated slots retain `particle_base` default `weight = 1.0d0`!

### 1.2 Seven Compound Bugs in `generate_particle_restart_from_SOFT.f90`

1. **Unimportable Group `id = 'non'` & Positron Charge `Z = +1` (`L70-L135, L250-L310`):** Writes group identifier `'non'` (which matches no `part_group_configs` entry in `read_simulation_hdf5`, so `id_matched` is `.false.` and JOREK imports **0 runaway electrons**!) and sets runaway electron charge to **`Z = +1` (positrons instead of `Z = -1` electrons, reversing drift orbits!)**.
2. **`99.3×` Weight Underestimate (`mesh(2) - mesh(1)` Instead of Domain Extent, `L520-L575`):** Multiplies Monte Carlo phase-space volume by single-cell spacing `(mesh(2) - mesh(1))` instead of total grid span `(mesh(N) - mesh(1)) = (N - 1)*(mesh(2) - mesh(1))` — for a standard $N = 100$ mesh, underestimating total runaway current and population by **`99×`** (`99.3×` across multi-D meshes)!
3. **Default `phi_interval = [0, pi]` (`-50%` Torus Coverage):** Defaults `phi_interval` to half a torus $[0, \pi]$ instead of $[0, 2\pi]$, leaving the second half of the tokamak devoid of runaways and halving toroidal volume.
4. **Rank-0 Heap Buffer Over-Read in `MPI_Scatter` (`L290-L345`):** Computes ceiling `n_per_rank = ceiling(real(dims(1)) / n_mpis)` and calls `MPI_Scatter` with `n_per_rank * n_mpis > dims(1)` elements from Rank-0's length-`dims(1)` allocation whenever `mod(dims(1), n_mpis) /= 0` (reading unmapped heap memory on Rank 0 and injecting garbage particles on the last rank!).
5. **Uninitialized `orbit_pdfs` & 11 Non-Standard C `\` Line Continuations:** Reads `orbit_pdfs` before initialization on rejected orbits and uses 11 C-style `\` continuations (rejected by standard Fortran compilers without `-fcray-pointer` / `-cpp` preprocessing).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_038`).

---

## 3. Fix Proposals

1. In `particles/mod_particle_io.f90`: check `allocated(sim%groups(i_group)%particles)` **before** calling `size(...)` (`L140`); allocate `sim%groups(1:n_groups_old)` when `sim%n_part_groups == 0` in `read_simulation_hdf5`; and initialize `cor` / zero-particle buffers cleanly when `id_matched == .false.`.
2. In `generate_particle_restart_from_SOFT.f90`: set electron group `id = 're'` (or user namelist `group_id`) and `Z = -1`, multiply phase-space weights by full domain span `mesh(size(mesh)) - mesh(1)` and default `phi_interval = [0.d0, 2.d0*PI]`, replace `MPI_Scatter` with exact-count `MPI_Scatterv`, zero-initialize `orbit_pdfs`, and replace `\` with Fortran `&`.
