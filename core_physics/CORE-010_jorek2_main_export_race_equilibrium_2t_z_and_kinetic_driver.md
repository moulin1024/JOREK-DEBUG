# CORE-010: `jorek2_main` Multi-Rank `export_restart` File Race & `REDO_LU` MPI Deadlock, `equilibrium.f90` 2T Uninitialized/Stale `Z` & Omitted Full-MHD `psi_offset_freeb`, & `kinetic_main` `DIRECT_CONSTRUCTION` Crash

| Field | Value |
|---|---|
| **Bug ID** | `CORE-010` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Multi-Rank File Corruption on Fresh Runs, 2T `DEBUG=1` `SIGFPE`, Collective MPI Deadlock, & `kinetic_main` Null-Deref / Heap Overflow)** |
| **Category** | Main Driver, Equilibrium Output, & Kinetic-MHD Coupling (`jorek2_main.f90`, `models/equilibrium.f90`, `core/mod_jorek_timestepping.f90`, `models/mod_iterate2area.f90`, `datatypes/profiles.f90`) |
| **Affected File(s)** | [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/jorek2_main.f90#L141), [L378-L380](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/jorek2_main.f90#L378-L380), [L426-L443](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/jorek2_main.f90#L426-L443), [L931-L953](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/jorek2_main.f90#L931-L953); [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L434-L444), [L712-L717](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L712-L717); [core/mod_jorek_timestepping.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/core/mod_jorek_timestepping.f90#L222-L237), [L397](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/core/mod_jorek_timestepping.f90#L397); [models/mod_iterate2area.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_iterate2area.f90#L47-L68), [L112-L115](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_iterate2area.f90#L112-L115); [datatypes/profiles.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/datatypes/profiles.f90#L59-L70), [L285-L297](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/datatypes/profiles.f90#L285-L297) |
| **Affected Models** | **All JOREK models** (`jorek2_main`, `equilibrium.f90`, `kinetic_main`, `profiles.f90`) |
| **Trigger Conditions** | **Live Default** on 100% of multi-rank fresh fixed-boundary runs (Bug 1a) and 100% of 2T fresh equilibria (Bug 2b); **Live Opt-In** for `regrid_from_rz`, `REDO_LU`/`STOP_NOW`, Full-MHD `psi_offset_freeb /= 0`, `kinetic_main` + `DIRECT_CONSTRUCTION`, and `freeb_equil_iterate_area` |
| **Git Provenance** | Core driver, equilibrium, & profile modules ([`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |

---

## 1. Detailed Bug Cluster & Execution Proofs

1. **`jorek2_main.f90` Multi-Rank `export_restart` Race, Uninitialized `freeb_equil2`, & `REDO_LU` MPI Deadlock (`L378-380, L426-443, L931-953`):**
   - **`LIVE DEFAULT` multi-rank race (`L426-429`, `L378-380`):** Calls `export_restart(node_list, element_list, 'jorek_equil_rz')` **without `if (my_id == 0)`** (`mod_export_restart.f90` has no rank guard!). Because `L524-528` have not run yet, every worker rank `my_id > 0` still has `n_nodes = 0, n_elements = 0` and concurrently truncates/overwrites `jorek_equil_rz.h5` with empty datasets (or crashes inside non-collective `H5Fcreate`)!
   - **Uninitialized `freeb_equil2` (`L141, L407, L443`):** Only assigned inside `if (.not. regrid_from_rz)`; when `regrid_from_rz = .true.` and `n_flux > 1`, `L443` branches on stack garbage.
   - **Collective MPI deadlock (`L931-953`):** Every rank independently calls `inquire(file='REDO_LU', ...)` while rank 0 deletes `REDO_LU` at `L949`. Ranks observing `.true.` enter collective `update_pc_mat` (`mod_sparse.f90:145-154`) while ranks observing `.false.` skip it $\to$ **MPI deadlock** (same unsynchronized race on `STOP_NOW` at `L931-939`).
2. **`models/equilibrium.f90` Omitted Full-MHD `psi_offset_freeb` & `LIVE DEFAULT` 2T Uninitialized/Stale `Z` (`L434-444, L712-717`):**
   - `L434-435` subtracts `psi_offset_freeb` from `psi_axis`/`psi_bnd`, but subtracting `psi_offset_freeb` from `node_list%node(i)%values(1,1,1)` (`L441`) is trapped inside `#ifndef fullmhd`! In Full-MHD (`model710/711/712/750`), `node_list` keeps $+\psi_{\text{offset}}$, violating vacuum tangential continuity and shifting `get_psi_n` / `qprofile.dat`.
   - `L712-717` (`if (with_TiTe)`) passes `Z` (assigned **only** at `L444` inside `#ifndef fullmhd`) to `temperature_i`/`temperature_e` when writing `T_rho_profiles.dat`: **uninitialized (`SIGFPE` in `DEBUG=1`)** in 2T Full-MHD (`model711/712/750`), and **stale last-node divertor `Z`** in 2T R-MHD (`model401/502`/2T `600`, collapsing core profile output to edge values; compare 1T `L728` passing `.false., xcase2, 0.d0`).
3. **`core/mod_jorek_timestepping.f90` `kinetic_main` Segfault & `n_tor`-Fold Heap Buffer Overflow (`L222-237, L397`):**
   - `L397` calls `solve_sparse_system(this%a_mat, this%rhs_vec, this%deltas, this%solver)` **omitting `this%mhd_sim`**, causing guaranteed NULL-pointer SIGSEGV under `DIRECT_CONSTRUCTION` (`mod_direct_construction.f90:54`).
   - `L222-237` never sets `this%mhd_sim%n_tor = n_tor` (stays `1`) or `this%a_mat%nmpi = sim%n_mpi`, causing `mod_direct_construction.f90:75-77` to write **`n_tor` times past the end of `pc%row_index`**!
4. **Bisection & Profile API Bugs (`models/mod_iterate2area.f90:47-68, 114` & `datatypes/profiles.f90:59-70, 285-297`):**
   - `area_inside_flux_contour` (`L114`) returns early when `n_pieces < 2` without setting `area, Rlim, Zlim` (or freeing `surface_list`), so `iterate2area` reads uninitialized/stale `area` and pushes the bisection bracket **further outward** into open contours!
   - `constructProf` & `constructProfNeo` call `destructProf(x, y, len)` (which sets `len = 0`) *before* `len = max(len, 1)`, **unconditionally allocating length `1`** regardless of requested `len`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_010`).

---

## 3. Fix Proposals

1. Guard `jorek2_main.f90:378-384, 426-429, 432-436` with `if (my_id == 0)`, initialize `freeb_equil2 = freeboundary_equil` before `L386`, and `inquire` + delete `STOP_NOW`/`REDO_LU` only on rank 0 followed by `MPI_Bcast`.
2. Move `node_list%node(i)%values(1,1,1) -= psi_offset_freeb` before `#ifndef fullmhd` in `models/equilibrium.f90:436`, and pass `.false., xcase2, 0.d0` at `L713, L716`.
3. Set `this%a_mat%nmpi = sim%n_mpi`, `this%mhd_sim%n_tor = n_tor`, and pass `this%mhd_sim` at `mod_jorek_timestepping.f90:397`; return a `found` flag from `area_inside_flux_contour`; save `reqLen = max(len, 1)` before `destructProf` in `datatypes/profiles.f90`.
