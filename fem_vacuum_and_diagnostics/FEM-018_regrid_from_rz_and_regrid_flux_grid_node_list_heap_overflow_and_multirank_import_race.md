# FEM-018: `regrid_from_rz = .true.` & `regrid` Flux-Grid Builders Overflow Shrunk `node_list%node` (`100%` Deterministic `SIGSEGV`, Live Binary Reproduced) & Multi-Rank `import_restart('jorek_equil_rz')` Race

| Field | Value |
|---|---|
| **Bug ID** | `FEM-018` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Live `jorek_model199` Binary Reproduced `exit = -11` [`SIGSEGV`]: `import_restart` Shrinks `node_list%node` From `max_nodes = 60001` to `N_RZ`, Then All 6 Flux-Grid / Patch Builders Write `1..N_new` [or Unconditionally `1..60001` in `grid_flux_surface`] Past `size(node_list%node)` Without Reallocating, Corrupting Derived-Type Heap Descriptors; Plus `jorek2_main.f90:434` Calls `import_restart` on All MPI Ranks Without `if (my_id == 0)`)** |
| **Category** | Flux-Aligned Regridding & Equilibrium Grid Import (`jorek2_main.f90`, `communication/mod_import_restart.f90`, `grids/grid_*.f90`, `grids/grid_utils/{define_final_grid,finish_grid}.f90`) |
| **Affected File(s)** | [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L430-L442); [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L190-L202), [L1240-L1255](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1240-L1255); [grids/grid_flux_surface.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_flux_surface.f90#L398-L410); [grids/grid_xpoint.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint.f90#L1528-L1540); [grids/grid_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L1970-L1982); [grids/grid_upper_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L1895-L1907); [grids/grid_utils/define_final_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_final_grid.f90#L1250-L1275); [grids/grid_utils/finish_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/finish_grid.f90#L360-L391) |
| **Affected Models** | **All tokamak models (`199`–`750`)** using `regrid_from_rz = .true.` or `restart = .true., regrid = .true.` |
| **Trigger Conditions** | **100% deterministic crash** on `regrid_from_rz = .true.` in `grid_flux_surface` (whenever `N_RZ < 60001`, i.e., practically every run!) and in `grid_xpoint`, `grid_xpoint_wall`, `grid_upper_xpoint_wall`, `define_final_grid`, & `finish_grid` whenever `N_new > N_RZ` (`element_list` likewise when `E_new > E_RZ`); multi-rank `regrid_from_rz = .true.` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(distinct from [FMHD-021](../full_mhd/FMHD-021_bc_natural_flux_noop_regrid_restart_wipeout_and_disabled_adaptive_time.md) `regrid = .true.` variable/harmonic loss when `N_new <= N_RZ` and [CORE-010](../core_physics/CORE-010_jorek2_main_export_race_equilibrium_2t_z_and_kinetic_driver.md) `export_restart('jorek_equil_rz')`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `import_restart` Shrinks `node_list%node` From `max_nodes` (`60001`) to `N_RZ`, Causing Guaranteed Derived-Type Heap Overflow Across All 6 Flux-Grid Builders (Live `jorek_model199` Reproduced `exit = -11`)

On fresh startup (`restart = .false., regrid_from_rz = .false.`), `initial_grid` allocates `node_list%node(1:max_nodes)` (`max_nodes = 60001`) and `element_list%element(1:max_elements)`. However, in the standard two-stage equilibrium workflow (`Step A:` solve Grad–Shafranov on an $(R,Z)$ grid of $N_{\text{RZ}}$ nodes and save `jorek_equil_rz.h5`; `Step B:` run with `regrid_from_rz = .true.` to build a flux-aligned mesh):
1. [jorek2_main.f90:L434](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L434) calls `import_restart(..., 'jorek_equil_rz', ...)`.
2. Both `import_binary_restart` ([communication/mod_import_restart.f90:L195](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L195)) and `import_hdf5_restart` ([L1246](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1246)) deallocate `node_list%node` and reallocate it to **exact checkpoint size `node_list%node(1:N_RZ)`** (e.g., `N_RZ = 193`)!
3. Next, `flux_grid` invokes the target flux-surface builder, **every one of which assumes `node_list%node` still has capacity `max_nodes = 60001` and copies `newnode_list` directly into `node_list%node(...)` without checking `size(node_list%node)` or reallocating**:
   - **`grids/grid_flux_surface.f90:400-406` (Unconditional `1..60001` Overflow!):** Loops `do i = 1, max_nodes` (`60001`!) writing `node_list%node(i) = newnode_list%node(i)` — overflowing `node_list%node(1:N_RZ)` by **`60001 - N_RZ` full `type_node` structs (`>10 MB` of derived-type allocatable descriptors!)** even when the new grid is smaller than the $(R,Z)$ grid!
   - **`grids/grid_xpoint.f90:1530-1531`, `grids/grid_xpoint_wall.f90:1975`, `grids/grid_upper_xpoint_wall.f90:1900`, `grids/grid_utils/define_final_grid.f90:1252-1274`, and `grids/grid_utils/finish_grid.f90:360-391`:** Copy `1..newnode_list%n_nodes` (`N_new`) and `1..newelement_list%n_elements` (`E_new`) into `node_list%node` and `element_list%element`, overflowing the heap whenever `N_new > N_RZ` or `E_new > E_RZ`!
- **Live Binary Verification (`jorek_model199`):**
  - Step A (`n_radial = 12, n_pol = 16, n_flux = 0`) converged and exported `jorek_equil_rz.h5` (`N_RZ = 193`, `exit = 0`).
  - Step B (`regrid_from_rz = .true., n_flux = 11, n_tht = 16`) crashed immediately inside `grid_flux_surface` with **`exit = -11` (`SIGSEGV`)** during derived-type intrinsic assignment into unallocated heap memory!

### 1.2 Unguarded All-Rank `import_restart(..., 'jorek_equil_rz', ...)` in `jorek2_main.f90:434`

Throughout `jorek2_main.f90`, grid construction before `broadcast_nodes` / `distribute_nodes_elements` runs **exclusively on Rank 0 (`if (my_id == 0)`)**, leaving worker ranks (`my_id > 0`) with unallocated `node_list` / `element_list` until broadcast. At [jorek2_main.f90:L434](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L434), however, `if (regrid_from_rz)` calls `import_restart(..., 'jorek_equil_rz', ...)` **without `if (my_id == 0)`** — causing all MPI ranks to open and allocate `jorek_equil_rz.h5` simultaneously (leaking or clobbering worker `node_list` right before `broadcast_nodes`!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_018`).

---

## 3. Fix Proposals

1. Before copying `newnode_list` / `newelement_list` into `node_list` / `element_list` in `grid_flux_surface.f90` (where the copy loop must also bound at `newnode_list%n_nodes`, never `max_nodes`!), `grid_xpoint.f90`, `grid_xpoint_wall.f90`, `grid_upper_xpoint_wall.f90`, `define_final_grid.f90`, and `finish_grid.f90`, deallocate and reallocate `node_list%node(1:newnode_list%n_nodes)` (initializing sub-arrays via `alloc_node`) and `element_list%element(1:newelement_list%n_elements)` whenever `size(node_list%node) < newnode_list%n_nodes` or `size(element_list%element) < newelement_list%n_elements`.
2. Guard `import_restart` inside `if (my_id == 0)` (or broadcast metadata cleanly) at `jorek2_main.f90:434`.
