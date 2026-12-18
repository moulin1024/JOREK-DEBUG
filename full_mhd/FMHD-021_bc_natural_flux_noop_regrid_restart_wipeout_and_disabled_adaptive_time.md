# FMHD-021: Documented Full-MHD `bc_natural_flux` Silently Ignored (`0` Readers), `regrid = .true.` on Restart Wipes `100%` of Non-$\psi$ & 3D Fields (`exit = 0`), & `adaptive_time` Commented Out Across 19 Models

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-021` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) — **`regrid = .true.` Live Binary Reproduced on `jorek_model600`**) |
| **Severity** | **High — T2 (Documented Full-MHD `/in1/` Switch `bc_natural_flux = .true.` Has Zero Executable Readers Anywhere in JOREK; `regrid = .true.` on Restart Runs Silently With `exit = 0` While Wiping `100%` of `rho, T, Ti, Te, u, w, zj, Vpar, rhon` and `100%` of 3D $n \ge 1$ Modes to `0.0` [Live `jorek_model600`: `rho` Drops `31,615×`, $\psi$ Blows Up to `7.72×10⁴`]; & `adaptive_time = .true.` Is 100% Commented Out Despite Active `/in1/` Parsing & Logging)** |
| **Category** | Full-MHD & Global `/in1/` Runtime Option Fidelity (`matrix/construct_matrix_mod.f90`, `models/model710..750/`, `jorek2_main.f90`) |
| **Affected File(s)** | [matrix/construct_matrix_mod.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L19), [L499](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L499); [models/model750/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L94); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L331-L366), [L799-L812](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L799-L812) |
| **Affected Models** | **Bug 1:** `model710`, `711`, `712`, `750`. **Bug 2:** All 21 JOREK models (`regrid = .true.`). **Bug 3:** All 19 tokamak/slab models exposing `adaptive_time = .true.` |
| **Trigger Conditions** | Setting `bc_natural_flux = .true.` (`model710`–`750`), `restart = .true.` with `regrid = .true.`, or `adaptive_time = .true.` in `&in1` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Live Binary Evidence

*(Strictly distinct from [CORE-010](../core_physics/CORE-010_jorek2_main_export_race_equilibrium_2t_z_and_kinetic_driver.md) [`regrid_from_rz` uninitialized `freeb_equil2`] and [FMHD-020](FMHD-020_fullmhd_default_mach1_zero_3d_rhs_and_freeboundary_rmp_drop.md).)*

1. **Documented Full-MHD `/in1/` Parameter `bc_natural_flux` Has Zero Executable Readers (`matrix/construct_matrix_mod.f90:L19, L499`, `models/model{710..750}/initialise_parameters.f90`):**
   `docs/compiling/input.md:102` documents `bc_natural_flux` as supported across `model710, 711, 712, 750`; all four models parse it in `/in1/`, and `broadcast_phys.f90:732, 1751` packs/unpacks it across MPI. Yet in `construct_matrix_mod.f90`, `bc_natural_flux` appears only in `use phys_module` (`L19`) and an `!$omp shared(...)` clause (`L499`), with **zero executable statements anywhere in the repository reading it** (while `model710`–`750` `mod_boundary_conditions.f90` unconditionally enforce fixed Dirichlet penalties on `boundary == 2, 3` with `exit = 0`).
2. **`regrid = .true.` on Restart Silently Wipes `100%` of Non-$\psi$ & 3D Perturbation Fields — Live Binary Reproduced on `jorek_model600` (`exit = 0`):**
   `regrid` is exposed in `&in1` across all 21 models, broadcast, logged, and emitted in `eqdsk2jorek.f90:611` and `util/jobscript_templates/EXAMPLE/input.template:4`. On restart (`jorek2_main.f90:331-350`), `import_restart` initializes the R-tree (`mod_import_restart.f90:955, 2516`) and `grid_xpoint` / `grid_flux_surface` replaces `node_list` with newly allocated nodes carrying **only** axisymmetric `values(1, :, 1) = psi` and `0.d0` for all `k = 2..n_var` and all `in = 2..n_tor`, skipping old-to-new field projection with zero warning or abort (`exit = 0`).
   - **Live 3D `jorek_model600` reproduction (`restart = .true., regrid = .true.`, `exit = 0`):** In `jorek000002.h5`, **100% of 3D $n = 1$ modes (`var 1..9`) and `var_rhon` are wiped to exact `0.0000e+00`**, `var_rho` collapses **`31,615×`** (`15.61 -> 4.94e-4`), `var_Ti`/`var_Te` collapse **`225×`**, and `var_psi`/`var_Vpar` blow up to **`7.72e+04` / `7.10e+05`**.
3. **`adaptive_time = .true.` Is 100% Commented Out ([jorek2_main.f90:L799-L812](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L799-L812)):**
   Read in `/in1/` across 19 models, broadcast (`broadcast_phys.f90:721, 1740`), and logged as active (`mod_log_params.f90:381-385`), yet the entire `if (gmres .and. adaptive_time)` block in `jorek2_main.f90:799-812` is commented out (and absent in `mod_jorek_timestepping.f90`), silently running with fixed `tstep`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_021`).

---

## 3. Fix Proposals

1. Either wire `if (bc_natural_flux)` into `construct_matrix_mod.f90` + `model{710..750}/mod_boundary_conditions.f90` or abort explicitly when `bc_natural_flux = .true.` in `initialise_parameters.f90`.
2. When `restart .and. regrid` (or `adaptive_time = .true.`), abort collectively via `MPI_Abort` with a clear diagnostic message until old-to-new field projection (for all `1..n_tor, 1..n_var`) and variable-step BDF2 adaptive control are enabled.
