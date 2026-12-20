# FMHD-021 — Restart regridding clears the saved fields, and `bc_natural_flux` and `adaptive_time` have no effect

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-021` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2**. The common restart path rebuilds the grid without projecting the saved field values. The option defaults off, has been documented as broken since 2010 and has no enabled regression here. The other two flags are parsed but have no effect on assembly or timestep control. |
| **Category** | Full-MHD & Global `/in1/` Runtime Option Fidelity (`matrix/construct_matrix_mod.f90`, `models/model710..750/`, `jorek2_main.f90`) |
| **Affected File(s)** | [matrix/construct_matrix_mod.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L19), [L499](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L499); [models/model750/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L94); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L331-L366), [L799-L812](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L799-L812) |
| **Affected Models** | `bc_natural_flux` in models 710, 711, 712 and 750. The common `jorek2_main` restart and timestep paths span 21 models. The original run report covers model600 only. |
| **Trigger Conditions** | Setting `bc_natural_flux = .true.` (`model710`–`750`), `restart = .true.` with `regrid = .true.`, or `adaptive_time = .true.` in `&in1`. All three default to `.false.` (`preset_parameters.f90` L62, L78, L706); no regression test, namelist, how-to or template sets any of them true. |
| **Git Provenance** | **`regrid`:** block from the initial import [`779aa2f00`](https://github.com/iterorganization/JOREK/commit/779aa2f008156e6fd1b62ce8640b57e0a42d139d) (2008-07-22); marked broken in [`35bfdc30e`](https://github.com/iterorganization/JOREK/commit/35bfdc30e41ec3283435ad664da837b22e372677) (2010-11-30) and reconfirmed "(still broken)" in [`1b7464392`](https://github.com/iterorganization/JOREK/commit/1b74643922b6b81b080e14d742e8f67f32567dbc) (2023-10-30). **`bc_natural_flux`:** its only reader came with [`e9c6174e0`](https://github.com/iterorganization/JOREK/commit/e9c6174e04463237584ae6b4ae2f68988bee4b0c) (2014-07-25) and was deleted in [`217f5aeff`](https://github.com/iterorganization/JOREK/commit/217f5aeffbb9be4567a44fb0ce32263866af3273) (2020-11-14), when natural boundary conditions on types 2/3 moved under `bc_natural_open`; the namelist entries remain from [`a8b8544fb`](https://github.com/iterorganization/JOREK/commit/a8b8544fb3e953dae8420c653657c505c71495ea) (`model710`, 2017-06-01), [`9e36098ce`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280) (`711`), [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (`712`) and [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (`750`). **`adaptive_time`:** commented out in [`cf168295c`](https://github.com/iterorganization/JOREK/commit/cf168295cfbfec5ea727ded258143fd6674ed514) (2022-07-04). The record previously cited only the baseline `963d5790a`. |

---

## 1. Code paths and reported run

*(Strictly distinct from [CORE-010](../core_physics/CORE-010_jorek2_main_export_race_equilibrium_2t_z_and_kinetic_driver.md) [`regrid_from_rz` uninitialized `freeb_equil2`] and [FMHD-020](FMHD-020_fullmhd_default_mach1_zero_3d_rhs_and_freeboundary_rmp_drop.md).)*

1. **The solver ignores `bc_natural_flux`.**
   `docs/compiling/input.md:102` documents `bc_natural_flux` as supported across `model710, 711, 712, 750`; all four models parse it in `/in1/`, and `broadcast_phys.f90:732, 1751` packs/unpacks it across MPI. Yet in `construct_matrix_mod.f90`, `bc_natural_flux` appears only in `use phys_module` (`L19`) and an `!$omp shared(...)` clause (`L499`), with no branch applying it in the boundary assembly. The behaviour it was meant to enable has been provided by `bc_natural_open` since [`217f5aeff`](https://github.com/iterorganization/JOREK/commit/217f5aeffbb9be4567a44fb0ce32263866af3273) (2020-11-14, `construct_matrix_mod.f90` L158–L161), so the flag is vestigial.
2. **Regridding discards restart values before the next solve.**
   The root rank enters the `restart` branch in `jorek2_main.f90` and calls a new grid builder at L331–350. The four paths clear the nodal `values` arrays and refill only `values(1,:,1)` with the axisymmetric flux (see `grid_flux_surface.f90` L402, `grid_xpoint.f90` L756, `define_final_grid.f90` L88 and `finish_grid.f90` L325). There is no old-to-new field projection. The restart skips the fresh-start initialization at L371. `grid_flux_surface` can also leave old `node%deltas` on renumbered nodes. The source already warns “DOES NOT WORK CURRENTLY” at L330. See also `phys_module.f90` L77, `input.md` L91 and `running.md` L57.
   - **Original model600 run, after solving.** The original report records `exit = 0` and `jorek000002.h5` with zero $n=1$ components in variables 1–9 and zero `var_rhon`. It reports `var_rho` falling from 15.61 to $4.94\times10^{-4}$, `var_Ti` and `var_Te` falling by a factor of about 225, and `var_psi` and `var_Vpar` reaching $7.72\times10^4$ and $7.10\times10^5$. This review did not rerun the binary. Immediately after the reset, density is exactly zero in the cleared array.
3. **The `adaptive_time` controller is commented out ([jorek2_main.f90:L799-L812](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L799-L812)).**
   Read in `/in1/` across all 21 models, broadcast (`broadcast_phys.f90:814, 1833`), and printed in the log (`mod_log_params.f90:884`), yet the entire `if (gmres .and. adaptive_time)` block in `jorek2_main.f90:799-812` is commented out (and absent in `mod_jorek_timestepping.f90`), silently running with fixed `tstep`. Even when it was live it acted only with `gmres = .true.`, by halving `tstep`, and it is documented as "(presently not useful)" (`phys_module.f90` L97, `input.md` L109).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_fmhd_021` starts with 108 nonzero values at a synthetic node, across three Fourier slots, four basis coefficients and nine variables. The no-regrid control keeps all 108. The simulated regrid keeps only four axisymmetric flux coefficients. This checks the pre-solve reset only. The reported post-solve values require a binary restart run.

---

## 3. Fix Proposals

1. Diagnose the obsolete `bc_natural_flux` flag at input and explain when `bc_natural_open` applies. Test both boundary settings independently before supporting any alias.
2. Reject `restart .and. regrid` collectively until the code projects every field, mode and required time-history coefficient onto the new grid. Add a restart test with a nonzero 3D perturbation before advancing time. Report `adaptive_time` as unsupported until a timestep controller is available.
