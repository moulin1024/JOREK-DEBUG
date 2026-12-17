# JOREK-DEBUG: Master Bug Audit Documentation

This repository (`moulin1024/JOREK-DEBUG`) is the living master reference for all physics, mathematical, numerical, and software bugs identified and independently verified across the JOREK codebase. Every bug document includes exact pinned source citations, rigorous mathematical derivations/proofs, minimal analytical and JOREK reproductions, quantitative physical and publication impact analysis, and patch-ready fix proposals (including Jacobian updates where applicable).

- **Interactive Web Portal (GitHub Pages):** **[https://moulin1024.github.io/JOREK-DEBUG/](https://moulin1024.github.io/JOREK-DEBUG/)** — filterable by severity, status, category, & JOREK model with full-text search, KaTeX math rendering, syntax-highlighted diffs, and live verification badges (auto-deployed via `.github/workflows/pages.yml`)
- **Audit Baseline Manifest:** [jorek_baseline.json](jorek_baseline.json) — pinned to `iterorganization/JOREK` `develop` (`e0b2b812d`) · **88** tracked bug records (**81** Open, **1** Open PR, **5** Branched, **1** Fixed & Archived)
- **Automated Verification Suite:** [verification/verify_all_derivations.py](verification/verify_all_derivations.py) (**86/86 analytical & numerical checks passing**)
- **Upstream Sync & Drift Detector:** [scripts/sync_jorek.py](scripts/sync_jorek.py) + `.github/workflows/watch-jorek.yml`
- **Companion Audit Archives:** [reports/deep_bug_audit_report.md](reports/deep_bug_audit_report.md) · [reports/publication_impact_report.md](reports/publication_impact_report.md) · [reports/math_refactoring_report.md](reports/math_refactoring_report.md)

---

## Directory Structure

```text
JOREK-DEBUG/
├── README.md                                  # Master index, status tracker & maintenance guide
├── CHANGELOG.md                               # Versioned log of audits, proofs & PR fix transitions
├── jorek_baseline.json                        # Machine-readable JOREK commit binding & per-bug status
├── .gitignore                                 # Ignore Python caches & editor temporary files
├── .github/workflows/
│   ├── verify.yml                             # GitHub Actions CI running check_docs.py
│   ├── pages.yml                              # Auto-build & deploy interactive portal to GitHub Pages
│   └── watch-jorek.yml                        # Scheduled weekly JOREK upstream drift watcher -> GitHub Issue
├── site_src/                                  # Static frontend for the GitHub Pages interactive portal
│   ├── index.html
│   └── assets/
│       ├── app.css
│       └── app.js
├── templates/
│   └── BUG_REPORT_TEMPLATE.md                 # Standard template for adding new bug reports
├── scripts/
│   ├── build_site.py                          # Stdlib static site builder emitting _site/ + data/portal.json
│   ├── check_docs.py                          # Repo integrity checker (manifest, index, links & math suite)
│   ├── sync_jorek.py                          # Hunk-level JOREK diff & line-drift classifier
│   ├── install_jorek_watch_hook.sh            # Optional local post-merge hook installer for JOREK checkouts
│   └── hooks/pre-commit                       # Local pre-commit hook (enable via core.hooksPath)
├── verification/
│   └── verify_all_derivations.py              # Standalone stdlib-only math verification suite (86 checks)
├── reports/                                   # Companion broad audit, publication & refactoring reports
│   ├── deep_bug_audit_report.md
│   ├── publication_impact_report.md
│   └── math_refactoring_report.md
├── rmhd_core/                                 # Core reduced-MHD tokamak PDE RHS, BCs & Jacobians
│   ├── RMHD-001_thermalization_missing_density.md
│   ├── RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md
│   ├── RMHD-003_grazing_sheath_ion_heating.md
│   ├── RMHD-004_vpar_inertia_missing_Bpol2.md
│   ├── RMHD-005_singleT_impurity_parallel_convection_rn0_typo.md
│   ├── RMHD-006_singleT_impurity_pressure_gradient_factor2.md
│   ├── RMHD-007_double_counted_D_ionization_energy.md
│   ├── RMHD-008_shock_capturing_uninitialized_test_function_v.md
│   ├── RMHD-009_recombination_ion_energy_gamma_factor_and_density.md
│   ├── RMHD-010_vpar_inward_pinch_missing_BB2.md
│   ├── RMHD-011_diamagnetic_viscosity_Wdia_gradTi_and_R2_mismatch.md
│   ├── RMHD-012_mach1_bc_ExB_spurious_Btot.md
│   ├── RMHD-013_rhoimp_toroidal_sc_diffusivity_missing.md
│   ├── RMHD-014_model501_502_nan_d2z_r4_ohmic_and_2t_ohms_law.md
│   ├── RMHD-015_open_bc_and_mach1_bugs_model500_501_502_307_333.md
│   ├── RMHD-016_fft_toroidal_deriv_model500_307_333_and_btheta2_metric.md
│   ├── RMHD-017_model401_2t_temp_floor_inflation_diamag_init_and_namelist.md
│   ├── RMHD-018_model303_401_open_bc_neo_nan_ohmic_cap_and_tg_bugs.md
│   ├── RMHD-019_model305_306_mach1_var_jec_nan_build_breaks_and_vt0.md
│   └── RMHD-TIER3_minor_and_jacobian_issues.md
├── core_physics/                              # Shared physics: ADAS radiation, bootstrap, D atomic, GS eq, Vloop, resistivity, Poisson/F_prof
│   ├── CORE-001_adas_radiation_clamped_density_cancellation.md
│   ├── CORE-002_bootstrap_current_divj_and_spline_errors.md
│   ├── CORE-003_deuterium_atomic_lowT_recomb_heating_and_scd.md
│   ├── CORE-004_equilibrium_limiter_psibnd_2T_fb_and_jropes.md
│   ├── CORE-005_loop_voltage_bc_missing_2pi.md
│   ├── CORE-006_resistivity_overwrite_product_rule_and_fmhd_emf.md
│   ├── CORE-007_mod_poiss_perturbation_overwrite_amix_and_iharm1.md
│   ├── CORE-008_f_profile_fb_force_balance_xpoint_overwrite_and_neutral_dz.md
│   ├── CORE-009_equil_info_lcfs_mpi_split_inf_fmhd_divzero_and_xpoint.md
│   ├── CORE-010_jorek2_main_export_race_equilibrium_2t_z_and_kinetic_driver.md
│   └── CORE-011_openadas_coronal_splinear_and_tools_bugs.md
├── full_mhd/                                  # Full-MHD tokamak models (model710, model711, model712, model750)
│   ├── FMHD-001_model750_hyperresistivity_antidiffusion_sign.md
│   ├── FMHD-002_deuterium_ionization_27eV_and_recomb_sqrt2.md
│   ├── FMHD-003_model750_dTe0_corr_dT_zero_ne_jorek_and_frad_bg.md
│   ├── FMHD-004_diamagnetic_hall_neo_halved_tau_IC.md
│   ├── FMHD-005_parallel_viscosity_broken_ibp_rigid_rotation_braking.md
│   ├── FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md
│   ├── FMHD-007_model710_eq_aux_stack_overflow_elmpnn_and_ohmic_cap.md
│   └── FMHD-008_fullmhd_centrifugal_ohmic_hall_eta_araz_and_bc_bugs.md
├── stellarator/                               # Stellarator JOREK3D (model180, model183, mod_chi, mod_semianalytical)
│   ├── STEL-001_semianalytical_gencode_precedence_drops_Bv2.md
│   ├── STEL-002_model180_open_bc_curlB_missing_Bp_over_R.md
│   └── STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md
├── particles_and_rng/                         # Kinetic particles, RNG, collisions, wall interaction, pushers, projection
│   ├── PART-001_pcg32_jump_ahead_mpi_overlap.md
│   ├── PART-002_vhs_neutral_collision_missing_sqrt.md
│   ├── PART-003_fluid_sputtering_deuterium_tritium_charge.md
│   ├── PART-004_sample_discrete_bin1_and_q_coronal_indexing.md
│   ├── PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md
│   ├── PART-006_homma_sign_folding_and_takizuka_abe_collisions.md
│   ├── PART-007_eckstein_sputtering_energy_missing_div_Y_and_wall_bugs.md
│   ├── PART-008_coupled_projection_filter_and_rep_epf_overcounting.md
│   ├── PART-009_kinetic_gc_conversion_missing_1_over_R_and_pusher_bugs.md
│   ├── PART-010_stellarator_reversed_E_es_and_mod_fields_bugs.md
│   ├── PART-011_group_config_misindexing_restart_wipe_and_puffing_mass_loss.md
│   ├── PART-012_initializer_pdf_inversion_maxwell_hang_and_recomb_energy.md
│   └── PART-013_wall_collision_grazing_drops_and_particle_diag_bugs.md
├── sources_and_injection/                     # MGI, SPI, pellet, & core heat/particle source modules
│   ├── SRC-001_asdex_mgi_valve_exponential_formula.md
│   ├── SRC-002_spi_rotation_sign_and_pellet_phi_mutation.md
│   ├── SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md
│   ├── SRC-004_d2_mgi_50pct_mass_loss_and_neutral_source_bugs.md
│   └── SRC-005_all_models_upper_pfr_core_source_injection.md
├── fem_vacuum_and_diagnostics/                # FEM/grids, STARWALL, live/VTK/IMAS diagnostics
│   ├── FEM-001_interp_derivatives_and_stellarator_open_bc.md
│   ├── FEM-002_exchange_indices_bijection_find_rz_nearby_and_grid_bugs.md
│   ├── FEM-003_biquintic_c2_continuity_mach1_h1ss_and_hz_coord_pp.md
│   ├── FEM-004_rz_minmax_root_and_element_rtree_bugs.md
│   ├── VAC-001_ideal_wall_segfault_and_pf_coil_clamp.md
│   ├── VAC-002_vacuum_matmul_mpi_row_offset.md
│   ├── VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md
│   ├── DIAG-001_new_diag_curvature_machpol_and_integrals3D.md
│   ├── DIAG-002_live_integrals3d_2t_nperiod_energy_oob_and_fmhd_q.md
│   ├── DIAG-003_diagno_missing_mpi_rank_powers_postproc_and_integrals.md
│   ├── DIAG-004_vtk_3d_helicity_flip_solcurrent_spitzer_and_q_tracers.md
│   ├── DIAG-005_imas_ids_filename_psi_sign_and_species_bugs.md
│   ├── DIAG-006_live_boundary_orientation_limiter_and_find_strike.md
│   ├── DIAG-007_divertor_strikes_ordered_target2vtk_and_wallload.md
│   ├── DIAG-008_fieldline_connection_postprocessors_bugs.md
│   └── DIAG-009_gauss_vorticity_and_wall_forces_postprocessors.md
├── solvers_and_timestepping/                  # GMRES, BiCGStab, Newton, STRUMPACK, PaStiX, MUMPS, matv, MPI/restarts, Gears
│   ├── SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md
│   ├── SOLV-002_mpi_broadcast_bss_overflow_restart_xpoint_and_intsize64.md
│   ├── SOLV-003_mumps_uninit_precond_row_factor_and_num_rhon_crash.md
│   ├── SOLV-004_construct_matrix_keep_n0_treat_axis_and_direct_const.md
│   ├── SOLV-005_convert2csr_mkl_intsize64_pastix_coicsr_and_block_csr.md
│   ├── SOLV-006_gmres2_false_abort_scaling_deadlock_int64_and_pastix6.md
│   └── SOLV-007_strumpack_abi_matv_int64_bicgstab_and_latent_solvers.md
├── tools_and_numerics/                        # Sorting, interpolation, EQDSK & FFT utilities
│   ├── NUM-002_quicksort_two_element_array.md
│   ├── NUM-003_2d_bilinear_interpolation_soft_and_l2dinterp.md
│   ├── NUM-004_eqdsk_taylor_cross_term_and_boundary_psi_rz.md
│   └── NUM-005_my_fft_bounds_and_single_precision_truncation.md
└── fixed/                                     # Archived bugs merged into upstream/develop (struck through below)
    └── NUM-001_runge_kutta_adaptive_integrator.md
```

---

## Severity & Status Rubric

- **Critical — Tier 1:** Silent converged-physics error affecting default or primary production workflows (wrong equation, sign reversal, conservation violation, or order-of-magnitude error).
- **High — Tier 1 / Tier 2:** Confirmed physical/mathematical error or undefined behavior affecting specific physics options, multi-physics combinations, or non-default regimes.
- **Medium — Tier 2 / Tier 3:** Narrower regime, diagnostic-only, edge-case, thread-safety, or Newton-Jacobian-only defects (does not bias a converged implicit solution when RHS is exact).
- **Status:** `Open` (unfixed in `upstream/develop` `e0b2b812d`) · `Branched` (fix committed on `origin/bugfix/*`, pending PR/merge) · `Fixed (PR #...)` (PR open, pending merge) · ~~`Fixed (Merged)`~~ (merged into `upstream/develop`, struck through here and archived under `fixed/`).

---

## Master Bug Registry

### 1. Core Reduced-MHD Tokamak PDE RHS & Boundary Conditions (`rmhd_core/`)

| Bug ID | Document | Severity | Status | Affected Models | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`RMHD-001`** | [RMHD-001](rmhd_core/RMHD-001_thermalization_missing_density.md) | **Critical (T1)** | Open | `model600` (BUG 2 also `401`, `712`, `750`) | `with_TiTe=.true.`, `with_impurities=.false.`, default `thermalization=.true.` | [`e749632028`](https://github.com/iterorganization/JOREK/commit/e7496320284c73047e8658d968956e46f329e70f) (2022-02, reg. from [`4966f0253`](https://github.com/iterorganization/JOREK/commit/4966f0253c83dc7b2e3d455ac5e751c93ea8d628)) | Missing `* r0_corr` & wrong $\ln\Lambda$ branch: $1/\tilde{\rho}$ error (**$53.5\times$** in SOL, $+16.6\text{–}21.1\%$ in core) |
| **`RMHD-002`** | [RMHD-002](rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) | **Critical (T1)** | Open | `model600`, `model500` | `with_neutrals=.true.`, default `delta_n_convection=0` (and `tauIC=0` in `model600`) | [`375d567687`](https://github.com/iterorganization/JOREK/commit/375d56768786f0698057cadf23315422ab597c6b) / [`43527a8b6e`](https://github.com/iterorganization/JOREK/commit/43527a8b6eba761bea12f8ebd69ab8d7f8c9bb44) (2025) + `model500` | $2\times$ ionization drag + energy leak; recombination runaway anti-drag ($v \propto \rho^{-2}$, $E_{\text{kin}} \propto \rho^{-3}$) |
| **`RMHD-003`** | [RMHD-003](rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) | **High (T1)** | Open | `model600`, `model500` | Opt-in `bc_natural_open=.true.` (default `.false.`), `min_sheath_angle=1.0` | Initial open BC | Sign-reversed grazing heat flux (`+1.111` ion **heating** vs `-1.667` cooling; 1T $21\times$ too small or reversed for $\gamma_s < 6.67$) |
| **`RMHD-004`** | [RMHD-004](rmhd_core/RMHD-004_vpar_inertia_missing_Bpol2.md) | **Medium (T2)** | Open | All RMHD (`303`, `305`–`307`, `401`, `500`–`502`, `600`) | Unconditional (`with_vpar=.true.`; strongest in STs / conservative mode) | Legacy RMHD | Mass matrix drops $B_{\text{pol}}^2$: breaks conservative continuity cancellation ($+v_\parallel B_{\text{pol}}^2\partial_t\rho$); sound speed $+17\text{–}41\%$ in STs (`JOREK_FINDINGS.md` #6) |
| **`RMHD-005`** | [RMHD-005](rmhd_core/RMHD-005_singleT_impurity_parallel_convection_rn0_typo.md) | **Critical (T1)** | Open | `model600` | `with_TiTe=.false.`, `with_impurities=.true.` | [`98367df1cd`](https://github.com/iterorganization/JOREK/commit/98367df1cdcc13e7f0ef86e20104e094f73272b5) (2022-02) | `rn0` used instead of `rimp0` in poloidal $\mathbf{B}\cdot\nabla T$: breaks $\mathbf{B}\cdot\nabla T = 0$ field-alignment by $\mathcal{O}(1)$ |
| **`RMHD-006`** | [RMHD-006](rmhd_core/RMHD-006_singleT_impurity_pressure_gradient_factor2.md) | **Critical (T1)** | Open | `model600` *(clean in `model750`)* | `with_TiTe=.false.`, `with_impurities=.true.` | [`a80db6d7d2`](https://github.com/iterorganization/JOREK/commit/a80db6d7d2dc731ba0c7e45d854d4c0618d3b402) (2022-03) | `alpha_e_bis` multiplies $d\alpha_e/dT_0$ by `Te0=T0/2`: misses 50% of $dZ_{\text{imp}}/dT$ in $\nabla P$ ($-33\%$ at $s_Z=2$) |
| **`RMHD-007`** | [RMHD-007](rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) | **High (T2)** | Open | `model600` | `with_impurities=.true.` AND `with_neutrals=.true.` | 2021 / 2025-04 | Double-counted D ionization ($27.3\,\text{eV}$ vs $13.6\,\text{eV}$) + **$+13.6\,\text{eV}$ free electron heating** on recombination |
| **`RMHD-008`** | [RMHD-008](rmhd_core/RMHD-008_shock_capturing_uninitialized_test_function_v.md) | **Medium (T2)** | Open | `model600` | Opt-in `use_sc=.true.`, `add_sources_in_sc=.true.`, `with_impurities=.true.` | [`0096d08bf4`](https://github.com/iterorganization/JOREK/commit/0096d08bf480c6700530d671195565bfbf66dc15) (2023-03) | Uninitialized/stale host test function `v *` inside `calculate_sc_quantities()` + missing `/BigR`, inflated `Ptot_corr`, & `frad_bg` SC errors |
| **`RMHD-009`** | [RMHD-009](rmhd_core/RMHD-009_recombination_ion_energy_gamma_factor_and_density.md) | **High (T2)** | Open | `model600` | `with_neutrals=.true.` (cold recombining plasma; `+with_impurities` for `r0**2`) | [`85808c935c`](https://github.com/iterorganization/JOREK/commit/85808c935c41e1b2c25d0744a90f635e4802eff2) (2025-11 revert) / [`203ca153ae`](https://github.com/iterorganization/JOREK/commit/203ca153ae1a7eb8bfee9cc070c61c9858ecea0b) (2026-02) | Spurious `(GAMMA-1)` in 1T drives $+\frac{1}{3}T_i R_{\text{rec}}$ artificial heating; `r0_corr**2` ignores $n_e n_D$ with impurities (RHS + Jacobian `:4124,:4249`) |
| **`RMHD-010`** | [RMHD-010](rmhd_core/RMHD-010_vpar_inward_pinch_missing_BB2.md) | **High (T2)** | Open | `model600` | Opt-in `V_prof_pinch /= 0` with `with_vpar=.true.` | [`7c9342e9f8`](https://github.com/iterorganization/JOREK/commit/7c9342e9f84c2e2ff751779b74efcf3848a066bf) (2026-03) | Missing `* BB2` ($6.25\times$ off at $2.5\,\text{T}$, $28.1\times$ at $5.3\,\text{T}$) + inverted Jacobian sign at `L3007`/`L3143` |
| **`RMHD-011`** | [RMHD-011](rmhd_core/RMHD-011_diamagnetic_viscosity_Wdia_gradTi_and_R2_mismatch.md) | **High (T2)** | Open | `model600` | Opt-in `Wdia=.true.`, default `visco_old_setup=.false.` (+ `visco_T_dependent=.true.`) | [`9f59147b99`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03) / [`a690c33963`](https://github.com/iterorganization/JOREK/commit/a690c339631fd626fefd2a4fcd338e5f3ad518a1) (2021-12) | `BigR**1` vs `BigR**3` breaks $\mathbf{v}_i=0$ cancellation by $R^2$ ($9\times$ JET, $38.4\times$ ITER) + `Ti0_x/y` with `dvisco_dT` ($2\times$ in 1T) |
| **`RMHD-012`** | [RMHD-012](rmhd_core/RMHD-012_mach1_bc_ExB_spurious_Btot.md) | **High (T2)** | Open | All RMHD (`303`, `306`–`307`, `500`, `600`; `501` clean) | Pointwise `mach1` BC with `tauIC /= 0` (Dirichlet $u = -\tau_{\text{IC}}p$) or non-Dirichlet $u_b \neq 0$ | [`bca152903`](https://github.com/iterorganization/JOREK/commit/bca152903d4e443e04839cf803fa80eee8717d40) (2015-05) | Spurious `/ Btot` on `BigR**2 * U0_b/ps0_b`: $80\%$ error on $E\times B$ normal flux compensation at $B=5\,\text{T}$ |
| **`RMHD-013`** | [RMHD-013](rmhd_core/RMHD-013_rhoimp_toroidal_sc_diffusivity_missing.md) | **Medium (T2)** | Open | `model600` | `use_sc=.true.`, `with_impurities=.true.`, `D_par_imp_sc_num /= 0`, 3D | `601553233` (2025-07) | Toroidal `rhs_ij_k(var_rhoimp)` omits `+ D_par_imp_sc_num*tau_sc` (RHS-only; Jacobian `:4580,:4636,:4652` already fixed) |
| **`RMHD-014`** | [RMHD-014](rmhd_core/RMHD-014_model501_502_nan_d2z_r4_ohmic_and_2t_ohms_law.md) | **Critical (T1)** | Open | `model501`, `model502` | **Default:** `model502` `thermalization`, `use_imp_adas`, `D_par/=D_perp`; opt-in `eta_ohmic>0`, `tauIC/=0` | 2019–2025 | `0/0=NaN` in `dnu_e_imp_dTe`; unconverted `d2Z_imp_dT2` ($\sim 10^{17}\times$); $R^4$ Ohmic `amat_63` ($81\text{–}1478\times$); dropped `amat_58_k/n`; 2T Ohm's law uses `pi0` & halved `tauIC` |
| **`RMHD-015`** | [RMHD-015](rmhd_core/RMHD-015_open_bc_and_mach1_bugs_model500_501_502_307_333.md) | **Critical (T1)** | Open | `model500`, `501`, `502`, `307`, `333` | **Default** open-field-line Mach-1 (`501`/`333`); opt-in `bc_natural_open=.true.` | 2019–2025 | `model501` wrong DOF `j/l` & `eq_t=0`; `model502` missing `Te` in `cs0` ($\sqrt{2}\times$) & $T$ in `amat_62/92` ($10^3\text{–}10^4\times$); `model500` double `tstep`; integer `(3/2)=1` Mach-1 ($50\text{–}2500\times$) |
| **`RMHD-016`** | [RMHD-016](rmhd_core/RMHD-016_fft_toroidal_deriv_model500_307_333_and_btheta2_metric.md) | **High (T2)** | Open | `model500`, `307`, `333`, `305`, `306` | **Default:** `model500` `amat(7,6)`; opt-in `use_epc`, `NEO=.true.`, `tgnum>0`, `use_pellet` | 2019–2025 | `model307`/`333` FFT toroidal-deriv corruption; `model500` double `xjac*theta*tstep` & inverted `amat(8,2)`; `model305/306` `Btheta2/BigR` ($R\times$) & axis `1/Btheta2**2`; `model333` uninit pellet `phi` |
| **`RMHD-017`** | [RMHD-017](rmhd_core/RMHD-017_model401_2t_temp_floor_inflation_diamag_init_and_namelist.md) | **Critical (T1)** | Open | `model401` | **Live Default** (2T edge temp floor); opt-in `tauIC/=0`, `RMP_on=.true.`, `wall_file` | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | Floors `Ti0`/`Te0` against total `T_1=2*Te_1` (**$+36.8\%$ $T$ $\to$ $+119\%$ $\chi_\parallel$, $-37.5\%$ $\eta/\mu/\nu_{ei}$, $+17\%$ $c_s$**); wrong `u=-tauIC*(pi+pe)` init; silent RMP misrouting to `(2,3)` & dropped `wall_file` |
| **`RMHD-018`** | [RMHD-018](rmhd_core/RMHD-018_model303_401_open_bc_neo_nan_ohmic_cap_and_tg_bugs.md) | **Critical (T1)** | Open | `model303`, `model401` | Opt-in `bc_natural_open`, `NEO=.true.`, `eta_ohmic>0`, `vpar_smoothing`, `tgnum(6/8)/=0` | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | Unfiltered open BC writes random-sign `Zbig=1e12` Mach-1 on closed walls (`bnd=2`) + `1e-6` floor ($10\times$ $c_s$); `401` unreset `NEO` `amat(7,2)`; `303` `1/Btheta2**2` NaN & $1000\times$ `amat_27`; uncapped `eta_T_ohm` (**$3.16\times 10^4\times$**); `bn_b` flip; `TG_num6/8` $R\times$ |
| **`RMHD-019`** | [RMHD-019](rmhd_core/RMHD-019_model305_306_mach1_var_jec_nan_build_breaks_and_vt0.md) | **Critical (T1)** | Open | `model305`, `model306` | **Live Default** (compile + open-field-line init); opt-in `normalized_velocity_profile=.false.`, `tgnum(6)/=0` | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | Writes Mach-1 `Vpar` into `var_jec/jec2` + guaranteed **`Inf*0=NaN`** for `n_tor>=2` + `0/0=NaN` open BC; hard compile failures (undeclared `Omega`, `model306` `aux_nodes` ABI); `Vt0` missing $2\pi R^2/F_0$; `TG_num6` $R\times$ |
| **`RMHD-TIER3`** | [RMHD-TIER3](rmhd_core/RMHD-TIER3_minor_and_jacobian_issues.md) | **Low–Med (T3)** | Open | `model600`, `model500`, `model750` | Various edge cases & Jacobians | Various | `d2Z_imp_dT2` zeroed (`L5409`), `with_rho=.false.` open BC OOB, `Dn_perp_num` factor, 6 Jacobian-only bugs (incl. Full-MHD `Ti` wrong sign `+3.5` vs `-1.11`) |

### 2. Shared Core Physics, Atomic Data, Bootstrap & Equilibrium (`core_physics/`)

| Bug ID | Document | Severity | Status | Affected Models | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`CORE-001`** | [CORE-001](core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) | **Critical (T1)** | Open | All impurity models (`model600`, `model750`, `model304`, `model500`) | **100% of ADAS impurity simulations** (`with_impurities=.true.`) | [`26c514e2f`](https://github.com/iterorganization/JOREK/commit/26c514e2f51451fb3d67eb8ff2c7e582159ebe4d) (2020-11) | Clamped $[10^{18}, 10^{21}]$ `Prad` divided by unclamped `10**density`: **$10\text{–}100\times$ radiation underestimate** above $10^{21}\,\text{m}^{-3}$ (SPI/MGI), $+7.58\%$ peak ($+7.455\%$ mid / $+5.01\%$ avg) convexity bias everywhere (low-$n_e$ blow-up if `ne_SI_min < 1e18`); plus `nimp_bg(1)` & `dLrad_dNe` errors |
| **`CORE-002`** | [CORE-002](core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) | **Critical (T1)** | Open | All models (`303`, `333`, `500`, `600`, `750`, `bootstrap=.true.`) | **100% of bootstrap-current runs** (`bootstrap=.true.`) | [`30e08f1aab`](https://github.com/iterorganization/JOREK/commit/30e08f1aabcbefefe23a2554997b4ac8273003f9) (2015-03) / [`a2af348643`](https://github.com/iterorganization/JOREK/commit/a2af34864344469e05466ad1b8c6308961a4827a) (2024-02) | Violates $\nabla\cdot\mathbf{j}_\parallel = 0$: **$+40.9\%$ LFS / $+11.7\%$ avg** at $\epsilon=0.33$, **$+117.1\%$ LFS / $+59.4\%$ avg** at $\epsilon=0.65$; `abs(Jb-Jb_0)` kills counter-current bootstrap; `q_knots(1:2)=0` & SOL cliff overshoot; constant edge $\epsilon$; spline 0/1-index bug |
| **`CORE-003`** | [CORE-003](core_physics/CORE-003_deuterium_atomic_lowT_recomb_heating_and_scd.md) | **Critical (T1)** | Open | All neutral models (`model500`, `model600`, `model750`) | Detached/cold recombining plasma ($T_e < 0.2\,\text{eV}$ or `old_deuterium_atomic=.true.`) | [`b3011f7a52`](https://github.com/iterorganization/JOREK/commit/b3011f7a5251802a9b72dfe3fd61699393058fd7) (2025-04) / [`7e35756ce2`](https://github.com/iterorganization/JOREK/commit/7e35756ce2dca501fde03f43f7377cf1fdbc45f2) (2021-01) | Discontinuous **$+13.71\,\text{eV}$/recomb electron heating** below $0.2\,\text{eV}$ ($8.7\times$ jump) & at all $T_e$ in `old_deuterium_atomic`; inverse jump at `ne0 < rho_min`; $\sqrt{2}$ extra factor on `Srec_T`; `rec_rate_to_kinetic` `scd(1)` (**Latent**, 0 callers) |
| **`CORE-004`** | [CORE-004](core_physics/CORE-004_equilibrium_limiter_psibnd_2T_fb_and_jropes.md) | **High (T1)** | Open | All tokamak models (`equilibrium.f90`) | Positive-PF limiter equilibria; 2T analytical free-boundary; `n_jropes > 0` | Legacy / 2019–2024 | Limiter `psi_bnd` clamped to `0.d0` (inverts $\Delta\psi$ & collapses profiles); 2T `current_FB_fact` ignores `Ti/Te` ($\beta_p \to \beta_p/c$); `n_jropes` overwrites RHS & divides `0/0` |
| **`CORE-005`** | [CORE-005](core_physics/CORE-005_loop_voltage_bc_missing_2pi.md) | **Critical (T1)** | Open | `model600`, `model183` | `loop_voltage /= 0` (Ohmic ramps, VDEs, disruptions) | [`29f7a92e18`](https://github.com/iterorganization/JOREK/commit/29f7a92e18756d10744672de62250472e7de6654) (2024-02) / [`90415cdd`](https://github.com/iterorganization/JOREK/commit/90415cdd6c7495c3fd570e540e034fa078408ef9) (2026-05) | Missing `/ (2*PI)`: applied loop voltage is **$2\pi = 6.283\times$ too large** ($+528.3\%$) |
| **`CORE-006`** | [CORE-006](core_physics/CORE-006_resistivity_overwrite_product_rule_and_fmhd_emf.md) | **Critical (T1)** | Open | Tokamak models (Jacobian; `501`/`502` clean); **`model750` (RHS)** | **Default-on** `eta_coul_log_dep=.true.` (or `with_impurities=.true.`) in `model750` | [`7b97e1087d`](https://github.com/iterorganization/JOREK/commit/7b97e1087d5f0cf67edb5b25225c4b3889ccab91) (2023-07) / [`4432c7b6ea`](https://github.com/iterorganization/JOREK/commit/4432c7b6eafea90a95eaf1891af28a923d6239d5) (2023-11) / [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) | Overwrites `eta_T`/`deta_dT` before product rule ($Z_{\text{eff}}$ term amplified by extra `eta_coef`); `model750` induction RHS omits $\nabla_{\rho,\rho_{\text{imp}}}\eta \times \mathbf{B}$ |
| **`CORE-007`** | [CORE-007](core_physics/CORE-007_mod_poiss_perturbation_overwrite_amix_and_iharm1.md) | **Critical (T1)** | Open | All models (`mod_poiss`); 13 RMHD models (`i_harm=1`) | **Default:** 3D RMHD `n_tor>1` init & `n_tor=2, tauIC/=0`; opt-in `amix>0` with `n_order>=5`/`forceSDN`/`tauIC/=0` | Legacy | Perturbation solves overwritten instead of added & GS `amix` scales linear projections ($-25\text{–}100\%$ error); 13 RMHD models hardcode `i_harm=1` leaving $u_{n>0}\equiv 0$ |
| **`CORE-008`** | [CORE-008](core_physics/CORE-008_f_profile_fb_force_balance_xpoint_overwrite_and_neutral_dz.md) | **High (T1)** | Open | Full-MHD (`710–750`), neutral models (`500/600/712/750`), all tokamak (`equil_info`), `model333` | **Default:** X-point Full-MHD `F_profile`, `equil_info`; opt-in free-boundary Full-MHD, `n_order=3` neutrals, `D_perp(10)=1` | Legacy | Free-boundary Full-MHD $t=0$ radial shock (`current_FB_fact`); X-point `dF_dz` $-50\%$ overwrite; `neutral_density` spurious `prof1+` in $Z$-derivs; `equil_info` double-null/X-point; SOL anti-diffusion |
| **`CORE-009`** | [CORE-009](core_physics/CORE-009_equil_info_lcfs_mpi_split_inf_fmhd_divzero_and_xpoint.md) | **Critical (T1)** | Open | All models (`equil_info`); Full-MHD (`710–750`) | **Live Default** on multi-rank VDE restarts & X-point loss; Full-MHD `bench_without_plot` / binary restart | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | `ES%LCFS_is_lost` **MPI rank split** (rank 0 SOL `1.01` vs worker physical $\psi_N$) + guaranteed **`-Inf`/`SIGFPE`** in `LCFS_shape_parameters`; Full-MHD `psi_axis_init=0` divide-by-zero; `find_xpoint` OOB segfault & false `ifail=0` |
| **`CORE-010`** | [CORE-010](core_physics/CORE-010_jorek2_main_export_race_equilibrium_2t_z_and_kinetic_driver.md) | **Critical (T1)** | Open | All models (`jorek2_main`, `equilibrium`, `kinetic_main`, `profiles`) | **Live Default:** 100% of multi-rank fresh fixed-boundary runs & 2T equilibria; opt-in `REDO_LU`, `regrid_from_rz`, Full-MHD `psi_offset_freeb`, `kinetic_main+DIRECT_CONSTRUCTION` | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | Unguarded multi-rank `export_restart('jorek_equil_rz')` race with empty workers; `REDO_LU` **MPI deadlock**; 2T uninit/stale `Z` (`SIGFPE` in Full-MHD) & omitted Full-MHD `psi_offset_freeb`; `kinetic_main` segfault & $n_{\text{tor}}\times$ `pc%row_index` overflow; `constructProf` len=`1` |
| **`CORE-011`** | [CORE-011](core_physics/CORE-011_openadas_coronal_splinear_and_tools_bugs.md) | **High (T1)** | Open | Impurity/coronal/ADAS (`mod_openadas`, `mod_coronal`, `mod_interp_splinear`, `pellet_module`), `radiation_function_diagno`, latent tools | **Live Default (ADAS/SPI):** Missing `PRC`/`CCD` (`DEBUG=1`), $n_e > 10^{21}\,\text{m}^{-3}$ in `L2D2interp_grad`, Ar/Ne SPI `z_out`-only calls; latent `mod_coordinate_transforms`, `tools/mod_radiation`, `besselk_cpp` | [`e9a61209c`](https://github.com/iterorganization/JOREK/commit/e9a61209ccb5ddd7795419c48574515d3a4dd3ee) / [`d7527c89a`](https://github.com/iterorganization/JOREK/commit/d7527c89aec3bec00ae153edf83b97d266085e8f) / [`23ea9d5c1`](https://github.com/iterorganization/JOREK/commit/23ea9d5c1179de2e583f40476ddc560ec682bcee) | Unallocated `ubound(a%GRC,3)` abort; unclamped transverse extrapolation flips ADAS derivatives & `SL2Dinterp` upper-knot bug; `present(p_Ne_out)` uninit `z_Ne_out` & bypassed `Z_flag` clamping ($Z_{\text{eff}} < 0 / > Z$); `radiation_function_diagno` real subscript & $10^{10}\,\text{m}^{-3}$; latent `v_y` sign flip & `log` vs `log10` |

### 3. Full-MHD Tokamak Models (`full_mhd/`)

| Bug ID | Document | Severity | Status | Affected Models | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`FMHD-001`** | [FMHD-001](full_mhd/FMHD-001_model750_hyperresistivity_antidiffusion_sign.md) | **Critical (T1)** | Open | `model750` | Any run with `eta_num > 0` | `model750` port | `+ eta_num` **anti-diffusion** ($\gamma = +\eta_{\text{num}} k_\perp^4 > 0$): exponentially amplifies grid-scale magnetic noise |
| **`FMHD-002`** | [FMHD-002](full_mhd/FMHD-002_deuterium_ionization_27eV_and_recomb_sqrt2.md) | **Critical (T1)** | Open | `model712`, `model750` | `with_neutrals=.true.`, `use_adas=.false.` | `model712` / `model750` | `coef_ion_3 = 27.2 eV` divided by `Te0`: ionization **$1.22\times 10^6\times$ too small** at $1\,\text{eV}$, **$1348\times$** at $2\,\text{eV}$, **$22.3\times$** at $5\,\text{eV}$, **$5.51\times$** at $10\,\text{eV}$; $\sqrt{2}$ inflated recombination |
| **`FMHD-003`** | [FMHD-003](full_mhd/FMHD-003_model750_dTe0_corr_dT_zero_ne_jorek_and_frad_bg.md) | **Critical (T1)** | Open | `model750` (and `model712` Bug A) | `with_impurities=.true.` (1T or 2T) or `with_neutrals=.true.` | `model750` port | `dTe0_corr_dT = 0` in 2T erases impurity ionization latent heat (`1.0` doubles it in 1T); 1T `ne_JOREK` inflates Ar$^{8+}$ $Z_{\text{eff}}$ **$1.78\times$** ($1.68\times$ Spitzer); `frad_bg = 0` erases neutral radiation |
| **`FMHD-004`** | [FMHD-004](full_mhd/FMHD-004_diamagnetic_hall_neo_halved_tau_IC.md) | **Critical (T1)** | Open | `model711`, `model712`, `model750` | Any run with `tauIC /= 0` (diamagnetic, Hall, neoclassical) | [`9e36098ce`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280) (2020-02) | `tau_IC = tauIC` instead of `2*tauIC`: **halves ($0.50\times$) all diamagnetic, Hall, and neoclassical terms** |
| **`FMHD-005`** | [FMHD-005](full_mhd/FMHD-005_parallel_viscosity_broken_ibp_rigid_rotation_braking.md) | **Critical (T1)** | Open | **All Full-MHD (`model710`, `711`, `712`, `750`)** | Any run with `visco_par /= 0` | `model710`–`750` | Pulling `BR0, BZ0, Bp0` outside `Qvisc_*` breaks integration by parts: spurious braking torque $-\frac{2\mu}{R^2} u_\phi$ on stress-free rigid rotation |
| **`FMHD-006`** | [FMHD-006](full_mhd/FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md) | **Critical (T1)** | Open | `model710`–`750` (§1.3), `model712`, `model750` | `with_neutrals=.true.`, `use_vms=.true.`, `Mach1_openBC`, or `-DDIRECT_CONSTRUCTION` precond | [`6dfaebacf`](https://github.com/iterorganization/JOREK/commit/6dfaebacf607ab1f792b91b2cc95cc31a3ed4b6e) (2024-02) / `model710`–`750` | 3-component neutral anti-drag + wrong friction heating; 6-bug `model750` VMS cluster (OOB/missing $-\mathbf{J}\times\mathbf{B}$); repulsive `+zbig` open BC (`|G|>1` under CN); squared $d_s$; inverted `Bp0_R/Z`; `-DDIRECT_CONSTRUCTION` precond halving |
| **`FMHD-007`** | [FMHD-007](full_mhd/FMHD-007_model710_eq_aux_stack_overflow_elmpnn_and_ohmic_cap.md) | **Critical (T1)** | Open | `model710`, `711`, `712`, `750` | Opt-in `use_epf=.true.` (`710`), `eta_ohmic>1e-12` + 3D FFT (`710–750`), X-point `eta_ohmic>0` (`711/712`) | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | `model710` `eq_aux` stack overflow (`n_aux_var=12 > n_var=8`, corrupting next Gauss point `PI_RR..PI_RZ`) + absent `aux_nodes` deref; unreset `ELM_pnn` growing unboundedly (`710–750`); `711/712` **$3.16\times 10^{10}\times$** uncapped `eta_T_ohm` |
| **`FMHD-008`** | [FMHD-008](full_mhd/FMHD-008_fullmhd_centrifugal_ohmic_hall_eta_araz_and_bc_bugs.md) | **Critical (T1)** | Open | **All Full-MHD (`model710`, `711`, `712`, `750`)** | **Live Default** ($U_{\phi 0} \neq 0$); opt-in `eta_ARAZ_const`, `eta_ohmic`, `tauIC/=0`, `Mach1_openBC=.false.`, `bc_natural_open` | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | Centrifugal Jacobian `2*Up*Up0**2/R` (**sign flip** for $U_{\phi 0}<0$); `eta_ARAZ_const` drops toroidal curl; `JZ0_AR__p` `/R**2` (**$36\times$ ITER**); Hall 3D sign flip; strong-form Mach-1 **inflow reversal** & overwritten `index_node`; open-BC `bf_t` in wrong DOF columns |

### 4. Stellarator JOREK3D (`stellarator/`)

| Bug ID | Document | Severity | Status | Affected Models | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`STEL-001`** | [STEL-001](stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) | **Critical (T1)** | Open | `model183` (`mod_semianalytical.f90`) | **100% of `model183` `with_vpar=.true.` runs** (4/6 W7-A regtests) | [`bdded7fe41`](https://github.com/iterorganization/JOREK/commit/bdded7fe41b19cff09cdbfbb8392e8c20c6ea62c) (2020-01) | Missing parentheses around `addcode` drops $B_v^2$ from `vpar2` & `v2`: **$-82.1\%$** advection loss in W7-A, **$-83.2\%$** in W7-X, **$-96.0\%$** at $5\,\text{T}$, **$100\%$ mirror-force loss** |
| **`STEL-002`** | [STEL-002](stellarator/STEL-002_model180_open_bc_curlB_missing_Bp_over_R.md) | **Critical (T1)** | Open | `model180` ($\to$ `model183` via `S_j`) | `bc_natural_open=.true.` in `model180` (4/6 `model183` regtests; `init_current_prof`+`keep_current_prof`) | [`ac3790f1c1`](https://github.com/iterorganization/JOREK/commit/ac3790f1c18fb0ea31d7d987c41c9b47975c4a7d) (2021-07) | `j_gvec` omits `-Bp/BigR`: injects **$+0.94\,\text{MA/m}^2$ fake current** in W7-A pure vacuum permanently baked into `S_j`; ignores non-Dommaschk fields |
| **`STEL-003`** | [STEL-003](stellarator/STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md) | **Critical (T1)** | Open | `model183` (`mod_chi.f90`) | `bc_natural_open=.true.`, `use_domm=.false.`, Gears; opt-in `use_ext_field`, `nu_phi_source /= 0` | 2021–2026 | Flipped `Psi0_xy` sign; axisymmetric `dl` underestimates 3D W7-X sheath area by **$-17.4\%$ peak** ($-4.7\%$ total, up to $-35\%$); 3 `mod_chi` errors; unstable `nu_phi_source` (`|G|=3.0`); missing `delta_p` Gears scaling |

### 5. Kinetic Particles & RNG (`particles_and_rng/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`PART-001`** | [PART-001](particles_and_rng/PART-001_pcg32_jump_ahead_mpi_overlap.md) | **Med–High (T2)** *(High manual / Med default)* | **Fixed (PR #90)** | `tools/mod_pcg32*.f90` | Multi-MPI `pcg32_rng()`: cross-rank clones ONLY with `use_manual_random_seed=.true.`; default uses `xor_time_pid()` (within-rank reuse only) | [`11f59184c`](https://github.com/iterorganization/JOREK/commit/11f59184c0bfa4250548b8e43947c4490cc78e07) (2018-04) | Inverted `-delta` & missing `* n_dims`: **78.0%** scalar / **48.6%** 8D-vector clones on PR #90 manual-seed benchmark; exact clones for $P > d$ |
| **`PART-002`** | [PART-002](particles_and_rng/PART-002_vhs_neutral_collision_missing_sqrt.md) | **High (T1)** | Open | `particles/mod_neutral_collision.f90` | Kinetic neutral–neutral VHS elastic collisions | [`96b763947`](https://github.com/iterorganization/JOREK/commit/96b76394746d90e88cb2591e2d0c0495e13a08ca) (2024-12) | Missing `sqrt()` in `asin(RN(4))`: $\mathbb{E}[\cos\Theta] = -1/3$, $\sigma_M$ **$+33.3\%$** ($D_{nn}$ $-25\%$), $\sigma_\mu$ **$-20.0\%$** ($\eta_{nn}$ $+25\%$) |
| **`PART-003`** | [PART-003](particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) | **High (T1)** *(Critical near threshold)* | Open | `particles/mod_particle_wall_interaction.f90` | `"fluid sputter"` / wall projection with D (`-2`) or T (`-3`); note `-1` is electron | [`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3) (2025-02) | `min(abs(fluid_Z),4)` sets $q=2$ for D ($E_{\text{imp}}$ **$+60\%$**) & $q=3$ for T (**$+120\%$**); $10\text{–}100\times$ W sputtering error near threshold |
| **`PART-004`** | [PART-004](particles_and_rng/PART-004_sample_discrete_bin1_and_q_coronal_indexing.md) | **Low–Med (Latent, T3)** | Open | `tools/mod_sampling.f90`, `mod_initialiser_functions.f90` | **Latent:** 0 callers pass `cor` (`q_coronal` unreachable; `sample_discrete` unused in production) | [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10) | Bin 1 unreachable + 0/1-index mismatch + missing `* central_density`: shifts $q$ up by $+1/+2$, produces impossible $q = Z+1$ if invoked |
| **`PART-005`** | [PART-005](particles_and_rng/PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md) | **Med–High (T2)** | Open | `particles/` (evolution, HB fields, relativistic pushers) | Diagnostic slot 7 `imp_P_rad`, HB fields, relativistic GC restarts/pushers | 2020–2025 | `imp_P_rad` off by $1/\Delta t$ (**diagnostic only** — MHD cooling clean); HB `P_ttime` transposed; `tmp_name` `End of record` abort; missing `EL_CHG` (dead); `int(p)` vs `int(q)` |
| **`PART-006`** | [PART-006](particles_and_rng/PART-006_homma_sign_folding_and_takizuka_abe_collisions.md) | **Critical (T1)** | Open | `particles/mod_collisions.f90` | **100% of Homma binary Coulomb collisions**; Takizuka–Abe collisions | [`b173b5757a`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) (2025-03) | Homma `sign(2*sqrt(R)-1, alpha)` folds backward hemisphere ($\mathbb{E}[\mu]=1/2$ vs $1/3$, **$+48\text{–}96\%$ bias vs intended clipped dist**); TA `tan(u*pi/2)` **$-25\%$** scattering & **$9\times$ energy violation** at $v_\perp < 10^{-14}, v_3 < 0$ |
| **`PART-007`** | [PART-007](particles_and_rng/PART-007_eckstein_sputtering_energy_missing_div_Y_and_wall_bugs.md) | **Critical (T1)** | Open | `particles/mod_particle_wall_interaction.f90` | **100% of default Eckstein sputtered-particle spawns** & fluid sputtering | [`88f871fd0a`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020) / [`711d20d35a`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3) (2025-02) | `E = Y_E * E` missing `/ Y`: sputtered W at $250\,\text{eV}$ D is **$42{,}735\times$ too cold** ($207\times$ too slow); `T_e` vs `T_i` in `fluid_sputtering_yield`; $\sqrt{m_{\text{ion}}/m_0}$ scaling bug; `0/0` NaNs & `[1,3]`/`[2,4]` axis swap |
| **`PART-008`** | [PART-008](particles_and_rng/PART-008_coupled_projection_filter_and_rep_epf_overcounting.md) | **Critical (T1)** | Open | `mod_particle_evolution.f90` (Live), `mod_coupled_projection.f90` (Stel opt-in), `mod_projection_functions.f90` (Dead), `mod_radiation.f90` (Ex.) | **Live:** `rep`/`epf` $M>1$, CX `n_e/T_e`; **Stel opt-in:** `filter_par`/`apply_dirichlet_proj`; **Dead/Ex.:** legacy projectors | 2019–2025 | `rep`/`epf` feedback over-counted by $M\times$ (live); stellarator `filter_par` damps field-aligned modes $\propto n^4$ (tokamaks clean); live CX `n_e/T_e`; dead `mod_projection_functions` (6 bugs) & example `mod_radiation` ($10^{20}\times$) |
| **`PART-009`** | [PART-009](particles_and_rng/PART-009_kinetic_gc_conversion_missing_1_over_R_and_pusher_bugs.md) | **Critical (T1)** | Open | `mod_boris.f90`, `mod_pusher_tools.f90`, `mod_gc_relativistic.f90` (Live); `mod_gc_variational.f90`, `mod_fields.f90` (Ex.); `mod_kinetic_relativistic.f90` (Latent) | **Live:** ALL 6 kinetic $\leftrightarrow$ GC conversions & rel. GC; **Ex.:** `orbits_3d.f90` (`calc_Qin`, `push_gc_rk4`) | 2019–2025 | All 6 kinetic$\leftrightarrow$GC conversions missing $1/R$ (**$6.2\times$ in ITER**, live); rel. GC drops `weight`/uninit OOB (live); `calc_Qin` & `push_gc_rk4` (example-only); `mod_kinetic_relativistic` OOB (latent) |
| **`PART-010`** | [PART-010](particles_and_rng/PART-010_stellarator_reversed_E_es_and_mod_fields_bugs.md) | **Critical (T1)** | Open | `particles/mod_fields.f90`, `mod_fields_linear.f90` | **Live Default** in `STELLARATOR_MODEL` (`model180/183`); CX `calc_vvector`; Full-MHD; `stop_at_end=.false.` | Stellarator port | Reversed stellarator $\mathbf{E}_{\text{es}}$ (**$200\%$ $\mathbf{v}_{E\times B}$ reversal** & **$2\times$ spurious $E_\parallel$**); hardcoded `[1,2,7]` in `calc_vvector`; uninit Full-MHD `psi`/`U`; $N\times$ $E_\phi$ blow-up |
| **`PART-011`** | [PART-011](particles_and_rng/PART-011_group_config_misindexing_restart_wipe_and_puffing_mass_loss.md) | **Critical (T1)** | Open | `mod_particle_sim`, `kinetic_main`, `mod_particle_allocation`, `mod_coupling_settings`, `mod_particle_io`, `mod_particle_puffing` | **Live Production:** Non-sequential `part_groups_in_use`, resize restart, MPI puffing, manual RNG seed, default `nout_particles` | Multi-group refactor | 4-file `part_group_configs(i)` mis-indexing (wrong element ADAS/type); resize restart **wipes 100% of particles**; MPI puffing **$-84.4\%$ mass loss**; identical MPI RNG streams & skipped interim checkpoint |
| **`PART-012`** | [PART-012](particles_and_rng/PART-012_initializer_pdf_inversion_maxwell_hang_and_recomb_energy.md) | **Critical (T1)** | Open | `mod_spatial_pdf`, `mod_initialiser_functions`, `mod_integrate_recomb`, `mod_particle_recomb` | **Live Production:** `init_pdf='current'` ($j_\phi<0$), `init_function='maxwell'`/`'re_gaussian'`, `use_kin_recombination=.true.` | Particle init / recomb | `current_pdf` gives `f=0` at axis & `1.0` in vacuum; `maxwell_phiplanes` uninit tail / `particle_gc` / hang; broken `include_vpar` ($\sim 10^6 B$); recomb **$-33\text{–}67\%$ energy** & factorial crash |
| **`PART-013`** | [PART-013](particles_and_rng/PART-013_wall_collision_grazing_drops_and_particle_diag_bugs.md) | **Critical (T1)** | Open | `mod_wall_collision`, `mod_output_file_routines`, `mod_particle_diagnostics`, `mod_uncoupled_projection`, `mod_neutral_density`, `mod_particle_conservation` | **Live Production:** 3D walls, rel. conservation, GC diagnostics, tokamak uncoupled projections, multi-group runs | 3D wall / diag | Unnormalized `epsilon=1e-6` [$\text{m}^2$] drops grazing wall hits + pointer UB; rel. energy **$+511\,\text{keV}$/e$^-$** ($11.2\times$ at $50\,\text{keV}$); GC $P_\phi$ use-before-assign + signed `mu`; `do_zonal` overflow; $2\times$/$92\times$ multi-group errors |

### 6. Gas & Pellet Injection Sources (`sources_and_injection/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`SRC-001`** | [SRC-001](sources_and_injection/SRC-001_asdex_mgi_valve_exponential_formula.md) | **High (T1)** | Open | `mod_injection_source.f90`, `mod_neutral_source.f90` | `ASDEX_MGI = .true.` (JET MGI unaffected; `model401` unaffected) | [`08043628c`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd) (2015-03) | `exp(-dt_open/(2*gam))` instead of `exp(-dt_open*gam/2)`: **$+18.8\text{–}72.5\%$** active rate jump (Ar/Ne/D2) & **$+15.8\text{–}42.0\%$** extra mass ($+116.2\%$ hypothetical $k=1.4$) |
| **`SRC-002`** | [SRC-002](sources_and_injection/SRC-002_spi_rotation_sign_and_pellet_phi_mutation.md) | **High (T1)** | Open | `models/pellet_module.f90` | Toroidally inclined SPI (`spi_Vel_RxZref /= 0`); combined `use_pellet` + MGI/SPI (`model501`/`502` clean for Bug B) | [`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5) (2019-08) / [`0a65531be`](https://github.com/iterorganization/JOREK/commit/0a65531be458b097af976b7ca0c248a3660144f3) (2020-04) | `- cos` inverts toroidal shard velocity (`-V_RxZref`) & distorts cone speeds ($-40\%$ to $+28\%$); `pellet_source2` mutates caller `phi` |
| **`SRC-003`** | [SRC-003](sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) | **Critical (T1)** | Open | `models/pellet_module.f90`, `mod_source_shape.f90`, `diagnostics/mod_integrals3D.f90` | **Live Opt-In:** `using_spi=.true.`, multi-injector `spi_tor_rot`, 2T `use_pellet=.true.`, unwrapped `spi_phi` | SPI / 2T pellet | Explicit-Euler radius creates **$+6.8\text{–}330\%$ excess SPI mass** ($4.3\times$ at $10\,\text{keV}$); multi-injector `spi_tor_rot` reverses $v_R$ by $180^\circ$; 2T uninit `T0_corr` $\to$ infinite pellet mass; seam truncation |
| **`SRC-004`** | [SRC-004](sources_and_injection/SRC-004_d2_mgi_50pct_mass_loss_and_neutral_source_bugs.md) | **Critical (T1)** | Open | `models/mod_injection_source.f90`, `models/mod_neutral_source.f90` | **Live Opt-In:** `JET_MGI` / `ASDEX_MGI` with $\text{D}_2$ (`mol_atom=2`), non-SPI `drift_distance /= 0` | [`c445e08a52`](https://github.com/iterorganization/JOREK/commit/c445e08a52130a84ea5fdbbfe176d70f294c6945) / [`3e6ab4e32f`](https://github.com/iterorganization/JOREK/commit/3e6ab4e32f3adb0237bd257ba1897ae6e60bffe5) | Unused `mol_atom=2` causes **exact $-50\%$ $\text{D}_2$ MGI mass loss**; `mod_neutral_source` `ASDEX_MGI` uses Neon `mnum=20.2` (**$2.11\times$ too slow**) & $-50\%$ mass; wrong `L_tube/(3*c0)` shift; uninit `spi_vol_tmp_drift` |
| **`SRC-005`** | [SRC-005](sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) | **Critical (T1)** | Open | **18 JOREK models** (`001`, `180`, `183`, `199`, `303`, `305`–`307`, `333`, `401`, `500`–`502`, `600`, `710`–`712`, `750`) | **Live Default** in every `UPPER_XPOINT` and `DOUBLE_NULL` equilibrium | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | `mod_sources.f90` omits `Z > Z_xpoint(2)` upper-PFR mirroring: injects **~100% core heat & particle sources** into the upper divertor PFR (**$20.1\times$** at $\psi_n=0.85$, **$403\times$** at $\psi_n=0.70$) |

### 7. FEM Core, Vacuum/Free-Boundary, & Diagnostics (`fem_vacuum_and_diagnostics/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`FEM-001`** | [FEM-001](fem_vacuum_and_diagnostics/FEM-001_interp_derivatives_and_stellarator_open_bc.md) | **High (T1)** | Open | `elements/mod_interp.f90`, `basis_at_gaussian.f90`, `model183`, `mod_interp_splinear.f90` | Stellarator (`n_coord_tor > 1`), `model183` open BC; `L2D2interp_grad` **Latent** (0 callers) | 2021–2024 | Negated `dHZ_coord` & `ddHZ`; `R_tphi/Z_tphi` wrong derivative (`H_s`); uninit `HZ_coord_pp(1,k)`; `model183` `/BigR` ($5.5\times$ in W7-X); latent `L2D2interp_grad` returns `0` |
| **`FEM-002`** | [FEM-002](fem_vacuum_and_diagnostics/FEM-002_exchange_indices_bijection_find_rz_nearby_and_grid_bugs.md) | **Critical (T1)** | Open | `mod_exchange_indices`, `mod_find_rz_nearby`, `mod_interp`, `mod_eqdsk_tools`, `finish_grid`, `find_theta_psi`, `refinement/` (Latent) | **Live Opt-In:** `freeboundary=.true., n_mpi>1`, axis crossings, `interp_PRZ_2`, EQDSK `mod(nr,5)/=4`, quintic/wall grids | Legacy / Grid utils | Duplicate/missing matrix DOFs in free-boundary MPI; axis-crossing clobber/particle deletion; inverted `ddHZ`/`R_tphi`; EQDSK heap overflow; `ifort` `logical`-to-`int` & quintic OOB; latent AMR bugs |
| **`FEM-003`** | [FEM-003](fem_vacuum_and_diagnostics/FEM-003_biquintic_c2_continuity_mach1_h1ss_and_hz_coord_pp.md) | **Critical (T1)** | Open | `mod_grid_conversions`, `mod_fix_axis_nodes`, **12 models** (`mod_boundary_conditions.f90`) | **Live Default** in all bi-quintic (`n_order >= 5`) non-uniform / `fix_axis_nodes` / open-field-line runs | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | Hardcoded `size(5:6)=1` breaks $C^2$/$G^2$ continuity (**$4\times$ jump** at 2:1 mesh step); `fix_axis_nodes` leaves DOFs `6..9` unpenalized (singular matrix); 12-model Mach-1 uses `H1_ss(1,2)=0` instead of `H1_ss(1,3)=20` |
| **`FEM-004`** | [FEM-004](fem_vacuum_and_diagnostics/FEM-004_rz_minmax_root_and_element_rtree_bugs.md) | **Critical (T1)** | Open | **All tokamak & stellarator models** (`RZ_minmax`, `root.f90`, `mod_element_rtree`) | **Live Default:** Any bowed quadratic or S-shaped cubic element edge; all `STELLARATOR_MODEL` 3D R-tree builds/queries | [`9716283f5`](https://github.com/iterorganization/JOREK/commit/9716283f56ad852086c3ea5fa0891e4d852f7d25) / [`b2344a8a2`](https://github.com/iterorganization/JOREK/commit/b2344a8a26a0d9aa0785918ba827801b54b61b71) / [`beae9eeab`](https://github.com/iterorganization/JOREK/commit/beae9eeabb6c2d5656cdbfd99342182c359f4c29) | `RZ_minmax` drops 2nd S-cubic extremum (`0.0` vs `+0.3849`) & `root.f90` drops **every** `A=0` quadratic curved-edge bulge (`ifail=99` R-tree misses); `RZP_minmax` **`intent(out) phi`** (`sNaN`/UB); `solve_newton_2d` clamp-after-copy; `nearby_elements` `phi=0` & unwrapped query `phi` |
| **`VAC-001`** | [VAC-001](fem_vacuum_and_diagnostics/VAC-001_ideal_wall_segfault_and_pf_coil_clamp.md) | **Critical (T1)** | Open | `vacuum/vacuum_response.f90`, `vacuum.f90`, `mod_vacuum_fields.f90` | PF coil hitting `I_coils_max`; free-boundary ideal wall (`resistive_wall=.false.`) | 2020 / 2024 | PF clamp gives $s I_{\max} - \delta$ (sign flip & $> I_{\max}$); ideal-wall guaranteed SIGSEGV; MPI width mismatches (`:432`, `:402`); triangle indexing |
| **`VAC-002`** | [VAC-002](fem_vacuum_and_diagnostics/VAC-002_vacuum_matmul_mpi_row_offset.md) | **Low (Latent, T3)** | **Branched** ([`0c40b14c9`](https://github.com/moulin1024/JOREK/commit/0c40b14c945f764e3f4ac41d632b7ceb815a20e1)) | `vacuum/vacuum_response.f90` | **Latent:** both callers (`L2965, L2977`) always have `M == N` | [`b81bfc10b3`](https://github.com/iterorganization/JOREK/commit/b81bfc10b3b98f7e6ff49829c7be0342c78016e5) (2017-11) | Wrong row offset `my_id*mat2%step` vs `mat1%step`: OOB write ($N>M$) or row overlap + zeroed tail ($M>N$) if ever called non-square |
| **`VAC-003`** | [VAC-003](fem_vacuum_and_diagnostics/VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) | **Critical (T1)** | Open | `vacuum_response.f90` (Prod), `mod_vacuum_fields.f90` & `mod_plasma_response.f90` (Postproc/Latent), `jorek2_main.f90` | **Prod:** resistive-wall variable-$\Delta t$/Gears & `sr%i_tor`; **Postproc:** `jz=0`, `n_period > 1`; **Latent:** `my_id=0` (`jorek2_IDS` aborts on `n_mpi>1`) | 2016–2025 | Step-$n$ `tstep`/`Y_coils0` used for step $n-1$; compacted `sr%i_tor` couples JOREK $n=2$ to STARWALL $n=1$; postproc `jz=0` cuts RMP $B_R$ by **$50\text{–}80\%$** & `n_period` aliasing |
| **`DIAG-001`** | [DIAG-001](fem_vacuum_and_diagnostics/DIAG-001_new_diag_curvature_machpol_and_integrals3D.md) | **High (Diag)** | Open | `diagnostics/new_diag/`, `mod_integrals3D`, `mod_energy3D`, `domains.f90` | Postprocessing `curvat_*`, `Mach_pol`, OpenMP 3D integrals, stellarator `energy3d`, upper X-point | 2011–2021 | `B_R`/`B_Z` dimensionally wrong (corrupts curvature); `Mach_pol` always `0` (before `Vtheta`); 8 missing OMP reductions; loop var `i=5` in `get_chi` |
| **`DIAG-002`** | [DIAG-002](fem_vacuum_and_diagnostics/DIAG-002_live_integrals3d_2t_nperiod_energy_oob_and_fmhd_q.md) | **Critical (T1)** | Open | **LIVE:** `diagnostics/integrals_3D.f90`, `energy.f90`, `determine_q_profile.f90` | **Live Default** during `jorek2_main` in 2T, `n_period>1`, `with_rho=.false.`/`model001–004`, & Full-MHD runs | Legacy | 2T drops $T_e$ (**$2\times$ thermal**, $2.83\times$ Ohmic, $3.12\times$ pellet) & omits `n_period` on Volume/live pellet/neutrals; `energy.f90` `eq_g(5)` OOB / temp-as-density; Full-MHD $q$ drops perturbed $B_\phi$ |
| **`DIAG-003`** | [DIAG-003](fem_vacuum_and_diagnostics/DIAG-003_diagno_missing_mpi_rank_powers_postproc_and_integrals.md) | **Critical (Diag)** | Open | **Postproc (`make most`):** `jorek2_diagno[_spi]`, `jorek2_powers`, `jorek2_postproc`, `integrals.f90` | `n_mpi>1` in `jorek2_diagno[_spi]`; any `jorek2_powers`; `jorek2_postproc` `spi_state`/`int2d`/`gourdon`/`for time`/`RHS_terms_vtk` | Legacy | Missing `MPI_COMM_RANK` replicates inner $1/N_{\text{MPI}}$ core $N_{\text{MPI}}\times$; `jorek2_powers` **$+50\%$ kinetic**, missing `* normal`, **$+66.7\%$ wetted area**; `spi_state` `phi_av/10^22` & stale SOL sources |
| **`DIAG-004`** | [DIAG-004](fem_vacuum_and_diagnostics/DIAG-004_vtk_3d_helicity_flip_solcurrent_spitzer_and_q_tracers.md) | **Critical (Diag)** | Open | **Postproc:** `jorek2vtk[_3d]`, `mod_poloidal_currents`, `jorek2_SOLcurrent`, `q_fmhd`, `q_stel`, `jorek2_poincare`, `jorek2_fast_camera`, `CARIDDI_wall_curr` | Running flagship VTK, SOL-current, safety-factor, or fast-camera postprocessors | Legacy | `Ionis_Jm-3` **$4.83\times 10^{22}$**, stale `BigR` Joule, `Vsound/Btot`, `Jpol` $7\times$; `vtk_3d` uninit `HZ_p` & **flipped helicity ($q\to -q$)**; `SOLcurrent` **$1.96\times$ Spitzer**; `q_fmhd` $\Delta q=\pm 1$; inverted $0.5$ fast camera |
| **`DIAG-005`** | [DIAG-005](fem_vacuum_and_diagnostics/DIAG-005_imas_ids_filename_psi_sign_and_species_bugs.md) | **High (IMAS)** | Open | **Utility/IMAS:** `communication/IMAS/jorek2_IDS.f90`, `mod_jorek2IMAS.f90` | IMAS IDS export (`rad_only_projections_h5`, equilibrium/wall/vacuum IDSs, `index_main_imp>1`) | IMAS port | `projections00001.h5.h5` guaranteed abort & constant `time_SI`; missing `fact_psi=-2*pi` & inverted `critical_type`; flipped vacuum sine handedness; `ion(2)` double-allocation |
| **`DIAG-006`** | [DIAG-006](fem_vacuum_and_diagnostics/DIAG-006_live_boundary_orientation_limiter_and_find_strike.md) | **Critical (T1)** | Open | **LIVE:** `find_limiter`, `boundary_check`, `mod_boundary`, `mod_vacuum_fields`, `equil_info`/`find_strike` | **Live Default:** Every tokamak run with side-3/4 wall elements, `reverse_elem`, or `equil_info`; free-boundary `boundary_check`/`mod_vacuum_fields` | [`f753c1fa5`](https://github.com/iterorganization/JOREK/commit/f753c1fa51d78abfa45b4d8c7e1f8b259a064c9e) / [`e54ef2aed`](https://github.com/iterorganization/JOREK/commit/e54ef2aedc0944cef96b3f3731f42acd0da14acc) / [`5a3950758`](https://github.com/iterorganization/JOREK/commit/5a3950758598c32395c7f0e2018384f6f25ef6e9) | **Mirror-inverted `(s,t)` on sides 3 & 4** (`u` vs `1-u`) in `find_limiter`, `boundary_check`, & `get_st_on_bnd`; `mod_vacuum_fields` wrong `i_bas` direction; `reverse_elem` wipes `%element/%side`; `find_strike` 3-vs-2 ABI mismatch & unbounded `R_strike(99)` OOB |
| **`DIAG-007`** | [DIAG-007](fem_vacuum_and_diagnostics/DIAG-007_divertor_strikes_ordered_target2vtk_and_wallload.md) | **Critical (Diag)** | Open | **Postproc:** `jorek2_strikes_ordered`, `jorek2_target2vtk`, `util/plot_wallload.py`, `divertor_desc` | Unconditional on every divertor target heat-load / strike-point / kinetic wall-load postprocessing run | [`4a56a8f3c`](https://github.com/iterorganization/JOREK/commit/4a56a8f3c0146bce21dcf751741a3e8c79fe04f5) / [`d43eac029`](https://github.com/iterorganization/JOREK/commit/d43eac02930acab090bcad8d03f9dee5ce92563a) / [`61c11c6ca`](https://github.com/iterorganization/JOREK/commit/61c11c6ca2d2534d7a265aeaad8150da1b899ba6) | `strikes_ordered` **guaranteed segfault** + **identically zero `heat_flux.dat`** + `INTEGER`/`real*4` MPI overflows; `target2vtk` **inverted `nV3.n` sign on `s=const`**, phase/`n_period` aliasing, $1.5\times$ `nvT_gam`, 2T/corner/`xtime` OOB; `plot_wallload.py` **overwrites `eload` with `iangle`**; `divertor_desc` `return` aborts multi-part search |
| **`DIAG-008`** | [DIAG-008](fem_vacuum_and_diagnostics/DIAG-008_fieldline_connection_postprocessors_bugs.md) | **Critical (Diag)** | Open | **Postproc (`make most`):** `jorek2_connection2`, `jorek2_connection_flux_aligned`, `jorek2_connection_stan`, `jorek2_connection_fmhd` | Unconditional on every field-line connection-length postprocessor run | [`3d289048f`](https://github.com/iterorganization/JOREK/commit/3d289048fcc1383199c7e1adbf4ca07a25c96412) / [`c4a86d563`](https://github.com/iterorganization/JOREK/commit/c4a86d563dc88a183e691cda61c99391fc5f1934) | `connection2` **fatal uninit `Zjac` divide-by-zero (`Inf`/`NaN`)** on every RMHD step + 2× `real*4` MPI & strike OOB + missing `dl2` cross-term; `flux_aligned` `i_elm=0` OOB + `i_var_n=1`; `stan` `n_mpi=1` skips **50% core**; `fmhd` populates **empty R-tree before `import_restart`** & phase-lagged RK2 |
| **`DIAG-009`** | [DIAG-009](fem_vacuum_and_diagnostics/DIAG-009_gauss_vorticity_and_wall_forces_postprocessors.md) | **High (Diag)** | Open | **Postproc (`make most`):** `jorek2vtk_GaussVortTerms`, `jorek2_wall_forces` | Every run of `jorek2vtk_GaussVortTerms`; missing restart step in `jorek2_wall_forces` | [`5315df05c`](https://github.com/iterorganization/JOREK/commit/5315df05c398446e46048cf4349ed392400ae6a0) / [`e799cfe4f`](https://github.com/iterorganization/JOREK/commit/e799cfe4f98172a26084bf7a7092ed08792a6287) | Triple heap OOB (`element_neighbours(3,:)` on side 4, `j<=0` at `i=1`), hardcoded `n_var=7`, broken `visco_num_W_2`, **$3\times$ error** in `rot_Vstar_2`, wrong `dS/dpsi` in `Source_term_2`; `wall_forces` `rst_file_ind_fmt(-1)` OOB crash |

### 8. Solvers & Time-Stepping (`solvers_and_timestepping/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`SOLV-001`** | [SOLV-001](solvers_and_timestepping/SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md) | **Critical (T1)** | Open | `mod_newton_solver.f90`, `mod_strumpack.f90`, `convert2csr.cpp`, `ptx.cpp`, `mod_import_restart.f90`, `mod_jorek_timestepping.f90` | Opt-in `use_newton=.true.` (3 regtests); STRUMPACK (`!USEMKL`, `spss%projection`+`n_mpi>1`, `USEMKL+INTSIZE64`); PaStiX 6; Gears restart/step-1 | 2018–2025 | Broken Newton frozen linear residual & `L89` `deltas` overwrite; STRUMPACK 1-based `row_ptr` + `a_mat%ng=n_d` MKL bug + unsorted BCOO (`eql` latent); PaStiX 6 stack `spm2` + `spmExit` on Fortran `c_loc`; Gears **$4\text{–}34\times$ jump** & $-\frac{1}{2}h$ lag |
| **`SOLV-002`** | [SOLV-002](solvers_and_timestepping/SOLV-002_mpi_broadcast_bss_overflow_restart_xpoint_and_intsize64.md) | **Critical (T1)** | Open | `broadcast_phys.f90`, `mod_import_restart.f90`, `mod_export_restart.f90`, `matrix_split_reduce.f90`, `matrix_split_bcast.f90` | **Live Default:** EVERY multi-rank MPI run (`proj_collection_period`) & EVERY HDF5 restart (`R/Z/psi_xpoint_t`); opt-in `JECCD`, binary/v2 restart, `INTSIZE64` `nnz>2^31-1` | MPI / Restart | **156-byte `.bss` MPI unpack overflow** on every multi-rank run + 20/180-byte `kin_bg_coll_type` truncation; 2nd X-point history wiped to 0 on HDF5 restart; `t_energies2/3/4` self-copy; 32-bit `INTSIZE64` negative-offset heap corruption |
| **`SOLV-003`** | [SOLV-003](solvers_and_timestepping/SOLV-003_mumps_uninit_precond_row_factor_and_num_rhon_crash.md) | **High (T1)** | Open | `solvers/mod_mumps.f90`, `mod_preconditioner.f90`, `derive_num_profiles.f90`, `broadcast_num_profiles.f90` | **Live Opt-In:** `use_mumps=.true.`, `autodistribute_modes=.false.`, `rhon_file /= 'none'` | Solvers / Profiles | `mmss%mumps_ordering`/`use_BLR_compression`/`epsilon_BLR` never initialized (random BLR/ordering); `pc%row_factor` overwritten by last family; guaranteed crash on `rhon_file /= 'none'` |
| **`SOLV-004`** | [SOLV-004](solvers_and_timestepping/SOLV-004_construct_matrix_keep_n0_treat_axis_and_direct_const.md) | **Critical (T1)** | Open | `matrix/construct_matrix_mod.f90`, `mod_direct_construction.f90`, `models/mod_poiss.f90`, `communication/update_values.f90` | **Live Opt-In:** `keep_n0_const` + `DIRECT_CONSTRUCTION`/`JECCD`, `treat_axis`, free-boundary `DIRECT_CONSTRUCTION` | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | `keep_n0_const` overwrites all $n>0$ cosine diagonals with `1e15` & mis-slices `#ifdef JECCD`; `treat_axis` `i_harm(i)` heap overflow; free-boundary `DIRECT_CONSTRUCTION` null-ptr segfault; singular free-boundary `treat_axis` GS; compounded $P(m)\cdots P(1)$ in `update_values` |
| **`SOLV-005`** | [SOLV-005](solvers_and_timestepping/SOLV-005_convert2csr_mkl_intsize64_pastix_coicsr_and_block_csr.md) | **Critical (T1)** | Open | `mod_pastix.f90`, `convert2csr.cpp`, `global_distributed_matrix.f90`, `sorting_module.f90`, `datatypes/mod_sparse_matrix.f90` | **Live Opt-In:** PaStiX 6 (`local nnz < ng+1` or `USEMKL+INTSIZE64`), `-DINTSIZE64` `nnz>2^31-1`, `block_size=1`, `use_newton` | [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e) | PaStiX `coicsr` heap overflow (`ng` vs `n_d`) & `USEMKL+INTSIZE64` equilibrium CSC corruption; `convert2csr` OOB/ABI; 5-file 32-bit `INTSIZE64` negative-index truncation; BCSR `B=1` OOB; `type_SP_MATRIX` `iblockptr` leak & aliased pointers |
| **`SOLV-006`** | [SOLV-006](solvers_and_timestepping/SOLV-006_gmres2_false_abort_scaling_deadlock_int64_and_pastix6.md) | **Critical (T1)** | Open | **All 3D models (`n_tor > 1`):** `solvers/mod_gmres2.f90`, `solvers/mod_sparse.f90` | **Live Default** on every 3D iterative solve; `USE_PASTIX6` build without `USE_PASTIX` | [`496598bc9`](https://github.com/iterorganization/JOREK/commit/496598bc9e1f87cd6c4af3462029accea15cdb57) (2026-06) | Unset `iter_gmres` on `totit=0`/restart exits **falsely aborts converged runs** + `0/0=NaN`; `||r0||` scaling + happy-breakdown `1/0`; missing MPI exit consensus **deadlock**; `INTSIZE64` kind mismatch + 32-bit `V` overflow; `USE_PASTIX6` silently disables preconditioning (`row_factor * I`) |
| **`SOLV-007`** | [SOLV-007](solvers_and_timestepping/SOLV-007_strumpack_abi_matv_int64_bicgstab_and_latent_solvers.md) | **Critical (T1)** | Open | `solvers/spk.cpp`, `numerics/mod_matv.f90`, `mod_bicgstab.f90`, `mod_newton_methods.f90`, latent solvers | **Live Default (`STRUMPACK`/`INTSIZE64`):** `spk_delete_factors`, `bcsr_matv`; opt-in `USE_BICGSTAB`, `find_flux_surfaces`; latent `real2complex`/`wsmp`/`dpackgmres` | [`66fba8d95`](https://github.com/iterorganization/JOREK/commit/66fba8d9562abe6f8e12e70a98d1905b069d6445) / [`6cc45f9cb`](https://github.com/iterorganization/JOREK/commit/6cc45f9cb4f89f7708800b4e6eb459646bd69dad) / [`8553e90db`](https://github.com/iterorganization/JOREK/commit/8553e90dbced3b3e5db2cf892192d3e41c41546a) | `spk_delete_factors` `<double,int>` **C++ ABI corruption** under `INTSIZE64` + dead STRUMPACK`<7` fallback + `Cblacs_exit(1)`; `mod_matv` 32-bit `iA_start` negative overflow (`-2.15e9`); `BiCGStab` `0/0=NaN`, silent breakdown acceptance, & `USE_PASTIX6`; `st_found(3)` OOB; latent `CMPLX` `float32` truncation |

### 9. Tools, Grid & Numerical Utilities (`tools_and_numerics/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| ~~`NUM-001`~~ | ~~[NUM-001](fixed/NUM-001_runge_kutta_adaptive_integrator.md)~~ | ~~Med (Latent, T3)~~ | **Fixed (PR #87, [`d6cc9d885`](https://github.com/iterorganization/JOREK/commit/d6cc9d88504a2f725843f5a8a33308f39f214153))** — *Archived in `fixed/`* | ~~`tools/mod_runge_kutta.f90`~~ | ~~Latent utility (0 active callers): adaptive Cash-Karp RK4(5)~~ | ~~2020-02~~ | ~~Stage index typo `n_stages+1` (`-38.7%` $\mathcal{O}(h)$ error), shrinking `dt`, uninitialized `solution`~~ |
| **`NUM-002`** | [NUM-002](tools_and_numerics/NUM-002_quicksort_two_element_array.md) | **Low (Diag, T3)** | **Branched** ([`3f382f341`](https://github.com/moulin1024/JOREK/commit/3f382f341b7a3a14a3e4fd42cf509ad200f97470)) | `tools/mod_quicksort.f90` | Diagnostic-only (`mod_event.f90:571` with 2 ranks) on any 2-element array | [`390fd57e20`](https://github.com/iterorganization/JOREK/commit/390fd57e202066673958858323d1a5f8f577b2aa) (2018-04) | Off-by-one guard `j - i > 1` skips sorting all 2-element arrays (`[2, 1]` remains unsorted) |
| **`NUM-003`** | [NUM-003](tools_and_numerics/NUM-003_2d_bilinear_interpolation_soft_and_l2dinterp.md) | **Medium (T2)** | **Branched** ([`ec5d83344`](https://github.com/moulin1024/JOREK/commit/ec5d833444a06a67247f6306831dd58dee65578f)) | `generate_particle_restart_from_SOFT.f90`, `tools/mod_interp_splinear.f90` | Standalone SOFT runaway-electron utility; out-of-domain `L2Dinterp` (`ty-y` dropped: not a bug on monotone grids) | 2018-05 / 2023-04 | Swapped off-diagonal bilinear corners locally transpose $f(x,y) \to f(y,x)$; unclamped `y` in `L2Dinterp` |
| **`NUM-004`** | [NUM-004](tools_and_numerics/NUM-004_eqdsk_taylor_cross_term_and_boundary_psi_rz.md) | **Medium (T2)** | **Branched** ([`b68551c0a`](https://github.com/moulin1024/JOREK/commit/b68551c0a35f88bec0017e77c194ad41550bef3d)) | `grids/grid_utils/mod_eqdsk_tools.f90` | Opt-in `RZ_grid_inside_wall=.true.` (`taylor_psi_from_eqdsk_grid`) | [`9e1510423b`](https://github.com/iterorganization/JOREK/commit/9e1510423bf343f0cdef72d1bfffdd4e6076c7df) (2018-07) | Erroneous `0.5*dR*dZ*psi_RZ` (`-h^2/8` error at nodes) + boundary `psi_RZ` diverges as $\mathcal{O}(1/h)$ (boundary $\psi$ error is $\mathcal{O}(h)$) |
| **`NUM-005`** | [NUM-005](tools_and_numerics/NUM-005_my_fft_bounds_and_single_precision_truncation.md) | **Low–Med (Latent, T3)** | **Branched** ([`d2b98e481`](https://github.com/moulin1024/JOREK/commit/d2b98e481d0a8b464fe6c06525987c1ca9615ec0)) | All **21** copies of `my_fft` (`models/*/mod_elt_matrix_fft.f90`, `mod_coupled_projection.f90`) | **Portability hazard** when built without `-fdefault-real-8` (verified empirically: standard `DEBUG=1 + -fdefault-real-8` does NOT trap) | [`9f59147b99`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03) | Reads $n/2 - 1$ uninitialized complex pairs (traps only without `-fdefault-real-8`); `cmplx(r8,r8)` truncates ~9 digits to `float32` without promotion |

### 10. Fixed & Archived Bugs (`fixed/`)

| Bug ID | Archived Document | Merged In | Branch / Fix Commit | Summary |
|---|---|---|---|---|
| ~~`NUM-001`~~ | [fixed/NUM-001_runge_kutta_adaptive_integrator.md](fixed/NUM-001_runge_kutta_adaptive_integrator.md) | **[PR #87](https://github.com/iterorganization/JOREK/pull/87)** ([`d6cc9d885`](https://github.com/iterorganization/JOREK/commit/d6cc9d88504a2f725843f5a8a33308f39f214153)) | `bugfix/runge-kutta-adaptive-integrator` ([`b848aa6b6`](https://github.com/iterorganization/JOREK/commit/b848aa6b6cf3213366424611ab8a330d5abcd081)) | ~~Four bugs in adaptive Cash-Karp RK4(5) integrator (`tools/mod_runge_kutta.f90`)~~ |

---

## Core Reduced-MHD Verification Ledger (Audited & Confirmed Clean)

During the deep audit of `model600` ([models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90)), `model303`, and `model500`, the following foundational reduced-MHD PDE operators were independently derived from first principles and **verified mathematically sound** (no RHS physics bugs found):

1. **Induction equation (`var_psi`):** Ohm's law, $E\times B$ advection $[\psi, u] + \frac{F_0}{R}\partial_\phi u$, resistive diffusion $-\eta(j - j_0)$, hyper-resistivity $\eta_{\text{num}}\nabla^2 j$, Hall / electron diamagnetic $\nabla_\parallel p_e$, bootstrap current, and Taylor–Galerkin stabilization.
2. **Toroidal current definition (`var_j`):** Weak form of $j = \Delta^* \psi = R^2\nabla\cdot(R^{-2}\nabla\psi)$ including exact cylindrical $R$-weight cancellation.
3. **Vorticity definition (`var_w`):** Weak form of $w = \nabla_{\text{pol}}^2 u$ (note `W_dia` viscosity mismatch is tracked separately in `RMHD-011`).
4. **Core ideal-MHD perpendicular momentum (`var_u`):**
   - Lorentz force $\mathbf{e}_\phi\cdot\nabla\times(R^2 \mathbf{j}\times\mathbf{B})$ (`[psi, j]`, `F0*j_p`, and `R`-metric signs).
   - Ballooning / curvature pressure drive $\mathbf{e}_\phi\cdot\nabla\times(-R^2\nabla p) = +R^2[p, \cdot]$ (`+BigR**2*(v_s*p0_t - v_t*p0_s)`).
   - Gyro-viscous / diamagnetic cancellation terms (`tauIC`) and inertial polarization advection $\partial_t(\nabla\cdot(\rho R^2 \nabla u)) + \dots$ (for pure MHD without fluid neutrals; neutral drag is tracked in `RMHD-002`).
5. **Core parallel pressure gradient & advection (`var_vpar`):** $-\mathbf{B}\cdot\nabla p$ (`-F0/R*P0_p - [P0, psi]`) and $\rho(\mathbf{v}\cdot\nabla)(v_\parallel\mathbf{B})\cdot\mathbf{B}$ spatial terms (inertia mass-matrix bug tracked in `RMHD-004`).
6. **Mass continuity (`var_rho`, `var_rhoimp`, `var_rhon`):** $E\times B$ advection, parallel compression $-\nabla\cdot(\rho v_\parallel\mathbf{B})$, isotropic/parallel diffusion, and neutral ionization/recombination sources/sinks (toroidal SC impurity term tracked in `RMHD-013`).
7. **Core thermal advection, compression, & Braginskii conduction (`var_Ti`, `var_Te`, `var_T`):** $\mathbf{v}_{E\times B}\cdot\nabla p$, $\gamma p\nabla\cdot\mathbf{v}$, Ohmic heating $\eta j^2$, viscous heating, and anisotropic parallel heat conduction $\kappa_\parallel \hat{\mathbf{b}}\hat{\mathbf{b}}:\nabla\nabla T$ (except the specific bugs tracked in `RMHD-001`, `RMHD-005`, `RMHD-007`, `RMHD-009`).
8. **Kinetic-to-fluid impurity radiation feedback (`mod_particle_evolution.f90`):** Verified that `E_Te_idx_kin` / `E_idx_kin` MHD electron cooling does **not** suffer the double-timestep division (which affects diagnostic slot 7 `imp_P_rad` only; see `PART-005`).

---

## Running the Automated Checks

Run the full repository validator (README index check, link & line-bound check, plus all 86 math/numerical proofs):

```bash
python3 scripts/check_docs.py
```

Or run only the standalone mathematical verification suite ([verification/verify_all_derivations.py](verification/verify_all_derivations.py), stdlib-only):

```bash
python3 verification/verify_all_derivations.py
```

Expected exit code: `0` (`86/86 passed, 0 failed`).

### Local Preview of the GitHub Pages Portal

```bash
python3 scripts/build_site.py --out _site
python3 -m http.server -d _site 8000
```
Then open `http://localhost:8000` in your browser.

---

## Tracking Upstream JOREK Commits & Automatic Update Flagging

### 1. Commit Association ([jorek_baseline.json](jorek_baseline.json))
[jorek_baseline.json](jorek_baseline.json) binds this repository to an exact JOREK commit (`baseline_sha`, currently `e0b2b812d`) and stores per-bug `status`, `verified_sha`, `pr`, and `fix_sha`. `scripts/check_docs.py` verifies that every bug doc is registered and that every pinned `iterorganization/JOREK/blob/<sha>/...` link matches its bug's `verified_sha`.

### 2. Local Hunk-Level Drift Check ([scripts/sync_jorek.py](scripts/sync_jorek.py))
Whenever JOREK is updated locally, run:

```bash
git -C /path/to/JOREK fetch upstream
python3 scripts/sync_jorek.py --jorek-root /path/to/JOREK --target upstream/develop
```

Each bug is classified by parsing `git diff --unified=0 <verified_sha>..<target>`:
- **`DIRECT_HIT`**: Upstream commits modified lines overlapping the bug's cited range (possible upstream fix or surrounding refactor — re-verify immediately).
- **`LINE_DRIFT`**: Commits modified the same file *above* the bug's lines, printing the exact projected new line range (`±ΔL`).
- **`FILE_TOUCHED`**: Same file modified elsewhere with zero overlap and zero line shift.
- **`UNTOUCHED` / `UP_TO_DATE`**: Safe to carry forward without re-inspection.

You can also install an optional non-intrusive `post-merge` hook inside your local JOREK checkout (modifies only `.git/hooks/post-merge`, never tracked JOREK files):

```bash
bash scripts/install_jorek_watch_hook.sh /path/to/JOREK
```

### 3. Automatic GitHub Actions Upstream Watcher (`.github/workflows/watch-jorek.yml`)
Every Monday at 07:00 UTC (or manually via **Actions → Watch Upstream JOREK for Updates → Run workflow**), GitHub Actions performs a fast blobless clone of `iterorganization/JOREK` `develop`, runs `scripts/sync_jorek.py`, and automatically **creates or updates a single GitHub Issue** labeled `jorek-update` whenever any tracked bug has a `DIRECT_HIT`, `LINE_DRIFT`, or core watched file change. Once you re-verify and bump `jorek_baseline.json`, the next run automatically closes the issue.

**One-time GitHub setup:** Add a read-only Personal Access Token with `Contents: Read` access to `iterorganization/JOREK` under **Settings → Secrets and variables → Actions → New repository secret** named **`JOREK_READ_TOKEN`**.

---

## Git Maintenance Workflow

This repository (`git@github.com:moulin1024/JOREK-DEBUG.git`) runs CI automatically via `.github/workflows/verify.yml` and provides a version-controlled `pre-commit` hook. On any fresh clone, enable the local hook once with:

```bash
git config core.hooksPath scripts/hooks
```

### Adding a New Bug Entry
1. Copy [templates/BUG_REPORT_TEMPLATE.md](templates/BUG_REPORT_TEMPLATE.md) into the matching category folder (`rmhd_core/`, `core_physics/`, `full_mhd/`, `stellarator/`, `particles_and_rng/`, `sources_and_injection/`, `fem_vacuum_and_diagnostics/`, `solvers_and_timestepping/`, or `tools_and_numerics/`).
2. Add a matching `verify_<bug_id>()` test to [verification/verify_all_derivations.py](verification/verify_all_derivations.py).
3. Register the bug in [jorek_baseline.json](jorek_baseline.json), add a row to the Master Bug Registry in this `README.md`, and note the addition in [CHANGELOG.md](CHANGELOG.md).
4. Commit using a conventional prefix, e.g. `audit(rmhd): add RMHD-014 ...`.

### Archiving a Bug When Its Fix Merges into Upstream `develop`
1. Move the bug document into `fixed/` (`git mv <category>/<BUG-ID>_*.md fixed/`), strike through its heading with `~~...~~`, and record the PR number, fix SHA, and merge SHA.
2. Update [jorek_baseline.json](jorek_baseline.json): set `"status": "fixed_in_develop"`, `"doc": "fixed/..."`, `"pr"`, `"fix_sha"`, `"merge_sha"`, and updated `"verified_sha"`.
3. Strike through the bug's row in the category table of `README.md` (`~~`BUG-ID`~~`), add it to **Section 10 (`Fixed & Archived Bugs`)**, and log the transition in [CHANGELOG.md](CHANGELOG.md). *(Both `fixed/` placement and `README.md` strikethrough are automatically enforced by `scripts/check_docs.py`!)*
4. Commit with `status(<id>): archive <ID> (fixed in JOREK PR #...)`.
5. **Never conflate Jacobian-only bugs with RHS physics bugs:** Place Jacobian-only, diagnostic, or edge-case issues in `RMHD-TIER3` (or tag them explicitly as `Diagnostic Only` / `Jacobian Only`).
