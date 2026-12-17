# JOREK-DEBUG: Master Bug Audit Documentation

This repository (`moulin1024/JOREK-DEBUG`) is the living master reference for all physics, mathematical, numerical, and software bugs identified and independently verified across the JOREK codebase. Every bug document includes exact pinned source citations, rigorous mathematical derivations/proofs, minimal analytical and JOREK reproductions, quantitative physical and publication impact analysis, and patch-ready fix proposals (including Jacobian updates where applicable).

- **Audit Baseline Manifest:** [jorek_baseline.json](jorek_baseline.json) — pinned to `iterorganization/JOREK` `develop` (`e0b2b812d`) · **30** tracked bug records (**23** Open, **1** Open PR, **5** Branched, **1** Fixed & Archived)
- **Automated Verification Suite:** [verification/verify_all_derivations.py](verification/verify_all_derivations.py) (**28/28 analytical & numerical checks passing**)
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
│   └── watch-jorek.yml                        # Scheduled weekly JOREK upstream drift watcher -> GitHub Issue
├── templates/
│   └── BUG_REPORT_TEMPLATE.md                 # Standard template for adding new bug reports
├── scripts/
│   ├── check_docs.py                          # Repo integrity checker (manifest, index, links & math suite)
│   ├── sync_jorek.py                          # Hunk-level JOREK diff & line-drift classifier
│   ├── install_jorek_watch_hook.sh            # Optional local post-merge hook installer for JOREK checkouts
│   └── hooks/pre-commit                       # Local pre-commit hook (enable via core.hooksPath)
├── verification/
│   └── verify_all_derivations.py              # Standalone stdlib-only math verification suite (28 checks)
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
│   └── RMHD-TIER3_minor_and_jacobian_issues.md
├── particles_and_rng/                         # Kinetic particles, RNG, collisions, wall interaction
│   ├── PART-001_pcg32_jump_ahead_mpi_overlap.md
│   ├── PART-002_vhs_neutral_collision_missing_sqrt.md
│   ├── PART-003_fluid_sputtering_deuterium_tritium_charge.md
│   ├── PART-004_sample_discrete_bin1_and_q_coronal_indexing.md
│   └── PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md
├── sources_and_injection/                     # MGI, SPI, and pellet injection modules
│   ├── SRC-001_asdex_mgi_valve_exponential_formula.md
│   └── SRC-002_spi_rotation_sign_and_pellet_phi_mutation.md
├── fem_vacuum_and_diagnostics/                # FEM interpolation, stellarator BC, STARWALL, diagnostics
│   ├── FEM-001_interp_derivatives_and_stellarator_open_bc.md
│   ├── VAC-001_ideal_wall_segfault_and_pf_coil_clamp.md
│   ├── VAC-002_vacuum_matmul_mpi_row_offset.md
│   └── DIAG-001_new_diag_curvature_machpol_and_integrals3D.md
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
| **`RMHD-001`** | [RMHD-001](rmhd_core/RMHD-001_thermalization_missing_density.md) | **Critical (T1)** | Open | `model600` | `with_TiTe=.true.`, `with_impurities=.false.`, default `thermalization=.true.` | `e749632028` (2022-02) | Missing `* r0_corr` & wrong $\ln\Lambda$ branch: $1/\tilde{\rho}$ error (**$53.5\times$** in SOL, $+16.6\text{–}21.1\%$ in core) |
| **`RMHD-002`** | [RMHD-002](rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) | **Critical (T1)** | Open | `model600`, `model500` | `with_neutrals=.true.`, default `delta_n_convection=0` (and `tauIC=0` in `model600`) | `375d567687` / `43527a8b6e` (2025) + `model500` | $2\times$ ionization drag + energy leak; recombination runaway anti-drag ($v \propto \rho^{-2}$, $E_{\text{kin}} \propto \rho^{-3}$) |
| **`RMHD-003`** | [RMHD-003](rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) | **Critical (T1)** | Open | `model600`, `model500` | `bc_natural_open=.true.`, default `min_sheath_angle=1.0`, `gamma_sheath_i=-0.111` | Initial open BC | Sign-reversed grazing heat flux (`+1.111` ion **heating** vs `-1.667` cooling; 1T $21\times$ too small or reversed) |
| **`RMHD-004`** | [RMHD-004](rmhd_core/RMHD-004_vpar_inertia_missing_Bpol2.md) | **High (T1)** | Open | All RMHD (`303`, `401`, `500`–`502`, `600`) | Unconditional (`with_vpar=.true.`) | Legacy RMHD | Mass matrix drops $B_{\text{pol}}^2$: sound speed $+\sqrt{1+B_{\text{pol}}^2/B_\phi^2}$ ($+17\text{–}41\%$ in STs) + spurious conservative force $+v_\parallel B_{\text{pol}}^2\partial_t\rho$ |
| **`RMHD-005`** | [RMHD-005](rmhd_core/RMHD-005_singleT_impurity_parallel_convection_rn0_typo.md) | **Critical (T1)** | Open | `model600` | `with_TiTe=.false.`, `with_impurities=.true.` | `98367df1cd` (2022-02) | `rn0` used instead of `rimp0` in poloidal $\mathbf{B}\cdot\nabla T$: breaks $\mathbf{B}\cdot\nabla T = 0$ field-alignment by $\mathcal{O}(1)$ |
| **`RMHD-006`** | [RMHD-006](rmhd_core/RMHD-006_singleT_impurity_pressure_gradient_factor2.md) | **Critical (T1)** | Open | `model600`, `model750` | `with_TiTe=.false.`, `with_impurities=.true.` | `a80db6d7d2` (2022-03) | `alpha_e_bis` multiplies $d\alpha_e/dT_0$ by `Te0=T0/2`: misses 50% of $dZ_{\text{imp}}/dT$ in $\nabla P$ ($-33\%$ at $s_Z=2$) |
| **`RMHD-007`** | [RMHD-007](rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) | **High (T2)** | Open | `model600` | `with_impurities=.true.` AND `with_neutrals=.true.` | `model600` merge | Double-counted D ionization ($27.3\,\text{eV}$ vs $13.6\,\text{eV}$) + **$+13.6\,\text{eV}$ free electron heating** on recombination |
| **`RMHD-008`** | [RMHD-008](rmhd_core/RMHD-008_shock_capturing_uninitialized_test_function_v.md) | **High (T2)** | Open | `model600` | `use_sc=.true.`, `add_sources_in_sc=.true.`, `with_impurities=.true.` | `0096d08bf4` (2023-03) | Uninitialized/stale host test function `v *` inside `calculate_sc_quantities()` + missing `/BigR` and `E_ion_bg` SC errors |
| **`RMHD-009`** | [RMHD-009](rmhd_core/RMHD-009_recombination_ion_energy_gamma_factor_and_density.md) | **High (T2)** | Open | `model600` | `with_neutrals=.true.` (cold recombining plasma; `+with_impurities` for `r0**2`) | `85808c935c` (2025-11) / `203ca153ae` (2026-02) | Spurious `(GAMMA-1)` in 1T drives $+\frac{1}{3}T_i R_{\text{rec}}$ artificial heating; `r0_corr**2` ignores $n_e n_D$ with impurities |
| **`RMHD-010`** | [RMHD-010](rmhd_core/RMHD-010_vpar_inward_pinch_missing_BB2.md) | **High (T2)** | Open | `model600` | `with_vpar=.true.`, `V_prof_pinch /= 0` | `7c9342e9f8` (2026-03) | Missing `* BB2` ($6.25\times$ off at $2.5\,\text{T}$, $28.1\times$ at $5.3\,\text{T}$) + inverted Jacobian sign at `L3007`/`L3143` |
| **`RMHD-011`** | [RMHD-011](rmhd_core/RMHD-011_diamagnetic_viscosity_Wdia_gradTi_and_R2_mismatch.md) | **High (T2)** | Open | `model600` | `Wdia=.true.`, default `visco_old_setup=.false.` (+ `visco_T_dependent=.true.`) | `a690c33963` (2021-12) | `BigR**1` vs `BigR**3` breaks $\mathbf{v}_i=0$ cancellation by $R^2$ ($9\times$ JET, $38.4\times$ ITER) + `Ti0_x/y` with `dvisco_dT` ($2\times$ in 1T) |
| **`RMHD-012`** | [RMHD-012](rmhd_core/RMHD-012_mach1_bc_ExB_spurious_Btot.md) | **Med–High (T2)** | Open | All RMHD (`303`, `500`, `600`, ...) | Pointwise `mach1` BC with non-Dirichlet $u$ ($u_b \neq 0$) | `c2618c1573` + legacy | Spurious `/ Btot` on `BigR**2 * U0_b/ps0_b`: $80\%$ error on $E\times B$ normal flux compensation at $B=5\,\text{T}$ |
| **`RMHD-013`** | [RMHD-013](rmhd_core/RMHD-013_rhoimp_toroidal_sc_diffusivity_missing.md) | **Medium (T2)** | Open | `model600` | `use_sc=.true.`, `with_impurities=.true.`, `D_par_imp_sc_num /= 0`, 3D | `8c5cb44886` (2025-04) | Toroidal `rhs_ij_k(var_rhoimp)` omits `+ D_par_imp_sc_num*tau_sc`: cross-field leakage & `rho`/`rhoimp` mismatch |
| **`RMHD-TIER3`** | [RMHD-TIER3](rmhd_core/RMHD-TIER3_minor_and_jacobian_issues.md) | **Low–Med (T3)** | Open | `model600`, `model500` | Various edge cases & Jacobians | Various | `d2Z_imp_dT2` zeroed (`L5409`), `with_rho=.false.` OOB in open BC, `fact_conservative_u` implicit `SAVE`, `Dn_perp_num`/factor tags, 6 Jacobian-only bugs |

### 2. Kinetic Particles & RNG (`particles_and_rng/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`PART-001`** | [PART-001](particles_and_rng/PART-001_pcg32_jump_ahead_mpi_overlap.md) | **High (T1)** | **Fixed (PR #90)** | `tools/mod_pcg32*.f90` | Multi-MPI `pcg32_rng()` (`'maxwell'`, `'experimental'` initializers) | `11f59184c` (2018-04) | Inverted `-delta` & missing `* n_dims`: **78.0%** scalar / **48.6%** 8D-vector clones on PR #90 benchmark; exact clones for $P > d$ |
| **`PART-002`** | [PART-002](particles_and_rng/PART-002_vhs_neutral_collision_missing_sqrt.md) | **High (T1)** | Open | `particles/mod_neutral_collision.f90` | Kinetic neutral–neutral VHS elastic collisions | `24e5d8aef` (2025-05) | Missing `sqrt()` in `asin(RN(4))`: $\mathbb{E}[\cos\Theta] = -1/3$, $\sigma_M$ **$+33.3\%$** ($D_{nn}$ $-25\%$), $\sigma_\mu$ **$-20.0\%$** ($\eta_{nn}$ $+25\%$) |
| **`PART-003`** | [PART-003](particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) | **Critical (T1)** | Open | `particles/mod_particle_wall_interaction.f90` | `"fluid sputter"` / wall projection with D (`-2`) or T (`-3`) | `711d20d35` (2025-02) | `min(abs(fluid_Z),4)` sets $q=2$ for D ($E_{\text{imp}}$ **$+60\%$**) & $q=3$ for T (**$+120\%$**); $10\text{–}100\times$ W sputtering error near threshold |
| **`PART-004`** | [PART-004](particles_and_rng/PART-004_sample_discrete_bin1_and_q_coronal_indexing.md) | **High (T1)** | Open | `tools/mod_sampling.f90`, `mod_initialiser_functions.f90` | `sample_discrete` ($N\ge 3$) & 100% of `q_coronal` calls | `88f871fd0` (2020-10) | Bin 1 unreachable + 0/1-index mismatch + missing `* central_density`: shifts $q$ up by $+1/+2$, produces impossible $q = Z+1$ |
| **`PART-005`** | [PART-005](particles_and_rng/PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md) | **Med–High** | Open | `particles/` (evolution, HB fields, relativistic pushers) | Diagnostic slot 7 `imp_P_rad`, HB fields, relativistic GC/FO pushers/restarts | 2020–2025 | `imp_P_rad` off by $1/\Delta t$ (**diagnostic only** — MHD cooling clean); HB `P_ttime` transposed; `len=23` restart truncation; missing `EL_CHG`; `int(p)` vs `int(q)` |

### 3. Gas & Pellet Injection Sources (`sources_and_injection/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`SRC-001`** | [SRC-001](sources_and_injection/SRC-001_asdex_mgi_valve_exponential_formula.md) | **High (T1)** | Open | `mod_injection_source.f90`, `mod_neutral_source.f90` | `ASDEX_MGI = .true.` (JET MGI unaffected) | `08043628c` (2015-03) | `exp(-dt_open/(2*gam))` instead of `exp(-dt_open*gam/2)`: Ne **$+27.5\text{–}43.9\%$** rate jump / **$+21.5\text{–}30.5\%$** extra mass; D2 **$+72.5\%$** jump / **$+42.0\%$** extra mass |
| **`SRC-002`** | [SRC-002](sources_and_injection/SRC-002_spi_rotation_sign_and_pellet_phi_mutation.md) | **High (T1)** | Open | `models/pellet_module.f90` | Toroidally inclined SPI (`spi_Vel_RxZref /= 0`); combined `use_pellet` + MGI/SPI | `fad2d5949` (2019-08) / `0a65531be` (2020-04) | `- cos` inverts toroidal shard velocity (`-V_RxZref`) & distorts cone speeds ($-40\%$ to $+28\%$); `pellet_source2` mutates caller `phi` |

### 4. FEM Core, Vacuum/Free-Boundary, & Diagnostics (`fem_vacuum_and_diagnostics/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| **`FEM-001`** | [FEM-001](fem_vacuum_and_diagnostics/FEM-001_interp_derivatives_and_stellarator_open_bc.md) | **High (T1)** | Open | `elements/mod_interp.f90`, `basis_at_gaussian.f90`, `model183`, `mod_interp_splinear.f90` | Stellarator (`n_coord_tor > 1`), `model183` open BC, `L2D2interp_grad(..., dim=2)` | 2021–2024 | Negated `dHZ_coord` & `ddHZ`; `R_tphi/Z_tphi` use `H_s`; uninit `HZ_coord_pp(1,k)`; `model183` `/BigR` ($5.5\times$ in W7-X); `L2D2interp_grad` returns `0` |
| **`VAC-001`** | [VAC-001](fem_vacuum_and_diagnostics/VAC-001_ideal_wall_segfault_and_pf_coil_clamp.md) | **Critical (T1)** | Open | `vacuum/vacuum_response.f90`, `vacuum.f90`, `mod_vacuum_fields.f90` | PF coil hitting `I_coils_max`; free-boundary ideal wall (`resistive_wall=.false.`) | 2020 / 2024 | PF clamp gives $s I_{\max} - \delta$ (sign flip & $> I_{\max}$); ideal-wall guaranteed SIGSEGV; MPI width mismatches; triangle indexing |
| **`VAC-002`** | [VAC-002](fem_vacuum_and_diagnostics/VAC-002_vacuum_matmul_mpi_row_offset.md) | **Critical (T1)** | **Branched** (`0c40b14c9`) | `vacuum/vacuum_response.f90` | Multi-MPI non-square `matrix_multiplication` (`dim(1) /= dim(2)`) | `b81bfc10b3` (2017-11) | Wrong row offset `my_id*mat2%step` vs `mat1%step`: OOB write ($N>M$) or row overlap + zeroed tail ($M>N$) |
| **`DIAG-001`** | [DIAG-001](fem_vacuum_and_diagnostics/DIAG-001_new_diag_curvature_machpol_and_integrals3D.md) | **High (Diag)** | Open | `diagnostics/new_diag/`, `mod_integrals3D`, `mod_energy3D`, `domains.f90` | Postprocessing `curvat_*`, `Mach_pol`, OpenMP 3D integrals, stellarator `energy3d`, upper X-point | 2011–2021 | `B_R`/`B_Z` dimensionally wrong (corrupts curvature); `Mach_pol` computed before `Vtheta`; 8 missing OMP reductions; loop var `i=5` in `get_chi` |

### 5. Tools, Grid & Numerical Utilities (`tools_and_numerics/`)

| Bug ID | Document | Severity | Status | Affected Subsystem | Key Trigger | Provenance | Quantitative Impact |
|---|---|---|---|---|---|---|---|
| ~~`NUM-001`~~ | ~~[NUM-001](fixed/NUM-001_runge_kutta_adaptive_integrator.md)~~ | ~~High (T1)~~ | **Fixed (PR #87, `d6cc9d885`)** — *Archived in `fixed/`* | ~~`tools/mod_runge_kutta.f90`~~ | ~~Adaptive Cash-Karp RK4(5) integrator~~ | ~~2020-02~~ | ~~Stage index typo `n_stages+1` (`-38.7%` $\mathcal{O}(h)$ error), infinite loop, uninitialized `solution`~~ |
| **`NUM-002`** | [NUM-002](tools_and_numerics/NUM-002_quicksort_two_element_array.md) | **Med–High (T2)** | **Branched** (`3f382f341`) | `tools/mod_quicksort.f90` | `quicksort(a)` on any 2-element array (`size(a) == 2`) | `390fd57e20` (2018-04) | Off-by-one guard `j - i > 1` skips sorting all 2-element arrays (`[2, 1]` remains unsorted) |
| **`NUM-003`** | [NUM-003](tools_and_numerics/NUM-003_2d_bilinear_interpolation_soft_and_l2dinterp.md) | **High (T1)** | **Branched** (`ec5d83344`) | `generate_particle_restart_from_SOFT.f90`, `tools/mod_interp_splinear.f90` | SOFT runaway-electron restarts; out-of-domain `L2Dinterp` | 2018-05 / 2023-04 | Swapped off-diagonal bilinear corners locally transpose $f(x,y) \to f(y,x)$; unclamped `y` in `L2Dinterp` |
| **`NUM-004`** | [NUM-004](tools_and_numerics/NUM-004_eqdsk_taylor_cross_term_and_boundary_psi_rz.md) | **High (T1)** | **Branched** (`b68551c0a`) | `grids/grid_utils/mod_eqdsk_tools.f90` | GEQDSK `taylor_psi_from_eqdsk_grid` ($\psi_{RZ} \neq 0$) & boundary points | `9e1510423b` (2018-07) | Erroneous `0.5*dR*dZ*psi_RZ` (`-h^2/8` error at nodes) + boundary `psi_RZ` diverges as $\mathcal{O}(1/h)$ |
| **`NUM-005`** | [NUM-005](tools_and_numerics/NUM-005_my_fft_bounds_and_single_precision_truncation.md) | **High (T1)** | **Branched** (`d2b98e481`) | All **21** copies of `my_fft` (`models/*/mod_elt_matrix_fft.f90`, `mod_coupled_projection.f90`) | `DEBUG=1` sNaN trapping (`do i=1,n` beyond Nyquist); builds without `-fdefault-real-8` | `9f59147b99` (2021-03) | Reads $n/2 - 1$ uninitialized complex pairs (`SIGFPE` under `DEBUG=1`); `cmplx(r8,r8)` truncates ~9 digits to `float32` |

### 6. Fixed & Archived Bugs (`fixed/`)

| Bug ID | Archived Document | Merged In | Branch / Fix Commit | Summary |
|---|---|---|---|---|
| ~~`NUM-001`~~ | [fixed/NUM-001_runge_kutta_adaptive_integrator.md](fixed/NUM-001_runge_kutta_adaptive_integrator.md) | **[PR #87](https://github.com/iterorganization/JOREK/pull/87)** ([`d6cc9d885`](https://github.com/iterorganization/JOREK/commit/d6cc9d88504a2f725843f5a8a33308f39f214153)) | `bugfix/runge-kutta-adaptive-integrator` (`b848aa6b6`) | ~~Four bugs in adaptive Cash-Karp RK4(5) integrator (`tools/mod_runge_kutta.f90`)~~ |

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

Run the full repository validator (README index check, link & line-bound check, plus all 22 math/numerical proofs):

```bash
python3 scripts/check_docs.py
```

Or run only the standalone mathematical verification suite ([verification/verify_all_derivations.py](verification/verify_all_derivations.py), stdlib-only):

```bash
python3 verification/verify_all_derivations.py
```

Expected exit code: `0` (`28/28 passed, 0 failed`).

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
1. Copy [templates/BUG_REPORT_TEMPLATE.md](templates/BUG_REPORT_TEMPLATE.md) into the matching category folder (`rmhd_core/`, `particles_and_rng/`, `sources_and_injection/`, or `fem_vacuum_and_diagnostics/`).
2. Add a matching `verify_<bug_id>()` test to [verification/verify_all_derivations.py](verification/verify_all_derivations.py).
3. Register the bug in [jorek_baseline.json](jorek_baseline.json), add a row to the Master Bug Registry in this `README.md`, and note the addition in [CHANGELOG.md](CHANGELOG.md).
4. Commit using a conventional prefix, e.g. `audit(rmhd): add RMHD-014 ...`.

### Archiving a Bug When Its Fix Merges into Upstream `develop`
1. Move the bug document into `fixed/` (`git mv <category>/<BUG-ID>_*.md fixed/`), strike through its heading with `~~...~~`, and record the PR number, fix SHA, and merge SHA.
2. Update [jorek_baseline.json](jorek_baseline.json): set `"status": "fixed_in_develop"`, `"doc": "fixed/..."`, `"pr"`, `"fix_sha"`, `"merge_sha"`, and updated `"verified_sha"`.
3. Strike through the bug's row in the category table of `README.md` (`~~`BUG-ID`~~`), add it to **Section 6 (`Fixed & Archived Bugs`)**, and log the transition in [CHANGELOG.md](CHANGELOG.md). *(Both `fixed/` placement and `README.md` strikethrough are automatically enforced by `scripts/check_docs.py`!)*
4. Commit with `status(<id>): archive <ID> (fixed in JOREK PR #...)`.
5. **Never conflate Jacobian-only bugs with RHS physics bugs:** Place Jacobian-only, diagnostic, or edge-case issues in `RMHD-TIER3` (or tag them explicitly as `Diagnostic Only` / `Jacobian Only`).
