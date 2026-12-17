# Changelog

All notable additions, mathematical verification updates, and bug-status transitions in this repository are recorded here.

## [0.6.0] - 2026-12-17 — Interactive GitHub Pages Bug Portal

- **Static Site Builder (`scripts/build_site.py` + `site_src/`):**
  - Pure Python stdlib generator compiling `jorek_baseline.json`, `README.md`, `CHANGELOG.md`, all **51** bug documents, all **3** companion reports, and live `verification/verify_all_derivations.py` proof outputs into `_site/data/portal.json`.
  - Interactive client-side Bug Explorer with clickable KPI cards, category pills, multi-facet filters (Severity, Status, Tier, JOREK Model/Subsystem), full-text search, sortable columns, CSV export, and `/` / `⌘K` quick command palette.
  - Full Bug Reader view with collapsible sidebar, prev/next navigation, math-protected Markdown + KaTeX rendering, Highlight.js Fortran/diff/Python/C++ syntax highlighting with 1-click copy buttons, sticky right-hand TOC, light/dark mode toggle, and dedicated Verification Ledger, Audit Reports, and Changelog views.
- **Automated Deployment (`.github/workflows/pages.yml`):**
  - Runs `scripts/check_docs.py`, builds `_site/`, and auto-deploys to `https://moulin1024.github.io/JOREK-DEBUG/` on every push to `main`.

## [0.5.0] - 2026-12-17 — Adversarial Cross-Check & Accuracy Hardening Across All 51 Bug Records

- **Round 1 Adversarial Reconciliation (all 30 docs verified against `e0b2b812d`):**
  - **False sub-claims removed:** `RMHD-006` in `model750` (already clean), `PART-005` §3.1 `len=23` (Fortran 2003 LHS reallocation handles it cleanly), `NUM-003` Bug B `L2Dinterp` `ty-y` (not a bug on monotone grids), and `RMHD-TIER3` `#3` & `#4a`.
  - **Empirical & reachability recalibration:** Verified `NUM-005` Bug A directly with `gfortran` (`DEBUG=1 + -fdefault-real-8` does *not* trap; portability hazard only without `-fdefault-real-8`); downgraded 12 over-rated/latent/opt-in entries (`RMHD-003` $\to$ High, `RMHD-004`/`RMHD-008` $\to$ Medium, `PART-001` $\to$ Med–High [cross-rank clones only under `use_manual_random_seed=.true.`], `PART-003` $\to$ High, `PART-004`/`NUM-005` $\to$ Low–Med Latent, `VAC-002`/`NUM-002` $\to$ Low, `NUM-001` $\to$ Med Latent, `NUM-003`/`NUM-004` $\to$ Medium) and upgraded `RMHD-012` $\to$ High (triggered by Dirichlet $u = -\tau_{\text{IC}}p$ whenever `tauIC /= 0`).
  - **Precision fixes:** Corrected provenance SHAs (`RMHD-001`, `RMHD-007`, `RMHD-011`, `RMHD-012`, `RMHD-013`, `PART-002`), model coverage (`RMHD-001` BUG 2 family-wide `401/600/712/750`, `RMHD-004` `305–307`, `RMHD-012` `306–307` & `501` clean, `SRC-001` `401` clean, `SRC-002` `501/502` clean), `RMHD-008` inverted `Ptot_corr` direction & `frad_bg` diff, `RMHD-013` RHS-only Jacobian status, `RMHD-TIER3` `#5.6` Full-MHD `Ti` Jacobian wrong sign (`+3.5` vs `-1.11`), and `DIAG-001` / `VAC-001` exact line citations.
- **Round 2 Adversarial Reachability, Algebra, & Fix-Verification Audit (all 21 docs):**
  - **False sub-claims removed:** `FMHD-006` §1.3.2 (`vertex(1) /= 1,3` uninitialized claim — guarded) and `PART-008` §1.2 (division-by-zero claim — clamped at `mod_particle_evolution.f90:748-750`).
  - **Critical fix-proposal bugs caught & corrected prior to patching:**
    - `CORE-004`: Fix #1 replaced naive `L416-427` sentinel (`±999.d0`) check and added `mod_import_restart.f90:544-548, 1999-2003` & `broadcast_phys:1698-1699`.
    - `CORE-005`: Added missing `PI` import in `model183/mod_boundary_conditions.f90:L40` (would otherwise fail compilation!).
    - `SOLV-001`: In `solvers/ptx.cpp:154-164`, fix now NULLs Fortran `c_loc`-owned pointers before `spmExit(spm)` to prevent C `free()` heap corruption.
    - `PART-007`: Fixed `L2058-2059` bilinear weighting to `area([1,3])` ($\phi_0$) vs `area([2,4])` ($\phi_1$) — uncovering a pre-existing poloidal/toroidal axis swap! — plus `L1929` `atomic_weights(Z_ion)`.
    - `STEL-003` (`nu_phi_source` fix preserves `/Bv2`), `CORE-002` (reverse-loop `do i = n_spline-1, 2, -1`), `STEL-002` (`construct_matrix_mod.f90:181-189`), and `VAC-003` (`j_resp`, `det_psibnd_vec`, `response_index`, `boundary_check.f90:155`).
  - **Scope & reachability precision:** Expanded `CORE-006` to **DEFAULT-ON** (`eta_coul_log_dep=.true.`) while removing clean `model501/502`; expanded `FMHD-004` to `model711` and `FMHD-005` to all Full-MHD models (`model710–750`); downgraded `CORE-004` to High; tagged dead/latent/diagnostic-only/example-only sub-items across `CORE-003` (Bug D latent), `VAC-003` (§1.3a/1.4 postprocessor-only, §1.3b latent), `SOLV-001` (`eql` latent vs MKL `spss%projection` live), `PART-008` (§1.1 `STELLARATOR_MODEL`-only opt-in, §1.3a dead, §1.3b example-only), and `PART-009` (§1.2/1.3a example-only, §1.3b(a) latent).
- **Manifest & Verification Sync:** Updated `jorek_baseline.json`, `README.md`, and `verification/verify_all_derivations.py` (exact `CORE-001` `+7.58%` peak / `+7.455%` mid / `+5.01%` log-avg and `FMHD-002` `2 eV` `1348x`).

## [0.4.0] - 2026-12-17 — Deep Audit Round 2 (21 New Critical/High Bugs Across All Subsystems)

- **Shared Core Physics (`core_physics/`, 6 new Tier-1 Critical records):**
  - `CORE-001`: ADAS `radiation_function_linear` clamped $[10^{18}, 10^{21}]$ `Prad` divided by unclamped `10**density` ($10\text{–}100\times$ radiation suppression in SPI/MGI above $10^{21}\,\text{m}^{-3}$, blow-up below $10^{18}$, $+7.45\%$ convexity bias everywhere), plus `nimp_bg(1)` and `dLrad_dNe` bugs.
  - `CORE-002`: Sauter bootstrap current violates $\nabla\cdot\mathbf{j}_\parallel = 0$ ($+40.9\%$ LFS / $+11.7\%$ avg at $\epsilon=0.33$; $+117.1\%$ LFS / $+59.4\%$ avg at $\epsilon=0.65$), `abs(Jb)` destroys counter-current bootstrap, broken $q$/$\epsilon$/SOL splines, and 0/1-based spline indexing bug.
  - `CORE-003`: Deuterium atomic tables produce discontinuous $+13.71\,\text{eV}$/recomb electron heating below $0.2\,\text{eV}$ ($8.7\times$ jump) and at all $T_e$ in `old_deuterium_atomic`, $\sqrt{2}$ inflated `Srec_T`, and `rec_rate_to_kinetic` indexing `scd(1)`.
  - `CORE-004`: Limiter `psi_bnd` clamped against hardcoded `0.d0`, 2T analytical free-boundary `current_FB_fact` ignoring `Ti`/`Te`, and `n_jropes` RHS overwrite & `0/0` NaN.
  - `CORE-005`: `loop_voltage` boundary condition missing `/ (2*PI)` ($6.283\times$ too large in `model600` & `model183`).
  - `CORE-006`: `resistivity()` overwrites `eta_T` before product rule (escalated from `RMHD-TIER3` to Tier-1 RHS in Full-MHD `model750`) + omitted $\nabla_{\rho,\rho_{\text{imp}}}\eta\times\mathbf{B}$ in `model750` induction.
- **Full-MHD Tokamak Models (`full_mhd/`, 6 new Tier-1 Critical records):**
  - `FMHD-001`: `model750` `+ eta_num` hyper-resistivity anti-diffusion ($\gamma = +\eta_{\text{num}} k_\perp^4 > 0$).
  - `FMHD-002`: `model712`/`model750` doubled $27.2\,\text{eV}$ D ionization threshold ($1.22\times 10^6\times$ too small at $1\,\text{eV}$) & $\sqrt{2}$ inflated recombination.
  - `FMHD-003`: `model750` `dTe0_corr_dT = 0` in 2T (erasing impurity latent heat) / `1.0` in 1T (doubling it), 1T `ne_JOREK` `alpha_imp` error ($1.78\times$ Ar$^{8+}$ $Z_{\text{eff}}$), and `frad_bg = 0`.
  - `FMHD-004`: `model712`/`model750` `tau_IC = tauIC` instead of `2*tauIC` halving all diamagnetic, Hall, and neoclassical terms.
  - `FMHD-005`: `model712`/`model750` broken integration by parts on parallel viscosity braking stress-free rigid rotation ($-\frac{2\mu}{R^2}u_\phi$).
  - `FMHD-006`: 3-component neutral anti-drag + wrong friction heating, 6-bug `model750` VMS cluster, repulsive `+zbig` `Mach1_openBC`, squared $d_s$ `element_size_perp`, inverted `Bp0_R/Z`, and non-FFT ELM preconditioner halving.
- **Stellarator JOREK3D (`stellarator/`, 3 new Tier-1 Critical records):**
  - `STEL-001`: `mod_semianalytical.f90` missing parentheses around `addcode` drops $B_v^2$ from `vpar2`/`v2` in `model183` ($-82.1\%$ W7-A, $-83.2\%$ W7-X, $-96.0\%$ at $5\,\text{T}$, $100\%$ mirror-force loss).
  - `STEL-002`: `model180` open BC `j_gvec` omits `-Bp/BigR` ($+0.94\,\text{MA/m}^2$ fake vacuum current in W7-A) and ignores non-Dommaschk fields.
  - `STEL-003`: `model183` flipped `Psi0_xy` sign, axisymmetric `dl` vs 3D `normal_mag` ($-17.4\%$ peak / $-4.7\%$ total W7-X sheath area), 3 `mod_chi.f90` errors, unstable `nu_phi_source` (`|G|=3.0`), and missing `delta_p` Gears scaling.
- **Kinetic Particles (`particles_and_rng/`, 4 new Tier-1 Critical records):**
  - `PART-006`: Homma `sign()` hemisphere folding ($\mathbb{E}[\mu]=1/2$ vs $1/3$, $+48\text{–}96\%$ heat-flux bias) and Takizuka–Abe `tan(u*pi/2)` ($-25\%$ scattering & $9\times$ energy violation at $v_\perp < 10^{-14}, v_3 < 0$).
  - `PART-007`: Default Eckstein sputtered energy `E = Y_E * E` missing `/ Y` ($42{,}735\times$ too cold for $250\,\text{eV}$ D$\to$W), `T_e` vs `T_i` in `fluid_sputtering_yield`, $\sqrt{m_{\text{ion}}/m_0}$ bug, and `0/0` NaNs.
  - `PART-008`: `mod_coupled_projection` `filter_parallel` $n^4$ damping & $n=0$ vanishing, `rep`/`epf` $M\times$ over-counting, 6 projection bugs, and $10^{20}\times$ missing density in `mod_radiation`.
  - `PART-009`: All 6 kinetic $\leftrightarrow$ GC conversions missing $1/R$ ($6.2\times$ in ITER), `calc_Qin` spurious `R*dBn(3)`, `push_gc_rk4` frozen stage-1/missing $1/q$, and relativistic GC bugs.
- **Vacuum & Solvers (`fem_vacuum_and_diagnostics/`, `solvers_and_timestepping/`, 2 new Tier-1 Critical records):**
  - `VAC-003`: Resistive-wall step-$n$ `tstep`/`Y_coils0` bug, compacted `sr%i_tor` harmonic mismatch, `triang_fields_at_xyz` `jz=0` ($50\text{–}80\%$ RMP $B_R$ loss) + hardcoded `my_id=0`, and `n_period > 1` aliasing.
  - `SOLV-001`: Broken Newton solver frozen linear residual, STRUMPACK 1-based `row_ptr`/col wrap/unsorted BCOO, PaStiX 6 dangling stack `spm2`, and Gears restart `tstep_prev` ($4\text{–}34\times$ jump) & step-1 `zeta=0.5` ($-\frac{1}{2}h$ lag).
- **Tooling & Verification:**
  - Extended `verification/verify_all_derivations.py` to **49/49** passing standalone math & numerical proofs.
  - Registered all **51** bug records and expanded `core_watch_files` in `jorek_baseline.json` and `scripts/check_docs.py`.

## [0.3.0] - 2026-12-17 — Fixed Bug Archive (`fixed/`) & All Branched Fixes

- **Fixed & Archived (`fixed/`):**
  - ~~`NUM-001`~~ ([fixed/NUM-001_runge_kutta_adaptive_integrator.md](fixed/NUM-001_runge_kutta_adaptive_integrator.md)): Four bugs in adaptive Cash-Karp RK4(5) integrator (`tools/mod_runge_kutta.f90`), merged into `iterorganization/JOREK` `develop` via PR #87 (`d6cc9d885`, branch `bugfix/runge-kutta-adaptive-integrator` `b848aa6b6`). Struck through in `README.md` and archived under `fixed/`.
- **Added 5 Branched Bug Documents (fix ready on `origin/bugfix/*`):**
  - `NUM-002` (`bugfix/quicksort-two-element-array`, `3f382f341`): off-by-one guard skipping 2-element arrays in `tools/mod_quicksort.f90`.
  - `NUM-003` (`bugfix/2d-bilinear-interpolation`, `ec5d83344`): transposed off-diagonal bilinear corners in `generate_particle_restart_from_SOFT.f90` & unclamped `y` in `L2Dinterp`.
  - `NUM-004` (`bugfix/eqdsk-taylor-interpolation`, `b68551c0a`): `0.5*dR*dZ*psi_RZ` Taylor factor error & $\mathcal{O}(1/h)$-diverging boundary `psi_RZ` in `mod_eqdsk_tools.f90`.
  - `NUM-005` (`bugfix/my-fft-bounds-and-precision`, `d2b98e481`): out-of-bounds read past Nyquist & single-precision `cmplx()` truncation across all 21 copies of `my_fft`.
  - `VAC-002` (`bugfix/vacuum-matmul-row-offset`, `0c40b14c9`): wrong MPI row offset `my_id*mat2%step` in `vacuum/vacuum_response.f90`.
- **Tooling Updates:**
  - Extended `verification/verify_all_derivations.py` to **28/28** passing proofs (`verify_num_001`–`verify_num_005`, `verify_vac_002`).
  - Extended `scripts/check_docs.py` to enforce `fixed/` placement and `README.md` strikethrough for all `fixed_in_develop` entries.
  - Updated `scripts/sync_jorek.py` to treat `fixed_in_develop` entries as `ARCHIVED_FIXED`.

## [0.2.0] - 2026-12-17 — Commit Binding & Automated Upstream JOREK Sync

- Added [jorek_baseline.json](jorek_baseline.json) binding all 24 tracked bugs to exact JOREK `verified_sha` (`e0b2b812d`), `status`, `pr`, `fix_sha`, and `core_watch_files`.
- Added [scripts/sync_jorek.py](scripts/sync_jorek.py) with `git diff --unified=0` hunk-overlap and line-drift classification (`DIRECT_HIT`, `LINE_DRIFT`, `FILE_TOUCHED`, `UNTOUCHED`, `UP_TO_DATE`), Markdown/JSON reporting, and built-in unit self-tests.
- Added `.github/workflows/watch-jorek.yml` to check `iterorganization/JOREK` `develop` weekly (and on demand) via blobless clone and automatically open/update/close a `jorek-update` GitHub Issue.
- Added [scripts/install_jorek_watch_hook.sh](scripts/install_jorek_watch_hook.sh) for optional local `post-merge` notifications in JOREK checkouts.
- Extended [scripts/check_docs.py](scripts/check_docs.py) to validate `jorek_baseline.json` registration, pinned link SHA consistency, and `sync_jorek.py --self-test`.

## [0.1.0] - 2026-12-17 — Initial Baseline Audit

- **JOREK Baseline Audited:** `upstream/develop` (`e0b2b812d`) and branch `bugfix/pcg32-jump-ahead` (`0facf48fb`, PR #90).
- **Added 14 Reduced-MHD Core PDE & BC Documents (`rmhd_core/`):**
  - Tier 1 (`RMHD-001` through `RMHD-006`): thermalization missing `* r0_corr` & $\ln\Lambda$ branch, neutral momentum double-counting & recombination anti-drag, grazing-angle sheath ion heating, `var_vpar` missing $B_{\text{pol}}^2$ inertia, 1T impurity parallel convection `rn0` typo, and 1T impurity pressure gradient `alpha_e_bis` $2\times$ error.
  - Tier 2 (`RMHD-007` through `RMHD-013`): double-counted D ionization energy, shock-capturing uninitialized `v`, recombination `(GAMMA-1)` & `r0_corr**2`, `var_vpar` inward pinch missing `* BB2` + inverted Jacobian sign, `W_dia` $R^2$ & `Ti0_x/y` mismatch, `Mach1BC` spurious `/ Btot`, and `var_rhoimp` missing toroidal SC diffusivity.
  - Tier 3 (`RMHD-TIER3`): `d2Z_imp_dT2` zeroing, `with_rho=.false.` open BC OOB, `fact_conservative_u` implicit `SAVE`, `Dn_perp_num`/factor tags, and 6 Jacobian-only issues.
- **Added 5 Kinetic Particle & RNG Documents (`particles_and_rng/`):**
  - `PART-001` (PCG32 `jump_ahead`, marked **Fixed in PR #90**), `PART-002` (VHS collision missing `sqrt()`), `PART-003` (D/T fluid sputtering charge $q=2,3$), `PART-004` (`sample_discrete` bin 1 & `q_coronal` indexing/`central_density`), `PART-005` (`imp_P_rad` diagnostic-only verification + relativistic pushers/restarts & Hermite–Birkhoff).
- **Added 2 Injection Source Documents (`sources_and_injection/`):**
  - `SRC-001` (ASDEX DMV exponential formula) and `SRC-002` (SPI rotation sign & `pellet_source2` `phi` mutation).
- **Added 3 FEM, Vacuum & Diagnostic Documents (`fem_vacuum_and_diagnostics/`):**
  - `FEM-001`, `VAC-001`, and `DIAG-001`.
- **Added Automated Tooling & GitHub Integration:**
  - `verification/verify_all_derivations.py` (22/22 standalone math & numerical assertions passing).
  - `scripts/check_docs.py` (README-index, portable relative link, pinned JOREK GitHub source line-bound, and math-suite validator).
  - `.github/workflows/verify.yml` (GitHub Actions CI), `templates/BUG_REPORT_TEMPLATE.md`, and `scripts/hooks/pre-commit`.
  - Archived companion top-level reports into `reports/` and converted all internal/source links to portable relative + immutable pinned GitHub blob URLs for `moulin1024/JOREK-DEBUG`.
