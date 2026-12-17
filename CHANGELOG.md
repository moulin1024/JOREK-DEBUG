# Changelog

All notable additions, mathematical verification updates, and bug-status transitions in this repository are recorded here.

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
