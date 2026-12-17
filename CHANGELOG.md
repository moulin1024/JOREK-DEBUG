# Changelog

All notable additions, mathematical verification updates, and bug-status transitions in this repository are recorded here.

## [0.9.0] - 2026-12-17 — Deep Audit Round 5: GMRES/Krylov Solvers, OpenADAS/Tools, & Divertor Strike-Point Diagnostics (8 New Verified Bug Records; 88 Total)

- **GMRES, BiCGStab, STRUMPACK, & Sparse Matvec (`SOLV-006`, `SOLV-007`):**
  - `SOLV-006`: `LIVE DEFAULT` across every 3D (`n_tor > 1`) run in `solvers/mod_gmres2.f90`: exiting at `totit = 0` or any restart boundary leaves `solver%iter_gmres = iter_max` $\to$ `step_success = .false.` falsely aborts converged solves (plus `0/0 = NaN` when `rho == 0` and exact-`maxit` rejection); normalizes relative tolerance by `||M^{-1}(b - A x_0)||` instead of `||M^{-1}b||` (stalling below machine epsilon when $M \approx A$); unguarded happy-breakdown `1/0`; missing rank-0 `MPI_Bcast` exit consensus deadlock under multithreaded BLAS ULP differences; `INTSIZE64` kind mismatch + 32-bit `V` overflow; `#ifdef USE_PASTIX` omits `USE_PASTIX6` silently disabling preconditioning (`row_factor * I`).
  - `SOLV-007`: `solvers/spk.cpp` `spk_delete_factors` hardcodes `<double,int>**` instead of `<double,int_all>**` (C++ template ABI / heap corruption under `STRUMPACK + INTSIZE64`), dead STRUMPACK `< 7` fallback, and process-global `Cblacs_exit(1)` in per-instance `spk_finalize`; `numerics/mod_matv.f90` 32-bit `nnz` truncation & signed 32-bit `iA_start` negative overflow (`-2,147,447,295`); `solvers/mod_bicgstab.f90` commented-out half-step check (`0/0 = NaN`), silent breakdown acceptance as `step_success = .true.`, `USE_PASTIX6` omission, & 32-bit overflow; `mod_newton_methods.f90` `st_found(3)` OOB; latent `real2complex_mod` unqualified `CMPLX` (`float32` truncation), `wsmp_module` `ldb` order, & `mod_dpackgmres` defects.
- **Element Bounding Boxes, Spatial R-Tree, OpenADAS, Coronal, & Tools (`FEM-004`, `CORE-011`):**
  - `FEM-004`: `LIVE DEFAULT` in `diagnostics/RZ_minmax.f90` + `solvers/root.f90`: skips the 2nd interior extremum of S-shaped cubic edges (`0.0` vs `+0.3849`) and rejects `A == 0` (dropping the curved bulge of **every** symmetric quadratic edge $\to$ R-tree drops valid elements with `find_RZ` `ifail = 99`); `RZP_minmax` declares `phi` as **`intent(out)`** (`sNaN`/UB in `STELLARATOR_MODEL`!); `tools/mod_element_rtree.f90` `solve_newton_2d` clamp-after-copy, `nearby_elements` hardcoded `phi = 0`, & `elements_containing_point` unwrapped `phi`.
  - `CORE-011`: `tools/mod_openadas.f90` illegal non-short-circuiting `ubound(a%GRC,3)` on unallocated `PRC`/`CCD` (`DEBUG=1` abort); `tools/mod_interp_splinear.f90` `L2D2interp_grad` unclamped transverse extrapolation diverging/flipping ADAS derivatives at $n_e > 10^{21}\,\text{m}^{-3}$ & `SL2Dinterp` upper-knot secant bug; `tools/mod_coronal.f90` `present(p_Ne_out)` uninit `z_Ne_out`, bypassed `Z_flag` clamping in `pellet_module` Ar/Ne SPI ($Z_{\text{eff}} < 0 / > Z$), & missing quotient-rule term; `radiation_function_diagno.f90` real subscript & index-as-density (`10^{10}\,\text{m}^{-3}`); latent `cartesian_velocity_to_cylindrical` `(R,Z,phi)` handedness flip, `tools/mod_radiation.f90` `log` vs `log10`, & `besselk_cpp.cpp` silent `0.e0`.
- **Live Boundary/Limiter/Strike Infrastructure & Divertor/Field-Line/Wall Postprocessors (`DIAG-006`, `DIAG-007`, `DIAG-008`, `DIAG-009`):**
  - `DIAG-006`: `LIVE` mirror-inverted `(s,t)` parameterization on element sides 3 & 4 (`u` vs `1-u`) across `diagnostics/find_limiter.f90`, `diagnostics/boundary_check.f90`, and `grids/mod_boundary.f90::get_st_on_bnd` (plus `vacuum/mod_vacuum_fields.f90` wrong `i_bas` direction on sides 2 & 4); `grids/mod_boundary.f90::reverse_elem` wiping `%element`/`%side`; `boundary_check.f90` ideal-wall wrong matrix bounds & `psibnd_coils` leak; `equil_info.f90:324` $\to$ `find_strike.f90` 3-vs-2 ABI mismatch & unbounded `R_strike(99)` OOB.
  - `DIAG-007`: `jorek2_strikes_ordered.f90` guaranteed segfault (unallocated `heatflux_par`/`dens_norm`), identically zero `heat_flux.dat` (`psi_s`/`psi_t` never accumulated), & `MPI_DOUBLE_PRECISION` into `INTEGER`/`real*4` overflows; `jorek2_target2vtk.f90` inverted `nV3.n` sign on `s=const` walls, toroidal phase/`n_period` aliasing, $1.5\times$ `nvT_gam`, 2T/corner/`xtime` OOB; `util/plot_wallload.py` overwriting `eload` with `iangle` & infinite-line limiter distance; `divertor_desc.f90` `return` aborting multi-part search.
  - `DIAG-008`: `jorek2_connection2.f90` fatal uninitialized `Zjac` divide-by-zero (`Inf`/`NaN`) on every RMHD step, 2× `real*4` MPI & strike overflows, & missing `dl2` cross-term; `jorek2_connection_flux_aligned.f90` `i_elm=0` OOB, overwritten `rcoord_min_all`, `i_var_n=1`, & wrong `t=0` vertex; `jorek2_connection_stan.f90` `n_mpi=1` skipping 50% core & misaligned `C_all_4`; `jorek2_connection_fmhd.f90` populating empty R-tree before `import_restart`, phase-lagged RK2, `cycle` vs `exit`, & `var_T=0` OOB.
  - `DIAG-009`: `jorek2vtk_GaussVortTerms.f90` triple OOB (`element_neighbours(3,:)` on side 4, `j<=0` at `i=1`), hardcoded `n_var=7`, broken `visco_num_W_2`, missing factor `3.` in `rot_Vstar_2`, & wrong `dS/dpsi` in `Source_term_2`; `jorek2_wall_forces.f90` `rst_file_ind_fmt(-1)` OOB crash on missing restart steps.
- **Verification & Portal:** Extended `verification/verify_all_derivations.py` to **86/86** passing proofs, verified zero commit-author attributions across all tracked docs, and rebuilt the interactive portal with all **88** bug records.

## [0.8.0] - 2026-12-17 — Deep Audit Round 4: Classic Models (`303/401/305/306/710/711`) & Equilibrium/FEM Core (11 New Verified Bug Records; 80 Total)

- **Core Sources (`SRC-005`):**
  - `SRC-005`: `LIVE DEFAULT` across **18 JOREK models** (`001, 180, 183, 199, 303, 305–307, 333, 401, 500–502, 600, 710–712, 750`): `mod_sources.f90` omits `Z > Z_xpoint(2)` upper-PFR mirroring, injecting ~100% core heat & particle sources into the upper divertor PFR ($20.1\times$ at $\psi_n=0.85$, $403\times$ at $\psi_n=0.70$) in every `UPPER_XPOINT` and `DOUBLE_NULL` simulation.
- **Classic Reduced-MHD Models (`RMHD-017`, `RMHD-018`, `RMHD-019`):**
  - `RMHD-017`: `model401` `LIVE DEFAULT` 2T `corr_neg_temp` floors single-species `Ti0`/`Te0` against total `T_1=2*Te_1` ($+36.8\%$ $T$ $\to$ $+119\%$ $\chi_\parallel$, $-37.5\%$ $\eta/\mu/\nu_{ei}$, $+17\%$ $c_s$); wrong 2T diamagnetic init `u=-tauIC*(pi+pe)` vs `-2*tauIC*pi`; namelist omissions silently misrouting RMPs to `(2,3)` and dropping `wall_file` / `gamma_*_stangeby` / `Wdia`.
  - `RMHD-018`: `model303`/`401` unfiltered `boundary_matrix_open` imposing random-sign `Zbig=1e12` Mach-1 flow on closed walls (`bnd=2`) + `1e-6` floor ($10\times$ $c_s$); `model401` unreset `NEO` `amat(7,2)`; `model303` unregularized `1/Btheta2**2` NaN & $1000\times$ `amat_27`; uncapped `eta_T_ohm` ($3.16\times 10^4\times$); `bn_b` missing edge sign flip; `TG_num6/8` `BigR**2` vs `BigR**3`; $\partial_s\partial_t(R^2\Omega)$ copy-paste typos.
  - `RMHD-019`: `model305`/`306` Mach-1 `Vpar` overwriting `var_jec`/`var_jec2` + guaranteed `Inf*0=NaN` for `n_tor>=2` + `0/0=NaN` open BC; hard compile failures (undeclared `Omega`/`dOmega_*`, `model306` `aux_nodes` ABI); `Vt0` missing $2\pi R^2/F_0$; `TG_num6` $R\times$.
- **Full-MHD Tokamak Models (`FMHD-007`, `FMHD-008`):**
  - `FMHD-007`: `model710` `eq_aux` stack buffer overflow (`n_aux_var=12 > n_var=8` under `'epf'`, corrupting adjacent Gauss point `PI_RR..PI_RZ`) + absent `aux_nodes` deref; unreset `ELM_pnn` growing unboundedly (`710/711/712/750`); `model711`/`712` uncapped `eta_T_ohm` ($3.16\times 10^{10}\times$).
  - `FMHD-008`: `model710/711/712/750` `LIVE DEFAULT` centrifugal Jacobian `2*Up*Up0**2/R` (sign flip for $U_{\phi 0}<0$); `eta_ARAZ_const` missing toroidal curl; `JZ0_AR__p` `/R**2` ($36\times$ ITER); 3D Hall Jacobian sign flip & missing cancellation; strong-form Mach-1 `bn` extra `/R`, late `cs_direction=1` inflow reversal, spurious `factor*R_b/R`, `L_b^2` scaling mismatch, overwritten `index_node` (`n_order>=5`); open-BC `bf_t` dumped into tangential columns.
- **Bi-Quintic FEM, Matrix Assembly, & Sparse Solvers (`FEM-003`, `SOLV-004`, `SOLV-005`):**
  - `FEM-003`: Symbolically verified `elements/mod_basisfunctions.f90` clean, while exposing 3 bi-quintic (`n_order>=5`) bugs: broken $C^2$/$G^2$ continuity (`size(5:6)=1` $\to$ $4\times$ curvature jump on 2:1 mesh), `fix_axis_nodes` leaving DOFs `6..9` unpenalized (singular matrix), and 12-model Mach-1 `H1_ss(1,2)==0` instead of `H1_ss(1,3)==20`.
  - `SOLV-004`: `construct_matrix_mod` `keep_n0_const` corrupting all $n>0$ cosine preconditioner diagonals with `1e15` & broken `#ifdef JECCD` loop; `treat_axis` `i_harm(i)` heap overflow; free-boundary `DIRECT_CONSTRUCTION` null-ptr segfault & hardcoded `i_tor` bounds; `mod_poiss` untransformed `ELM_axis`/`ELM_bnd` & singular free-boundary axis GS; `update_values` compounded $P(m)\cdots P(1)$ corruption.
  - `SOLV-005`: PaStiX 6 `coicsr` heap overflow (`ac_mat%ng` vs `n_d`) & `-DUSEMKL -DINTSIZE64` equilibrium CSC corruption; `convert2csr` OOB/ABI; 5-file 32-bit `INTSIZE64` negative-index truncation; BCSR `block_size=1` OOB; `type_SP_MATRIX` `iblockptr` leak, stale `bcsr_mapped`, & aliased `move_to` pointers.
- **Equilibrium, Profiles, & Core Driver (`CORE-009`, `CORE-010`):**
  - `CORE-009`: `equil_info.f90` `LIVE DEFAULT` `ES%LCFS_is_lost` MPI rank split (rank 0 SOL `1.01` vs workers physical $\psi_N$) + guaranteed `-Inf`/`SIGFPE` in `LCFS_shape_parameters`; Full-MHD `psi_axis_init=0` divide-by-zero; `find_xpoint` uninitialized `i_elm_xp_init` OOB segfault & false `ifail=0`.
  - `CORE-010`: `jorek2_main.f90` `LIVE DEFAULT` multi-rank unguarded `export_restart('jorek_equil_rz')` race with empty worker ranks, uninitialized `freeb_equil2`, & `REDO_LU`/`STOP_NOW` collective MPI deadlock; `equilibrium.f90` 2T uninitialized/stale `Z` (`SIGFPE` in Full-MHD) & omitted Full-MHD `psi_offset_freeb` subtraction; `kinetic_main` `DIRECT_CONSTRUCTION` segfault & $n_{\text{tor}}\times$ `pc%row_index` overflow; `mod_iterate2area` uninitialized/stale `area`; `datatypes/profiles.f90` `constructProf` zeroing `len`.
- **Provenance & Verification:** Removed all commit author attributions across all 71 tracked docs (253 clickable GitHub commit links), extended `verification/verify_all_derivations.py` to **78/78** passing proofs, and rebuilt the interactive portal with all **80** bug records.

## [0.7.0] - 2026-12-17 — Deep Audit Round 3 (18 New Verified Bug Records Across Unaudited Subsystems; 69 Total)

- **MPI, Restarts, Solvers, & Grids (`SOLV-002`, `SOLV-003`, `FEM-002`):**
  - `SOLV-002`: `LIVE DEFAULT` 156-byte `.bss` MPI unpack overflow on scalar `proj_collection_period` + 20/180-byte `kin_bg_coll_type` truncation in `broadcast_phys.f90`; `LIVE DEFAULT` HDF5 restart corruption wiping 2nd X-point histories (`R/Z/psi_xpoint_t`); `mod_export_restart` `t_energies2/3/4` self-assignment; 4 binary/HDF5 restart bugs; 32-bit `INTSIZE64` negative-offset overflow in `matrix_split_reduce`/`matrix_split_bcast`.
  - `SOLV-003`: Uninitialized `mmss%mumps_ordering`/`use_BLR_compression`/`epsilon_BLR` in `mod_mumps.f90`, `pc%row_factor` overwrite in `mod_preconditioner.f90`, and guaranteed crash on `rhon_file /= 'none'` (`derive_num_profiles` + `broadcast_num_profiles`).
  - `FEM-002`: `mod_exchange_indices` breaks free-boundary MPI DOF bijection (duplicate/missing matrix rows), `mod_find_rz_nearby` axis-crossing clobber/deletion, `mod_interp` inverted `ddHZ`/`R_tphi`, `mod_eqdsk_tools` row-tail overflow, `finish_grid`/`find_theta_psi` bugs, and latent AMR `refinement/` defects.
- **Pellet, SPI, MGI, Poisson & Shared Physics (`SRC-003`, `SRC-004`, `CORE-007`, `CORE-008`):**
  - `SRC-003`: SPI explicit-Euler radius mass creation ($+6.8\text{–}330\%$ excess mass) & uncapped burnout, multi-injector `spi_tor_rot` spiral reversal, 2T pellet uninitialized `T0_corr` infinite mass, and `mod_source_shape` seam truncation.
  - `SRC-004`: Exact $-50\%$ $\text{D}_2$ MGI mass loss (unused `mol_atom`), Neon `mnum=20.2` in `mod_neutral_source` `ASDEX_MGI` ($2.11\times$ too slow), wrong `L_tube/(3*c0)` shift, and uninitialized `spi_vol_tmp_drift`.
  - `CORE-007`: `mod_poiss.f90` overwrites perturbation solves (`itype=1,2,3,-2`) & applies GS `amix` to linear projections ($-25\text{–}100\%$), compounded by hardcoded `i_harm=1` across 13 RMHD `initial_conditions.f90`.
  - `CORE-008`: Full-MHD `F_profile` free-boundary force-balance violation & X-point $-50\%$ overwrite, `neutral_density` spurious `prof1+` in $Z$-derivatives, `equil_info` double-null/X-point bugs, and `diffusivities` SOL anti-diffusion.
- **Specialized Reduced-MHD Models (`RMHD-014`, `RMHD-015`, `RMHD-016`):**
  - `RMHD-014`: `model502` `LIVE DEFAULT` `0/0=NaN` in `dnu_e_imp_dTe`, `model501/502` unconverted `d2Z_imp_dT2` ($\sim 10^{17}\times$), `model501` $R^4$ Ohmic `amat_63`, dropped `amat_58_k/n`, and `model502` 2T Ohm's law using `pi0` + halved `tauIC`.
  - `RMHD-015`: `model501` open-BC wrong DOF `j/l` & `eq_t=0`, `model502` missing `Te` in `cs0` ($\sqrt{2}\times$) & missing $T$ in `amat_62/92` ($10^3\text{–}10^4\times$), `model500` double `tstep`, and `model501`/`333` integer `(3/2)=1` / `sqrt` Mach-1 Jacobians.
  - `RMHD-016`: `model307`/`333` FFT toroidal-derivative bugs, `model500` double `xjac*theta*tstep` & inverted `amat(8,2)`, `model305/306` `Btheta2/BigR` ($R\times$) & axis `1/Btheta2**2`, and `model333` uninitialized 3D pellet `phi`.
- **Kinetic Particles Part 2 (`PART-010`, `PART-011`, `PART-012`, `PART-013`):**
  - `PART-010`: Stellarator `calc_EBpsiU` reverses $\mathbf{E}_{\text{es}}$ ($200\%$ $\mathbf{v}_{E\times B}$ reversal & $2\times$ spurious $E_\parallel$), `calc_vvector` hardcoded `[1,2,7]`, uninit Full-MHD `psi`/`U`, and `mod_fields_linear` $N\times$ $E_\phi$ blow-up.
  - `PART-011`: 4-file `part_group_configs(i)` mis-indexing, restart resize wiping 100% of particles, MPI puffing $-84.4\%$ mass loss, and manual-seed MPI RNG clones + missing interim checkpoint write.
  - `PART-012`: `current_pdf` core/vacuum inversion for $j_\phi < 0$, `maxwell_phiplanes` uninit tail/hang, broken `include_vpar` ($\sim 10^6 B$), `re_gaussian` `NaN`/race, and volume recombination $-33\text{–}67\%$ energy / factorial crash.
  - `PART-013`: 3D wall collision grazing-hit drops (`epsilon=1e-6` [$\text{m}^2$]) & pointer UB, relativistic $+511\,\text{keV}$ energy error, GC $P_\phi$ use-before-assignment + signed `mu`, uncoupled projection corner/zonal bugs, and multi-group double-counting.
- **Live & Postprocessor Diagnostics + IMAS (`DIAG-002`, `DIAG-003`, `DIAG-004`, `DIAG-005`):**
  - `DIAG-002`: Live `integrals_3D` 2T drops $T_e$ ($2\times$ thermal, $2.83\times$ Ohmic, $3.12\times$ pellet) & omits `n_period` on Volume/live pellet/neutrals; live `energy.f90` hardcoded `eq_g(5)` OOB; live Full-MHD `determine_q_profile` omits perturbed $B_\phi$.
  - `DIAG-003`: `jorek2_diagno[_spi]` missing `MPI_COMM_RANK` ($N_{\text{MPI}}\times$ core replication), `jorek2_powers` $+50\%$ kinetic / missing `* normal` / $+66.7\%$ wetted area, `jorek2_postproc` (5 bugs), and `integrals.f90` stale SOL sources.
  - `DIAG-004`: `jorek2vtk` ($4.83\times 10^{22}$ `Ionis_Jm-3`, stale `BigR` Joule, `Vsound/Btot`, OOB `i_tor`, `mod_poloidal_currents` $7\times$), `jorek2vtk_3d` flipped helicity ($q\to -q$), `jorek2_SOLcurrent` $1.96\times$ Spitzer, `q_fmhd`/`q_stel`/`jorek2_poincare`/`jorek2_fast_camera`/`CARIDDI_wall_curr`.
  - `DIAG-005`: IMAS `jorek2_IDS` `projections00001.h5.h5` abort & constant `time_SI`, missing `fact_psi=-2*pi` & inverted `critical_type`, flipped vacuum sine handedness, and `ion(2)` double-allocation.
- **Verification & Portal:** Extended `verification/verify_all_derivations.py` to **67/67** passing proofs and auto-rebuilt the interactive GitHub Pages portal with all **69** bug records.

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
