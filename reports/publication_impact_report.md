# JOREK Bug Audit — Publication Impact Assessment

Audit baseline: `upstream/develop` ([`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e), audited 2026-12-17).  
Companion technical catalog: [`deep_bug_audit_report.md`](./deep_bug_audit_report.md) and [`math_refactoring_report.md`](./math_refactoring_report.md).

> **Scientific Caveat & Methodology:** A bug in a codebase does **not** automatically invalidate a paper that used JOREK. Every item below was cross-checked against:
> 1. Exact `git blame` / `git log -S` introduction date and commit,
> 2. Active production reachability (verifying callers rather than assuming dead/test code is executed), and
> 3. Whether the bug alters **converged physical solutions** vs. only **postprocessing diagnostics**, **Newton Jacobians**, or **loud runtime crashes**.
>
> Actual impact on any specific paper depends on the exact commit hash, namelist parameters, build flags, and postprocessing scripts used in that study.

---

## Summary Matrix

| # | Bug | File(s) | Introduced (`git blame`) | Quantitative / Physical Effect | Impact Scope |
|---|---|---|---|---|---|
| A1 | PCG32 MPI superblock `jump_ahead` (`-n`, missing `n_dims`) + `find_theta_psi` missing `(u2 - u1)` | `tools/mod_pcg32.f90`, `tools/mod_pcg32_rng.f90` (PR #90), `grids/grid_utils/find_theta_psi.f90:155-160` | `2018-04-17` ([`11f59184c`](https://github.com/iterorganization/JOREK/commit/11f59184c0bfa4250548b8e43947c4490cc78e07)); `tae_loop` `2020-10-08` ([`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6)); `find_theta_psi` `2016-12-15` ([`6ba660980`](https://github.com/iterorganization/JOREK/commit/6ba6609804eb02c92b446290bf8edf04d3729b05)) | ~78% exact scalar duplicates & 48.6% duplicate 8D particle-trial vectors on 4 MPI ranks; collapses effective marker count & increases Monte Carlo noise | Converged physics (multi-MPI runs using `pcg32_rng()`) |
| A2 | ASDEX-U DMV MGI valve formula `exp(-dt_open/(2*gam))` | `models/mod_injection_source.f90:243`, `models/mod_neutral_source.f90:140` | `2015-03-18` ([`08043628c`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd)) | +20% to +83% upward jump in injection rate at `t = dt_open` (`1.0–1.5 ms`) and matching overshoot of DMV reservoir inventory | Converged physics (only when `ASDEX_MGI = .true.`) |
| A3 | SPI shard rotation sign error (`- cos(spi_rotation_02)`) & `pellet_source2` mutating `phi` | `models/pellet_module.f90:893-895`, `L68,83` | `2019-08-24` ([`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5)); `2020-04-09` ([`0a65531be`](https://github.com/iterorganization/JOREK/commit/0a65531be458b097af976b7ca0c248a3660144f3)) | Flips sign of toroidal shard velocity & breaks speed conservation for toroidally inclined SPI; mirrors $\phi > \pi$ to $2\pi-\phi$ when `use_pellet` + MGI/SPI combined | Converged physics (only when `spi_Vel_RxZref /= 0` or `use_pellet` + MGI/SPI) |
| A4 | 2025 kinetic neutrals VHS missing `sqrt`, fluid D/T sputtering `abs(fluid_Z)`, `ics` `imp_P_rad` double-dt division, & `sample_discrete` bin 1 unreachable | `particles/mod_neutral_collision.f90:395`, `particles/mod_particle_wall_interaction.f90:1825`, `particles/mod_particle_evolution.f90:112,670`, `tools/mod_sampling.f90:390-405` | `2025-05-27` ([`24e5d8aef`](https://github.com/iterorganization/JOREK/commit/24e5d8aef12d31b03191cf9deda1a802c95d577f)); `2025-02-25` ([`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3)); `2025-03-07` ([`521ee734a`](https://github.com/iterorganization/JOREK/commit/521ee734aee5bed6c1a20051c589266800b9a452)); `2020-10-08` ([`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6)) | +33.3% neutral-neutral momentum-transfer cross-section bias; D (`-2`)/T (`-3`) treated as $q=2,3$ (orders-of-magnitude W sputtering overestimate + 60–120% heat-flux overestimate); $10^6\text{–}10^9\times$ `imp_P_rad` error; `q_coronal` cannot sample $q=0$ | Converged physics (2025–2026 neutral/sputtering studies; `2020–2026` `q_coronal`) |
| A5 | Stellarator `model183` open BC missing `/BigR`, `energy3d` passing `i=5` to `get_chi`, `dHZ_coord` inverted sign | `models/model183/mod_boundary_matrix_open.f90:348-349`, `diagnostics/mod_energy3D.f90:99`, `elements/mod_interp.f90:554,570,644-645` | `2021-09-22` ([`15a2469ea`](https://github.com/iterorganization/JOREK/commit/15a2469ea54be3387c2b5281a27e4c143bfae52f)); `2021-07-01` ([`f8249b389`](https://github.com/iterorganization/JOREK/commit/f8249b38915019d415149efcd6ef938647f84d01)); `2024-09-28`/`2024-10-09` ([`bbcfb5617`](https://github.com/iterorganization/JOREK/commit/bbcfb56176152adc7d2b0732f2d419b54d3d76bb), [`e3dae8e85`](https://github.com/iterorganization/JOREK/commit/e3dae8e85c1b9e76b409987bdecdcb80b34fc110)) | Natural `zj` BC off by $R$ (~5.5× in W7-X) when `bc_natural_open = .true.`; `W_mag`/`W_kin` corrupted when non-`USE_DOMM`; stellarator particle `R_phi`/`Z_phi` negated | Converged physics & diagnostics (stellarator runs matching flags) |
| A6 | Free-boundary PF coil clamping sign flip & `vacuum_plasma_fields` wrong `i_bas` index | `vacuum/vacuum_response.f90:2492-2497`, `vacuum/mod_vacuum_fields.f90:706-707` | `2020-11-18` ([`9059e01c8`](https://github.com/iterorganization/JOREK/commit/9059e01c87d8287f3ab78ad3ac34245e199ad896)); `2024-08-14` ([`990f95de0`](https://github.com/iterorganization/JOREK/commit/990f95de02b504b9a883b430d80e01b342a3d4a0)) | Coil clamp sets `sign*I_max - delta` (flips sign & violates `I_coils_max`); transverse derivative used on boundary triangles | Converged physics (if `I_coils_max` hit) & post-Aug-2024 vacuum diagnostics |
| A7 | Hermite–Birkhoff `P_ttime` transposition (`values(:,4,3)`) & GC gyroperiod floor missing `EL_CHG` | `particles/mod_fields_hermite_birkhoff.f90:234`, `particles/pushers/mod_gc_relativistic.f90:220` | `2020-02-21` ([`582c11a72`](https://github.com/iterorganization/JOREK/commit/582c11a726a7de2df010fe0022609a0ccb3e24d2)) | Corrupts $\partial_t \mathbf{b}$ (`dbdt`) in relativistic GC pushing when Hermite–Birkhoff time interpolation is selected | Converged physics (only when HB time interpolation enabled) |
| B1 | `new_diag` curvature missing `BR/BZ/Btor`, `Mach_pol == 0`, `mod_integrals3D` `Bnorm` + 8 OpenMP races, `UPPER_XPOINT` domain bug | `diagnostics/new_diag/mod_expression.f90:1297,1336,1494`, `diagnostics/mod_integrals3D.f90`, `models/domains.f90:78-86`, `diagnostics/jorek2vtk.f90:1492,1684` | `2011–2020` ([`f37a63e3c`](https://github.com/iterorganization/JOREK/commit/f37a63e3c146eb5d69490c8d5771908d6ace236c), [`c961e0554`](https://github.com/iterorganization/JOREK/commit/c961e05543f810c8510a9ff6023e9e38b8884930), [`9515b7407`](https://github.com/iterorganization/JOREK/commit/9515b74077629d34d1ef268c5ff0a010de0867ca), [`e2a439232`](https://github.com/iterorganization/JOREK/commit/e2a439232c3f014e3c77224e99b1b60bed7ba03f)) | Dimensionally wrong `curvat_*`/`gradPdotCurv`; `Mach_pol` identically `0`; corrupted `int_B_norm` & OpenMP-parallel `SAW_tot`/`Px`/`Py`; broken `UPPER_XPOINT` domain integrals | Diagnostics / plots only (MHD state unaffected) |

---

## Category A — Bugs Capable of Silently Altering Converged Physics Results

### A1. PCG32 MPI Superblock `jump_ahead` Overlap (`tools/mod_pcg32.f90`, `tools/mod_pcg32_rng.f90` — PR #90) + `find_theta_psi` Missing `(u2 - u1)`
- **Origin:** `pcg32_jumpahead` (`delta = -n`) and missing `n_dims` scaling introduced `2018-04-17` ([`11f59184c`](https://github.com/iterorganization/JOREK/commit/11f59184c0bfa4250548b8e43947c4490cc78e07)). Hardcoded `pcg32_rng()` calls in `particles/examples/tae_loop.f90_dep:113`, `tae_phase_space_project.f90_dep:116`, and `full_coupling.f90_dep:100` date back to `2020-10-08` ([`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6)), and remain hardcoded for `'maxwell'` and `'experimental'` in `particles/initialisers/mod_particle_group_init.f90:132,149`. `grids/grid_utils/find_theta_psi.f90:155-160` (missing `(u2 - u1)` chain-rule factor in cubic Hermite interpolation) dates to `2016-12-15` ([`6ba660980`](https://github.com/iterorganization/JOREK/commit/6ba6609804eb02c92b446290bf8edf04d3729b05)) and is called directly inside `initialise_particles_maxwell*`.
- **Physical effect:** Across 4 MPI ranks × 3 superblock iterations (`n_dims = 8`), `upstream/develop` produces **78.0% exact duplicate scalar draws** and **48.6% bit-for-bit duplicate 8D particle-trial vectors** (plus 19–31% within-rank self-reuse across iterations). In multi-MPI kinetic/hybrid simulations, this collapses effective Monte Carlo statistics and increases marker noise (linear growth rates may still agree with benchmarks if per-rank marker count was already large enough).
- **Potentially affected publications (`2020–2026`, multi-MPI runs initialized with `pcg32_rng()`):**
  - T. J. Bogaarts et al., *"Development and application of a hybrid MHD-kinetic model in JOREK"*, *Physics of Plasmas* **29** (2022) — ITPA TAE hybrid kinetic-MHD benchmarks (uses `tae_loop` / `initialise_particles_maxwell*` with `pcg32_rng()`).
  - Subsequent `2022–2026` multi-MPI energetic-particle / experimental-distribution JOREK studies using `initialise_particles_maxwell*` or `initialise_particles_experimental` (including overview sections in M. Hoelzl et al., *Nuclear Fusion* **64**, 112016 (2024) and M. Hoelzl et al., *Nuclear Fusion* (2026)).
- **Unaffected:** Studies using `sobseq_rng()` (e.g., D. C. van Vugt et al., *"Kinetic modeling of ELM-induced tungsten transport in a tokamak plasma"*, *Physics of Plasmas* **26** (2019), `W_example.f90_dep`) or time-evolution RNGs initialized via `setup_shared_rngs`.

---

### A2. ASDEX Upgrade DMV MGI Time-Evolution Formula `exp(-dt_open/(2*gam))`
- **Locations:** `models/mod_injection_source.f90:235-247` (`dt_open = 1.0d-3`) and `models/mod_neutral_source.f90:132-144` (`dt_open = 1.5d-3`).
- **Origin:** Introduced `2015-03-18` ([`08043628c`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd): *"Update of model500 to include recombination and radiation for deuterium MGI, as well as realistic sources of neutrals (D2 MGI) for JET and ASDEX"*) and propagated across `model500`, `model501`, `model502`, `model401`, `model600`, `model712`, and `model750`.
- **Trigger condition:** Only executes when `ASDEX_MGI = .true.`. Does **not** affect `JET_MGI` or prescribed constant-rate `ns_amplitude`.
- **Quantitative impact:** For ASDEX-U DMV parameters (`gam ~ 365 s⁻¹` for Ne to `810 s⁻¹` for D2), the true continuity factor `exp(-dt_open * gam / 2)` is `0.833` (Ne, 1 ms) / `0.667` (D2, 1 ms) / `0.545` (D2, 1.5 ms), whereas buggy `exp(-dt_open / (2 * gam))` evaluates to `0.999999`. At `t = dt_open`, the gas injection rate jumps discontinuously upward by **+20% to +83%**, and total injected particle count exceeds the DMV reservoir inventory by the same margin.
- **Potentially affected publications (`2015–2026`, ASDEX-U MGI studies with `ASDEX_MGI = .true.`):**
  - ASDEX Upgrade MGI sections in A. Fil's PhD thesis (2015), E. Nardon et al., *"Progress in understanding disruptions triggered by massive gas injection via 3D non-linear MHD modelling with JOREK"*, *Plasma Physics and Controlled Fusion* **59** (2017), and M. Hoelzl et al., *Nuclear Fusion* **61**, 065001 (2021) & **64**, 112016 (2024) — wherever `ASDEX_MGI = .true.` was used.
- **Unaffected:** JET MGI studies (e.g., A. Fil et al., *"Three-dimensional non-linear magnetohydrodynamic modeling of massive gas injection triggered disruptions in JET"*, *Physics of Plasmas* **22** (2015)), which used `JET_MGI`.

---

### A3. Shattered Pellet Injection (SPI) Velocity Rotation Sign Error & `pellet_source2` Mutating `phi`
- **Locations:** `models/pellet_module.f90:893-895` (`init_spi_pellets`) and `models/pellet_module.f90:68, 83` (`pellet_source2`, called from `model500/600/712/750` before MGI/SPI sources).
- **Origin:** `2019-08-24` ([`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5)) for `spi_Vel_RxZ_tmp`; `2020-04-09` ([`0a65531be`](https://github.com/iterorganization/JOREK/commit/0a65531be458b097af976b7ca0c248a3660144f3)) for `pellet_source2`.
- **Trigger conditions:**
  - `spi_Vel_RxZ_tmp` (`- cos(spi_rotation_02)` instead of `+ cos(spi_rotation_02)`): **unaffected** for purely radial SPI (`spi_Vel_RxZref == 0`, where `cos(spi_rotation_02) == 0`). For **any toroidally inclined SPI** (`spi_Vel_RxZref /= 0`), the sign of the toroidal shard velocity component is inverted (`-spi_Vel_RxZref` instead of `+spi_Vel_RxZref`) and the non-orthogonal rotation distorts shard speeds for `spi_angle > 0`.
  - `pellet_source2` mutating `phi`: **only** affects simulations running `use_pellet = .true.` together with MGI/SPI in the same run (`phi > pi` is mirrored to `2*pi - phi`, zeroing sources at $\phi_0 \in (\pi, 2\pi)$ and doubling those in $(0, \pi)$).
- **Potentially affected publications (`2019–2026`, ONLY if toroidally inclined SPI `spi_Vel_RxZref /= 0` or combined pellet + MGI/SPI was configured):**
  - M. Hoelzl et al., *"First predictive simulations for deuterium shattered pellet injection in ASDEX Upgrade"*, *Physics of Plasmas* **27**, 022510 (2020).
  - D. Hu et al., *"Radiation asymmetry and MHD destabilization during the thermal quench after impurity shattered pellet injection"*, *Nuclear Fusion* **61** (2021).
  - Subsequent `2021–2026` AUG / JET / ITER / KSTAR SPI studies (D. Hu, M. Kong, S.-J. Lee, E. Nardon, M. Hoelzl et al., and SPI sections of M. Hoelzl et al., *Nuclear Fusion* **64**, 112016 (2024)) where angled toroidal SPI barrels were modeled.

---

### A4. 2025 Kinetic Neutral VHS Collisions, Fluid D/T Sputtering, `ics` Radiation Projection, & `sample_discrete` Bin-1 Bug
- **Locations & origins:**
  - `particles/mod_neutral_collision.f90:395` (`Theta = PI - 2*asin(RN(4))` missing `sqrt`): `2025-05-27` ([`24e5d8aef`](https://github.com/iterorganization/JOREK/commit/24e5d8aef12d31b03191cf9deda1a802c95d577f)) — biases neutral-neutral scattering backward (`<cos Theta> = -1/3` instead of `0`), inflating momentum-transfer cross section by **+33.3%** and distorting viscosity cross section by **-20%**.
  - `particles/mod_particle_wall_interaction.f90:1825` (`q = min(abs(this%fluid_Z), 4)`): `2025-02-25` ([`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3)) — maps Deuterium (`Z = -2`) to `q = 2` and Tritium (`Z = -3`) to `q = 3`, raising sheath acceleration $3qT_e$ from $3T_e$ to $6T_e$ / $9T_e$ (orders-of-magnitude overestimate of near-threshold D/T-on-W sputtering yields and +60–120% overestimate of diagnostic incident wall heat flux).
  - `particles/mod_particle_evolution.f90:112, 670`: `2025-03-07` ([`521ee734a`](https://github.com/iterorganization/JOREK/commit/521ee734aee5bed6c1a20051c589266800b9a452)) — divides `imp_P_rad` by `tstep_part_adj` and again by `sim%tstep_fluid_si`, overestimating projected impurity radiated power by $1/\Delta t_{\text{part}} \sim 10^6\text{–}10^9\times$.
  - `tools/mod_sampling.f90:390-405` (`sample_discrete`): `2020-10-08` ([`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6)) — bin `1` is permanently unreachable for `size(p) >= 3`, making charge state `q = 0` impossible to sample in `q_coronal`.
- **Potentially affected publications:**
  - **2025–2026 studies & preprints (earlier 2019–2024 neutral/tungsten papers such as D. C. van Vugt *Phys. Plasmas* 2019 and S. Q. Korving *Phys. Plasmas* 2023/2024 predate the Feb–May 2025 bugs!):**
    - D. Maris et al. (2026), *"JOREK transient detachment simulations with kinetic neutral collisions: initial results for ASDEX Upgrade"* (directly uses VHS neutral-neutral collisions).
    - M. Hoelzl et al., *"Advances in 3D transient plasma dynamics and control through MHD and hybrid fluid-kinetic simulations with JOREK"*, *Nuclear Fusion* (2026) (co-authored by D. Maris, S. Korving, G. Su — covers kinetic neutral collisions, fluid-driven D/T sputtering, and `ics` impurity coupling).
    - Y.-C. Liang et al., *"JOREK simulations of the X-point radiator formation and its movement in ASDEX Upgrade"*, *Physics of Plasmas* (2026) (if kinetic neutral collisions or `ics` were enabled).
    - Any `2020–2026` kinetic impurity simulation using `q_coronal` (`sample_discrete`).

---

### A5. Stellarator JOREK3D Open-Boundary `zj` BC, `energy3d` Mode Energies, & Particle-Tracing Derivatives
- **Locations & origins:**
  - `models/model183/mod_boundary_matrix_open.f90:348-349, 469-470`: `2021-09-22` ([`15a2469ea`](https://github.com/iterorganization/JOREK/commit/15a2469ea54be3387c2b5281a27e4c143bfae52f)) — missing `/BigR` factor fails to cancel dominant toroidal second derivative by factor $R$ (~5.5× in W7-X) when `bc_natural_open = .true.`.
  - `diagnostics/mod_energy3D.f90:99`: `2021-07-01` ([`f8249b389`](https://github.com/iterorganization/JOREK/commit/f8249b38915019d415149efcd6ef938647f84d01)) — passes exhausted vertex loop counter `i = 5` instead of `ife` as `i_elm` to `get_chi`, corrupting `W_mag`/`W_kin` whenever compiled **without `USE_DOMM`** (GVEC vacuum correction `get_chi_corr` / `get_chi_corr_ext`).
  - `elements/mod_interp.f90:554, 570, 644-645`: `2024-09-28` / `2024-10-09` ([`bbcfb5617`](https://github.com/iterorganization/JOREK/commit/bbcfb56176152adc7d2b0732f2d419b54d3d76bb), [`e3dae8e85`](https://github.com/iterorganization/JOREK/commit/e3dae8e85c1b9e76b409987bdecdcb80b34fc110)) — negates all `dHZ_coord` (`R_phi`, `Z_phi`) and copies `H_s` into `R_tphi`/`Z_tphi` in `interp_PRZP_1`/`2`.
  - `models/mod_chi.f90:531`: `2026-05-07` ([`192b82eec`](https://github.com/iterorganization/JOREK/commit/192b82eec26a7ef423d2acbc4b46f4496387ce8d)) — sets `get_chi_corr_ext(0,1,1) = B_p(3)` instead of `B_p(2)`.
- **Potentially affected publications:**
  - R. Ramasamy et al., *"Nonlinear MHD modeling of soft $\beta$ limits in W7-AS"*, *Nuclear Fusion* **64**, 086030 (2024) and R. Ramasamy et al., *"A comparison of low-n Mercier unstable Wendelstein stellarators and quasi-interchange modes in tokamaks"*, *Journal of Plasma Physics* **91**, E119 (2025) — specifically `energy3d` (`W_mag`/`W_kin`) diagnostics if non-`USE_DOMM`, and any post-Oct-2024 stellarator particle tracing.
  - Any `2022–2026` open-boundary (`bc_natural_open = .true.`) stellarator divertor simulation using `model183`.
- **Unaffected:** Fixed-boundary Dirichlet Dommaschk-potential (`USE_DOMM`) benchmarks such as W7-A in N. Nikulsin et al., *"JOREK3D: An extension of the JOREK nonlinear MHD code to stellarators"*, *Physics of Plasmas* **29**, 063901 (2022).

---

### A6. Free-Boundary Active PF Coil Clamping & Vacuum Field Postprocessing
- **Locations & origins:**
  - `vacuum/vacuum_response.f90:2492-2497`: `2020-11-18` ([`9059e01c8`](https://github.com/iterorganization/JOREK/commit/9059e01c87d8287f3ab78ad3ac34245e199ad896)) — coil current clamp computes `sign*I_max - delta` instead of `sign*I_max`, flipping sign and violating `I_coils_max`.
  - `vacuum/mod_vacuum_fields.f90:700-709`: `2024-08-14` ([`990f95de0`](https://github.com/iterorganization/JOREK/commit/990f95de02b504b9a883b430d80e01b342a3d4a0)) — uses `node%x(1, i_bas, 1:2)` instead of `direction(i_vertex, i_bas)` on boundary triangles.
- **Potentially affected publications:**
  - Free-boundary VDE / active vertical-position feedback studies (e.g., M. Hoelzl et al., *Nuclear Fusion* **61**, 065001 (2021); N. Schwarz et al., *"The mechanism of the global vertical force reduction in disruptions mitigated by massive material injection"*, *Nuclear Fusion* **63**, 126016 (2023); F. J. Artola et al., *"Modelling of vertical displacement events in tokamaks: status and challenges ahead"*, *Plasma Physics and Controlled Fusion* **66**, 055015 (2024)) — **only if** PF coil current limits `I_coils_max` were hit during a simulation, plus post-Aug-2024 synthetic magnetic diagnostics computed via `vacuum_plasma_fields`.

---

### A7. Relativistic Particle Pushers & Hermite–Birkhoff Field Interpolation
- **Locations & origins:**
  - `particles/mod_fields_hermite_birkhoff.f90:234`: transposed `values(:,4,3)` instead of `values(:,3,4)` corrupts `P_ttime` ($\partial_t\mathbf{b}$) for relativistic GC runs using Hermite–Birkhoff time interpolation.
  - `particles/pushers/mod_gc_relativistic.f90:220`: `2020-02-21` ([`582c11a72`](https://github.com/iterorganization/JOREK/commit/582c11a726a7de2df010fe0022609a0ccb3e24d2)) — gyroperiod timestep floor missing `EL_CHG` (off by $1.6\times 10^{-19}$).
  - `particles/pushers/mod_kinetic_relativistic.f90:349`: `2020-02-19` ([`c21b704b9`](https://github.com/iterorganization/JOREK/commit/c21b704b9597715c3611498426f7f5e16feaba21)) — `runge_kutta_fixed_dt` passes `int(particle%p)` instead of `int(particle%q)` (causes obvious trajectory blowup if ever run).
- **Potentially affected publications:**
  - `2020–2026` relativistic guiding-center runaway-electron studies (e.g., K. Särkimäki et al., *"Confinement of passing and trapped runaway electrons in the simulation of an ITER current quench"*, *Nuclear Fusion* **62** (2022) and follow-up RE studies) **only if** Hermite–Birkhoff time interpolation was selected over linear interpolation.
- **Unaffected:** C. Sommariva et al., *"Electron acceleration in a JET disruption simulation"*, *Nuclear Fusion* **58**, 016043 (2018) (used the volume-preserving full-orbit pusher); `mod_ccoll_relativistic.f90` is only wired to `test_bump.f90` and `ccoll_generate_L0L1.f90`, not main production pushers.

---

## Category B — Published Diagnostic Figures Potentially Affected (Underlying MHD State Unaffected)

- **Magnetic curvature (`curvat_R/Z/phi`, `gradPdotCurv`) & `Mach_pol` in `new_diag` (`diagnostics/new_diag/mod_expression.f90:1297, 1336, 1494`):**
  - `B_R`/`B_Z` missing `BR*`/`BZ*`/`Btor*` introduced `2020-09-15` ([`e2a439232`](https://github.com/iterorganization/JOREK/commit/e2a439232c3f014e3c77224e99b1b60bed7ba03f)); `Mach_pol = Vtheta / Vsound` computed before `Vtheta` introduced `2014-02-17` ([`c961e0554`](https://github.com/iterorganization/JOREK/commit/c961e05543f810c8510a9ff6023e9e38b8884930)).
  - Affects any `2020–2026` ELM / ballooning / interchange drive diagnostic figure computed via `jorek2_postproc` / `new_diag` (e.g., A. Cathey et al., *Nuclear Fusion* **60**, 124007 (2020) and follow-up ELM/interchange analyses), and yields identically `0.0` for `'Mach_pol'`.
- **3D Integral Diagnostics (`diagnostics/mod_integrals3D.f90:1981` & 8 missing OpenMP reductions):**
  - Swapped and unnormalized `Bnorm` (`int_B_norm`, introduced `2019-05-09`, [`9515b7407`](https://github.com/iterorganization/JOREK/commit/9515b74077629d34d1ef268c5ff0a010de0867ca)) plus data races on `SAW_tot`, `momentum_x/y`, `local_Prb_cooling`, `local_pn_e/i`, and `local_radiation_cooling*` under multi-thread OpenMP runs (`2019–2026`).
- **Upper-Single-Null Domain Classification (`models/domains.f90:78-86`, introduced `2011-11-23`, [`f37a63e3c`](https://github.com/iterorganization/JOREK/commit/f37a63e3c146eb5d69490c8d5771908d6ace236c)):**
  - `UPPER_XPOINT` checks `psi_xpoint(1)`/`Z_xpoint(1)` instead of `(2)`, affecting core vs. SOL vs. private-flux integral separation in any `UPPER_XPOINT` study using `integrals.f90` / `integrals_3D.f90`.
- **VTK Ohmic Heating (`diagnostics/jorek2vtk.f90:1492, 1684`):**
  - Divides neutral/impurity Ohmic heating VTK fields across the entire mesh by the stale `BigR**2` of the last grid node.

---

## Category C — Severe Bugs That Do **Not** Invalidate Converged Published Physics

- **Jacobian-only bugs:** `models/mod_plasma_functions.f90` (`resistivity` / `coulomb_log_ei`), `models/model711/712/750/mod_boundary_matrix_open.f90` (2T sheath Jacobian), `models/model600/mod_elt_matrix_fft.f90` (`visco_par_par` & `dLrad_imp_bg_dT`), `tools/mod_interp_splinear.f90` (`L2D2interp_grad` in Jacobians), and `solvers/mod_preconditioner.f90` (`pc%row_factor`). These degrade Newton convergence or cause step rejections, but do **not** bias a nonlinear solution once Newton converges to tolerance. *(Similarly, PR #87 in `tools/mod_runge_kutta.f90` caused massive over-stepping, not wrong converged trajectories.)*
- **Loud crashes, masked paths, or unwired code:** Ideal-wall `vacuum_response.f90` SIGSEGV, `particle_gc_relativistic` `len=23` restart abort, `mod_fields_linear.f90` 83-char record overflow, `broadcast_num_profiles.f90` `num_rhon` crash, `mod_ccoll_relativistic.f90` (unwired from main pushers), `ddHZ` in `elements/mod_interp.f90:222` (`P_phiphi` currently discarded by `mod_fields_linear.f90`), and `vacuum_response.f90` `matrix_multiplication` row offset (masked in current callers because `mat1%dim(1) == mat2%dim(2) == n_dof_starwall`).
