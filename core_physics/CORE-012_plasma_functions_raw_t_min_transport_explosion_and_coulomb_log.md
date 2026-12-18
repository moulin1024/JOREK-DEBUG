# CORE-012: `LIVE DEFAULT` `T_raw < T_min` Bypasses `corr_neg_temp` ($10^{24}\text{–}10^{48}\times$ Transport Explosion) & `mod_plasma_functions` Clamp/Derivative Bugs

| Field | Value |
|---|---|
| **Bug ID** | `CORE-012` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. Real defect on the default path: with default `T_min = 1.0d-20`, any quadrature point with $T_{\text{raw}} < T_{\min}$ raises $\eta$ and $\mu_\perp$ by roughly $10^{22}\text{–}10^{26}$ over the smooth `corr_neg_temp` value **and simultaneously collapses parallel thermal conductivity $\chi_\parallel \propto T^{5/2}$ to $\sim 10^{-50}$** (`ZKpar_T_dependent = .true.` is on by default at `preset_parameters.f90:L30` with `T_min_ZKpar -> T_min = 1.0d-20`; ohmic heating and the $10^{48}$ hyper-transport branch need non-default `eta_ohmic`, `eta_num_T_dependent`, or `visco_num_T_dependent`). In **2D direct-solver runs (`n_tor = 1`)**, `mod_sparse.f90:L116` sets `solver%step_success = .true.` unconditionally so even a $10^{24}$ spike integrates `100%` silently (`exit = 0`), as do **3D SPI runs with physical `T_min = 5.d-5`** across a silent `7×` (1T) to `19.5×` (2T, cf. `RMHD-036`) jump at $T_{\text{raw}} = 0$; whereas in **3D iterative GMRES runs at default `T_min = 1.0d-20`**, the $10^{24}$ harmonic coupling typically stalls GMRES into a loud `NO CONVERGENCE ... ABORTING` stop (`jorek2_main.f90:L784`). Graded `T1` rather than `T0` because it triggers only at quadrature points where raw FEM temperature has already crossed below zero ($T_{\text{raw}} < T_{\min}$), i.e. under-resolved cold-front floor regularization rather than smooth $T > 0$ physics. Bugs 2–3 are Jacobian- or near-vacuum-level (T3–T4). |
| **Category** | Shared Core Physics & Transport (`models/mod_plasma_functions.f90`, `models/preset_parameters.f90`) |
| **Affected File(s)** | [models/mod_plasma_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L90-L126), [L172-L186](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L172-L186), [L217-L231](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L217-L231), [L258-L264](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L258-L264), [L296-L306](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L296-L306), [L343-L349](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L343-L349), [L376-L384](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L376-L384); [models/preset_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L292-L297); [models/initialise_and_broadcast_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/initialise_and_broadcast_parameters.f90#L56-L59); [models/model303/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L618-L663) |
| **Affected Models** | `model600`, `model750`, `model303`, and sibling classic RMHD models *(distinct from [CORE-006](CORE-006_resistivity_overwrite_product_rule_and_fmhd_emf.md); `model501`/`model502` `ZKpar` clean)* |
| **Trigger Conditions** | **Live Default:** Any temperature-dependent transport run (`eta_T_dependent`, `visco_T_dependent`, `ZKpar_T_dependent`, `eta_num_T_dependent`, or `visco_num_T_dependent`) whenever raw `T_raw < T_min = 1.0d-20` at any single quadrature point (e.g. any slight negative overshoot in SOL/ELM/MGI/SPI transients); Bug 2–3 under `coulomb_log_ei` / `eta_coul_log_dep` |
| **Git Provenance** | [`7ac6e15d0`](https://github.com/iterorganization/JOREK/commit/7ac6e15d012b8544fde97763dae62e254f04fa0e) (2021-02-19, *"changin default value for T_min and rho_min"*) changed the default `T_min` from `-1.0d20` to `1.0d-20` on `develop`, arming the raw-$T$ floor on X-point grids in every model whose floor is gated by `xpoint2` (`model303`, `model712`, and `model600` from its creation in [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee), 2021-03-23). [`f632e6e87`](https://github.com/iterorganization/JOREK/commit/f632e6e878ba0d4180b1fbb0f88a8d5d9a851dd6) (2022-01-11, *"remove unnecessary xpoint conditions for minimum T/rho"*, on `develop` by mid-February 2022) extended it to every `model600` grid. The `IMAS-4799` centralisation ([`7b97e1087`](https://github.com/iterorganization/JOREK/commit/7b97e1087d5f0cf67edb5b25225c4b3889ccab91), 2023-07-27; merged with [`add02c7395`](https://github.com/iterorganization/JOREK/commit/add02c73951c60f19e183fbaabd5c2462814b142), 2023-08-03) moved it into `mod_plasma_functions.f90` and extended it to every `model750` grid. *(Corrected 2026-12-18: earlier versions dated it to `add02c7395` and [`0502d8de79`](https://github.com/iterorganization/JOREK/commit/0502d8de799ee3b349fefc9ce61b5d475cf84b0e) (2024-10-21); the latter only reverted a feature-branch value, and `develop` has used `1.0d-20` since 2021-02-19.)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### Bug 1 (`LIVE DEFAULT`): `T_raw < T_min` Overrides `corr_neg_temp(T_raw)` Across All 5 Transport Routines
In [models/preset_parameters.f90:L292-L297](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L292-L297), `T_min` defaults to `1.0d-20`, and [models/initialise_and_broadcast_parameters.f90:L57-L59](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/initialise_and_broadcast_parameters.f90#L57-L59) copies `T_min` into `T_min_ZKpar`, `Ti_min_ZKpar`, and `Te_min_ZKpar`.

In [models/mod_plasma_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L172-L384) (used by `model600` and `model750`) and [models/model303/mod_elt_matrix_fft.f90:L618-L663](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L618-L663) (`xpoint2`), all five transport functions first evaluate smoothly using `T_corr = corr_neg_temp(T_raw)` and then **overwrite the value by testing raw `T_raw .lt. T_min`**:
```fortran
! models/mod_plasma_functions.f90:172-186 (resistivity; identical pattern in viscosity, hyper_*, conductivity_parallel)
if ( eta_T_dependent .and. T_corr <= T_max ) then
  eta_T     =   eta_0 * (T_corr/T0)**(-1.5d0)
  ...
end if
if ( eta_T_dependent .and. (T_raw .lt. T_min) ) then   ! BUG: tests raw T_raw instead of T_corr!
  eta_T       = eta_0 * (T_min/T0)**(-1.5d0)
  ...
endif
```

**Mathematical Proof & Quantitative Impact:**
`corr_neg_temp(T_raw)` smoothly floors cold/negative temperatures to $T_{\text{corr}} \ge 0.5\,T_1$ (for `corr_neg_temp_coef = (0.5, 0.5)`; at $T_{\text{raw}} = 0$, $T_{\text{corr}}(0) = T_1(0.5 + 0.5 e^{-2}) = 0.56767\,T_1$). For a typical tokamak equilibrium with $T_0 = 10^{-4}$ and $T_1 = 10^{-8}$:
- Immediately above $T_{\text{raw}} = 10^{-20}$: $T_{\text{corr}} \approx 5.677\times 10^{-9}$, giving $\eta_T/\eta_0 = (T_{\text{corr}}/T_0)^{-3/2} = 2.339\times 10^6$ and $\eta_{\text{num},T}/\eta_{\text{num}} = (T_{\text{corr}}/T_0)^{-3} = 5.470\times 10^{12}$.
- The instant $T_{\text{raw}}$ dips below $T_{\min} = 10^{-20}$ at **any single quadrature point**:
  - `eta_T`, `eta_T_ohm`, and `visco_T` jump discontinuously to $(10^{-20}/10^{-4})^{-3/2} = \mathbf{10^{24}}$ — a **$4.28\times 10^{17}\times$ upward explosion** that catastrophically blows up Ohmic heating and destroys matrix conditioning.
  - `eta_num_T` and `visco_num_T` jump to $(10^{-20}/10^{-4})^{-3} = \mathbf{10^{48}}$ — a **$1.83\times 10^{35}\times$ explosion**.
  - `ZK_par_T`, `ZKi_par_T`, and `ZKe_par_T` collapse from $2.44\times 10^{-11}$ to $(10^{-20}/10^{-4})^{+5/2} = \mathbf{10^{-40}}$ (**$4.10\times 10^{-30}\times$ drop**) on $T_{\text{raw}} \in [0, 10^{-20})$ (and for all $T_{\text{raw}} < 10^{-20}$ whenever `ZK_par_neg_thresh < 0`).
- Furthermore, setting `T_min = 0.d0` produces `+Inf`/`SIGFPE` (`0**(-1.5)`), and `T_min < 0.d0` produces `NaN` (`(neg)**(-1.5)`) whenever `T_raw < T_min`.

### Bug 2: `coulomb_log_ei` Unclamped Derivatives & Latent Uninitialized `dne_cm3_dT` (`mod_plasma_functions.f90:L91-L125`)
1. **Latent API hazard (`L91-L93`):** `dne_cm3_dT` is only assigned inside `if (present(dalpha_e_dT))`, with no `= 0.d0` initialization — any caller omitting `dalpha_e_dT` while requesting `dlnA_dT` or `d2lnA_dT2` reads an uninitialized local variable *(latent across the 10 current in-tree call sites, each of which either passes `dalpha_e_dT` or omits `dlnA_dT`)* .
2. **Live clamp derivative mismatch (`L97`):** `if (ne_cm3 < 1.d10) ne_cm3 = 1.d10` clamps `ne_cm3` without zeroing `dne_cm3_dT`, `dne_cm3_dr0`, or `dne_cm3_drimp0`. For $n_0 = 10^{20}\,\text{m}^{-3}$ (`central_density = 1`), `dlnA_dr0 = -0.5 / 1e10 * 1e14 = -5000` in the clamped flat region where the true derivative is `0`.

### Bug 3: `eta_coul_log_dep = .true.` Scales Clamped/Constant Resistivity & Missing `dT_corr_dT` / `d2T_corr_d2T` Chain Rule (`mod_plasma_functions.f90:L174-L379`)
1. `if (eta_coul_log_dep)` (`L217-L231`, **default `.true.`**) executes unconditionally even when `eta_T_dependent = .false.` or when `eta_T` was clamped at `T_min`/`T_max`, making supposedly constant or clamped resistivity vary with $T$ and $\rho$ and emit nonzero `deta_dT`/`deta_dr0`.
2. `resistivity` (`L174-175`), `hyper_resistivity` (`L260`), `hyper_viscosity` (`L345`), and `viscosity` (`L378-379`) all omit the `dT_corr_dT` (and second-derivative `d2T_corr_d2T`) chain-rule factors (unlike `conductivity_parallel:L314`), causing Jacobian and second-derivative mismatches in the smooth floor transition region $T_{\text{raw}} \lesssim T_1$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_012`).

---

## 3. Fix Proposals

1. In all five transport routines of `models/mod_plasma_functions.f90` (and `models/model303/mod_elt_matrix_fft.f90` + classic siblings), replace `(T_raw .lt. T_min)` / `(T_raw .lt. T_min_ZKpar)` with `(T_corr .lt. T_min)` / `(T_corr .lt. T_min_ZKpar)` guarded by `T_min > 0.d0`, and align `T_raw > T_max_visco` in `viscosity()` with `T_corr > T_max_visco`.
2. In `coulomb_log_ei`: initialize `dne_cm3_dT = 0.d0` unconditionally before `L91`, and zero `dne_cm3_dT`, `dne_cm3_dr0`, `dne_cm3_drimp0` (plus `d2ne_cm3_dT2`) inside `if (ne_cm3 < 1.d10)`.
3. Gate `if (eta_coul_log_dep .and. eta_T_dependent .and. (T_corr >= T_min) .and. (T_corr <= T_max))` in `resistivity()`, multiply first derivatives by `dT_corr_dT` across `resistivity`, `viscosity`, `hyper_resistivity`, and `hyper_viscosity`, and apply the full second-derivative chain rule $f_{TT}(T_{\text{raw}}) = (T'_{\text{corr}})^2 f''(T_{\text{corr}}) + T''_{\text{corr}} f'(T_{\text{corr}})$ to `d2eta_d2T` and `d2visco_d2T`.
