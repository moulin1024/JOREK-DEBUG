# FMHD-018: `model750`/`712` Energy, Momentum & Open-BC Jacobian Corruptions, All-Full-MHD Disabled `NEO` & `mp=1` 3D Bootstrap, & `model750` Namelist Omissions

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-018` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1 (FD-Verified `model750` Default-1T Halved `Te0` Jacobian, Dead `UgradTe_Te__n`, 2×/0× `E_ion_bg`, 2× Open-BC `rhoVdia_dot_n_Ti`; `model712` Wrong-Column Biharmonic; All-Full-MHD Hardcoded-Off `NEO` Jacobian & 3D `mp=1` Bootstrap; & Live-Reproduced `model750` Namelist Aborts)** |
| **Category** | Full-MHD PDE Jacobians, Open BCs, Neoclassical/Bootstrap & Namelist I/O (`models/model7{10,11,12,50}/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L723-L758), [L2375-L2484](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2375-L2484), [L3455-L3467](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L3455-L3467), [L4095-L4107](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4095-L4107), [L4159](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4159), [L4356-L4392](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4356-L4392); [models/model750/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_matrix_open.f90#L290-L296), [L575](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_matrix_open.f90#L575); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L579-L607), [L1856-L1965](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1856-L1965), [L2979](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L2979); [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L638-L663), [L1849-L1958](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1849-L1958); [models/model711/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L545-L573), [L1647-L1756](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L1647-L1756); [models/model750/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L57-L58), [L244-L254](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L244-L254), [L327](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L327) |
| **Affected Models** | `model710`, `model711`, `model712`, `model750` |
| **Trigger Conditions** | **Default 1T (`model750`):** `L4159` active unconditionally; `with_impurities=.true.` triggers `L4095-4107, 4356-4392, 3455-3467`; `bc_natural_open=.true.` + `tauIC/=0` triggers `mod_boundary_matrix_open:575`. **`model712`:** `Dn_perp_num /= 0`. **All Full-MHD (`710–750`):** `NEO=.true.` or `bootstrap=.true.` (`n_tor > 1`). **`model750` I/O:** setting `bootstrap`, `use_newton`, `use_imp_adas`, `imp_reflection`, `gamma_e/i_stangeby`, `T_max_eta*`, or 1T `gamma_stangeby`. |
| **Git Provenance** | Full-MHD element-matrix, open-BC, & namelist routines ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `model750` 1T & 2T Energy/Momentum Jacobian Errors (`mod_elt_matrix_fft.f90`)
Verified via 5-way finite-difference Gateaux Jacobian audit against `Qvec_p/k`:
1. **Default 1T `Qjac_p(var_T, var_UR)` uses `Te0 = 0.5*T0` (`L4159`):**
   ```fortran
   4159: Qjac_p (var_T,var_UR) = + v * ( - rho0 * UgradT_UR - Te0 * UgradRho_UR - gamma * p0 * divU_UR )
   ```
   Contrast with `L4163` (`var_UZ`, which correctly uses `- T0 * UgradRho_UZ`) and `Qvec_p(var_T)`. Halves the radial density-advection linearization on **every** default 1T `model750` run!
2. **1T impurity energy Jacobian (`L4356`, `L4367`, `L4375`, `L4385`, `L4389-4392`):**
   - `L4356`: uses dead 2T variable `UgradTe_Te__n = 0.d0` instead of `UgradT_T__n`.
   - `L4367`: uses `UgradTe` ($=0.5\,\mathbf{u}\cdot\nabla T$) instead of `UgradT`.
   - `L4389-4392`: `Qjac_kn(var_T, var_rhoimp)` duplicates the two `E_ion_bg` diffusion lines verbatim (**2×** background ionization-energy diffusion Jacobian in 1T), while 2T `Qjac_kn(var_Te, var_rhoimp)` (`L4105-4107`) **omits** both `E_ion_bg` lines (**0×**)!
   - `L4095, L4104, L4375, L4385`: subtract `D_prof_imp` from `D_par` (`(D_par - D_prof_imp)`) instead of `(D_par - D_prof)` (mixing main-ion parallel with impurity perpendicular diffusivity, unlike `L4101`).
3. **Toroidal momentum `Qjac(var_Up, var_AR/AZ/A3)` (`L3455-3467`):** Omits the `pf0 * BgradVstar_{AR,AZ,A3}` impurity-pressure magnetic-perturbation linearizations present in `Qvec(var_Up)`.
4. **1T Open-BC diamagnetic Jacobian `2×` too large (`models/model750/mod_boundary_matrix_open.f90:290-296, 575`):** In 1T mode `Ti0 = 0.5*T0`, yet `rhoVdia_dot_n_Ti` differentiates with `Ti = bf` instead of `0.5*bf`, making `Qjac(var_rho, var_T) = +v * rhoVdia_dot_n_Ti` (`L575`) **$2\times$ too large** (open-BC counterpart to `FMHD-004`).

### 1.2 `model712` Biharmonic Neutral Hyper-Diffusion Placed in Wrong Jacobian Column (`L2979`)
```fortran
! models/model712/mod_elt_matrix_fft.f90:2977-2979
2977: Qjac_p (var_rhon,var_rho )  = - v *       rho * rhon0_corr * Sion_T &
2978:                               + v * 2.0 * rho * rho0_corr  * Srec_T &
2979:                               - Dn_perp_num * lap_Vstar * lap_bf
```
`- Dn_perp_num * lap_Vstar * lap_bf` belongs in `Qjac_p(var_rhon, var_rhon)` (`L2984`), **not** `Qjac_p(var_rhon, var_rho)`. Putting 4th-order neutral hyper-diffusion in the plasma-density column simultaneously injects spurious $\nabla^4\rho$ into the neutral equation Jacobian and leaves $\nabla^4\rho_n$ 100% explicit (destabilizing implicit timesteps whenever `Dn_perp_num > 0`).

### 1.3 All 4 Full-MHD Models (`710`–`750`): Hardcoded-Off `NEO` Jacobian & 3D `mp = 1` Bootstrap Field
1. **Disabled & broken `NEO` Jacobian (`710:1849-1958`, `711:1647-1756`, `712:1856-1965`, `750:2375-2484`):** The entire poloidal neoclassical friction Jacobian is wrapped in `if (.false.)` (leaving NEO 100% explicit in all 4 models!). Inside the disabled block, `Vtht_rho/Ti__*` contains non-basis `UR0`/`UZ0` terms and `Vneo_*` flips the sign of `aki_neo_prof`.
2. **3D toroidal plane `mp = 1` read for axisymmetric `bootstrap` (`710:638-663`, `711:545-573`, `712:579-607`, `750:723-758`):** Calls `temperature`/`density` and `bootstrap_current` using `eq_g(1, ...)` (total 3D perturbed fields on plane $\phi = 0$, breaking toroidal rotation invariance $\phi \to \phi + \phi_0$ in every 3D nonlinear `n_tor > 1` Full-MHD run, sibling of [RMHD-023](../rmhd_core/RMHD-023_3d_sources_psi_phi0_symmetry_breaking_and_rotation_overflow.md)).

### 1.4 `model750/initialise_parameters.f90`: Missing Active Namelist Objects & Ignored 1T `gamma_stangeby`
- **Live-Reproduced Fortran Namelist Abort:** Passing `bootstrap = .true.` or `use_newton = .true.` in `&in1` to `jorek_model750` immediately aborts with `Fortran runtime error: Cannot match namelist object name`. The `/in1/` namelist in `models/model750/initialise_parameters.f90` omits actively consumed parameters including `bootstrap`, `use_newton`, `use_imp_adas` (checked at `L327`!), `imp_reflection`, `gamma_e_stangeby`, `gamma_i_stangeby`, `T_max_eta`, and `T_max_eta_ohm` *(note: `ZK_perp_num` is tracked separately in [FMHD-011](FMHD-011_model750_double_d_ionization_hardcoded_imp1_hall_ne_and_missing_zk_namelist.md))*.
- In addition, `gamma_stangeby` is accepted in `/in1/` (`L57`), yet `L244-254` only reads `gamma_e/i_stangeby` in 2T and never maps `gamma_stangeby` to `gamma_sheath` in 1T (silently ignoring user input!).

---

## 2. Minimal Reproduction

1. **Analytical / Unit Check:** Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_018`).
2. **Live `model750` Namelist Abort:** Add `bootstrap = .t.` (or `use_newton = .t.`) to `inxflow_750_TiTe_rhon/input` and run `jorek_model750 < input` $\to$ immediate fatal namelist read error.

---

## 3. Fix Proposals

1. In `models/model750/mod_elt_matrix_fft.f90`: change `Te0` $\to$ `T0` at `L4159`, `UgradTe_Te__n` $\to$ `UgradT_T__n` at `L4356`, `UgradTe` $\to$ `UgradT` at `L4367`, remove duplicate `E_ion_bg` lines at `L4391-4392`, add missing `E_ion_bg` lines to 2T `Qjac_kn` (`L4105-4107`), fix `(D_par - D_prof)` at `L4095, 4104, 4375, 4385`, and add `pf0 * BgradVstar_*` to `Qjac(var_Up, var_AR/AZ/A3)`.
2. In `models/model750/mod_boundary_matrix_open.f90:575`: multiply `rhoVdia_dot_n_Ti` by `0.5d0` in 1T mode.
3. In `models/model712/mod_elt_matrix_fft.f90`: move `- Dn_perp_num * lap_Vstar * lap_bf` from `L2979` (`var_rho`) to `Qjac_p(var_rhon, var_rhon)` (`L2984`).
4. Across `model710`–`model750`: compute axisymmetric ($n=0$) `eq_g` for `bootstrap_current`, fix and enable the `NEO` Jacobian, and expose the missing active parameters (+ 1T `gamma_stangeby` mapping) in `models/model750/initialise_parameters.f90`.
