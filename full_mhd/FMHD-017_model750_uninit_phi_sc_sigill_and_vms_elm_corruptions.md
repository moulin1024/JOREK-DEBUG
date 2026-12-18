# FMHD-017: `model750` Impurity & Shock-Capturing Uninitialized Variables (`phi`, `source_pellet`, `D_prof_imp`, `Dn0*` $\to$ Live `DEBUG=1` `SIGILL`), `src_rhon = 0` Wipe, & `add_vms_to_elm` Matrix Corruptions

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-017` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`LIVE` Uninitialized `phi` in `impurities_modeling`, Live `DEBUG=1` `SIGILL` on Element 1 of `use_sc=.true.` via Uninitialized `D_prof_imp`/`Dn0*`/`source_pellet`, `src_rhon=0` Wipe, & `add_vms_to_elm` Sign-Cancellation / Wrong-Column / Wrong-Row Overwrite)** |
| **Category** | Full-MHD Impurity Sources, Shock Capturing & VMS Stabilization (`models/model750/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4929-L4934), [L4988-L4995](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4988-L4995), [L5385-L5401](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5385-L5401), [L5448-L5463](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5448-L5463), [L5831](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5831), [L5917-L5922](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5917-L5922) |
| **Affected Models** | `model750` |
| **Trigger Conditions** | **Bug 1:** `with_impurities=.true., with_neutrals=.false.` (explicitly recommended by `initialise_parameters.f90:348-350`). **Bug 2:** `use_sc=.true.` (any combination missing either neutrals or impurities, or both active with `add_sources_in_sc=.true.`). **Bug 3:** `use_vms=.true.` (once [FMHD-006](FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md) `L4475` is fixed). |
| **Git Provenance** | `model750` impurity, shock-capturing, & VMS extensions ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Analysis & Live `DEBUG=1` Proofs

### 1.1 Uninitialized `phi` Passed to `total_imp_source` When `with_impurities = .true., with_neutrals = .false.` (`L4930`, `L4990`)
In `models/model750/mod_elt_matrix_fft.f90`, the toroidal angle `phi` is assigned **only** inside `subroutine neutrals_modeling()` (`L4930`):
```fortran
! L4930 (inside neutrals_modeling, called only when with_neutrals = .true.)
phi       = 2.d0*PI*float(mp-1)/float(n_plane) / float(n_period)
```
When `with_impurities = .true.` and `with_neutrals = .false.` (the exact configuration recommended by `model750/initialise_parameters.f90:348-350`), `neutrals_modeling()` is skipped, and `impurities_modeling()` (`L4990`) unconditionally passes **uninitialized `phi`** to `total_imp_source` at every single Gauss point:
```fortran
! L4990 (inside impurities_modeling)
call total_imp_source(x_g(ms,mt),y_g(ms,mt),phi,A30,source_bg_arr,source_imp_arr,m_i_over_m_imp,index_main_imp)
```
Under `DEBUG=1` (`-finit-real=snan -ffpe-trap=invalid`), `phi = sNaN` crashes immediately on Element 1; under release builds, `phi` contains stack garbage, randomly relocating or destroying 3D MGI/SPI impurity injection profiles.

### 1.2 `calculate_sc_quantities`: Live `DEBUG=1` `SIGILL` Crash on Uninitialized `D_prof_imp`, `Dn0R/Z/p`, & `source_pellet`, Plus `src_rhon = 0` Overwrite (`L5385-L5401`, `L5448-L5462`)
Inside `subroutine calculate_sc_quantities()`:
```fortran
5385:   if(add_sources_in_sc)then
5386:     src_rho    = (particle_source(ms,mt) + source_pellet)  ! <-- UNINIT source_pellet if .not. with_neutrals!
...
5397:     if(with_impurities)then
5398:       src_rho    = src_rho + source_bg + source_imp
5399:       src_rhon   = 0.d0                                    ! <-- WIPES neutral src_rhon computed at L5392-5394!
5400:       src_rhoimp = source_imp
5401:     endif
...
5450:   D_prof_imp  = D_prof_imp  + D_perp_imp_sc_num * tau_sc   ! <-- UNINIT D_prof_imp if .not. with_impurities!
...
5460:   Dn0R = Dn0R + Dn_pol_sc_num * tau_sc                     ! <-- UNINIT Dn0R/Z/p if .not. with_neutrals!
5461:   Dn0Z = Dn0Z + Dn_pol_sc_num * tau_sc
5462:   Dn0p = Dn0p + Dn_p_sc_num   * tau_sc
```
- **Live `DEBUG=1` + MUMPS Differential Reproduction (`jorek_model750` `with_TiTe=.true., with_neutrals=.true., with_impurities=.false.` on `inxflow_750_TiTe_rhon` with `use_sc = .true.`):**
  1. Unmodified `963d5790a` (with both `add_sources_in_sc = .true.` and `.false.`): immediate **`SIGILL` (`exit = 132`)** on Element 1 of `construct global matrix`.
  2. Guarding `L5450` with `if (with_impurities)` **together** with [FMHD-006](FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md)'s `L4475` (`if (use_vms) call add_vms_to_elm()`): immediately restores **`exit = 0`** with clean MUMPS solve and diagnostics (`min/max T_i, T_e, rho, rho_n` all finite).
- In addition, `L5386` reads uninitialized `source_pellet` (only set at `L4932` inside `neutrals_modeling`) whenever `add_sources_in_sc = .true.` and `with_neutrals = .false.`; `L5460-L5462` read uninitialized `Dn0R/Z/p` when `with_neutrals = .false.`; and `L5399` unconditionally wipes `src_rhon = 0.d0` whenever both `with_neutrals` and `with_impurities` are enabled.

### 1.3 `add_vms_to_elm`: Cancelled Cylindrical Metric Term, Wrong Jacobian Derivative, & Wrong Row Overwrite (`L5831`, `L5920-L5921`)
Distinct from the 6 VMS items already tracked in [FMHD-006](FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md) (`L4475`, `L5484-5486`, `L5497-5502`, `L5585`, `L5753`, `L5763`), `add_vms_to_elm` contains three additional matrix assembly errors:
```fortran
! L5831: -UR/R**2 + UR/R**2 cancels identically to 0 (should keep -UR/R**2 from cylindrical vector Laplacian of u_R!)
5831:   vsR_UR__p = UR / R + UR_RR + UR_ZZ - UR / R**2 + UR / R**2

! L5917-5921 (inside var_AZ row, var_AR column):
5917:   res_jac__n(var_AZ, var_AR) = ...
5920:                                + eta_T * JZ0_AZ__n     ! <-- WRONG: uses JZ0_AZ__n instead of JZ0_AR__n!
5921:   res_jac__nn(var_AR, var_AR) = + eta_T * JZ0_AR__nn   ! <-- WRONG ROW: overwrites (var_AR, var_AR) instead of (var_AZ, var_AR)!
```
- `L5831`: The cylindrical vector Laplacian $(\nabla^2 \mathbf{u})_R = \partial_{RR} u_R + \frac{1}{R}\partial_R u_R + \partial_{ZZ} u_R - \frac{u_R}{R^2} + \frac{1}{R^2}\partial_{\phi\phi} u_R$ has **two** errors here: `UR/R` (missing `_R` derivative, sibling of `FMHD-006` `L5484`) AND `-UR/R**2 + UR/R**2 = 0` cancelling the required $-u_R/R^2$ curvature term!
- `L5920`: Inside `res_jac__n(var_AZ, var_AR)`, `eta_T * JZ0_AZ__n` substitutes the `var_AZ` derivative of $J_Z$ for the `var_AR` derivative `JZ0_AR__n`.
- `L5921`: Overwrites `res_jac__nn(var_AR, var_AR)` (already set at `L5893`) instead of populating `res_jac__nn(var_AZ, var_AR)`, simultaneously corrupting the `(var_AR, var_AR)` resistive Jacobian and leaving `(var_AZ, var_AR)` missing its toroidal second-derivative coupling.

---

## 2. Minimal Reproduction

1. **Analytical / Unit Check:** Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_017`).
2. **Live `DEBUG=1` JOREK Reproduction:** Run `jorek_model750` (`DEBUG=1`, `with_TiTe=.true., with_neutrals=.true., with_impurities=.false.`) on `inxflow_750_TiTe_rhon` with `use_sc = .true.` $\to$ deterministic `SIGILL` (`exit = 132`) on Element 1.

---

## 3. Fix Proposals

1. Compute `phi = 2.d0*PI*float(mp-1)/float(n_plane) / float(n_period)` and initialize `source_pellet = 0.d0` in the main Gauss-point loop **before** `if (with_neutrals)` / `if (with_impurities)`.
2. In `calculate_sc_quantities`: guard `L5450` with `if (with_impurities)`, guard `L5460-L5462` with `if (with_neutrals)`, and remove `src_rhon = 0.d0` on `L5399`.
3. In `add_vms_to_elm`: fix `L5831` to `UR_R / R + UR_RR + UR_ZZ - UR / R**2`, change `JZ0_AZ__n` $\to$ `JZ0_AR__n` on `L5920`, and change `res_jac__nn(var_AR, var_AR)` $\to$ `res_jac__nn(var_AZ, var_AR)` on `L5921`.
