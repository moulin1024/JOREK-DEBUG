# RMHD-008: Uninitialized / Stale Test Function `v *` Inside Shock-Capturing `calculate_sc_quantities()` (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-008` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Medium — Tier 2 (Opt-In: Uninitialized Memory Read Corrupting SC Diffusivities When All 3 Flags Active)** |
| **Category** | Reduced-MHD Shock-Capturing Stabilization (`calculate_sc_quantities`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1483-L1490), [L5209-L5210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5209-L5210), [L5242](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5242), [L5255](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5255), [L5282-L5304](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5282-L5304) |
| **Affected Models** | `model600` ONLY |
| **Trigger Conditions** | **Opt-in:** requires `use_sc = .true.` (default `.false.`, `preset_parameters.f90:34`), `add_sources_in_sc = .true.` (default `.false.`, `:318`), and `with_impurities = .true.` (secondary SC bugs trigger whenever `use_sc = .true.` + `with_impurities = .true.`) |
| **Git Provenance** | [`0096d08bf4`](https://github.com/iterorganization/JOREK/commit/0096d08bf480c6700530d671195565bfbf66dc15) (2023-03-20, *"extending shock-capturing scheme for impurities"*) |

---

## 1. Detailed Bug Description

In `element_matrix_fft`, `calculate_sc_quantities()` is called at [L1484](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1484) **outside** the `do im = n_tor_start, n_tor_end` loop and **before** the test function `v` is computed at [L1490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1490):

```fortran
! L1483-1490:
tau_sc = 0.d0
if (use_sc) call calculate_sc_quantities()   ! <-- `v` IS NOT YET COMPUTED!

do im = n_tor_start, n_tor_end
  v = H(i,j,ms,mt) * element%size(i,j) * HHZ(im,mp)
```

Because `calculate_sc_quantities()` is an internal (`CONTAINS`) subroutine sharing host scope, lines [L5283-L5284](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5283-L5284) (2T) and [L5301-L5302](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5301-L5302) (1T) silently reference host variable `v` (a copy-paste remnant from `rhs_ij`):

```fortran
! L5282-5285 (2T):
src_pe = src_pe                                                 &
       - v * (r0_corr+alpha_e*rimp0_corr) * frad_bg             & ! BUG: UNINITIALIZED / STALE `v`!
       - v * (r0_corr+alpha_e*rimp0_corr) * rimp0_corr * Lrad     ! BUG: UNINITIALIZED / STALE `v`!

! L5298-5303 (1T):
src_p = src_p                                                                       &
      + ((GAMMA - 1.)/2.) * vpar0**2 * BB2 * (source_bg_drift + source_imp_drift)   &
      + ((GAMMA - 1.)/2.) * vv2 * (source_bg_drift + source_imp_drift)              &
      - v * (r0_corr+alpha_e*rimp0_corr) * frad_bg                                  & ! BUG: UNINITIALIZED / STALE `v`!
      - v * (r0_corr+alpha_e*rimp0_corr) * rimp0_corr * Lrad                          ! BUG: UNINITIALIZED / STALE `v`!
```

### Additional Bugs Inside `calculate_sc_quantities()`
1. **`L5242` (1T `with_impurities`):** `Ptot_corr = Ptot_corr + rimp0_corr * alpha_e * T0_corr + ...` uses `alpha_e` instead of `alpha_imp = (alpha_i + alpha_e)/2`. Because `alpha_e >= alpha_imp` for $Z \ge 1$ (and `alpha_e >= -1` so `Ptot_corr` stays non-negative), this makes `Ptot_corr` too **large** (by up to $\sim 2\times$ at high $Z$) and `tau_sc` correspondingly too **small**.
2. **`L5255` (1T `with_impurities` + `with_neutrals` + `delta_n_convection`):** `d_p = T0*R_rho + rho_eff*R_T + T0*R_rhon + ...` uses `T0*R_rhon` instead of `0.5d0*T0*R_rhon` (compare `L5237`) and drops `0.5d0*rn0` from `rho_eff` (likewise `L5194`/`L5209` drops `rn0` from `rhoi_eff` in 2T when both neutrals and impurities are on).
3. **`L5291` (1T `with_neutrals`):** Includes `+ ((GAMMA - 1.)/2.) * vv2 * (r0_corr*rn0*Sion_T)` but omits the parallel kinetic-energy friction term `vpar0**2 * BB2` (present in 2T at `L5271`).
4. **`L5295` & `L5301` (1T `with_neutrals` + `with_impurities`):** Subtracts `frad_bg` twice (once inside `if(with_neutrals)` and again inside `if(with_impurities)`).

---

## 2. Mathematical & Runtime Proof

1. **First quadrature point `(i=1, j=1, ms=1, mt=1, mp=1)`:** Local variable `v` has **never been assigned** in this invocation of `element_matrix_fft`. Under `DEBUG=1` (`-finit-real=snan`), this immediately triggers **`SIGFPE` / `NaN`**, which propagates into `s_p` $\to$ `tau_sc` $\to$ `visco_T, D_prof, ZK_prof, ZK_par_T, D_prof_imp, Dn0*`, destroying the entire element matrix!
2. **Subsequent quadrature points:** `v` holds the **stale test-function value from the previous `(i, j, ms, mt, mp, im=n_tor_end)` iteration**! Thus the physical shock-capturing viscosity/diffusivity `tau_sc` becomes **dependent on test function index `(i, j)`** (violating Galerkin linearity — different basis functions of the same element see completely different physical diffusivities, including negative/oscillatory `v` values from derivative DOFs `j = 2, 3, 4` and toroidal harmonics `HZ(n_tor_end, mp)`!).

---

## 3. Minimal Reproduction

1. Build `model600` with `WITH_Impurities` and `DEBUG=1` (signaling NaN initialization).
2. Enable `use_sc = .true.` and `add_sources_in_sc = .true.` with any non-zero impurity radiation (`Lrad > 0` or `frad_bg > 0`).
3. **Result:** Immediate `SIGFPE` (floating-point invalid operation) on the very first element's first Gauss point at [L5283](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5283) or [L5301](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5301). In non-`DEBUG` optimized builds, `tau_sc` silently incorporates random stack garbage on point 1 and wrong basis-dependent `v` weights on all subsequent points.

---

## 4. Impact Analysis

- **Affected studies:** Any `model600` impurity/SPI/MGI simulation run since March 2023 with shock-capturing stabilization (`use_sc = .true.`, `add_sources_in_sc = .true.`).
- **Physical consequences:** Non-deterministic / compiler-dependent corruption of `tau_sc` (and hence artificial viscosity, particle diffusivity, and thermal conductivity) across all equations in radiating regions; breaks Galerkin consistency by making element diffusivities depend on the previous test function's value/sign.

---

## 5. Fix Proposal

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -5191,7 +5191,8 @@ subroutine calculate_sc_quantities()
     Ptot_x   = Ptot_x    + (GAMMA-1.d0) * (rimp0 * dE_ion_dT * Te0_x + rimp0_x * E_ion)
     Ptot_y   = Ptot_y    + (GAMMA-1.d0) * (rimp0 * dE_ion_dT * Te0_y + rimp0_y * E_ion)
 
     rhoi_eff = r0_corr + alpha_i*rimp0 + rimp0*Ti0*dalpha_i_dT
+    if (with_neutrals) rhoi_eff = rhoi_eff + rn0
     rhoe_eff = r0_corr + alpha_e*rimp0 + rimp0*Te0*dalpha_e_dT + (GAMMA-1.d0)*rimp0*dE_ion_dT
@@ -5239,17 +5240,18 @@ subroutine calculate_sc_quantities()
   if (with_impurities)then
     Ptot     = Ptot      + (GAMMA-1.d0) * rimp0 * E_ion
-    Ptot_corr= Ptot_corr + rimp0_corr * alpha_e * T0_corr + (GAMMA-1.d0) * rimp0_corr * E_ion
+    Ptot_corr= Ptot_corr + rimp0_corr * alpha_imp * T0_corr + (GAMMA-1.d0) * rimp0_corr * E_ion
     Ptot_p   = Ptot_p    + (GAMMA-1.d0) * (rimp0 * dE_ion_dT * T0_p + rimp0_p * E_ion)
     Ptot_x   = Ptot_x    + (GAMMA-1.d0) * (rimp0 * dE_ion_dT * T0_x + rimp0_x * E_ion)
     Ptot_y   = Ptot_y    + (GAMMA-1.d0) * (rimp0 * dE_ion_dT * T0_y + rimp0_y * E_ion)
 
     rho_eff  = r0_corr + alpha_imp*rimp0 + rimp0*dalpha_imp_dT*T0 + (GAMMA-1.d0)*rimp0*dE_ion_dT
+    if (with_neutrals) rho_eff = rho_eff + 0.5d0 * rn0
              
     ! R_T = (\boldsymbol{v} \cdot \nabla T) + (GAMMA-1.d0) * (r0 + alpha_imp*rimp0)*T0 / rho_eff * divU
     R_T  = (GAMMA-1.d0) * (r0 + alpha_imp*rimp0)*T0 / rho_eff * divU &
          + Vpar0 * (T0_x * ps0_y - T0_y * ps0_x) / BigR &
          - BigR  * (T0_x * u0_y  - T0_y * u0_x)         &
          + F0    * Vpar0 * T0_p / BigR**2
 
-    d_p = T0*R_rho +  rho_eff*R_T + T0*R_rhon + (alpha_imp*T0+(GAMMA-1.d0)*E_ion)*R_rhoimp
+    d_p = T0*R_rho +  rho_eff*R_T + 0.5d0*T0*R_rhon + (alpha_imp*T0+(GAMMA-1.d0)*E_ion)*R_rhoimp
   endif
@@ -5280,27 +5282,28 @@ subroutine calculate_sc_quantities()
              + ((GAMMA - 1.)/2.) * vpar0**2 * BB2 * (source_bg_drift + source_imp_drift) &
              + ((GAMMA - 1.)/2.) * vv2 * (source_bg_drift + source_imp_drift)
       src_pe = src_pe                                                 &
-             - v * (r0_corr+alpha_e*rimp0_corr) * frad_bg             &
-             - v * (r0_corr+alpha_e*rimp0_corr) * rimp0_corr * Lrad  
+             - (r0_corr+alpha_e*rimp0_corr) * frad_bg                 &
+             - (r0_corr+alpha_e*rimp0_corr) * rimp0_corr * Lrad  
     endif
     s_p = src_pi + src_pe
   else ! (with_TiTe)
     src_p = heat_source(ms,mt)
     if(with_neutrals)then
       src_p = src_p                                                      &
+            + ((GAMMA - 1.)/2.) * vpar0**2 * BB2 * (r0_corr*rn0*Sion_T)  &
             + ((GAMMA - 1.)/2.) * vv2 * ((r0_corr*rn0*Sion_T))           &
             - ksi_ion_norm  * r0_corr * rn0_corr * Sion_T                &
             - r0_corr * rn0_corr * LradDrays_T                           &
-            - r0_corr * r0_corr  * LradDcont_corr                        &
-            - r0_corr * frad_bg
+            - r0_corr * r0_corr  * LradDcont_corr
+      if (.not. with_impurities) src_p = src_p - r0_corr * frad_bg
     endif
     if(with_impurities)then
       src_p = src_p                                                         &
             + ((GAMMA - 1.)/2.) * vpar0**2 * BB2 * (source_bg_drift + source_imp_drift) &
             + ((GAMMA - 1.)/2.) * vv2 * (source_bg_drift + source_imp_drift)            & 
-            - v * (r0_corr+alpha_e*rimp0_corr) * frad_bg                    &
-            - v * (r0_corr+alpha_e*rimp0_corr) * rimp0_corr * Lrad
+            - (r0_corr+alpha_e*rimp0_corr) * frad_bg                        &
+            - (r0_corr+alpha_e*rimp0_corr) * rimp0_corr * Lrad
     endif
```
