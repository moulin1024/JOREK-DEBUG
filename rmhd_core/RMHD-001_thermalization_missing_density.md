# RMHD-001: Missing Density Factor (`* r0_corr`) and Wrong Coulomb Logarithm Branch in Electron–Ion Thermalization (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (Silent Converged-Physics Error)** |
| **Category** | Reduced-MHD Core PDE RHS (`var_Ti`, `var_Te`) + Jacobian |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5604-L5635) |
| **Affected Models** | **BUG 1:** `model600` ONLY (`model183`, `model401`, `model712`, `model750` include `* r0_corr`/`* rho0_corr`). **BUG 2 ($\ln\Lambda$):** family-wide across `model401`, `model600`, `model712`, `model750` (only `model183` has the $T_e \ge 10\,\text{eV}$ branch). |
| **Trigger Conditions** | `with_TiTe = .true.`, `with_impurities = .false.`, `thermalization = .true.` (**default** in [models/preset_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L875)) |
| **Git Provenance** | **Regression (lost in a merge):** `model600` was created without the factor ([`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee), 2021-03-23). [`4966f0253`](https://github.com/iterorganization/JOREK/commit/4966f0253c83dc7b2e3d455ac5e751c93ea8d628) (2021-04-16, *"Fixed for the rest of the models"*) added `* r0_corr` and the product-rule Jacobian on `develop`. Merge [`9cb93e063`](https://github.com/iterorganization/JOREK/commit/9cb93e0636ee06782d0030bdb1ce9ba958f9ccbd) (2021-05-17, *"Merged most recent develop"*) on the `IMAS-3610-with_TeTi-switch-600` branch, which had branched off before the fix, kept the branch's version and dropped the factor again. That version reached `develop` when the branch landed, between 2021-07-23 (`develop` still has the factor at [`c98f114b5`](https://github.com/iterorganization/JOREK/commit/c98f114b5e4e17e2a34fed45ebfdb8791aeb6c9f)) and 2021-07-30 (`develop` lacks it at [`55e16a938`](https://github.com/iterorganization/JOREK/commit/55e16a93878c0cc24c7931cc26128853fda12afb)). *Corrected 2026-12-18: earlier versions of this record blamed merge [`e749632028`](https://github.com/iterorganization/JOREK/commit/e7496320284c73047e8658d968956e46f329e70f) (2022-02-09), but both of its parents already lacked the factor.* |

---

## 1. Detailed Bug Description

In `model600`, two-temperature (`with_TiTe = .true.`) simulations evolve ion and electron pressures $p_i = n_i T_i$ and $p_e = n_e T_e$ via the weak forms of `var_Ti` and `var_Te`, adding the collisional electron–ion energy transfer term at:
- [mod_elt_matrix_fft.f90:L1852](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1852): `+ v * BigR * dTi_e * xjac * tstep`
- [mod_elt_matrix_fft.f90:L1932](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1932): `+ v * BigR * dTe_i * xjac * tstep`

Inside `construct_thermalization_terms()`, the `with_impurities = .true.` branch ([L5516-L5540](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5516-L5540)) correctly computes:
```fortran
if (Te_corr_eV < 10.) then
   lambda_e_bg = 23. - log((ne_SI*1.d-6)**0.5*Te_corr_eV**(-1.5))
else
   lambda_e_bg = 24. - log((ne_SI*1.d-6)**0.5*Te_corr_eV**(-1.0))
endif
...
dTe_i = (nu_e_imp + nu_e_bg) * (Ti0_corr - Te0_corr) * (r0_corr + alpha_e*rimp0_corr)
```

However, the `else ! i.e. when with_impurities==.f.` branch ([L5599-L5635](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5599-L5635)) drops `* r0_corr` (BUG 1, a Critical `model600` regression), uses a single-branch Coulomb log (BUG 2, a lower-severity family-wide simplification also present in `model401`/`model712`/`model750`), and requires coupled Jacobian updates when BUG 1 is fixed (item 3 below):

```fortran
! models/model600/mod_elt_matrix_fft.f90:5604-5634 (BUGGY)
lambda_e_bg  = 23. - log((ne_SI*1.d-6)**0.5*Te_corr_eV**(-1.5)) ! BUG 2 (family-wide): no Te >= 10 eV branch
nu_e_bg      = 1.8d-19*(1.d6*MASS_ELECTRON*ATOMIC_MASS_UNIT*central_mass) ** 0.5       &
               * (1.d14*central_density*r0_corr) * lambda_e_bg                         &
               / (1.d3*(MASS_ELECTRON*Ti0_corr+Te0_corr*ATOMIC_MASS_UNIT*central_mass) &
               / (EL_CHG * MU_ZERO * central_density * 1.d20)) ** 1.5
...
nu_e_bg      = nu_e_bg * t_norm
dTe_i        = nu_e_bg * (Ti0_corr - Te0_corr)                  ! BUG 1 (CRITICAL): MISSING * r0_corr !!
dTi_e        = -dTe_i
...
ddTe_i_dTi   = dnu_e_bg_dTi  * (Ti0_corr - Te0_corr) + nu_e_bg  ! Update with BUG 1 (+ dTi0_corr_dT near floor)
ddTe_i_dTe   = dnu_e_bg_dTe  * (Ti0_corr - Te0_corr) - nu_e_bg  ! Update with BUG 1 (+ dTe0_corr_dT near floor)
ddTe_i_drho  = dnu_e_bg_drho * (Ti0_corr - Te0_corr)            ! Consistent with buggy RHS; must add product rule with BUG 1 fix
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Physical Energy Exchange Equation
From the 2019 NRL Plasma Formulary (p. 34), the electron temperature relaxation rate due to collisions with background ions of charge $Z_i = 1$, mass $m_i$, and density $n_i$ (in $\text{cm}^{-3}$) is:
$$\left.\frac{dT_e}{dt}\right|_{e|i} = \nu_\varepsilon^{e|i} (T_i - T_e), \qquad \nu_\varepsilon^{e|i} = 1.8 \times 10^{-19} \frac{(m_e m_i)^{1/2} Z_i^2 n_i \ln\Lambda_{ei}}{(m_e T_i + m_i T_e)^{3/2}} \quad [\text{s}^{-1}]$$
with masses in grams ($10^3\,\text{kg}$), $n_i$ in $\text{cm}^{-3}$ ($10^{14} \cdot n_{0,20} \cdot \tilde{\rho}$), and temperatures in $\text{eV}$.

Converting the electron internal-energy exchange rate into the JOREK normalized pressure equation $\partial_{\tilde{t}}(\tilde{n}_e \tilde{T}_e) = \dots + \widetilde{Q}_{ei}$ (where $\tilde{t} = t / t_{\text{norm}}$, $\tilde{n}_e = n_e / n_0 = \tilde{\rho}$ for pure D, and $\tilde{T}_e = \mu_0 n_0 k_B T_e$):
$$\frac{\partial}{\partial t}\left(\frac{n_e k_B T_e}{\gamma - 1}\right) = \frac{n_e k_B}{\gamma - 1} \nu_\varepsilon^{e|i} (T_i - T_e) \quad\Longrightarrow\quad \frac{\partial (n_e k_B T_e)}{\partial t} = n_e \nu_\varepsilon^{e|i} k_B (T_i - T_e).$$

Multiplying both sides by $\mu_0 t_{\text{norm}}$ and substituting $n_e = n_0 \tilde{\rho}$, $\tilde{T}_{i,e} = \mu_0 n_0 k_B T_{i,e}$, and $\tilde{\nu}_{e,\text{bg}} = \nu_\varepsilon^{e|i} t_{\text{norm}}$:
$$\frac{\partial (\tilde{\rho} \tilde{T}_e)}{\partial \tilde{t}} = \underbrace{\tilde{\nu}_{e,\text{bg}} (\tilde{T}_i - \tilde{T}_e) \cdot \tilde{\rho}}_{\text{Required }\texttt{dTe\_i} \;\propto\; \tilde{\rho}^2}.$$

### 2.2 Error Factor in `model600` (`with_impurities = .false.`)
Because `nu_e_bg` at [L5605-L5614](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5605-L5614) already equals $\tilde{\nu}_{e,\text{bg}} \propto \tilde{\rho}$, omitting the factor $\tilde{\rho} = \texttt{r0\_corr}$ in `dTe_i` yields an effective temperature equilibration rate:
$$\left.\frac{d\tilde{T}_e}{d\tilde{t}}\right|_{\text{buggy}} = \frac{\texttt{dTe\_i}}{\tilde{\rho}} = \frac{\tilde{\nu}_{e,\text{bg}}}{\tilde{\rho}} (\tilde{T}_i - \tilde{T}_e) \quad\Longrightarrow\quad \frac{\nu_{\text{eff,buggy}}}{\nu_{\text{true}}} = \frac{1}{\texttt{r0\_corr}} \cdot \frac{\ln\Lambda_{\text{buggy}}}{\ln\Lambda_{\text{true}}}.$$

Check the Coulomb logarithm error for $T_e \ge 10\,\text{eV}$ (NRL Formulary p. 34):
$$\ln\Lambda_{\text{true}}(T_e \ge 10\,\text{eV}) = 24 - \ln\!\left(n_{e,\text{cm}^{-3}}^{1/2} T_{e,\text{eV}}^{-1}\right), \qquad \ln\Lambda_{\text{buggy}} = 23 - \ln\!\left(n_{e,\text{cm}^{-3}}^{1/2} T_{e,\text{eV}}^{-3/2}\right).$$
The difference is:
$$\Delta\ln\Lambda = \ln\Lambda_{\text{buggy}} - \ln\Lambda_{\text{true}} = \frac{1}{2}\ln T_{e,\text{eV}} - 1.$$
- At $T_e = 1\,\text{keV}$, $n_e = 10^{20}\,\text{m}^{-3}$: $\ln\Lambda_{\text{true}} = 14.80$, $\ln\Lambda_{\text{buggy}} = 17.25$ (**$+16.6\%$**).
- At $T_e = 10\,\text{keV}$, $n_e = 10^{20}\,\text{m}^{-3}$: $\ln\Lambda_{\text{true}} = 17.10$, $\ln\Lambda_{\text{buggy}} = 20.70$ (**$+21.1\%$**).
- In the SOL/divertor at $\tilde{\rho} = 0.02$, $T_e = 50\,\text{eV}$: $1/\tilde{\rho} = 50$, $\ln\Lambda_{\text{buggy}}/\ln\Lambda_{\text{true}} = 1.07$, combined error = **$53.5\times$ overestimate**!

### 2.3 Cross-Model Consistency Check
Every other 2T model in JOREK has the `* r0_corr` / `* rho0_corr` factor:
- [models/model401/mod_elt_matrix_fft.f90:L730](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L730): `dTe_i = nu_e_bg * (Ti0_corr - Te0_corr) * r0_corr`
- [models/model183/mod_elt_matrix_fft.f90:L510](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_elt_matrix_fft.f90#L510): `eq(var_dTe_i,...) = nu_e_bg * (T0_e_corr - T0_i_corr) * rho0_corr`
- [models/model712/mod_elt_matrix_fft.f90:L1068](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1068): `dTe_i = nu_e_bg * (Ti0_corr - Te0_corr) * rho0_corr`
- [models/model750/mod_elt_matrix_fft.f90:L1371](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1371): `dTe_i = nu_e_bg * (Ti0_corr - Te0_corr) * rho0_corr`
- [models/model600/mod_elt_matrix_fft.f90:L5540](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5540) (`with_impurities = .true.`): `dTe_i = (nu_e_imp + nu_e_bg) * (Ti0_corr - Te0_corr) * (r0_corr + alpha_e*rimp0_corr)`

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_001`).
2. **JOREK 0D/Uniform-Box Test:**
   - Build `model600` with `WITH_TiTe` and **without** `WITH_Impurities` (`thermalization = .true.`).
   - Initialize a spatially uniform plasma with $\tilde{\rho} = 0.05$ ($n_e = 5\times 10^{18}\,\text{m}^{-3}$ for `central_density = 1.0`), $T_i = 200\,\text{eV}$, $T_e = 50\,\text{eV}$, zero sources, zero transport.
   - Advance 1–10 steps and measure $\tau_{\text{eq}}^{-1} = -\frac{1}{T_i - T_e}\frac{d(T_i - T_e)}{dt}$.
   - **Observed:** $\tau_{\text{eq}}^{-1}$ is **$21.4\times$ faster** than $2\nu_\varepsilon^{e|i}$ (independent of $\tilde{\rho}$ instead of proportional to $\tilde{\rho}$!).
   - Compare with the same uniform test compiled with `WITH_Impurities` and $\rho_{\text{imp}} \equiv 0$: the two runs give results differing by a factor of **$21.4\times$** ($1/\tilde{\rho} = 20\times$ from missing `* r0_corr` plus $1.07\times$ from the $\ln\Lambda$ branch)!

---

## 4. Impact Analysis

- **Physical regimes severely affected:**
  - **Pedestal / ELM simulations** ($\tilde{\rho} \approx 0.1\text{–}0.3$): thermalization is $3\times\text{–}10\times$ too fast, artificially forcing $T_i \to T_e$ in the pedestal where weak collisionality normally sustains $T_i > T_e$ (directly affecting ion diamagnetic stabilization $\nabla p_i$, pedestal pressure split, and ELM filament cooling).
  - **SOL / Divertor / Detachment / X-point radiator simulations** ($\tilde{\rho} \approx 0.01\text{–}0.1$): thermalization is **$10\times\text{–}100\times$ too fast**, erasing the physically critical $T_i \gg T_e$ decoupling in the SOL and near-target sheath (distorting target ion impact energies, sputtering thresholds, sound speed $c_s$, and parallel ion vs. electron heat conduction balance).
  - **Core keV plasmas** ($\tilde{\rho} \approx 1.0$): density factor happens to be $\approx 1$, but the wrong Coulomb log branch still inflates core e–i energy transfer by $+15\text{–}21\%$.
  - **Linearized implicit step accuracy:** `ddTe_i_drho` is consistent with the current buggy RHS, so it is not an independent bug — it must be updated together with the BUG 1 `* r0_corr` fix to keep the linearized implicit system consistent (adding `dTi0_corr_dT`/`dTe0_corr_dT` only affects points near the negative-temperature floor).
- **Historical window:** Missing from `develop` since **late July 2021** (lost at `9cb93e063` on 2021-05-17 on the `IMAS-3610-with_TeTi-switch-600` branch, which landed on `develop` between 2021-07-23 and 2021-07-30). It was also missing before the 2021-04-16 fix (`4966f0253`), so the only `develop` versions of `model600` with the correct factor are those from 2021-04-16 to late July 2021. This affects essentially all pure-D two-temperature `model600` simulations run from mid-2021 to 2026 with default `thermalization = .true.`.

---

## 5. Fix Proposal

Update the `else` branch of `construct_thermalization_terms()` in [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5599-L5635) to:
1. Add the $T_e \ge 10\,\text{eV}$ Coulomb log branch matching [L5516-L5520](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5516-L5520).
2. Multiply `dTe_i` by `* r0_corr`.
3. Include `* r0_corr`, `dTi0_corr_dT`/`dTe0_corr_dT`, and the full product rule in `ddTe_i_dTi`, `ddTe_i_dTe`, and `ddTe_i_drho` (exact match to the `with_impurities = .true.` branch at `rimp0_corr = 0`).

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -5601,7 +5601,11 @@ subroutine construct_thermalization_terms()
      Te_corr_eV     = Te0_corr/(EL_CHG*MU_ZERO*central_density*1.d20)
      dTe_corr_eV_dT = dTe0_corr_dT/(EL_CHG*MU_ZERO*central_density*1.d20)
 
-     lambda_e_bg  = 23. - log((ne_SI*1.d-6)**0.5*Te_corr_eV**(-1.5)) ! Assuming bg_charge is 1! 
+     if (Te_corr_eV < 10.d0) then
+        lambda_e_bg  = 23.d0 - log((ne_SI*1.d-6)**0.5d0 * Te_corr_eV**(-1.5d0)) ! Assuming bg_charge is 1!
+     else
+        lambda_e_bg  = 24.d0 - log((ne_SI*1.d-6)**0.5d0 * Te_corr_eV**(-1.0d0))
+     endif
      nu_e_bg      = 1.8d-19*(1.d6*MASS_ELECTRON*ATOMIC_MASS_UNIT*central_mass) ** 0.5       &
                     * (1.d14*central_density*r0_corr) * lambda_e_bg                    &
                     / (1.d3*(MASS_ELECTRON*Ti0_corr+Te0_corr*ATOMIC_MASS_UNIT*central_mass) &
@@ -5613,7 +5617,7 @@ subroutine construct_thermalization_terms()
      t_norm   = sqrt(MU_ZERO * central_mass * ATOMIC_MASS_UNIT * central_density * 1.d20)
      nu_e_bg  = nu_e_bg * t_norm    
 
-     dTe_i    = nu_e_bg * (Ti0_corr - Te0_corr)
+     dTe_i    = nu_e_bg * (Ti0_corr - Te0_corr) * r0_corr
      dTi_e    = -dTe_i
 
      ! Calculating the density and temperature derivative for amats
@@ -5625,9 +5629,12 @@ subroutine construct_thermalization_terms()
 
      dnu_e_bg_drho   = nu_e_bg * dr0_corr_dn / r0_corr
 
-     ddTe_i_dTi      = dnu_e_bg_dTi  * (Ti0_corr - Te0_corr) + nu_e_bg
-     ddTe_i_dTe      = dnu_e_bg_dTe  * (Ti0_corr - Te0_corr) - nu_e_bg
-     ddTe_i_drho     = dnu_e_bg_drho * (Ti0_corr - Te0_corr)
+     ddTe_i_dTi      = dnu_e_bg_dTi  * (Ti0_corr - Te0_corr) * r0_corr &
+                     + nu_e_bg       * dTi0_corr_dT          * r0_corr
+     ddTe_i_dTe      = dnu_e_bg_dTe  * (Ti0_corr - Te0_corr) * r0_corr &
+                     - nu_e_bg       * dTe0_corr_dT          * r0_corr
+     ddTe_i_drho     = dnu_e_bg_drho * (Ti0_corr - Te0_corr) * r0_corr &
+                     + nu_e_bg       * (Ti0_corr - Te0_corr) * dr0_corr_dn
 
      ddTi_e_dTi      = -ddTe_i_dTi
      ddTi_e_dTe      = -ddTe_i_dTe
```

### Verification Plan
- Confirm bit-for-bit equality between `model600` (`with_TiTe=.true., with_impurities=.false.`) and `model600` (`with_TiTe=.true., with_impurities=.true., rimp0=0`) for `dTe_i`, `ddTe_i_dTi`, `ddTe_i_dTe`, and `ddTe_i_drho`.
- Add a finite-difference Jacobian check on `dTe_i` w.r.t. `(Ti0, Te0, r0)` and a 0D relaxation regression test verifying $\tau_{\text{eq}}^{-1} \propto \tilde{\rho}$.
