# RMHD-007: Double-Counted Deuterium Ionization Energy ($27.3\,\text{eV}$) and $+13.7\,\text{eV}$ Excess Electron Heating on Recombination (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-007` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(re-graded from T2 on 2026-12-19 under the 1T+2T flagship-workflow rule)*. Silent, $O(1)$ energy-equation error in `model600` runs with both `with_impurities` and `with_neutrals` (the flagship SPI/MGI configuration, exercised by the 2T Ne SPI regression test `SPI_600_rhon_TiTe`): each D ionization costs $27.3\,\text{eV}$ instead of $13.6\,\text{eV}$, and each recombination leaves $13.7\,\text{eV}$ too much energy in the electrons. |
| **Category** | Reduced-MHD Core PDE RHS (`var_Te`, `var_T`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5377-L5390), [L1909-L1911](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1909-L1911), [L1947-L1973](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1947-L1973), [L2046-L2048](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2046-L2048), [L2085-L2111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2085-L2111); [models/mod_atomic_coeff_deuterium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L285-L286) |
| **Affected Models** | `model600`; `model750` has only the ionization double count (`E_ion_bg` at L1960/L2016 plus `ksi_ion` at L1949/L2005) because it uses the uncorrected `LradDcont_T` (L1951) |
| **Trigger Conditions** | `with_impurities = .true.` **AND** `with_neutrals = .true.`, with an impurity ionization-energy file `ion<suffix>.dat` loaded from `adas_dir` (`mod_elt_matrix_fft.f90` L5368; otherwise `E_ion_bg = 0`). Exercised by the regression test `SPI_600_rhon_TiTe` (2T, Ne SPI; ships `ion_ne.dat`), whose reference data include the error. With both switches, D-bearing SPI (`spi_quantity_bg > 0`) stops at [initialise_parameters.f90:L399](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L399)) and MGI gas is routed to the impurity source (`mod_injection_source.f90` around L410–L427), so deuterium enters only through background neutrals and recombination (detachment-type runs with impurities + fluid D neutrals are affected the same way) |
| **Git Provenance** | **Ionization double count:** the `ksi_ion` sink came first ([`507bce723`](https://github.com/iterorganization/JOREK/commit/507bce7237074603e5e2651ec3df1f59d81583c0), 2021-06-02, *"Adding neutrals to model600"*); `E_ion_bg` was declared in [`6dd52f5b8`](https://github.com/iterorganization/JOREK/commit/6dd52f5b8437423e153bd8a46c2b9b5f8a220301) (2021-08-18) but first entered the energy equations in [`da58d1848`](https://github.com/iterorganization/JOREK/commit/da58d1848f846e13113f0239821649d1ca111a58) (`var_Te`) and [`98367df1c`](https://github.com/iterorganization/JOREK/commit/98367df1cdcc13e7f0ef86e20104e094f73272b5) (`var_T`), both 2022-02-18 on `feature/model600-with-impurities`, on `develop` since 2023-01-26. **Recombination over-heating:** [`29d73b377`](https://github.com/iterorganization/JOREK/commit/29d73b3772d9bc2228afa40986edf73d40a67b88) (2025-04-07) switched `model600` to `LradDcont_corr`; [`67f303374`](https://github.com/iterorganization/JOREK/commit/67f30337480bccedbf625fc39e0789c5eb32aa7f) (2025-04-08) moved the correction into the module for the OpenADAS path only; [`b3011f7a5`](https://github.com/iterorganization/JOREK/commit/b3011f7a5251802a9b72dfe3fd61699393058fd7) (2025-04-10) applied it to all options including the default fit. Branch `bugfix/correction_for_LradDcont_T_for_fluid_neutrals`, on `develop` since about 2025-04-28 (before that the uncorrected `LradDcont_T` was used). |

---

## 1. Detailed Bug Description

In `construct_imp_charge_states()` ([L5368-L5390](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5368-L5390)), `model600` unconditionally sets the background-Deuterium ionization potential energy `E_ion_bg = 13.6 eV` whenever `with_impurities = .true.` and ADAS ionization energies are loaded:

```fortran
! L5377, L5390:
E_ion_bg = 13.6 ! We neglect the small difference between hydrogen and deuterium
...
E_ion_bg = E_ion_bg * EL_CHG*MU_ZERO*central_density*1.d20
```

This variable enters the LHS time derivative, advection, and diffusion of `var_Te` ([L1947-L1973](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1947-L1973)) and `var_T` ([L2085-L2111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2085-L2111)) as the ionization potential energy density $E_{\text{ion,bg}} (\rho - \rho_{\text{imp}})$ of ionized main-species Deuterium.

At the **exact same time**, when `with_neutrals = .true.`, `var_Te` ([L1909-L1911](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1909-L1911)) and `var_T` ([L2046-L2048](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2046-L2048)) ALSO include the explicit neutral-D ionization sink `- ksi_ion_norm * n_e * rn0 * Sion_T` ($13.7\,\text{eV}$) AND use `LradDcont_corr = LradDcont_T - Srec_T * ksi_ion_norm` ([mod_atomic_coeff_deuterium.f90:L285](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L285)), which **already subtracted** the $13.7\,\text{eV}$ cascade potential energy from `LradDcont_T` on the assumption that D potential energy is **not** evolved on the LHS!

---

## 2. Mathematical Derivation & Proof

Let $\rho_D = \rho - \rho_{\text{imp}}$ denote the ionized Deuterium density. Subtracting `var_rhoimp` ([L2171-L2198](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2171-L2198)) from `var_rho` ([L1654-L1687](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1654-L1687)) yields the main-ion conservation law:
$$\frac{\partial \rho_D}{\partial t} + \nabla\cdot(\rho_D \mathbf{v}) - \nabla\cdot(D_D \nabla \rho_D) = S_{\text{bg}} + R_{\text{ion}} - R_{\text{rec}}.$$

In `var_Te` (`L1909-L1973`), dividing the pressure equation by $(\gamma - 1)$ gives the electron internal-energy balance:
$$\frac{\partial}{\partial t}\left(\frac{p_e}{\gamma-1}\right) + E_{\text{ion,bg}}\underbrace{\left[\frac{\partial\rho_D}{\partial t} + \nabla\cdot(\rho_D\mathbf{v}) - \nabla\cdot(D_D\nabla\rho_D)\right]}_{= \; S_{\text{bg}} + R_{\text{ion}} - R_{\text{rec}}} + \dots = -\frac{\xi_{\text{ion}}}{\gamma-1} R_{\text{ion}} - \frac{L_{\text{rad,D,cont}} - \xi_{\text{ion}} S_{\text{rec}}}{\gamma-1} n_e \rho_D + \dots$$

Moving the $E_{\text{ion,bg}}$ bracket to the RHS (where $E_{\text{ion,bg}} = 13.6\,\text{eV}$ and $\xi_{\text{ion}}/(\gamma-1) = 13.7\,\text{eV}$ per particle):
$$\frac{\partial}{\partial t}\left(\frac{p_e}{\gamma-1}\right) = \dots - E_{\text{ion,bg}} S_{\text{bg}} - \underbrace{(13.6 + 13.7)\,\text{eV}}_{\mathbf{27.3\,\text{eV}}\text{ (2}\times\text{ cost!)}} R_{\text{ion}} - \left(\frac{L_{\text{rad,D,cont}}}{\gamma-1} - \underbrace{(13.6 + 13.7)\,\text{eV}}_{\mathbf{27.3\,\text{eV}}\text{ subtracted!}}\right) R_{\text{rec}}.$$

Because `LradDcont_T` contains Bremsstrahlung plus the recombination photon power (the default fit gives $\text{PRB}/\text{ACD} \approx 12.1\text{–}13.7\,\text{eV}$ for $T_e \le 2\,\text{eV}$ and $18.1\,\text{eV}$ at $5\,\text{eV}$, at $n_e = 10^{20}\,\text{m}^{-3}$):
- **On every D ionization:** Electrons lose **$27.3\,\text{eV}$** instead of $13.6\,\text{eV}$ ($2\times$ double-counting).
- **On every D recombination:** Electrons keep **$13.7\,\text{eV}$ (`ksi_ion`) too much energy**. With the default fit the net electron energy change per recombination is about $+15\,\text{eV}$ at $0.5\text{–}1\,\text{eV}$ (correct: about $+1\,\text{eV}$) and $+9.2\,\text{eV}$ at $5\,\text{eV}$ (correct: $-4.5\,\text{eV}$). The code's net heating stops only at $T_e \approx 10.6\,\text{eV}$, while the correct curve changes sign at $1.96\,\text{eV}$, so the sign is reversed for $2 \lesssim T_e \lesssim 10.6\,\text{eV}$.

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_007`).
2. **JOREK 0D Test:** Compile `model600` with both `WITH_Impurities` and `WITH_Neutrals`, set $\rho_{\text{imp}} \equiv 0$, $T_e = 1.0\,\text{eV}$, $\rho = 1.0$, $\rho_n = 0$: as D recombines, electrons keep $13.7\,\text{eV}$ too much *energy* per recombined ion (causing $T_e$ to rise instead of cool)! At $T_e = 20\,\text{eV}$ with $\rho_n = 1.0$, ionizing neutrals drains $27.3\,\text{eV}$ per ionization instead of $13.6\,\text{eV}$.

---

## 4. Impact Analysis

- **Affected studies:** Any `model600` simulation combining fluid impurities and fluid neutrals (e.g., seeded divertor detachment with fluid D neutrals + Ne/Ar impurities, or MGI/SPI with background fluid D neutrals + fluid impurities).
- **Physical consequences:** Destroys energy conservation in recombining divertor legs ($13.7\,\text{eV}$ excess electron heating per recombination works against detachment) and doubles ionization cooling in neutral-rich regions.

---

## 5. Fix Proposal

When `with_neutrals = .true.`, either:
- **(Recommended — clean & minimal):** Set `E_ion_bg = 0.d0` in `construct_imp_charge_states()` whenever `with_neutrals = .true.` (so fluid D ionization/recombination energy is accounted for **once** by `ksi_ion_norm` and `LradDcont_corr`, while impurity charge-state potential energy continues to be evolved by `E_ion * rho_imp`), OR
- **(Alternative):** Keep `E_ion_bg = 13.6 eV` and disable `ksi_ion_norm` + use uncorrected `LradDcont_T` (no `Srec_T * ksi_ion_norm` subtraction).

Option 1 is far cleaner because it preserves identical D-neutral thermodynamics regardless of whether `with_impurities` is compiled in (and note `initialise_parameters.f90:399` already forbids `spi_quantity_bg > 0` when both flags are active):

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -5374,7 +5374,11 @@ subroutine construct_imp_charge_states()
      ! Calculate the ionization potential energy and its derivative wrt. temperature
      E_ion     = 0.
      dE_ion_dT = 0.
-     E_ion_bg  = 13.6 ! We neglect the small difference between hydrogen and deuterium
+     if (with_neutrals) then
+       E_ion_bg = 0.d0 ! Neutral-D ionization/recombination energy is handled by ksi_ion_norm & LradDcont_corr
+     else
+       E_ion_bg = 13.6d0 ! We neglect the small difference between hydrogen and deuterium
+     endif
```

Keep the diagnostics consistent with any fix: `diagnostics/integrals.f90` (L235) and `diagnostics/mod_integrals3D.f90` also set `E_ion_bg = 13.6`.

*Side note (separate from this bug):* since `b3011f7a5` the `old_deuterium_atomic` option also subtracts $13.7\,\text{eV}\cdot S_{\text{rec}}$ from a radiation term that contains only bremsstrahlung (`mod_atomic_coeff_deuterium.f90` L183, L285).
