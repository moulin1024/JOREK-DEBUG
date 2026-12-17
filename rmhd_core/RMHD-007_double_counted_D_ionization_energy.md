# RMHD-007: Double-Counted Deuterium Ionization Energy ($27.3\,\text{eV}$) and $+13.6\,\text{eV}$ Free Electron Heating on Recombination (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-007` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — Tier 2 (Energy Conservation Violation in Combined Neutral+Impurity Runs)** |
| **Category** | Reduced-MHD Core PDE RHS (`var_Te`, `var_T`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5377-L5390), [L1909-L1911](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1909-L1911), [L1947-L1973](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1947-L1973), [L2046-L2048](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2046-L2048), [L2085-L2111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2085-L2111); [models/mod_atomic_coeff_deuterium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L285-L286) |
| **Affected Models** | `model600` (and `model750` if both flags enabled) |
| **Trigger Conditions** | `with_impurities = .true.` **AND** `with_neutrals = .true.` (allowed for MGI, divertor detachment with impurities + fluid D neutrals, and pure-impurity SPI with fluid D neutrals; only SPI with `spi_quantity_bg > 0` stops at [initialise_parameters.f90:L399](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L399)) |
| **Git Provenance** | **Two-part provenance:** Ionization double-counting dates to the 2021 `model600` merge of `with_impurities` (`E_ion_bg = 13.6 eV`) and `with_neutrals` (`ksi_ion_norm`). The recombination **$+13.6\,\text{eV}$ unphysical electron heating** appeared in **April 2025** ([`29d73b377`](https://github.com/iterorganization/JOREK/commit/29d73b3772d9bc2228afa40986edf73d40a67b88) / [`67f303374`](https://github.com/iterorganization/JOREK/commit/67f30337480bccedbf625fc39e0789c5eb32aa7f)), when `LradDcont_corr` began subtracting `Srec_T * ksi_ion_norm` (prior to April 2025, uncorrected PRB with `E_ion_bg` handled recombination consistently). |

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

Because `LradDcont_T` contains Bremsstrahlung plus the recombination photon power $E_{\text{ion}} + \langle E_{e,\text{cap}}\rangle \approx 13.6\,\text{eV} + \frac{3}{2}T_e$:
- **On every D ionization:** Electrons lose **$27.3\,\text{eV}$** instead of $13.6\,\text{eV}$ ($2\times$ double-counting).
- **On every D recombination:** Electrons **GAIN $+13.6\,\text{eV}$ of free unphysical heat** (since $L_{\text{rad,D,cont}} - 27.3\,\text{eV} \approx \frac{3}{2}T_e - 13.6\,\text{eV} < 0$ for all $T_e < 9\,\text{eV}$, which is the entire recombination temperature range!).

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_007`).
2. **JOREK 0D Test:** Compile `model600` with both `WITH_Impurities` and `WITH_Neutrals`, set $\rho_{\text{imp}} \equiv 0$, $T_e = 1.0\,\text{eV}$, $\rho = 1.0$, $\rho_n = 0$: as D recombines, electrons gain $\sim +13.6\,\text{eV}$ of unphysical *energy* per recombined ion (causing $T_e$ to rise instead of cool)! At $T_e = 20\,\text{eV}$ with $\rho_n = 1.0$, ionizing neutrals drains $27.3\,\text{eV}$ per ionization instead of $13.6\,\text{eV}$.

---

## 4. Impact Analysis

- **Affected studies:** Any `model600` simulation combining fluid impurities and fluid neutrals (e.g., seeded divertor detachment with fluid D neutrals + Ne/Ar impurities, or MGI/SPI with background fluid D neutrals + fluid impurities).
- **Physical consequences:** Destroys energy conservation in recombining divertor legs ($+13.6\,\text{eV}$ spurious electron heating prevents detachment!) and doubles ionization cooling in neutral-rich regions.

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
