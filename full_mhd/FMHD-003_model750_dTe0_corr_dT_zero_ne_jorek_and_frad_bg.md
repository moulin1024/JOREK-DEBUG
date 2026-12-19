# FMHD-003: `model750` Hardcodes `dTe0_corr_dT = 0` (2T) / `1.0` (1T), Uses `alpha_imp` in 1T `ne_JOREK`, and Wipes Out `frad_bg`

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(promoted from T1 on 2026-12-18 under the 1T+2T flagship-workflow rule)*. Silent, leading-order $O(1)$ energy-PDE and $Z_{\text{eff}}$ corruptions across 100% of flagship `model750` 1T and 2T impurity SPI/MGI runs (`with_impurities = .true.`): Bug A hardcodes `dTe0_corr_dT = 0.d0` in 2T (erasing 100% of $\rho_{\text{imp}}(T_e\,d\alpha_e/dT_e + (\gamma-1)\,dE_{\text{ion}}/dT_e)(\partial_t T_e + \mathbf{u}\cdot\nabla T_e)$ from the electron energy RHS) and `1.d0` instead of `0.5d0` in 1T (doubling it); Bug B uses `alpha_imp` instead of `alpha_e` in 1T `ne_JOREK` (inflating $Z_{\text{eff}}$ by $1.78\times$ for $\text{Ar}^{8+}$); Bug C wipes `frad_bg` in pure-neutral runs and double-counts it when both `with_neutrals` and `with_impurities` are active. |
| **Category** | Full-MHD Impurity & Background Radiation Coupling (`models/model750/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1048), [L1071](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1071), [L1138-L1168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1138-L1168), [L1516-L1543](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1516-L1543), [L1952-L1966](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1952-L1966), [L5073-L5154](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5073-L5154) |
| **Affected Models** | `model750` (RHS & Jacobian); note `model712:L868, L891` also hardcodes `dTi0_corr_dT = dTe0_corr_dT = 0.d0` (Jacobian-only impact in `model712`, which has no impurities) |
| **Trigger Conditions** | **Bug A:** 100% of `model750` impurity runs (`with_impurities = .true.`, both 1T & 2T). **Bug B:** 1T `with_impurities = .true.`. **Bug C:** `with_neutrals = .true.` with `nimp_bg(1) > 0` |
| **Git Provenance** | [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### Bug A: `dTe0_corr_dT` Hardcoded to `0.d0` (2T) and `1.d0` Instead of `0.5d0` (1T) ([L1048, L1071, L1138-L1168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1071))
- **2T (`with_TiTe = .true.`):** `Te0_corr = max(Te0, 1.d-12)`, yet `L1071` hardcodes `dTe0_corr_dT = 0.d0` (and `L1048` hardcodes `dTi0_corr_dT = 0.d0`)! Downstream at `L5073, 5100, 5114`, `dTe_corr_eV_dT = 0` **identically zeroes `dE_ion_dT`, `dZ_imp_dT`, `dalpha_e_dT`, and `dZ_eff_dT` everywhere in the plasma** — completely deleting $\rho_{\text{imp}}\left(T_e\frac{d\alpha_e}{dT_e} + (\gamma-1)\frac{dE_{\text{ion}}}{dT_e}\right)(\partial_t T_e + \mathbf{u}\cdot\nabla T_e)$ from the 2T electron energy PDE RHS (`L1956-1967`)!
- **1T (`with_TiTe = .false.`):** `L1139, 1155` set `Te0_corr = T0_corr / 2.d0`, yet `L1152, 1168` set `dTe0_corr_dT = 1.d0` instead of **`0.5d0`** — **doubling ($2\times$)** `dE_ion_dT`, `dZ_imp_dT`, `dalpha_imp_dT`, and `dZ_eff_dT` directly in the 1T energy PDE RHS (`L2012-2024`)!

### Bug B: 1T `ne_JOREK` Uses `alpha_imp` Instead of `alpha_e` ([L5150-L5154](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5150-L5154))
```fortran
if (with_TiTe) then
  ne_JOREK = rho0_corr + alpha_e * rhoimp0_corr
else
  ne_JOREK = rho0_corr + alpha_imp * rhoimp0_corr   ! BUG: alpha_imp = (n_e + n_i)/(2 n0) - 1, NOT n_e/n0 - 1!
endif
```
Quasineutral electron density is ALWAYS $\rho + \alpha_e \rho_{\text{imp}}$ regardless of 1T/2T! For pure $\text{Ar}^{8+}$ ($\rho_{\text{imp}} = \rho$, $m_i/m_{\text{Ar}} = 0.05$): $1 + \alpha_e = 0.40$ vs $1 + \alpha_{\text{imp}} = 0.225$ (**$-43.8\%$ error**), inflating $Z_{\text{eff}}$ by **$1.78\times$** (from $8.0$ to $14.22$) and JOREK's Spitzer resistivity factor by **$1.68\times$**! For $\text{Ar}^{16+}$, $Z_{\text{eff}}$ shoots to $30.12$ and slams into the `Z_eff > 18` clamp!

### Bug C: Unconditional `frad_bg = 0.d0` Wipes Out Neutral Background Radiation & Double-Counts With Impurities ([L1516, L1542-L1543, L1952, L1966](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1516-L1543))
`L1516` calls `neutrals_modeling()` which computes `frad_bg` from `nimp_bg(1)`, then `L1542-L1543` unconditionally overwrites `frad_bg = 0.d0; dfrad_bg_dT = 0.d0`! With `with_impurities = .false.` (default `model750`) and a background impurity density `nimp_bg(1) > 0` (default `0`), background radiation is **100% wiped out**; when BOTH `with_neutrals = .true.` and `with_impurities = .true.` (whether `use_imp_adas = .false.` OR `use_imp_adas = .true.` with `n_adas >= 2` and a non-main background impurity), `impurities_modeling()` recomputes `frad_bg` and BOTH `L1952` and `L1966` (or `L2008` + `L2023` in 1T) subtract it — totaling `(rho0_corr + rho0 + alpha_e*rhoimp0)*frad_bg` ($2\times$ at `rhoimp0 = 0`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_003`).

---

## 3. Impact Analysis

- Breaks energy conservation and ionization-enthalpy accounting in **100% of `model750` impurity disruption simulations** (both 1T and 2T), severely distorts 1T $Z_{\text{eff}}$ and current-quench resistivity, and disables background divertor impurity radiation (`nimp_bg`).
- `model600` does all three correctly: `dTe0_corr_dT = dcorr_neg_temp_dT(...)` in 2T and `dT0_corr_dT / 2` in 1T, and `ne_JOREK` always uses `alpha_e`.
- `model750` builds with `with_impurities = .false.` by default, and neither `model750` regression test (`inxflow_750_TiTe_rhon`, `inxflow_750_TiTe_rhon_n_order_5_BCopen`) enables impurities, so Bugs A and B are not exercised by the test suite. Bug C needs `nimp_bg(1) > 0`.

---

## 4. Fix Proposal

1. `L1048, L1071`: `dTi0_corr_dT = merge(1.d0, 0.d0, Ti0 > 1.d-12)` and `dTe0_corr_dT = merge(1.d0, 0.d0, Te0 > 1.d-12)`.
2. `L1152, L1168`: `dTi0_corr_dT = 0.5d0 * dT0_corr_dT` and `dTe0_corr_dT = 0.5d0 * dT0_corr_dT`.
3. `L5150-L5154` (and `L5436-L5437`, `L5574`): unconditionally use `alpha_e` in `ne_JOREK`.
4. Remove duplicate reset at `L1542-L1543` and apply `frad_bg` once using `-(rho0_corr + alpha_e*rhoimp0_corr) * frad_bg` (removing the duplicate neutral-block `frad_bg` / `dfrad_bg_dT` lines in RHS `L1952, 2008`, Jacobians `L3916, 3922, 4195, 4201`, and VMS `L5540, 5567, 6328, 6472, 6478` when `with_impurities` is active).
