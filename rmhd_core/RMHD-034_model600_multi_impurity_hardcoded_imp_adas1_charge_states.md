# RMHD-034: Flagship `model600` Multi-Impurity `construct_imp_charge_states` Hardcodes `imp_adas(1)` / `imp_cor(1)` Instead of `index_main_imp` (`2.7×–16×` Charge-State, Ionization-Energy, & `Z_eff` Corruption)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-034` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE` Multi-Impurity Flagship `model600` Disruptions / SPI / MGI: `construct_imp_charge_states` & `P_imp` Allocations Hardcode `imp_adas(1)` and `imp_cor(1)` Instead of `index_main_imp`, Silently Replacing Fluid Impurity $\bar{Z}$, $E_{\text{ion}}$, $dE_{\text{ion}}/dT$, $\alpha_e$, $n_e$, and $Z_{\text{eff}}$ With Background Species 1 [`2.7×–4×` Electron Density Error, `4×–10×` Ionization Energy Error, `7×–16×` `Z_eff_imp` Error])** |
| **Category** | Flagship Reduced-MHD Multi-Impurity Charge-State Physics (`models/model600/mod_elt_matrix_fft.f90`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L368-L369), [L5338](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5338), [L5368-L5396](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5368-L5396), [L5458-L5490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5458-L5490) |
| **Affected Models** | **`model600`** *(counterpart to Full-MHD `model750` `FMHD-011`)* |
| **Trigger Conditions** | Any multi-impurity `model600` simulation (`with_impurities = .true.`, `n_adas > 1`, `index_main_imp > 1`, e.g., background Be/C/W at slot 1 + fluid Ne/Ar SPI/MGI at `index_main_imp = 2`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Description & Proof

In `models/model600/mod_elt_matrix_fft.f90`, lines `1379, 1452, 5338, 5756, 5803` all honor `index_main_imp` for the fluid impurity's mass (`m_imp`), injection sources, and radiation (`Lrad`). However, `P_imp`/`dP_imp_dT` allocation (`L368-L369`) and the entire ADAS coronal charge-state / ionization-energy / `Z_eff` evaluator (`L5368-L5396, L5458-L5490`) hardcode index **`1`**:
```fortran
! L368-L369:
allocate(P_imp(0:imp_adas(1)%n_Z))
allocate(dP_imp_dT(0:imp_adas(1)%n_Z))
...
! L5368-L5384, L5458-L5468:
if (allocated(imp_adas(1)%ionisation_energy)) then
   call imp_cor(1)%interp_linear(density=20., temperature=log10(Te_corr_eV*EL_CHG/K_BOLTZ), ...)
   do ion_i = 1, imp_adas(1)%n_Z
      E_ion     = E_ion     + P_imp(ion_i)     * imp_adas(1)%ionisation_energy(ion_k)
      dE_ion_dT = dE_ion_dT + dP_imp_dT(ion_i) * imp_adas(1)%ionisation_energy(ion_k)
...
do ion_i = 1, imp_adas(1)%n_Z
   Z_eff = Z_eff + m_i_over_m_imp * rimp0_corr * P_imp(ion_i) * real(ion_i, 8)**2
```

### Quantitative Impact
- **Be/C wall background at slot 1 + fluid Ar SPI/MGI at `index_main_imp = 2` ($T_e = 1\,\text{keV}$):** Ar's true $\bar{Z} \approx 16$, $E_{\text{ion}} \approx 4.6\,\text{keV}$, $\langle Z^2\rangle \approx 256$ are silently replaced by Be/C values ($\bar{Z} = 4\text{–}6$, $\langle Z^2\rangle = 16\text{–}36$) — **`2.7×–4.0×` error in impurity electron density, `4×–10×` error in ionization potential energy, and `7.1×–16.0×` error in `Z_eff_imp`** (directly corrupting Spitzer resistivity, pressure `Pe0`, and e–i thermalization)!
- **W ($Z = 74$) background at slot 1 + fluid Ne ($Z = 10$) at `index_main_imp = 2`:** Ne is assigned W's $\bar{Z} \approx 25\text{–}45$ and $E_{\text{ion}} \sim 20\text{–}50\,\text{keV}$ (**`2.5×–4.5×` overestimation of $\bar{Z}$**)!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_034`).

---

## 3. Fix Proposal

Replace every hardcoded `imp_adas(1)` and `imp_cor(1)` at `models/model600/mod_elt_matrix_fft.f90:368-369, 5368-5396, 5458-5490` with `imp_adas(index_main_imp)` and `imp_cor(index_main_imp)` (guarding `index_main_imp >= 1`).
