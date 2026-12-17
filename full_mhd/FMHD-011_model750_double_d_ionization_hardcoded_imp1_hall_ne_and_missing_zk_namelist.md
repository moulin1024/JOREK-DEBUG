# FMHD-011: `model750` Double-Counts D Ionization ($27.2\,\text{eV}$ + $+13.6\,\text{eV}$ Recomb Heating), Hardcodes `imp_*(1)` Instead of `index_main_imp`, Uses `rho0_corr` for $n_e$ in Hall/D-Rates, & Omits 1T `ZK_perp_num` From `/in1/`

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-011` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Double $27.2\,\text{eV}$ D Ionization Loss & Unphysical $+13.6\,\text{eV}$ Recombination Heating When `with_neutrals .and. with_impurities`, Wrong Species Tables When `index_main_imp > 1`, Hall & D-Rates Off by $n_e/\rho$, $4\times$ `dLradDcont_dT` Error, & Unconfigurable 1T `ZK_perp_num`)** |
| **Category** | Full-MHD Coupled Impurity + Neutral Physics & Namelist (`models/model750/`, `models/model712/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1450), [L1949-L2026](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1949-L2026), [L4879-L4895](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4879-L4895), [L4984-L5243](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4984-L5243); [models/model750/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L71-L73); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1222) |
| **Affected Models** | `model750` (Bugs 1–5); `model712` (`dLradDcont_dT` in Bug 4) *(strictly distinct from [FMHD-002](FMHD-002_deuterium_ionization_27eV_and_recomb_sqrt2.md), [FMHD-003](FMHD-003_model750_dTe0_corr_dT_zero_ne_jorek_and_frad_bg.md), and [FMHD-006](FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md))* |
| **Trigger Conditions** | **Live Default (`model750` with impurities + neutrals):** Bugs 1, 2, 4; **`index_main_imp > 1`:** Bug 3; **1T `model750` (`with_TiTe = .false.`):** Bug 5 |
| **Git Provenance** | [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09) & [`a7a335d49`](https://github.com/iterorganization/JOREK/commit/a7a335d495da0a2555af922ac053a199e3819269) (2026-12-03) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Double-Counted Deuterium Ionization Energy ($27.2\,\text{eV}$ vs $13.6\,\text{eV}$) & Spurious $+13.6\,\text{eV}$ Recombination Heating When `with_neutrals .and. with_impurities` (`L1949-L2024`)
*(Distinct from [FMHD-002](FMHD-002_deuterium_ionization_27eV_and_recomb_sqrt2.md), which covers the `2.d0 * EL_CHG` factor in `ksi_ion_norm` itself.)*
In `model750/mod_elt_matrix_fft.f90`, when **both** `with_neutrals = .true.` (default `.true.`) and `with_impurities = .true.` are active:
- The `if (with_neutrals)` block (`L1949`, `L2005`) already subtracts `- v * ksi_ion_norm * rho0_corr * rhon0 * Sion_T` ($13.6\,\text{eV}$ per ionization; $27.2\,\text{eV}$ before fixing `FMHD-002`).
- Immediately afterward, the `if (with_impurities)` block (`L1960-L1988`, `L2015-L2024`, ported from `model600` where `E_ion_bg` replaces `ksi_ion_norm`!) **also** evolves the full total-potential-energy conservation terms `-(GAMMA - 1) * E_ion_bg * [d_t(rho - rhoimp - rhon) + div((rho - rhoimp - rhon)*v)]`!
- Using continuity $\partial_t(\rho - \rho_{\text{imp}} - \rho_n) + \nabla\cdot[(\rho - \rho_{\text{imp}} - \rho_n)\mathbf{v}] = \rho n_n S_{\text{ion}} - \rho^2 S_{\text{rec}} - S_n$, the `E_ion_bg` block **subtracts a second $13.6\,\text{eV}$ per D ionization** (totaling $27.2\,\text{eV}$ even after `FMHD-002` is fixed, or **$40.8\,\text{eV} = 3\times 13.6\,\text{eV}$** today!) AND **adds $+13.6\,\text{eV}$ of unphysical free-electron heating on every radiative three-body/radiative recombination event** (whose binding energy escapes as photons, already counted in `LradDcont_T`)!

### 1.2 Deuterium Atomic Rates & Hall Term Use Total Mass Density `rho0_corr` Instead of Electron Density `ne_JOREK` (`L1450, L1946-L1951, L2002-L2007`)
1. **D ionization/recombination/line-radiation rates (`L1946-1951, L2002-2007`):** Multiply `Sion_T`, `Srec_T`, `LradDline_T`, `LradDcont_T` by `rho0_corr` ($\rho = \rho_D + \rho_{\text{imp}}$) instead of main-ion density $\rho_D = \rho - \rho_{\text{imp}}$ and electron density `ne_JOREK` ($\rho + \alpha_e \rho_{\text{imp}}$)! In a cold $\text{Ar}^{2+}$ disruption cloud ($\rho = 21, \rho_D = 1, n_e = 3$), $\rho_0^2 S_{\text{rec}} = 441\,S_{\text{rec}}$ vs true $n_D n_e S_{\text{rec}} = 3\,S_{\text{rec}}$ — a **$147\times$ recombination rate error**!
2. **Hall term (`L1450`):** `BgradPe = ... / rho0_corr` divides electron pressure gradient by total mass density `rho0_corr` instead of `ne_JOREK` (full-MHD counterpart of [RMHD-025](../rmhd_core/RMHD-025_model600_diamagnetic_init_gyroviscous_metric_hall_imp_and_jacobians.md): **$5.5\times$ too small** in $\text{Ar}^{2+}$ at $n_e/n_D = 2$) and omits the `pef0` fast-electron coupling term.

### 1.3 `impurities_modeling` Hardcodes `imp_adas(1)` / `imp_cor(1)` / `imp_type(1)` Instead of `index_main_imp` (`L4984-L5243`)
Across 20+ lines in `impurities_modeling` (`L4984, 5047, 5058, 5094, 5192-5243`), `model750` indexes `imp_type(1)`, `imp_adas(1)`, and `imp_cor(1)` instead of `index_main_imp` (`preset_parameters.f90`). Whenever species 1 is a background divertor radiator (e.g. intrinsic $\text{C}$ or $\text{W}$) and `index_main_imp = 2` is the injected SPI/MGI species (e.g. $\text{Ne}$ or $\text{Ar}$), `model750` evaluates the **wrong atomic element's** charge state $Z_{\text{imp}}$, ionization energy $E_{\text{ion}}$, and radiative cooling $L_{\text{rad}}$!

### 1.4 Derivative Conversion Errors in `neutrals_modeling` & `impurities_modeling` (`model712:L1222`, `model750:L4879, L4892, L5083`)
1. **`dLradDcont_dT` $4\times$ too small (`model712:L1222`, `model750:L4892`):** Divides by `8.d0 * EL_CHG` instead of `2.d0 * EL_CHG` (from $\frac{d\sqrt{T_{\text{eV}}}}{d T_{\text{JOREK}}} = \frac{1}{2\sqrt{T_{\text{eV}}}} \frac{d T_{\text{eV}}}{d T_{\text{JOREK}}}$), underestimating the Jacobian by **$4\times$**.
2. **1T `dSion_dT` omits `dTe0_corr_dT = 0.5` (`model750:L4879`):** Off by $2\times$ in 1T mode.
3. **Unconverted `d2Z_imp_dT2` (`model750:L5083`):** Leaves `d2Z_imp_dT2` in $\text{K}^{-2}$ without multiplying by $(d T_K / d T_{\text{JOREK}})^2$, corrupting `alpha_e_tri` in 2nd-order `Pe0_xx`/`Pe0_yy` derivatives.

### 1.5 1T `ZK_perp_num` Used in `model750` Energy Equation (`L1997`) Is Missing From `namelist /in1/` (`initialise_parameters.f90:L71-L73`)
`model750/initialise_parameters.f90:71-73` exposes `ZKi_perp_num` and `ZKe_perp_num` in `/in1/`, but **omits `ZK_perp_num`**, making 1T perpendicular heat diffusivity unconfigurable via `/in1/`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_011`).

---

## 3. Fix Proposals

1. In `models/model750/mod_elt_matrix_fft.f90`: omit the `E_ion_bg` background-D block (`L1960-1988, L2015-2024`) when `with_neutrals` already accounts for D ionization via fixed `13.6 eV` `ksi_ion_norm` (or gate `ksi_ion_norm` on `.not. with_impurities` and subtract radiative recombination photons cleanly without adding $+13.6\,\text{eV}$ heating).
2. Use `rhoD_corr = max(rho0_corr - rhoimp0_corr, 0.d0)` and `ne_JOREK` in D atomic rates (`n_D * n_e * Sion`, `n_i,D * n_e * Srec`) and divide Hall `BgradPe` (`L1450`) by `ne_JOREK`.
3. Replace hardcoded `(1)` with `(index_main_imp)` across `impurities_modeling` (`L4984-L5243`).
4. Fix `2.d0 * EL_CHG` in `dLradDcont_dT` (`model712:1222`, `model750:4892`), multiply 1T `dSion_dT` by `dTe0_corr_dT`, convert `d2Z_imp_dT2` (`L5083`) to JOREK units, and add `ZK_perp_num` to `namelist /in1/` in `models/model750/initialise_parameters.f90:71`.
