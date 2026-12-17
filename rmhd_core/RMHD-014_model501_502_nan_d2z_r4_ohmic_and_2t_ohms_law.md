# RMHD-014: `model501` & `model502` Impurity Model Bugs — `0/0 = NaN` in `dnu_e_imp_dTe`, Unconverted `d2Z_imp_dT2` ($10^{17}\times$), $R^4$ Ohmic Jacobian, Dropped `amat_58_k/n`, & 2T Ohm's Law Using Ion Pressure `pi0` + Halved `tauIC`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-014` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` `0/0 = NaN` Poisoning Linear Solve, $10^{17}\times$ `d2Z_imp_dT2`, Wrong Species `pi0` & Halved `tauIC` in 2T Ohm's Law)** |
| **Category** | Reduced-MHD Impurity Models (`models/model501/`, `models/model502/`) |
| **Affected File(s)** | [models/model502/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L913-L945), [L1167-L1168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1167-L1168), [L1334-L1335](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1334-L1335), [L1841-L1867](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1841-L1867), [L2141-L2146](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L2141-L2146), [L3301-L3302](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L3301-L3302); [models/model501/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L818-L846), [L1656](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L1656), [L1822-L1826](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L1822-L1826), [L1946](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L1946), [L2667-L2668](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L2667-L2668) *(and non-FFT twins `mod_elt_matrix.f90`)* |
| **Affected Models** | `model501` (1T impurities), `model502` (2T impurities) *(not in `model600`)* |
| **Trigger Conditions** | **Live Default:** `model502` (`thermalization=.true.`) in cold edge/MGI cloud; `model501`/`502` (`use_imp_adas=.true.`); `D_par /= D_perp`. **Live Opt-In:** `eta_ohmic > 0` (`model501`); `tauIC /= 0` (`model502`); `TG_num2 > 0` (`model501`) |
| **Git Provenance** | [`97de2fbb92`](https://github.com/iterorganization/JOREK/commit/97de2fbb92721dd1bd538ce9a314813c9dc45699) (`dnu_e_imp_dTe`), [`1eb33869c5`](https://github.com/iterorganization/JOREK/commit/1eb33869c5c1b25c649a6eab7042c74beb28b734) (`d2Z_imp_dT2`), [`d2bdc5cc21`](https://github.com/iterorganization/JOREK/commit/d2bdc5cc21049fdbc191325a7bb0c2457b692fdb) (`amat_63`), [`0468d7ff32`](https://github.com/iterorganization/JOREK/commit/0468d7ff3297542e91bcd544cdf1131e2df056b5) (`pi0`/`tauIC`), [`8c5cb44886`](https://github.com/iterorganization/JOREK/commit/8c5cb4488657f54137e62ac148d70067a76f9df7) (`amat_58_k/n`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **`LIVE DEFAULT` `0/0 = NaN` in `dnu_e_imp_dTe` (`model502/mod_elt_matrix_fft.f90:1167-1168` & `mod_elt_matrix.f90:1150-1151`):**
   `nu_e_imp` scales with $Z_{\text{eff,imp}}$ (clamped to `0.d0` at `L973`). In any cold edge or un-ionized MGI/SPI cloud ($T_e \lesssim 1\,\text{eV}$), `Z_eff_imp = 0` and `nu_e_imp = 0`, so `+ nu_e_imp * dZ_eff_imp_dT / Z_eff_imp` evaluates **`0.d0 / 0.d0 = NaN`**, poisoning `amat_69`/`amat_99` and the entire linear solve (`model600:5546` guards via `max(Z_eff_imp, 1d-8)`).
2. **`LIVE DEFAULT` Unconverted `d2Z_imp_dT2` ($\sim 10^{17}\times$ Too Small — `model501:818-846`, `model502:913-945` & non-FFT twins):**
   `coronal` returns `d2Z_imp_dT2` in $\text{K}^{-2}$ (`tools/mod_coronal.f90:388-390`). While `dZ_imp_dT` is converted to $\text{JU}^{-1}$, `d2Z_imp_dT2` is **never converted** — missing $C^2 = (2 k_B \mu_0 n_0)^{-2} \approx \mathbf{8.3\times 10^{16}}$ (`model501`) to $\mathbf{3.3\times 10^{17}}$ (`model502`) at $n_0 = 10^{20}\,\text{m}^{-3}$, effectively zeroing the entire $\partial^2\bar{Z}/\partial T^2$ curvature term in `alpha_imp_tri`/`alpha_e_tri`, `P0_xx/yy/xy`, and all pressure/energy Jacobians!
3. **2T Ohm's Law Uses Ion Pressure `pi0` Instead of Electron Pressure `pe0` & Halves `tauIC` (`model502:1334-1335, 1841-1867` & non-FFT twin):**
   - Generalized Ohm's law requires $-\frac{1}{e n_e}\nabla_\parallel p_e$, NOT ion pressure `pi0` (critically wrong during radiative collapse where $T_e \ll T_i$!).
   - In 2T JOREK units ($p_i = \rho T_i, p_e = \rho T_e$), every diamagnetic term requires `2.d0 * tauIC` (as in `model401` and `model600:1556-1666`); `model502` uses `1*tauIC`, **halving ($0.50\times$) all diamagnetic drifts/rotations** across Eq 1, Eq 2, and Eq 5!
   - `amat_11` (`L1841-1843`) mixes `pi0` with total `p0` and unregularized `r0`, and puts diamagnetic derivatives in `amat_16` (`Ti`) instead of `amat_19` (`Te`).
4. **Ohmic Heating Jacobian `amat_63` Off by $R^4$ (`model501:1946` & `mod_elt_matrix.f90:1816`):**
   RHS (`L1298`) has `(zj0 / BigR)**2`, whereas LHS `amat_63` multiplies by `* 2. * BigR**2` instead of `/ BigR**2` — too large by **$R^4$** (**$81\times$ in JET** at $R=3\,\text{m}$, **$1{,}478\times$ in ITER** at $R=6.2\,\text{m}$!).
5. **Computed `amat_58_k` & `amat_58_n` Dropped From FFT Assembly (`model501:1822-1826, 2667-2668`, `model502:2141-2146, 3301-3302`) + Extra `BigR**2` in `amat_25` (`model501:1656`):**
   Both models compute the 3D impurity parallel-diffusion cross-Jacobians `amat_58_k` and `amat_58_n`, then never add them to `ELM_k`/`ELM_n`! In `amat_25` (`TG_num2 > 0`), `rho_x_hat` already includes $R^2$, so the extra `* BigR**2` inflates the term by $R^2$ ($9\text{–}38\times$).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_014`).

---

## 3. Fix Proposals

1. Guard `if (Z_eff_imp > 0.d0)` in `model502` `dnu_e_imp_dTe` (or differentiate directly without dividing by `Z_eff_imp`).
2. Convert `d2Z_imp_dT2` via `d2Z_imp_dT2 = d2Z_imp_dT2 * (C * dT0_corr_dT)**2 + dZ_imp_dT_JU * d2T0_corr_dT2` in all four `model501/502` matrix files.
3. In `model502`: replace `pi0`/`p0`/`Ti` with `pe0`/`Te` in Eq 1 RHS & LHS (moving to `amat_19`) and multiply `tauIC` by `2.d0` across Eq 1, 2, 5.
4. Change `* BigR**2 *` to `/ BigR**2 *` in `model501` `amat_63`, add `ELM_k`/`ELM_n` assembly for `amat_58_k/n` in `model501/502`, and remove duplicate `* BigR**2` in `amat_25`.
