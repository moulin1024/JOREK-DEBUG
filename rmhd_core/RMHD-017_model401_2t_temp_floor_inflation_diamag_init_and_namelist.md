# RMHD-017: `model401` 2T Edge Temperature Floor Inflation ($+36.8\%$ $T$ $\to$ $+119\%$ $\chi_\parallel$, $-37.5\%$ $\eta/\mu/\nu_{ei}$), Wrong Diamagnetic Equilibrium Flow, & Silent RMP / Namelist Misrouting

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-017` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` 2T Converged-Physics Transport/Sheath Corruption + Silent RMP Harmonic Misrouting)** |
| **Category** | Classic 2T Reduced-MHD (`models/model401/`) |
| **Affected File(s)** | [models/model401/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L406-L420), [L594](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L594), [L627-L629](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L627-L629), [L931](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L931); [models/model401/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_boundary_matrix_open.f90#L223-L227); [models/model401/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initial_conditions.f90#L71-L76), [L105-L112](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initial_conditions.f90#L105-L112), [L171-L186](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initial_conditions.f90#L171-L186); [models/model401/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initialise_parameters.f90#L21-L154), [L186-L210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initialise_parameters.f90#L186-L210); [models/model401/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_boundary_conditions.f90#L124), [L264](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_boundary_conditions.f90#L264) |
| **Affected Models** | `model401` (classic 2T reduced-MHD; `model600` avoids Bug 1 via `corr_neg_temp(Ti0*2.d0)/2.d0`) |
| **Trigger Conditions** | **Live Default** for Bug 1 (every `model401` run with default `eta_T_dependent`, `visco_T_dependent`, `ZKpar_T_dependent = .true.`); **Live Opt-In** for Bugs 2–3 (`tauIC /= 0`, `RMP_on = .true.`, `wall_file`, `gamma_*_stangeby`) |
| **Git Provenance** | Legacy `model401` 2T implementation ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT` 2T Temperature Floor Against Total `T_1 = 2 * Te_1` ([mod_elt_matrix_fft.f90:L406-L420, L594](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L406-L420), [mod_boundary_matrix_open.f90:L223-L227](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_boundary_matrix_open.f90#L223-L227))
In `preset_parameters.f90:535-537`, `T_1 = 1.d-8` is the **total** edge temperature $T_1 = T_{i,1} + T_{e,1}$, while single-species defaults are `Ti_1 = Te_1 = 5.d-9 = 0.5 * T_1`. `corr_neg_temp1(val)` compares `val < T_1` and returns $T_1\bigl(0.5 + 0.5\exp(2(\text{val}/T_1 - 1))\bigr)$. Whereas `model600:640,653` scales by `corr_neg_temp(Ti0*2.d0)/2.d0`, `model401` passes raw `Ti0, Te0`. Throughout the entire edge/SOL/divertor ($T_e \in [T_{e,1}, 2 T_{e,1}]$), at $T_e = T_{e,1} = 0.5 T_1$:
$$T_{e,\text{corr}} = (0.5 + 0.5 e^{-1})\,T_1 = \mathbf{1.3679\,T_e} \quad (\mathbf{+36.8\%\text{ inflation}}).$$
Because `eta_T_dependent`, `visco_T_dependent`, and `ZKpar_T_dependent` are all `.true.` by default, this directly biases converged steady-state transport and sheath physics:
- `eta_T`, `visco_T`, `eta_T_ohm`, `nu_e_bg` ($\propto T_{e,\text{corr}}^{-3/2}$): **$-37.5\%$ too low** ($0.625\times$).
- `ZKi_par_T`, `ZKe_par_T` ($\propto T_{\text{corr}}^{+5/2}$): **$+118.9\%$ too high** ($2.189\times$).
- `eta_num_T`, `visco_num_T` ($\propto T_{e,\text{corr}}^{-3}$): **$-60.9\%$ too low** ($0.391\times$).
- Open-BC sound speed `cs0` (`mod_boundary_matrix_open.f90:227`): **$+17.0\%$ too high** ($\sqrt{1.3679} = 1.170\times$).

### 1.2 Wrong 2T & Non-Uniform-$\rho$ Diamagnetic Equilibrium Flow `u = -tauIC*(p_i + p_e)` ([initial_conditions.f90:L71-L76, L105-L112, L171-L186](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initial_conditions.f90#L71-L76))
In `model401/mod_elt_matrix_fft.f90:700, 924-928, 943, 977`, $\mathbf{v}_E = R^2\nabla u\times\nabla\phi$ while ion diamagnetic drift is $\mathbf{v}_{*i} = \frac{2\tau_{\text{IC}}}{\rho}R^2\nabla p_i\times\nabla\phi$, so stationary initial ions $\mathbf{v}_E + \mathbf{v}_{*i} = 0$ require $\frac{d u_{\text{eq}}}{d\psi} = -\frac{2\tau_{\text{IC}}}{\rho(\psi)}\frac{d p_i}{d\psi}$ ($u_{\text{eq}} = -2\tau_{\text{IC}} p_i$ only when $\rho = 1$). Setting `zp = zn * (zTi + zTe)` and `u = -tauIC * zp` launches a spurious net perpendicular ion velocity whenever $T_i \neq T_e$ or $\rho(\psi) \neq 1$. For `n_order >= 5`, `L171-186` also omits projecting `var_u` before `Poisson(2, var_u, var_w)`, leaving $u = w = 0$ at $t = 0$.

### 1.3 Namelist Omissions Silently Misrouting RMPs & Dropping `wall_file` / `Wdia` / `gamma_*_stangeby` ([initialise_parameters.f90:L21-L154, L186-L210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initialise_parameters.f90#L21-L154))
- `RMP_on, RMP_har_cos, RMP_har_sin` are in `/in1/`, but `Number_RMP_harmonics, RMP_har_cos_spectrum, RMP_har_sin_spectrum` are **missing**. Because `mod_boundary_conditions.f90:124, 264, 279, 322-323` reads ONLY the `*_spectrum` arrays (preset to `(2, 3)` before `/in1/`), **any** `RMP_har_cos/sin` input (e.g., $n=2$ or $n=3$) is silently applied to $n=1$ `(2, 3)`!
- `wall_file` is in `/in1/` (`L108-109`) but has no file-reading block (unlike `model303:198-212`), leaving `R_limiter/Z_limiter` unpopulated.
- `gamma_e_stangeby`, `gamma_i_stangeby`, `Wdia`, `no_mach1_bc`, `normalized_velocity_profile`, `T_max_eta`, `T_max_eta_ohm`, `Vpar_smoothing*`, and `ZK_i/e_perp_file` are omitted from `/in1/`. *(If `Wdia` is later exposed, `mod_elt_matrix_fft.f90:931` also multiplies `dvisco_dT = d(visco(Te))/dTe` by `grad(Ti)` instead of `grad(Te)`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_017`).

---

## 3. Fix Proposals

1. Match `model600`: set `Ti0_corr = corr_neg_temp(Ti0*2.d0)/2.d0`, `Te0_corr = corr_neg_temp(Te0*2.d0)/2.d0` (and matching derivatives/open-BC lines) and sync `T_1 = Ti_1 + Te_1`.
2. In `model401/initial_conditions.f90`: integrate $d u_{\text{eq}}/d\psi = -(2\tau_{\text{IC}}/\rho(\psi))\,d p_i/d\psi$ (with ion pressure $p_i = n T_i$ and matching $(1/\rho)\nabla p_i$ Hermite derivatives), and add an `ivar_out == var_u` branch in `models/element_matrix_projection.f90` before calling `Poisson(..., 0, ..., var_psi, var_u, ...)` when `n_order >= 5`.
3. Add missing namelist parameters + `wall_file` reader + `RMP_har_*_spectrum(1) = RMP_har_*` fallback to `model401/initialise_parameters.f90`, and replace `Ti0_x/y` with `Te0_x/y` in `W_dia` (`L931, 1379, 1403, 1422`).
