# RMHD-035: `model501`/`502` Hardcoded `imp_adas(1)%n_Z` Clamps `Z_eff` & `Z_eff_imp` (`100×–324×` Thermalization Error), Non-FFT `Dn0p / BigR` Metric, Missing `amat_71_k`, & `model333` `mach1_ds_Ti` / `d2visco_dT2` Bugs

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-035` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1 (`LIVE` Multi-Species `model501`/`502` Hardcodes `imp_adas(1)%n_Z` Clamping `Z_eff` & `Z_eff_imp` to `1` [`100×–324×` Thermalization Error], Non-FFT `BigR×` Toroidal Diffusion Metric Error, Missing `amat_71_k`; & `model333` `10^2–10^4×` Open-BC `mach1_ds_Ti` Jacobian Error + `10^6–10^7×` Un-Renormalized `d2visco_dT2`)** |
| **Category** | Reduced-MHD Impurity Disruption Models (`model501`, `model502`) & Modular RMHD (`model333`) (`models/`) |
| **Affected File(s)** | [models/model501/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L868-L892); [models/model501/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix.f90#L845-L865), [L1708-L1715](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix.f90#L1708-L1715), [L2245-L2252](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix.f90#L2245-L2252); [models/model502/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L970-L999); [models/model502/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix.f90#L956-L982), [L2004-L2011](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix.f90#L2004-L2011), [L2448-L2455](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix.f90#L2448-L2455); [models/model333/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_boundary_conditions.f90#L744-L775); [models/model333/construct_variables.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/construct_variables.f90#L611-L629) |
| **Affected Models** | `model501`, `model502`, `model333` |
| **Trigger Conditions** | **Bug 1:** `model501`/`502` multi-species MGI/SPI with `index_main_imp /= 1` (e.g. D at species 1, Ne/Ar at species 2). **Bug 2:** `model501`/`502` non-FFT assembly (`n_tor <= n_tor_fft_thresh`) with `Dn0p > 0`. **Bug 3:** Any `model501`/`502` 3D run with `vpar0 /= 0`. **Bug 4:** Every open-field-line `model333` simulation (Mach-1 BC); and `model333` with `renormalise = .true.` + `Wdia = .true.`. |
| **Git Provenance** | `model501`/`502` multi-impurity & non-FFT matrix assembly and `model333` Mach-1/renormalization ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `model501` & `model502` (All 4 Matrix Files): Hardcoded `imp_adas(1)%n_Z` Clamps `Z_eff` & `Z_eff_imp` to `1.0`
*(Sibling of [RMHD-034](RMHD-034_model600_multi_impurity_hardcoded_imp_adas1_charge_states.md), which covers `model600`.)*
Across all four element-matrix files (`501_fft:870,888`, `501:845,863`, `502_fft:972-973,978,996`, `502:956-957,962,980`), surrounding charge-state loops correctly index `imp_adas(index_main_imp)%n_Z`, yet the clamping guards hardcode species `1`:
```fortran
! models/model502/mod_elt_matrix_fft.f90:972-978, 996 (identical in non-FFT and model501)
 972: if ((Z_eff_imp < 0.d0) .or. (Z_eff_imp > imp_adas(1)%n_Z**2)) then
 973:   Z_eff_imp = min(max(Z_eff_imp,0.d0),real(imp_adas(1)%n_Z)**2)
 ...
 978: if ( (Z_eff >= 1.d0) .and. (Z_eff <= imp_adas(1)%n_Z) ) then
 ...
 996:   if (Z_eff > imp_adas(1)%n_Z)  Z_eff = imp_adas(1)%n_Z
```
Whenever background deuterium (`n_Z = 1`) is at index `1` and injected Ar (`n_Z = 18`) or Ne (`n_Z = 10`) is at `index_main_imp = 2`:
- `Z_eff` is unconditionally clamped to `1.0`, wiping out all Spitzer resistivity enhancement (`eta_coef = 1.0`) and zeroing `dZ_eff_dT`, `dZ_eff_dr0`, `dZ_eff_drn0`.
- In `model502`, `Z_eff_imp` is clamped to `1.0` instead of $Z_{\max}^2$ ($100$ for Ne, $324$ for Ar), underestimating electron–impurity thermalization $\nu_{e,\text{imp}} \propto Z_{\text{eff,imp}}$ by **$100\times\text{–}324\times$** and zeroing `dZ_eff_imp_dT`!

### 1.2 `model501` & `model502` Non-FFT Wrong Metric `/ BigR` Instead of `/ BigR**2` on `Dn0p`, & Missing `amat_71_k`
1. **Non-FFT toroidal impurity diffusion metric (`501:1711, 2248`, `502:2007, 2451`):**
   ```fortran
   ! models/model502/mod_elt_matrix.f90:2007 (amat_58) and L2451 (amat_88)
   + BigR * (Dn0x * rhon_x * v_x + Dn0y * rhon_y * v_y + Dn0p * rhon_p * v_p*eps_cyl**2/BigR) * xjac * theta * tstep
   ```
   The matching RHS (`501:1149,1381`, `502:1375,1537`) has `BigR * (... - Dn0p * rn0_p * v_p * eps_cyl**2 / BigR**2)`. Dividing by `BigR` instead of `BigR**2` inflates both `amat_58` and `amat_88` toroidal diffusion Jacobians by a factor of `BigR` ($\approx 3\text{–}6\times$) whenever non-FFT assembly runs.
2. **Missing `amat_71_k` (`BB2_psi` parallel-advection linearization for `v_p`) in all 4 files:**
   Verified by complex-step Gateaux differentiation: `rhs_ij_7_k` contains `+ 0.5d0 * r0 * vpar0**2 * BB2 * F0 / BigR * v_p * xjac * tstep`, yet the matching `- 0.5d0 * r0 * vpar0**2 * BB2_psi * F0 / BigR * v_p * xjac * theta * tstep` term is completely absent from `model501` and `model502` (both FFT and non-FFT).

### 1.3 `model333`: `mach1_ds_Ti` Missing `**3` (`10^2–10^4×` SOL Jacobian Error) & Un-Renormalized `d2visco_dT2` (`10^6–10^7×`)
1. **`models/model333/mod_boundary_conditions.f90:749, 772`:**
   ```fortran
   745: mach1_ds    =   zbig*Vpar0_s - zbig * direction / Btot * 0.5d0  * GAMMA    * Ti0_s / sqrt(GAMMA*Ti0)
   749: mach1_ds_Ti =                + zbig * direction / Btot * 0.25d0 * GAMMA**2 * Ti0_s / sqrt(GAMMA*Ti0)
   ```
   Differentiating $-\frac{1}{2}\Gamma T_{i,s}(\Gamma T_i)^{-1/2}$ with respect to $T_i$ yields $+\frac{1}{4}\Gamma^2 T_{i,s}(\Gamma T_i)^{-3/2}$. Omitting `**3` on `sqrt(GAMMA*Ti0)` leaves `mach1_ds_Ti` off by a factor of $\Gamma T_i \sim 10^{-4}\text{–}10^{-2}$ (**$10^2\text{–}10^4\times$ error** in the SOL!) on both `side == 2` (`L749`) and `side == 3` (`L772`).
2. **`models/model333/construct_variables.f90:611-629`:** When `renormalise = .true.`, `visco_T` and `dvisco_dT` are scaled by `sqrt(mu_zero / rho_norm)`, but **`d2visco_dT2` (and `d2eta_d2T`) are omitted**, leaving `d2visco_dT2` off by $\sqrt{\mu_0/\rho_{\text{norm}}} \sim 10^6\text{–}10^7\times$ when `Wdia = .true.`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_035`).

---

## 3. Fix Proposals

1. Replace `imp_adas(1)%n_Z` with `imp_adas(index_main_imp)%n_Z` across all 12 clamping lines in `model501`/`502` (`mod_elt_matrix_fft.f90` and `mod_elt_matrix.f90`).
2. Fix `/BigR` $\to$ `/BigR**2` on `Dn0p` in `model501`/`502` non-FFT `amat_58` & `amat_88`, and add `amat_71_k` (`- 0.5d0 * r0 * vpar0**2 * BB2_psi * F0 / BigR * v_p * xjac * theta * tstep`).
3. In `models/model333/mod_boundary_conditions.f90:749,772`: change `/ sqrt(GAMMA*Ti0)` to `/ (GAMMA*Ti0)**1.5d0`; in `models/model333/construct_variables.f90:622`: scale `d2visco_dT2` by `sqrt(mu_zero / rho_norm)` (and `d2eta_d2T` by `sqrt(rho_norm / mu_zero)`).
