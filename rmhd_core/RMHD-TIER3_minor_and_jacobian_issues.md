# RMHD-TIER3: Minor, Edge-Case, Diagnostic, and Jacobian-Only Issues in Reduced-MHD Core (`model600`, `model500`, `mod_plasma_functions`)

This document tracks all verified Tier 3 (edge-case, diagnostic-only, thread-safety, and Newton-Jacobian-only) issues uncovered during the reduced-MHD core audit so they are fixed cleanly without being conflated with converged-physics RHS bugs.

---

## 1. `d2Z_imp_dT2` Zeroed Everywhere in Plasma (`model600`)
- **Location:** [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L5405-L5410) (commits `c444587fd4`, `0e964354fa`, Mar 2025).
- **Bug:**
  ```fortran
  d2Z_imp_dT2 = d2Z_imp_dT2 * (EL_CHG / K_BOLTZ)**2.
  d2Z_imp_dT2 = d2Z_imp_dT2 / ((EL_CHG*MU_ZERO*central_density*1.d20)**2.)
  d2Z_imp_dT2 = d2Z_imp_dT2 * d2Te0_corr_dT2
  ```
- **Mathematical Proof:** By the chain rule for $f(g(T))$ where $g(T) = T_{\text{corr}}(T)$:
  $$\frac{d^2 Z_{\text{imp}}}{dT^2} = \frac{d^2 Z_{\text{imp}}}{dT_e^2}\left(\frac{dT_{e,\text{corr}}}{dT}\right)^2 + \frac{dZ_{\text{imp}}}{dT_e}\frac{d^2 T_{e,\text{corr}}}{dT^2}.$$
  Everywhere in the plasma above the temperature floor ($T_e > T_{\min}$), $T_{e,\text{corr}}(T)$ is linear, so `d2Te0_corr_dT2 == 0.d0` identically! Multiplying `d2Z_imp_dT2` by `d2Te0_corr_dT2` therefore **identically zeroes `d2Z_imp_dT2`**, `d2alpha_e_dT2`, and `d2alpha_imp_dT2` everywhere above $T_{\min}$ (and also omits the factor `1/4` from $(dT_e/dT)^2 = 1/4$ in 1T mode).
- **Impact:** Corrupts `Pe0_ss/tt/st/xx/yy/xy` (not currently used in RHS, since `var_u` gyro-viscous uses `Pi0_xx/yy/xy`) and omits the `d2alpha_*_dT2` term from Newton Jacobian entries using `alpha_e_tri`/`alpha_imp_tri`.
- **Fix:** Replace `L5406-L5409` with the full chain rule using `dTe_corr_eV_dT**2` plus the `d2Te0_corr_dT2` term:
  ```fortran
  d2Z_imp_dT2 = d2Z_imp_dT2 * (dTe_corr_eV_dT * EL_CHG / K_BOLTZ)**2 &
              + dZ_imp_dT * (d2Te0_corr_dT2 / max(dTe0_corr_dT, 1.d-30))
  ```
  (with the `d2Te0_corr_dT2` term computed before `dZ_imp_dT` is converted or directly from raw `z_avg_Te * (EL_CHG/K_BOLTZ) * d2Te_corr_eV_dT2`).

---

## 2. Out-of-Bounds Index `0` in `model600/mod_boundary_matrix_open.f90` When `with_rho = .false.`
- **Location:** [models/model600/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_matrix_open.f90#L232-L235), [L343](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_matrix_open.f90#L343), [L419-L430](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_matrix_open.f90#L419-L430).
- **Bug:** `eq_g(n_plane,n_var,n_gauss)`, `rhs_ij(n_var)`, and `amat(n_var,n_var)` are 1-indexed, while `var_rho = 0` when compiled with `with_rho = .false.`. Neither the field extraction (`L232`) nor the `var_rho` RHS/Jacobian writes (`L343`, `L419-L430`) are guarded by `if (with_rho)`.
- **Fix:** Guard `L232-L237` with `if (with_rho) then ... else r0 = 1.d0; r0_s = 0.d0; ... endif`, and guard `rhs_ij(var_rho)` (`L343-L344`) and `amat(var_rho, :)` (`L419-L430`) and `amat(:, var_rho)` with `if (with_rho)`.

---

## 3. Implicit `SAVE` on `fact_conservative_u` Inside OpenMP-Parallel `element_matrix_fft`
- **Location:** [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L205), [L279](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L279).
- **Bug:** `real*8 :: fact_conservative_u = 1.d0` gives `fact_conservative_u` the Fortran implicit `SAVE` attribute (shared static storage across OpenMP threads), and `L279` has no `else` branch.
- **Fix:** Remove `= 1.d0` from the declaration at `L205` and write:
  ```fortran
  if (tauIC /= 0.d0) then
    fact_conservative_u = 0.d0
  else
    fact_conservative_u = 1.d0
  endif
  ```

---

## 4. `var_rhoimp` Hyper-Diffusivity Parameter & `get_terms` Factor Tagging
- **Location:** [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2041-L2043), [L2072](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2072), [L2182-L2183](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2182-L2183), [L2197](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2197).
- **Details:**
  - `L2197`: `var_rhoimp` uses `Dn_perp_num` (the *neutral* hyper-diffusivity) for impurity hyper-diffusivity (should have a dedicated `D_imp_perp_num` or clearly documented shared parameter).
  - `L2182-L2183`: parallel compression `- v * rimp0 * (B.grad vpar)` is tagged with `factor(var_rhoimp, 3)` (`ExB` advection) instead of `factor(var_rhoimp, 4)` (compression, as at `L2179`).
  - `L2072`: `implicit_heat_source` in `var_T` uses `factor(var_T, 20)`, colliding with perpendicular viscous heating (`L2041-L2043`, also `factor(var_T, 20)`) during `get_terms` diagnostics.

---

## 5. Confirmed Jacobian-Only Bugs (Degrade Newton Convergence, Do NOT Bias Converged RHS)
1. **[models/mod_plasma_functions.f90:L117, L121, L199-L231](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_plasma_functions.f90#L117-L231)** *(Escalated to [CORE-006](../core_physics/CORE-006_resistivity_overwrite_product_rule_and_fmhd_emf.md) — Jacobian-only in RMHD, but Tier-1 RHS physics bug in Full-MHD `model750`)*:
   - `resistivity()` overwrites `eta_T = eta_T * eta_coef` (`L199`) and `eta_T = eta_T * lnA / lnA_center` (`L218`) *before* using `eta_T` in the product-rule derivatives `deta_dr0`, `deta_drimp0`, `deta_dT`, `d2eta_d2T` (multiplying the derivative second terms by an extra `eta_coef` or `lnA/lnA_center`).
   - `coulomb_log_ei()` omits `**2` on `dTe_corr_eV_dT` in `d2lnA_dT2` (`L117`, `L121`).
   - **Fix:** Save `eta_T_prev = eta_T` (and `deta_dT_prev = deta_dT`) before updating `eta_T`, and square `dTe_corr_eV_dT**2` at `L117`/`L121`.
2. **[models/model600/mod_elt_matrix_fft.f90:L5763, L5806](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L5763-L5806):**
   - `L5763`: `dLrad_imp_bg_dT = dLrad_imp_bg_dT * dT0_corr_dT` identically zeroes `dfrad_bg_dT` when `with_TiTe = .true.` (since `dT0_corr_dT = 0` at `L627`). Fix: use `dT_or_Te_corr_dT` (and check factor of 2 in 1T!).
   - `L5806`: `dLrad_dT = dLrad_dT * m_i_over_m_imp * dTe0_corr_dT` divides by 2 a second time in 1T mode (`dTe0_corr_dT = dT0_corr_dT / 2` at `L707`). Fix: use `dT_or_Te_corr_dT`.
3. **[models/model600/mod_elt_matrix_fft.f90:L3140-L3188](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L3140-L3188):**
   - Toroidal derivative `Bgrad_vpar_vpar_n` is omitted from `amat_n`/`amat_kn` for `visco_par_par`, leaving ~95%–99% of `visco_par_par` explicit for $n > 0$.
4. **[models/model600/mod_boundary_matrix_open.f90:L386-L394](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_matrix_open.f90#L386-L394):**
   - `element_size_perp` omits the `+3` sign flip on edge `1-2` (and uses `direction_perp(j)` instead of `direction_perp(l)`), corrupting `gradvpardotn` in `amat(var_Ti/T, var_vpar)` when `visco_par_heating /= 0`. *(Verified mathematically: in the RHS at `L150-L174`, any sign/scaling factor on `element_size_perp` cancels identically in `ps0_x/y`, `vpar0_x/y`, and `normal`!)*
5. **[models/model500/mod_boundary_matrix_open.f90:L347, L349](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model500/mod_boundary_matrix_open.f90#L347-L349):**
   - Extra `* tstep` in `amat_85` and `amat_86` (`... * tstep * c_angle * theta * tstep`).
6. **[models/model711/712/750/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_boundary_matrix_open.f90#L565-L573):**
   - Two-temperature sheath Jacobians use single-fluid `gamma_sheath - 1` instead of `gamma_sheath_i - 1` and `gamma_sheath_e - 1` (Jacobian-only; RHS uses the correct species factors).
