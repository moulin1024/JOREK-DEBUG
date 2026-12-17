# RMHD-020: Missing `* theta` in Diffusive Impurity Ionization-Energy Flux Jacobian (`model501`, `model502`, `model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-020` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Medium — Tier 2 ($2\times$ Jacobian Error Under Default Crank–Nicolson $\theta = 0.5$; $\mathcal{O}(\Delta t^2) \to \mathcal{O}(\Delta t)$ Single-Step Bias Under Default `use_newton = .false.`)** |
| **Category** | Reduced-MHD Temperature/Electron-Temperature Jacobian & Time Integration (`models/model{501,502,600}/mod_elt_matrix*.f90`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3766-L3767), [L3834-L3835](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3834-L3835), [L4212-L4213](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4212-L4213), [L4286-L4287](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4286-L4287); [models/model501/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix.f90#L1880-L1881); [models/model501/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L2038-L2039), [L2098-L2099](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L2098-L2099); [models/model502/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix.f90#L2700-L2701); [models/model502/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L3137-L3138), [L3203-L3204](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L3203-L3204) |
| **Affected Models** | `model600` (1T & 2T with `with_impurities = .true.`), `model501` (1T impurities), `model502` (2T impurities) *(not present in `model750`)* |
| **Trigger Conditions** | **Live Default for Impurity CN Runs:** Default `time_evol_scheme = 'Crank-Nicholson'` (`theta = 0.5`, [preset_parameters.f90:L14](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L14)), default `use_newton = .false.` ([preset_parameters.f90:L728](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L728)), with impurities active (`with_impurities = .true.` in `model600`, unconditional in `model501`/`model502`) and non-zero impurity diffusivity (`D_par_local_imp /= 0` or `D_prof_imp /= 0`) where `dE_ion_dT /= 0`. |
| **Git Provenance** | [`993a79afa6`](https://github.com/iterorganization/JOREK/commit/993a79afa689662111f21800d37ca406ce7b105a) (`2020-05-19`, `model501`), [`1f5fd4b585`](https://github.com/iterorganization/JOREK/commit/1f5fd4b5855ba7b060a3cc1bb8347cc83dd485c8) / [`61e2cc5bb1`](https://github.com/iterorganization/JOREK/commit/61e2cc5bb1683edd93da2107a790454b9c792d4c) (`2020-05-20`, `model502`), [`2c08f3287a`](https://github.com/iterorganization/JOREK/commit/2c08f3287a0723eb3ee01e87938c316b82854a7e) / [`a9fd5b29e1`](https://github.com/iterorganization/JOREK/commit/a9fd5b29e13e9f9f4beff201c329a226bd015608) (`2022-02-20`, ported into `model600`) |

---

## 1. Detailed Bug Description

In the impurity-enabled reduced-MHD models (`model501`, `model502`, and both the 1T `var_T` and 2T `var_Te` equations of `model600`), the weak-form temperature equation includes the diffusive transport of impurity ionization potential energy:

$$F_{\text{ion}}(T, \rho_{\text{imp}}) = -(\gamma - 1)\,E_{\text{ion}}(T)\,\Phi_{\text{diff}}(\rho_{\text{imp}}, v),$$

where $\Phi_{\text{diff}}$ combines the anisotropic parallel and isotropic perpendicular impurity-density diffusive fluxes. In the RHS assembly, this term is properly multiplied by `* xjac * tstep` (e.g., [model600/mod_elt_matrix_fft.f90:L1970-L1971, L1990-L1991, L2108-L2109, L2129-L2130](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1970-L1971)).

However, when differentiating $F_{\text{ion}}$ with respect to temperature (`dE_ion_dT * T` / `dE_ion_dT * Te`) to assemble the diagonal Jacobian blocks `amat(var_T, var_T)`, `amat_k(var_T, var_T)`, `amat(var_Te, var_Te)`, and `amat_k(var_Te, var_Te)` (and `amat_66[_k]` / `amat_99[_k]` in `model501`/`model502`), **all 16 lines across all 5 files omit the implicitness weight `* theta`**, writing `* xjac * tstep` instead of `* xjac * theta * tstep`.

For example, in [models/model600/mod_elt_matrix_fft.f90:L3763-L3767](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3763-L3767) (2T `amat(var_Te,var_Te)`):

```fortran
  + (GAMMA-1.) * v * rimp0 * dE_ion_dT * Vpar0 * (Te_s*ps0_t - Te_t*ps0_s)  * theta * tstep &

  ! New diffusive ionization energy flux term
  + (GAMMA - 1.) * dE_ion_dT * Te * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhoimp) * xjac * tstep &
  + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (v_x*(rimp0_x) + v_y*(rimp0_y)                                           ) * xjac * tstep &
```

Every adjacent Jacobian term in the exact same block—including the convective `dE_ion_dT` line immediately above (`L3763`), the `E_ion_bg` and `E_ion` diffusive ionization energy flux blocks in `amat(var_Te, var_rho)` (`L3700-L3701`, `L3724`, `L3734`, `L3747-L3748`), `amat(var_Te, var_rhoimp)` (`L3927-L3928`, `L3969`, `L3984`, `L3995-L3996`), and `amat(var_Te, var_psi)` (`L3603-L3605`, `L3629-L3630`)—correctly multiplies by `* theta * tstep`. The bug originated when the diffusive ionization flux was first added to `model501` in commit [`993a79afa6`](https://github.com/iterorganization/JOREK/commit/993a79afa689662111f21800d37ca406ce7b105a) (`2020-05-19`), and was then copied verbatim into `model502` and both 1T/2T blocks of `model600`.

### Complete Inventory of Affected Lines (5 Files, 16 Lines)

| File | Matrix Block | Buggy Lines (Missing `* theta`) | Reference RHS Lines |
|---|---|---|---|
| [models/model501/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix.f90#L1880-L1881) | `amat_66` (`var_T`) | `L1880-L1881` (2 lines) | [L1243-L1245](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix.f90#L1243-L1245) |
| [models/model501/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L2038-L2039) | `amat_66`, `amat_66_k` (`var_T`) | [L2038-L2039](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L2038-L2039), [L2098-L2099](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L2098-L2099) (4 lines) | [L1280-L1282](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L1280-L1282), [L1305-L1307](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L1305-L1307) |
| [models/model502/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix.f90#L2700-L2701) | `amat_99` (`var_Te`) | `L2700-L2701` (2 lines) | [L1629-L1631](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix.f90#L1629-L1631) |
| [models/model502/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L3137-L3138) | `amat_99`, `amat_99_k` (`var_Te`) | [L3137-L3138](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L3137-L3138), [L3203-L3204](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L3203-L3204) (4 lines) | [L1699-L1701](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1699-L1701), [L1717-L1719](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1717-L1719) |
| [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3766-L3767) | `amat(var_Te,var_Te)`, `amat_k(var_Te,var_Te)`, `amat(var_T,var_T)`, `amat_k(var_T,var_T)` | [L3766-L3767](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3766-L3767), [L3834-L3835](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3834-L3835), [L4212-L4213](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4212-L4213), [L4286-L4287](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4286-L4287) (8 lines) | [L1970-L1971](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1970-L1971), [L1990-L1991](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1990-L1991), [L2108-L2109](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2108-L2109), [L2129-L2130](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2129-L2130) |

---

## 2. Mathematical Derivation & Proof

JOREK advances the semi-discrete nonlinear system $M\,\partial_t \mathbf{u} = \mathbf{F}(\mathbf{u})$ with the $(\theta, \zeta)$ implicit scheme:

$$\left[(1 + \zeta)\,M - \theta\,\Delta t\,\frac{\partial \mathbf{F}}{\partial \mathbf{u}}\Big|_{\mathbf{u}^n}\right]\delta\mathbf{u} = \Delta t\,\mathbf{F}(\mathbf{u}^n) + \zeta\,M\,\delta\mathbf{u}^{n-1}.$$

For the diffusive impurity ionization-energy flux term in the temperature equation,

$$b_{\text{ion}}(\mathbf{u}^n) = \Delta t\,F_{\text{ion}}(T_0) = -(\gamma - 1)\,E_{\text{ion}}(T_0)\,\Phi_{\text{diff}}\,\Delta t,$$

the exact diagonal temperature Jacobian contribution is:

$$A_{\text{ion}}^{\text{exact}} = -\theta\,\Delta t\,\frac{\partial F_{\text{ion}}}{\partial T}\Big|_{T_0} = +(\gamma - 1)\,\frac{dE_{\text{ion}}}{dT}\,T\,\Phi_{\text{diff}}\,\theta\,\Delta t.$$

Omitting `* theta` assembles:

$$A_{\text{ion}}^{\text{buggy}} = +(\gamma - 1)\,\frac{dE_{\text{ion}}}{dT}\,T\,\Phi_{\text{diff}}\,\Delta t = \frac{1}{\theta}\,A_{\text{ion}}^{\text{exact}}.$$

1. **Jacobian Error Ratio:**
   - Under default **Crank–Nicolson** ($\theta = 0.5$, $\zeta = 0$): $A_{\text{ion}}^{\text{buggy}} / A_{\text{ion}}^{\text{exact}} = \mathbf{2.0\times}$ (effectively Backward Euler $\theta_{\text{eff}} = 1.0$ on this term while the rest of the PDE uses $\theta = 0.5$).
   - Under **Gears (BDF2)** or **Implicit Euler** ($\theta = 1.0$): $1/\theta = 1.0$, so the omission cancels identically.
2. **Temporal Accuracy Degradation Under Default Single-Step Linearized Solve (`use_newton = .false.`):**
   Consider the scalar linearized test problem $\partial_t T = -a\,T$ ($a > 0$) advanced with $\theta = 0.5, \zeta = 0$ (no Newton iterations, JOREK's default):
   - **Exact linearized CN:** $(1 + \tfrac{1}{2}a\Delta t)\delta T = -a\Delta t\,T^n \implies G_{\text{exact}} = \frac{1 - \frac{1}{2}a\Delta t}{1 + \frac{1}{2}a\Delta t} = e^{-a\Delta t} + \mathcal{O}((a\Delta t)^3)$ — **2nd-order accurate** ($\mathcal{O}(\Delta t^2)$ global error).
   - **Buggy missing-`theta` CN:** $(1 + a\Delta t)\delta T = -a\Delta t\,T^n \implies G_{\text{buggy}} = \frac{1}{1 + a\Delta t} = e^{-a\Delta t} + \frac{1}{2}(a\Delta t)^2 + \mathcal{O}((a\Delta t)^3)$ — **collapses to 1st-order Implicit Euler** ($\mathcal{O}(\Delta t)$ global error)!
   - The single-step increment is under-stepped by:
     $$\frac{\delta T_{\text{buggy}}}{\delta T_{\text{exact}}} = \frac{1 + \frac{1}{2}a\Delta t}{1 + a\Delta t} \;\xrightarrow{a\Delta t = 2}\; \frac{2}{3}\;(-33.3\%), \qquad \xrightarrow{a\Delta t \gg 1}\; \frac{1}{2}\;(-50.0\%).$$
3. **Newton Convergence Degradation Under `use_newton = .true.`:**
   When Newton iterations are enabled and converged to tolerance, the final solution satisfies the exact CN residual (RHS is unaffected), but quadratic Newton convergence degrades to linear convergence with asymptotic error contraction factor $\rho_{\text{Newton}} = \left|\frac{(1 - \theta)a\Delta t}{1 + a\Delta t}\right| = \frac{0.5\,a\Delta t}{1 + a\Delta t} \to 0.5$ as $a\Delta t \to \infty$.

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_020`), which checks:
   - Finite-difference Jacobian ratio $A_{\text{buggy}} / A_{\text{exact}} = 2.0$ at $\theta = 0.5$ and $1.0$ at $\theta = 1.0$.
   - Empirical global convergence order on a nonlinear diffusive-ionization ODE ($E_{\text{ion}}(T) = E_0 T / (T + T_*)$) dropping from **2.00** (fixed CN) to **1.00** (buggy CN) under default single-step `use_newton = .false.`.
   - Single-step increment ratio $\delta T_{\text{buggy}} / \delta T_{\text{exact}} = 2/3$ at $a\Delta t = 2$, and linear vs. quadratic Newton convergence under `use_newton = .true.`.

---

## 4. Impact Analysis

- **Affected studies / regimes:** Impurity injection (MGI/SPI), detached/radiating divertor, and disruption mitigation simulations in `model600` (`with_impurities = .true.`), `model501`, and `model502` using the default `Crank-Nicholson` (`theta = 0.5`) time integrator. Under default `use_newton = .false.`, the error directly biases the discrete single-step $\delta T$ / $\delta T_e$ update (and collapses temporal accuracy to 1st order) in regions with strong impurity density gradients and steep ionization-energy curves $dE_{\text{ion}}/dT$ (e.g., radiative collapse fronts and MGI/SPI ablation clouds). Under `use_newton = .true.`, Newton iteration counts increase due to loss of quadratic convergence.
- **Unaffected regimes:**
  - Simulations using **Gears (BDF2)** (`time_evol_scheme = 'Gears'`, $\theta = 1.0$) or **Implicit Euler** ($\theta = 1.0$).
  - Pure-deuterium runs (`with_impurities = .false.`) or runs with `D_par_local_imp = D_prof_imp = 0`.
  - Converged steady states or fully converged `use_newton = .true.` steps (since the RHS is unaffected).
  - Full-MHD `model750` (assembles `res_jac__*` before global `theta * tstep` scaling).

---

## 5. Fix Proposal

Multiply by `* theta` before `* tstep` on all 16 lines across the 5 affected files:

```diff
--- a/models/model501/mod_elt_matrix.f90
+++ b/models/model501/mod_elt_matrix.f90
@@ -1877,5 +1877,5 @@
                            + (GAMMA - 1.) * v * rn0 * dE_ion_dT * Vpar0 * (T_s*ps0_t - T_t*ps0_s)    * theta * tstep &
                            ! New diffusive ionization energy flux term
-                           + (GAMMA - 1.) * dE_ion_dT * T * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * tstep &
-                           + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y) + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * tstep &
+                           + (GAMMA - 1.) * dE_ion_dT * T * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * theta * tstep &
+                           + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y) + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * theta * tstep &
```

```diff
--- a/models/model501/mod_elt_matrix_fft.f90
+++ b/models/model501/mod_elt_matrix_fft.f90
@@ -2035,5 +2035,5 @@
                        ! New diffusive ionization energy flux term
-                       + (GAMMA - 1.) * dE_ion_dT * T * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * tstep &
-                       + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y)                                     ) * xjac * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * T * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * theta * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y)                                     ) * xjac * theta * tstep &
@@ -2095,5 +2095,5 @@
                        ! New diffusive ionization energy flux term
-                       + (GAMMA - 1.) * dE_ion_dT * T * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhon)                     * xjac * tstep &
-                       + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (                          + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * T * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhon)                     * xjac * theta * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (                          + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * theta * tstep &
```

```diff
--- a/models/model502/mod_elt_matrix.f90
+++ b/models/model502/mod_elt_matrix.f90
@@ -2697,5 +2697,5 @@
                            ! New diffusive ionization energy flux term
-                           + (GAMMA - 1.) * dE_ion_dT * Te * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * tstep &
-                           + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y) + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * tstep &
+                           + (GAMMA - 1.) * dE_ion_dT * Te * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * theta * tstep &
+                           + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y) + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * theta * tstep &
```

```diff
--- a/models/model502/mod_elt_matrix_fft.f90
+++ b/models/model502/mod_elt_matrix_fft.f90
@@ -3134,5 +3134,5 @@
                        ! New diffusive ionization energy flux term
-                       + (GAMMA - 1.) * dE_ion_dT * Te * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * tstep &
-                       + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y)                                     ) * xjac * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * Te * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhon)                       * xjac * theta * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (v_x*(rn0_x) + v_y*(rn0_y)                                     ) * xjac * theta * tstep &
@@ -3200,5 +3200,5 @@
                        ! New diffusive ionization energy flux term
-                       + (GAMMA - 1.) * dE_ion_dT * Te * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhon)                     * xjac * tstep &
-                       + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (                          + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * Te * (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhon)                     * xjac * theta * tstep &
+                       + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (                          + v_p*(rn0_p) * eps_cyl**2 /BigR**2 ) * xjac * theta * tstep &
```

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -3763,5 +3763,5 @@
                               ! New diffusive ionization energy flux term
-                              + (GAMMA - 1.) * dE_ion_dT * Te * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhoimp) * xjac * tstep &
-                              + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (v_x*(rimp0_x) + v_y*(rimp0_y)                                           ) * xjac * tstep &
+                              + (GAMMA - 1.) * dE_ion_dT * Te * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhoimp) * xjac * theta * tstep &
+                              + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (v_x*(rimp0_x) + v_y*(rimp0_y)                                           ) * xjac * theta * tstep &
@@ -3831,5 +3831,5 @@
                                   ! New diffusive ionization energy flux term
-                                  + (GAMMA - 1.) * dE_ion_dT * Te * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhoimp) * xjac * tstep &
-                                  + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (                                                   + v_p*(rimp0_p) /BigR**2 ) * xjac * tstep &
+                                  + (GAMMA - 1.) * dE_ion_dT * Te * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhoimp) * xjac * theta * tstep &
+                                  + (GAMMA - 1.) * dE_ion_dT * Te * D_prof_imp * BigR  * (                                                   + v_p*(rimp0_p) /BigR**2 ) * xjac * theta * tstep &
@@ -4209,5 +4209,5 @@
                           ! New diffusive ionization energy flux term
-                          + (GAMMA - 1.) * dE_ion_dT * T * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhoimp) * xjac * tstep &
-                          + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (v_x*(rimp0_x) + v_y*(rimp0_y)                                               ) * xjac * tstep &
+                          + (GAMMA - 1.) * dE_ion_dT * T * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_star * (Bgrad_rhoimp) * xjac * theta * tstep &
+                          + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (v_x*(rimp0_x) + v_y*(rimp0_y)                                               ) * xjac * theta * tstep &
@@ -4283,5 +4283,5 @@
                                           ! New diffusive ionization energy flux term
-                                          + (GAMMA - 1.) * dE_ion_dT * T * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhoimp) * xjac * tstep &
-                                          + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (                                                 + v_p*(rimp0_p) /BigR**2 ) * xjac * tstep &
+                                          + (GAMMA - 1.) * dE_ion_dT * T * ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhoimp) * xjac * theta * tstep &
+                                          + (GAMMA - 1.) * dE_ion_dT * T * D_prof_imp * BigR  * (                                                 + v_p*(rimp0_p) /BigR**2 ) * xjac * theta * tstep &
```
