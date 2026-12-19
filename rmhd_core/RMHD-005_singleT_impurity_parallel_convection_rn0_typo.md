# RMHD-005: Single-Temperature Impurity Parallel Convection Uses Neutral Density `rn0` Instead of Impurity Density `rimp0` (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-005` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(promoted from T1 on 2026-12-18 under the 1T+2T flagship-workflow rule)*. Silent, leading-order $O(1)$ PDE RHS error in 1T `model600` impurity disruption-mitigation runs (`with_TiTe = .false., with_impurities = .true., with_vpar = .true.`): the poloidal parallel-advection term uses fluid neutral density `rn0` instead of impurity density `rimp0` (`L2013`, whereas the toroidal partner `L2010` and the Jacobian `L4020, 4223, 4321, 4433` use `rimp0`), breaking $\mathbf{B}\cdot\nabla T = 0$ field alignment and corrupting parallel enthalpy transport inside impurity plumes. |
| **Category** | Reduced-MHD Core PDE RHS (`var_T`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2013) |
| **Affected Models** | `model600` ONLY (1T impurity branch) |
| **Trigger Conditions** | `with_TiTe = .false.` and `with_impurities = .true.` (and `with_vpar = .true.`). Exercised by the `SPI_600` regression test (`with_vpar=.true. with_impurities=.true. with_TiTe=.false. with_neutrals=.false.`), whose reference data therefore include the error. |
| **Git Provenance** | [`98367df1cd`](https://github.com/iterorganization/JOREK/commit/98367df1cdcc13e7f0ef86e20104e094f73272b5) (2022-02-18, *"Finished the implementation of the rhs terms (hopefully)"*) on `feature/model600-with-impurities`; on `develop` since 2023-01-25, when `develop` was fast-forwarded onto that branch ([`cf39b4a7c`](https://github.com/iterorganization/JOREK/commit/cf39b4a7c2a899ec5f3bf912ed6b479eacb332e4)). |

---

## 1. Detailed Bug Description

In single-temperature (`with_TiTe = .false.`) mode with fluid impurities (`with_impurities = .true.`), the total thermal pressure is $p = (\rho + \alpha_{\text{imp}}(T)\rho_{\text{imp}})T$, so its directional derivative is:
$$\mathbf{v}\cdot\nabla p = (\rho + \alpha_{\text{imp,bis}}\rho_{\text{imp}})(\mathbf{v}\cdot\nabla T) + T\,\mathbf{v}\cdot\nabla\rho + \alpha_{\text{imp}} T\,\mathbf{v}\cdot\nabla\rho_{\text{imp}}.$$

Look at the three advection terms of `var_T` in [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2004-L2015):

```fortran
! L2004 (ExB advection of T): CORRECT (uses rimp0)
+ v * (r0 + rimp0*alpha_imp_bis) * BigR**2 * (T0_s  * u0_t - T0_t * u0_s) * tstep

! L2010 (Toroidal parallel advection B_phi * dT/dphi): CORRECT (uses rimp0)
- v * (r0 + rimp0*alpha_imp_bis) * F0 / BigR * Vpar0 * T0_p * xjac * tstep

! L2013 (Poloidal parallel advection B_pol . grad T): BUG — TYPO `rn0` instead of `rimp0`!!
- v * (r0 + rn0*alpha_imp_bis) * Vpar0 * (T0_s * ps0_t - T0_t * ps0_s) * tstep
```

This is a classic copy-paste carryover from legacy `model501`, where variable `rn0` stored the **impurity** density, whereas in `model600` `rn0` is the **fluid neutral** density (`= 0.d0` when `with_neutrals = .false.`) and `rimp0` is the impurity density! (Notice the Jacobian at [L4020](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4020), [L4223](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4223), [L4321](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4321), [L4433](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4433) DOES use `rimp0`, making the RHS and Jacobian inconsistent as well!)

---

## 2. Mathematical Derivation & Proof

In JOREK reduced-MHD, the parallel advection operator along a magnetic field line is:
$$-\mathbf{v}_\parallel \cdot \nabla T = -v_\parallel \mathbf{B}\cdot\nabla T = -v_\parallel \left( \frac{F_0}{R^2}\partial_\phi T + \frac{1}{R}[T, \psi] \right).$$

Multiplying by $v\,(\rho + \alpha_{\text{imp,bis}}\rho_{\text{imp}})\,R\,x_{\text{jac}}$ yields:
$$-v\,(\rho + \alpha_{\text{imp,bis}}\rho_{\text{imp}})\frac{F_0}{R}v_\parallel T_\phi\, x_{\text{jac}} - v\,(\rho + \alpha_{\text{imp,bis}}\rho_{\text{imp}}) v_\parallel (T_s \psi_t - T_t \psi_s).$$

With the typo `rn0` in the second term, the code instead computes:
$$-v\,(\rho + \alpha_{\text{imp,bis}}\rho_{\text{imp}}) v_\parallel (\mathbf{B}\cdot\nabla T) + \underbrace{v\, \alpha_{\text{imp,bis}}(\rho_{\text{imp}} - \rho_n) v_\parallel \frac{1}{R}[T, \psi]}_{\text{Spurious non-field-aligned residual!}}.$$

### Consequences for a Pure Field-Aligned Temperature Structure ($\mathbf{B}\cdot\nabla T = 0$)
For an axisymmetric or helically aligned temperature distribution satisfying $\mathbf{B}\cdot\nabla T = 0$ (e.g., $\frac{F_0}{R^2}\partial_\phi T = -\frac{1}{R}[T,\psi]$ along a field line with $m/n = q$), the true parallel advection $-\mathbf{v}_\parallel\cdot\nabla T$ must vanish identically!
With `L2013` buggy (and `with_neutrals = .false.` so `rn0 = 0`):
- Toroidal term (`L2010`): $-(\rho + \alpha_{\text{imp,bis}}\rho_{\text{imp}}) v_\parallel \frac{F_0}{R^2}\partial_\phi T$
- Poloidal term (`L2013`): $-\rho v_\parallel \frac{1}{R}[T, \psi] = +\rho v_\parallel \frac{F_0}{R^2}\partial_\phi T$
- **Sum (non-zero!):** $-\alpha_{\text{imp,bis}}\rho_{\text{imp}} v_\parallel \frac{F_0}{R^2}\partial_\phi T \neq 0$!

And for an **axisymmetric ($n=0$) plasma** ($\partial_\phi T = 0$, poloidal temperature gradient $[T,\psi] \neq 0$ along open SOL field lines or inside an SPI plasmoid): the impurity temperature-gradient enthalpy term `rimp0 * alpha_imp_bis` is **dropped** when `rn0 = 0` or **corrupted by neutral density** when `rn0 /= 0` (note that the `T0 * alpha_imp * grad(rimp0)` term at `L2015` is kept).

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_005`).
2. **JOREK Test:**
   - Run `model600` (`with_TiTe = .false., with_impurities = .true., with_neutrals = .false.`) with a helical mode $(m, n)$ strictly resonant with $q = m/n$ ($\mathbf{B}\cdot\nabla T = 0$) in a uniform-$\rho_{\text{imp}}$, uniform-$v_\parallel$ plasma, OR inspect `get_terms` for term 4 of `var_T` in an axisymmetric impurity plasma with poloidal $\nabla_\parallel T \neq 0$.
   - The RHS does not vanish for $\mathbf{B}\cdot\nabla T = 0$, and differs from the linearized Jacobian `amat(var_T, var_T)` (`L4223`), also degrading Newton convergence.

---

## 4. Impact Analysis

- **Affected studies:** Every single-temperature (`with_TiTe = .false.`) `model600` impurity simulation (Ne/Ar MGI, SPI disruption mitigation, impurity seeding) on `develop` since **January 2023** (`cf39b4a7c`, 2023-01-25), and on the `feature/model600-with-impurities` branch used for the impurity/SPI development since **February 2022** (`98367df1cd`).
- **Magnitude:** Since `r0` is total mass density ($\rho_{\text{imp}} \le \rho$) and $\alpha_{\text{imp,bis}} = \frac{1}{2}\frac{m_i}{m_{\text{imp}}}(Z_{\text{imp}} + 1 + Z_{\text{imp}} s_Z) - 1 \in (-0.95, 0)$ for partially ionized Ne/Ar, `r0 + rimp0 * alpha_imp_bis` remains strictly positive ($\ge 0.05\,\rho > 0$, so no sign flip occurs). However, in an impurity-dominated plasmoid ($\rho_{\text{imp}} \approx \rho$) where `r0 + rimp0 * alpha_imp_bis` is much smaller than `r0`, replacing `rimp0` by `rn0 = 0` inflates the poloidal $\nabla T$ convection coefficient up to $\sim 5\text{–}20\times$ (an $\mathcal{O}(1)$ or larger relative error) and breaks exact $\mathbf{B}\cdot\nabla T = 0$ field-alignment of 3D MHD modes. For an impurity mass fraction $f = \rho_{\text{imp}}/\rho$ (and `rn0 = 0`) the relative error of the poloidal term is $|\alpha_{\text{imp,bis}}|f/(1 - |\alpha_{\text{imp,bis}}|f)$: about $10\%$ at $f = 0.1$ and about $4\times$ at $f = 0.9$ (for $\alpha_{\text{imp,bis}} \approx -0.9$); the $5\text{–}20\times$ above is the impurity-dominated limit.

---

## 5. Fix Proposal

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -2010,7 +2010,7 @@
                              - v * (r0 + rimp0*alpha_imp_bis) * F0 / BigR * Vpar0 * T0_p        * xjac * tstep * factor(var_T,4 ) &
                              - v * T0 * F0 / BigR * Vpar0 * (r0_p + alpha_imp * rimp0_p)        * xjac * tstep * factor(var_T,4 ) &
                             
-                             - v * (r0 + rn0*alpha_imp_bis) * Vpar0 * (T0_s * ps0_t - T0_t * ps0_s)    * tstep * factor(var_T,4 ) &
+                             - v * (r0 + rimp0*alpha_imp_bis) * Vpar0 * (T0_s * ps0_t - T0_t * ps0_s)  * tstep * factor(var_T,4 ) &
                              - v * T0 * Vpar0 * (r0_s * ps0_t - r0_t * ps0_s)                          * tstep * factor(var_T,4 ) &
                              - v * T0 * Vpar0 * alpha_imp * (rimp0_s * ps0_t - rimp0_t * ps0_s)        * tstep * factor(var_T,4 ) &
```

No Jacobian changes are needed — `amat(var_T, var_psi/T/vpar/rhoimp)` already uses `rimp0`!
