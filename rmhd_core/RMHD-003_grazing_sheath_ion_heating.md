# RMHD-003: Sign Reversal (Artificial Ion Heating) in Grazing-Angle Sheath Minimum Heat Flux (`model600` & `model500`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(re-graded from T2 on 2026-12-19 under the 1T+2T flagship-workflow rule)*. Silent sign reversal of the ion minimum sheath heat flux (ion **heating** at the default `gamma_sheath_i = -0.111`) and a 1.8–2× too-small electron minimum flux in 2T `model600` open-boundary runs (`bc_natural_open = .true.`), as used by the 2T SPI regression test `AUGSPI_600_vpar_TiTe_rhon`; 1T cooling 1.6–6× too weak at $\gamma_{sh}^{\text{Stangeby}} = 17.2$–$8$; `model500` (1T) likewise. |
| **Category** | Reduced-MHD Open-Boundary Natural Sheath BC (`var_Ti`, `var_T`) + Jacobian |
| **Affected File(s)** | [models/model600/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L346-L358) (+ Jacobians `L436-458`); [models/model500/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_boundary_matrix_open.f90#L266) |
| **Affected Models** | `model600` (sign-reversed **heating** in 2T for all $\gamma_{sh,i} < 4.17$; weak cooling in 1T: $6\times$ too small at $\gamma_{sh}=8$, $1.6\times$ at the default `gamma_sheath = 4.5` ($\gamma_{sh}\approx 17.2$), reversed only for $\gamma_{sh} < 6.67$); the same pattern appears in `model307` (L254) and `model502` (L293/L304, 2T), not audited; `model500` (1T, hardcodes `c_angle = 0.0174524 = sin 1°`, cools weakly at typical $\gamma_{sh}=7\text{–}8$) |
| **Trigger Conditions** | **Opt-in** `bc_natural_open = .true.` (defaults `.false.` in [preset_parameters.f90:L79](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L79)). Natural `Ti`/`Te`/`T` is already the default on boundary types 1, 4, 5, 9, 11, 15 and 19 (`preset_parameters.f90` L479–L498), and `with_vpar = .true.` (compile-time default) is needed; `with_TiTe = .true.` gives the ion sign reversal. It triggers automatically once enabled because `min_sheath_angle = 1.d0` ([L97](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L97)) and `gamma_sheath_i = -1.11d-1` ([L85](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L85)) are defaults. **Regression tests:** `AUGSPI_600_vpar_TiTe_rhon` (2T SPI; its `gamma_stangeby = 8` is only used in 1T, so the default `gamma_sheath_i` applies), `AUGSPI_600_vpar_T_rhon` and `particle_imp_xpoint_600` (1T, $\gamma_{sh} = 8$), and `SPI_500` (`model500`, `gamma_sheath = 8`); the `inxflow_600` tests set `min_sheath_angle = 0`. |
| **Git Provenance** | `model600`: [`410a75142`](https://github.com/iterorganization/JOREK/commit/410a75142207550a0731ad9c4f1411f0e925e351) (2021-06-02, *"Add neutral relfection BCs to model600"*, hard-coded `0.0174524` with `(gamma_sheath_i-1)`; the `-0.111` default already existed), made a parameter in [`f1a6f283f`](https://github.com/iterorganization/JOREK/commit/f1a6f283f7a5912463763a3bb4c801b7f07eb71d) (2021-07-30) and renamed `min_sheath_angle` in [`a0c59156a`](https://github.com/iterorganization/JOREK/commit/a0c59156a9241cc56f9d96db7fe40efa5c2e10cc) (2021-08-03); on `develop` by 2021-08-04. `model600`'s first commit `9f59147b9` (2021-03-23) had no `c_angle` term. `model500`: [`57da210e4`](https://github.com/iterorganization/JOREK/commit/57da210e4b49a0c0abbdb862160eeab81a56f5da) (2020-09-08), on `develop` by 2020-09-26. |

---

## 1. Detailed Bug Description

In [models/model600/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L346-L358), the natural sheath heat-flux boundary integral adds both the field-aligned conductive sheath term (`vpar0 * ps0_s * normal_sign3`) and the grazing-angle minimum diffusive heat-flux floor (`cs0 * BigR * dl * c_angle`, where `c_angle = min_sheath_angle * pi / 180` defaults to $1^\circ = 0.01745\,\text{rad}$):

```fortran
! models/model600/mod_boundary_matrix_open.f90:347-358 (BUGGY on lines 349, 353, 356; the `! BUG:` comments are annotations, not in the source)
if (with_TiTe) then
  rhs_ij(var_Ti)  = - v * (gamma_sheath_i-1.d0) * r0 * Ti0 * vpar0 * ps0_s * normal_sign3 * tstep &
                    - v * (gamma_sheath_i-1.d0) * r0 * Ti0 * cs0    * BigR * dl * c_angle * tstep & ! BUG: POSITIVE (HEATING)!
                    - v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl  * tstep  

  rhs_ij(var_Te)  = - v * (gamma_sheath_e-1.d0) * r0 * Te0 * vpar0 * ps0_s * normal_sign3 * tstep &
                    - v * (gamma_sheath_e-1.d0) * r0 * Te0 * cs0  * BigR * dl * c_angle   * tstep   ! BUG: wrong coeff!
else
  rhs_ij(var_T)   = - v * (gamma_sheath  -1.d0) * r0 * T0  * vpar0 * ps0_s * normal_sign3 * tstep &
                    - v * (gamma_sheath  -1.d0) * r0 * T0  * cs0    * BigR * dl * c_angle * tstep & ! BUG: wrong/reversed!
                    - v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl  * tstep  
endif
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Why `(gamma_sheath_i - 1.0)` Is Negative
As documented in [docs/howto/physics_options/boundary_conditions/sheath_heatflux_bc.md](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/physics_options/boundary_conditions/sheath_heatflux_bc.md#L175-L218) and implemented in [models/model600/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L288-L305), the JOREK conductive sheath factors are obtained by subtracting the parallel convective + kinetic enthalpy flux carried by $\mathbf{v}_\parallel\cdot\mathbf{n}$ from the physical Stangeby sheath transmission factors ($\gamma = 5/3$):

$$\gamma_{\text{sheath},i} = (\gamma - 1)\left(\gamma_{sh,i}^{\text{Stangeby}} - 1 - \gamma\right), \qquad \gamma_{\text{sheath},e} = (\gamma - 1)\left(\gamma_{sh,e}^{\text{Stangeby}} - 1\right),$$
$$\gamma_{\text{sheath}} = (\gamma - 1)\left(\frac{1}{2}\gamma_{sh}^{\text{Stangeby}} - 1 - \frac{\gamma}{2}\right).$$

Evaluating `-(gamma_sheath_* - 1.0)` for standard Stangeby values ($\gamma = 5/3$):

| Species / Mode | Physical Stangeby $\gamma_{sh}$ | Internal $\gamma_{\text{sheath}}$ | Code's grazing coeff `-(gamma_sheath - 1)` | True physical grazing coeff for $\partial_t(n T)$ | Error |
|---|---|---|---|---|---|
| **Ions (2T, default)** | $\gamma_{sh,i} = 2.5$ | `-0.111` | **`+1.111` (HEATING!)** | `-1.667` (or `-1.0` convective-free) | **Wrong sign!** |
| **Ions (2T, Stangeby 2.8)** | $\gamma_{sh,i} = 3.0$ | `+0.222` | **`+0.778` (HEATING!)** | `-2.000` | **Wrong sign!** |
| **Electrons (2T)** | $\gamma_{sh,e} = 5.0$ | `+2.667` | `-1.667` | `-3.333` | $2.0\times$ too small |
| **Electrons (2T, default)** | $\gamma_{sh,e} = 5.5$ (`gamma_sheath_e = 3.0`) | `+3.000` | `-2.000` | `-3.667` | $1.83\times$ too small |
| **Single-$T$ (1T)** | $\gamma_{sh} = 7.0$ | `+1.111` | `-0.111` | `-2.333` | **$21\times$ too small** |
| **Single-$T$ (1T, docs example & regression tests)** | $\gamma_{sh} = 8.0$ | `+1.444` | `-0.444` | `-2.667` | **$6\times$ too small** |
| **Single-$T$ (1T, default)** | $\gamma_{sh} \approx 17.2$ (`gamma_sheath = 4.5`) | `+4.500` | `-3.500` | `-5.722` | $1.6\times$ too small |
| **Single-$T$ (1T)** | $\gamma_{sh} = 6.0$ | `+0.778` | **`+0.222` (HEATING!)** | `-2.000` | **Wrong sign!** |

### 2.2 Why the Subtraction Is Invalid at Grazing Angles
At normal incidence ($\mathbf{v}_\parallel\cdot\mathbf{n} > 0$), the volume advection + compression terms already carry outward enthalpy + kinetic flux $\left(\frac{\gamma}{\gamma-1} + \gamma\right) n_i T_i \mathbf{v}_\parallel\cdot\mathbf{n} = 4.167\,n_i T_i \mathbf{v}_\parallel\cdot\mathbf{n}$. Because $4.167 > \gamma_{sh,i} \in [2.5, 3.0]$, the conductive flux $-\kappa_i\nabla T_i\cdot\mathbf{n}$ must be **inward** (`gamma_sheath_i - 1 < 0`) so that the *sum* of convective + kinetic + conductive equals $+2.5\text{–}3.0\,n_i T_i \mathbf{v}_\parallel\cdot\mathbf{n}$.

At **grazing incidence** ($\mathbf{b}\cdot\mathbf{n} \to 0$, where `c_angle` is designed to provide a minimum diffusive sink):
1. There is **zero** parallel velocity flux across the wall ($\mathbf{v}_\parallel\cdot\mathbf{n} = 0$), so **zero** convective enthalpy or kinetic energy leaves via the volume terms!
2. Instead, the `c_angle` term in `var_rho` ([L344](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L344)) applies a diffusive particle sink $\left.\partial_t \rho\right|_{\text{min}} = -\rho c_s \theta_{\min}$.
3. Using the JOREK pressure-equation identity $\rho\partial_t T_i = \partial_t(\rho T_i) - T_i \partial_t \rho$, the temperature evolution driven by the grazing-angle boundary terms at [L344](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L344) and [L349](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L349) is:
   $$\left.\rho\frac{\partial T_i}{\partial t}\right|_{\text{grazing}} = \left[ -(\gamma_{\text{sheath},i} - 1) - (-1) \right] \rho T_i c_s \theta_{\min} = (2 - \gamma_{\text{sheath},i}) \rho T_i c_s \theta_{\min}.$$
   For default $\gamma_{\text{sheath},i} = -0.111$, this equals **`+2.111 * r0 * Ti0 * cs0 * c_angle > 0`**!
4. By contrast, to impose the documented purely diffusive minimum heat flux ([sheath_heatflux_bc.md:L226](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/physics_options/boundary_conditions/sheath_heatflux_bc.md#L226)):
   $$\left.\mathbf{Q}_s\cdot\mathbf{n}\right|_{\min} = -\frac{\kappa_s}{\gamma - 1}\nabla T_s\cdot\mathbf{n} = \gamma_{sh,s}^{\text{Stangeby}} n_s k_B T_s c_s \sin\theta_{\min},$$
   the boundary integral $+\oint v (\kappa_s \nabla T_s\cdot\mathbf{n})\,dS$ in the pressure equation $\partial_t(n_s T_s)$ must be:
   - Ions (2T): $-(\gamma - 1)\gamma_{sh,i}^{\text{Stangeby}}\, r_0 T_i c_s R\,dl\,\sin\theta_{\min}$ (always strictly negative = cooling; with $\gamma_{sh,i} = 2.5$, coeff $= -1.667$, driving $\rho\partial_t T_i = -0.667\,\rho T_i c_s\theta_{\min} < 0$).
   - Electrons (2T): $-(\gamma - 1)\gamma_{sh,e}^{\text{Stangeby}}\, r_0 T_e c_s R\,dl\,\sin\theta_{\min}$ (with $\gamma_{sh,e} = 5.0$, coeff $= -3.333$).
   - Single-$T$ (1T): $-(\gamma - 1)\frac{1}{2}\gamma_{sh}^{\text{Stangeby}}\, r_0 T c_s R\,dl\,\sin\theta_{\min}$ (with $\gamma_{sh} = 7.0$, coeff $= -2.333$).

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_003`).
2. **JOREK Divertor/Grazing-Wall Test:**
   - Run `model600` (`with_TiTe = .true.`) with `bc_natural_open = .true.`, `bcs(i)%natural%Ti = .true.`, `bcs(i)%natural%rho = .true.`, `gamma_i_stangeby = 2.5` (or default `gamma_sheath_i = -0.111`), and default `min_sheath_angle = 1.0` on any wall/limiter/divertor segment with grazing field lines ($|\mathbf{b}\cdot\mathbf{n}| \ll 0.017$).
   - Observe the boundary heat flux integral on `var_Ti` on segments where $\mathbf{v}_\parallel\cdot\mathbf{n} \approx 0$ (the parallel part, $+1.111\,\rho T_i v_\parallel\cdot\mathbf{n}$, is positive by design): it is **positive** (heat flowing from the wall *into* the plasma), producing an artificial hot ion boundary layer along grazing wall segments.

---

## 4. Impact Analysis

- **Affected studies:** Every 2T `model600` open-boundary divertor/SOL/wall simulation using opt-in `bc_natural_open = .true.` with default `min_sheath_angle = 1.0`, plus 1T `model500`/`model600` open-boundary runs (weakened cooling: $21\times$ too small at $\gamma_{sh} = 7.0$, $6\times$ at $\gamma_{sh} = 8$, $1.6\times$ at the default `gamma_sheath = 4.5`; sign-reversed only if $\gamma_{sh} < 6.67$). This includes the flagship 2T SPI regression test `AUGSPI_600_vpar_TiTe_rhon`, whose reference data contain the ion heating.
- **Physical consequences:**
  - Directly violates the Second Law / dissipative boundary condition at grazing incidence: instead of preventing unphysical energy accumulation (the entire stated purpose of `min_sheath_angle`!), it **actively injects ion thermal energy** at grazing targets and first walls.
  - Even on strike-point divertor targets with typical incidence angles $\alpha \approx 2^\circ\text{–}3^\circ$, `c_angle = 1°` is 33%–50% of the field-line angle — so flipping its sign cancels a large fraction of ion cooling and severely distorts $T_i / T_e$ at the divertor target! With the default $\gamma_{sh,i} = 2.5$ the net ion energy loss is $44\%$ of the documented value at $2^\circ$ incidence and $58\%$ at $3^\circ$.

---

## 5. Fix Proposal

Use the Stangeby sheath transmission coefficients (already computed and stored in `phys_module` by [initialise_parameters.f90:L288-L305](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L288-L305)) for the purely diffusive `c_angle` minimum heat flux (note: keeping `c_angle = min_sheath_angle * PI / 180.d0` vs `sin(...)` is cosmetic at $1^\circ$, differing by $5\times 10^{-5}$):

```diff
--- a/models/model600/mod_boundary_matrix_open.f90
+++ b/models/model600/mod_boundary_matrix_open.f90
@@ -52,6 +52,7 @@
 real*8 :: c_angle
+real*8 :: gamma_min_i, gamma_min_e, gamma_min_T
@@ -74,6 +75,11 @@
 c_angle = min_sheath_angle     * PI / 180.d0 ! --- angle factor for minimum heat and particle fluxes (in radians here)
+if (with_TiTe) then
+  gamma_min_i = (gamma - 1.d0) * gamma_i_stangeby
+  gamma_min_e = (gamma - 1.d0) * gamma_e_stangeby
+else
+  gamma_min_T = (gamma - 1.d0) * 0.5d0 * gamma_stangeby
+endif
@@ -346,15 +352,15 @@
             if (with_TiTe) then
               rhs_ij(var_Ti)  = - v * (gamma_sheath_i-1.d0) * r0 * Ti0 * vpar0 * ps0_s * normal_sign3 * tstep &
-                                - v * (gamma_sheath_i-1.d0) * r0 * Ti0 * cs0    * BigR * dl * c_angle * tstep & 
+                                - v * gamma_min_i           * r0 * Ti0 * cs0    * BigR * dl * c_angle * tstep & 
                                 - v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl  * tstep  
 
               rhs_ij(var_Te)  = - v * (gamma_sheath_e-1.d0) * r0 * Te0 * vpar0 * ps0_s * normal_sign3 * tstep &
-                                - v * (gamma_sheath_e-1.d0) * r0 * Te0 * cs0  * BigR * dl * c_angle   * tstep  
+                                - v * gamma_min_e           * r0 * Te0 * cs0  * BigR * dl * c_angle   * tstep  
             else
               rhs_ij(var_T)   = - v * (gamma_sheath  -1.d0) * r0 * T0  * vpar0 * ps0_s * normal_sign3 * tstep &
-                                - v * (gamma_sheath  -1.d0) * r0 * T0  * cs0    * BigR * dl * c_angle * tstep & 
+                                - v * gamma_min_T           * r0 * T0  * cs0    * BigR * dl * c_angle * tstep & 
                                 - v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl  * tstep  
             endif
```

Update the matching `c_angle` terms in `amat(var_Ti, var_rho/Ti/Te)`, `amat(var_Te, var_rho/Te/Ti)`, and `amat(var_T, var_rho/T)` ([L436-L458](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L436-L458)) — note also that `amat(var_Ti, var_Te)` and `amat(var_Te, var_Ti)` should include `+ v * gamma_min_i * r0 * Ti0 * cs_Te * BigR * dl * c_angle * theta * tstep` (and symmetric for `Te`) since $c_s = \sqrt{\gamma(T_i + T_e)}$. Apply the same 1T fix to [models/model500/mod_boundary_matrix_open.f90:L266](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_boundary_matrix_open.f90#L266).
