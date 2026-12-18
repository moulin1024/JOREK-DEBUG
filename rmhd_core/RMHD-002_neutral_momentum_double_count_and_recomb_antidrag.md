# RMHD-002: Double-Counted Neutral Ionization Drag and Unphysical Recombination Runaway Anti-Drag in Momentum (`model600` & `model500`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (Silent Converged-Physics Error & Conservation Violation)** |
| **Category** | Reduced-MHD Core PDE RHS (`var_u`, `var_vpar`) + Jacobian |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1600-L1617), [L1740-L1743](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1740-L1743) (+ Jacobians `L2504-2506`, `L2570-2572`, `L2622-2628`, `L2653-2662`, `L2910-2913`, `L2987-2991`, `L3061-3080`, `L3112-3116`); [models/model500/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L957-L960), [L1114-L1117](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L1114-L1117) |
| **Affected Models** | `model600` (both bugs: double-counting + anti-drag); `model500` (long-standing net-source recombination modelling inconsistency) |
| **Trigger Conditions** | `with_neutrals = .true.` with default `delta_n_convection = 0.d0`; double-counting active whenever `tauIC == 0.d0` (**default**, giving `fact_conservative_u = 1.d0`) |
| **Git Provenance** | [`375d567687`](https://github.com/iterorganization/JOREK/commit/375d56768786f0698057cadf23315422ab597c6b) (2025-05-21, added `var_u` neutral momentum terms); [`43527a8b6e`](https://github.com/iterorganization/JOREK/commit/43527a8b6eba761bea12f8ebd69ab8d7f8c9bb44) (2025-07-29, moved pre-existing `var_vpar` terms); `model500` net-source recombination form dates to original `model500` design |

---

## 1. Detailed Bug Description

In `model600`, the momentum equations (`var_u` and `var_vpar`) default to **conservative form** (`fact_conservative_u = 1.d0` at [L205](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L205); only switched to `0.d0` when `tauIC /= 0.d0` at [L279](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L279)).

In conservative form, external/pellet/kinetic particle source drag terms are correctly gated by `(1.d0 - fact_conservative_u)` ([L1606-L1607](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1606-L1607), [L1706-L1707](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1706-L1707), [L1747](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1747)) because $\partial_t(\rho\mathbf{v}) + \nabla\cdot(\rho\mathbf{v}\mathbf{v}) = \rho D\mathbf{v}/Dt + \mathbf{v} S_\rho$ already supplies $-S_\rho \mathbf{v}$ automatically.

However, the fluid-neutral ionization and recombination momentum terms in `var_u` ([L1600-L1603](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1600-L1603)) and `var_vpar` ([L1740-L1743](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1740-L1743)) omit `(1.d0 - fact_conservative_u)` **and** apply an unphysical sign to recombination:

```fortran
! var_u (L1600-1603): remember +R^3 * D * (v_x*u0_x + v_y*u0_y) corresponds to -D * v_perp in momentum
+ (1.d0 - delta_n_convection) * ( &
    + BigR**3 * ((r0+alpha_e*rimp0) * rn0 * Sion_T) * (v_x * u0_x + v_y * u0_y) * xjac * tstep & ! -R_ion * v_perp
    - BigR**3 * ((r0+alpha_e*rimp0) * (r0-rimp0) * Srec_T) * (v_x * u0_x + v_y * u0_y) * xjac * tstep & ! +R_rec * v_perp
  )

! var_vpar (L1740-1743):
+ (1.d0 - delta_n_convection) * ( &
    - v * ((r0+alpha_e*rimp0) * rn0 * Sion_T) * vpar0 * BB2 * BigR * xjac * tstep & ! -R_ion * v_par * B^2
    + v * ((r0+alpha_e*rimp0) * (r0-rimp0) * Srec_T) * vpar0 * BB2 * BigR * xjac * tstep & ! +R_rec * v_par * B^2
  )
```

---

## 2. Mathematical Derivation & Proof

### 2.1 First-Principles Momentum Balance for Plasma–Neutral Fluid Exchange
Let $R_{\text{ion}} = n_e \rho_n S_{\text{ion}} \ge 0$ be the ionization mass source and $R_{\text{rec}} = n_e \rho_D S_{\text{rec}} \ge 0$ be the recombination mass sink in the plasma continuity equation:
$$\frac{\partial \rho}{\partial t} + \nabla\cdot(\rho\mathbf{v}) = S_{\text{ext}} + R_{\text{ion}} - R_{\text{rec}}.$$

Suppose neutrals move with velocity $\mathbf{v}_n = \delta_{\text{conv}} \mathbf{v}$ (where $\delta_{\text{conv}} = \texttt{delta\_n\_convection} \in \{0, 1\}$: $0$ = stationary neutrals, $1$ = neutrals co-moving with plasma).
- **Ionization** converts neutral mass at rate $R_{\text{ion}}$ moving at $\mathbf{v}_n = \delta_{\text{conv}} \mathbf{v}$ into plasma ions, transferring momentum source $+\delta_{\text{conv}} R_{\text{ion}} \mathbf{v}$ into the plasma fluid.
- **Recombination** removes plasma ions at rate $R_{\text{rec}}$ moving at the plasma velocity $\mathbf{v}$, transferring momentum **out** of the plasma fluid at rate $-R_{\text{rec}} \mathbf{v}$ (independent of $\delta_{\text{conv}}$, since the recombining ion is part of the plasma moving at $\mathbf{v}$!).

Therefore, the **exact conservative momentum equation** is:
$$\frac{\partial(\rho\mathbf{v})}{\partial t} + \nabla\cdot(\rho\mathbf{v}\mathbf{v}) = \mathbf{F}_{\text{MHD}} + \delta_{\text{conv}} R_{\text{ion}} \mathbf{v} - R_{\text{rec}} \mathbf{v}.$$

Expanding the LHS via the continuity equation gives the **exact non-conservative momentum equation**:
$$\rho\left(\frac{\partial\mathbf{v}}{\partial t} + \mathbf{v}\cdot\nabla\mathbf{v}\right) = \mathbf{F}_{\text{MHD}} - S_{\text{ext}}\mathbf{v} - (1 - \delta_{\text{conv}}) R_{\text{ion}}\mathbf{v} + \underbrace{0\cdot R_{\text{rec}}\mathbf{v}}_{\text{recombination exerts zero force!}}.$$

Writing both forms in a single unified formula using $f_c = \texttt{fact\_conservative\_u} \in \{0, 1\}$:
$$\text{RHS}_{\text{neutrals}} = \left[ f_c\,\delta_{\text{conv}} - (1 - f_c)(1 - \delta_{\text{conv}}) \right] R_{\text{ion}}\mathbf{v} - f_c\, R_{\text{rec}}\mathbf{v}.$$

Check all 4 corners of $(f_c, \delta_{\text{conv}})$:
| Mode $(f_c, \delta_{\text{conv}})$ | Exact RHS term on `Sion` | Exact RHS term on `Srec` | Code's RHS term (`model600`) | Code's resulting $\rho D\mathbf{v}/Dt$ |
|---|---|---|---|---|
| **Default** $(1, 0)$ | $0$ | $-R_{\text{rec}}\mathbf{v}$ | $-R_{\text{ion}}\mathbf{v}$ (wrong!), $+R_{\text{rec}}\mathbf{v}$ (wrong sign!) | **$-2 R_{\text{ion}}\mathbf{v} + 2 R_{\text{rec}}\mathbf{v}$** |
| $(1, 1)$ | $+R_{\text{ion}}\mathbf{v}$ | $-R_{\text{rec}}\mathbf{v}$ | $0$, $0$ | $-R_{\text{ion}}\mathbf{v} + R_{\text{rec}}\mathbf{v}$ (ignores $\delta_{\text{conv}}=1$!) |
| $(0, 0)$ (`tauIC /= 0`, `model500`) | $-R_{\text{ion}}\mathbf{v}$ | $0$ | $-R_{\text{ion}}\mathbf{v}$ (OK), $+R_{\text{rec}}\mathbf{v}$ (wrong!) | $-R_{\text{ion}}\mathbf{v} + R_{\text{rec}}\mathbf{v}$ |
| $(0, 1)$ | $0$ | $0$ | $0$, $0$ | $0$ (OK) |

### 2.2 Proof of Catastrophic Recombination Runaway ($v \propto \rho^{-2}$, $E_{\text{kin}} \propto \rho^{-3}$)
Consider a spatially uniform, recombining plasma ($\nabla = 0$, $\mathbf{F}_{\text{MHD}} = 0$, $R_{\text{ion}} = 0$, $R_{\text{rec}} > 0$) with default `fact_conservative_u = 1`, `delta_n_convection = 0`:
- Continuity: $\frac{d\rho}{dt} = -R_{\text{rec}}$.
- `model600` momentum: $\frac{d(\rho v)}{dt} = +R_{\text{rec}} v \implies \rho\frac{dv}{dt} = +2 R_{\text{rec}} v = -2 v \frac{d\rho}{dt}$.
- Separating variables:
  $$\frac{dv}{v} = -2\frac{d\rho}{\rho} \implies v(t) = v(0)\left(\frac{\rho(0)}{\rho(t)}\right)^2, \qquad E_{\text{kin}}(t) = \frac{1}{2}\rho v^2 = E_{\text{kin}}(0)\left(\frac{\rho(0)}{\rho(t)}\right)^3!!$$
- Even for non-conservative mode ($f_c = 0$, `tauIC /= 0` or `model500`): $\rho\frac{dv}{dt} = +R_{\text{rec}} v \implies v(t) = v(0)\frac{\rho(0)}{\rho(t)}$ and $E_{\text{kin}}(t) = E_{\text{kin}}(0)\frac{\rho(0)}{\rho(t)}$, unphysically creating kinetic energy out of nothing during recombination.

### 2.3 Proof of Energy Conservation Violation on Ionization
For ionization ($R_{\text{ion}} > 0$, $R_{\text{rec}} = 0$, $f_c = 1$, $\delta_{\text{conv}} = 0$):
- Kinetic energy loss rate in the buggy code: $\frac{d}{dt}\left(\frac{1}{2}\rho v^2\right) = v\frac{d(\rho v)}{dt} - \frac{1}{2}v^2\frac{d\rho}{dt} = -R_{\text{ion}} v^2 - \frac{1}{2} R_{\text{ion}} v^2 = -\mathbf{\frac{3}{2} R_{\text{ion}} v^2}$ (should be $-\frac{1}{2} R_{\text{ion}} v^2$!).
- Thermal friction heating in `var_Ti`/`var_T` ([L1831-L1832](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1831-L1832), [L2028-L2029](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2028-L2029)): $+\frac{1}{2} R_{\text{ion}} v^2$.
- **Net total energy disappears at rate $-R_{\text{ion}} v^2$** on ionization, and is **created at rate $+2 R_{\text{rec}} v^2$** on recombination!

*(Note: even the equation codegen script [util/equation_codegen/src/jorek_equations/model600.py:L754](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/model600.py#L754) carries a comment `# This one should probably be multiplied by (1 - fact_conservative_u)`.)*

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_002`).
2. **JOREK 0D Test:**
   - Initialize a uniform `model600` plasma with `with_neutrals = .true.`, `tauIC = 0`, `delta_n_convection = 0`, $T_e = 0.8\,\text{eV}$ (recombination-dominated), $\rho = 1.0$, $v_\parallel = 0.05$.
   - As $\rho$ drops by $2\times$ via recombination, physically $v_\parallel$ should stay constant (`0.05`), whereas current `model600` accelerates $v_\parallel$ by **$4\times$** (to `0.20`) and multiplies kinetic energy by **$8\times$**!
   - Repeat at $T_e = 50\,\text{eV}$ with $\rho_n = 1.0$ (ionization-dominated): as $\rho$ doubles from $1 \to 2$, physically momentum $\rho v_\parallel$ is conserved ($v_\parallel \to 0.5\,v_0$), whereas current `model600` damps $v_\parallel \to 0.25\,v_0$ ($\rho v_\parallel$ drops by $2\times$!).

---

## 4. Impact Analysis

- **Affected studies (by model, mode and period; default `delta_n_convection = 0`):**
  - **`model600`, `tauIC = 0` (default conservative form), parallel momentum `var_vpar`:** $2\times$ ionization drag and $+2R_{\text{rec}}v_\parallel$ anti-drag in every `with_neutrals = .true.` run since **2021-11-19**, when the conservative momentum form (`9ebd1450a`, 2021-08-20; `tauIC` switch `d61299f7f`) reached `develop` (`03ecaed18`) on top of the neutral `var_vpar` terms (`507bce723`, on `develop` since 2021-08-04). This covers MGI, SPI with fluid neutrals, detached divertor, X-point radiator and ELM/detachment-coupling studies.
  - **`model600`, `tauIC = 0`, perpendicular momentum `var_u`:** the same $2\times$ / $+2R_{\text{rec}}$ errors on $\mathbf{v}_\perp$ since **2025-05-21** (`375d56768`). From 2021-11-19 to 2025-05-21, `var_u` had no explicit neutral term: ionization was handled correctly, recombination gave a $+R_{\text{rec}}\mathbf{v}_\perp$ (1×) anti-drag, and the Jacobian carried ionization entries with no matching right-hand-side term.
  - **`model600`, `tauIC /= 0` (non-conservative, e.g. diamagnetic ELM runs):** `var_vpar` ionization drag is correct, but a $+R_{\text{rec}}v_\parallel$ (1×) anti-drag has been present since the neutral terms reached `develop` on 2021-08-04 (this was also the default-path error before 2021-11-19). In `var_u`, the ionization drag on $\mathbf{v}_\perp$ was missing entirely before 2025-05-21, and a $+R_{\text{rec}}\mathbf{v}_\perp$ (1×) anti-drag has been present since.
  - **`model500` (always non-conservative):** $+R_{\text{rec}}\mathbf{v}$ (1×) anti-drag in both `var_u` and `var_vpar` in every run with recombination since **2015-03-18** (`08043628c`).
- **Physical consequences:**
  - In **detached divertors / X-point radiators** (high $R_{\text{rec}}$ near targets): unphysical $+2 R_{\text{rec}}\mathbf{v}$ anti-drag accelerates flows toward the target as the plasma recombines, corrupting detachment fronts, pressure loss, and Mach profiles (and driving numerical instability requiring excess viscosity).
  - In **MGI / SPI gas clouds** (high $R_{\text{ion}}$): $2\times$ excessive drag on parallel flows since 2021-11-19 (and on $E\times B$ flows since 2025-05-21), plus $-R_{\text{ion}} v^2$ spurious kinetic-energy sink.

---

## 5. Fix Proposal

In `model600`, replace the neutral momentum terms in both `var_u` and `var_vpar` with the exact unified conservative/non-conservative expressions:
- Let $c_{\text{ion}} = f_c \delta_{\text{conv}} - (1 - f_c)(1 - \delta_{\text{conv}})$ (for $f_c=1, \delta_{\text{conv}}=0$: $c_{\text{ion}} = 0$; for $f_c=0, \delta_{\text{conv}}=0$: $c_{\text{ion}} = -1$; for $f_c=1, \delta_{\text{conv}}=1$: $c_{\text{ion}} = +1$).
- Let $c_{\text{rec}} = -f_c$ (for $f_c=1$: $-R_{\text{rec}}\mathbf{v}$ removes recombined ion momentum; for $f_c=0$: $0$).

*(Recall: in `var_u`, $+R^3 (v_x u_{0,x} + v_y u_{0,y}) \cdot D$ corresponds to $-\mathbf{v}_\perp D$ in the momentum equation, so `var_u` takes `-c_ion` and `-c_rec`!)*

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -1600,10 +1600,10 @@
-                         + (1.d0 - delta_n_convection) * (   &
-                               + BigR**3*((r0+alpha_e*rimp0) * rn0 * Sion_T)*(v_x * u0_x + v_y * u0_y)  * xjac * tstep * factor(var_u,10) & ! Density source from ionization
-                               - BigR**3*((r0+alpha_e*rimp0) * (r0-rimp0) * Srec_T)*(v_x * u0_x + v_y * u0_y)  * xjac * tstep * factor(var_u,10) & ! Density sink by recombination
-                           )  &
+                         + ((1.d0 - fact_conservative_u)*(1.d0 - delta_n_convection) - fact_conservative_u*delta_n_convection) &
+                               * BigR**3*((r0+alpha_e*rimp0) * rn0 * Sion_T)*(v_x * u0_x + v_y * u0_y)  * xjac * tstep * factor(var_u,10) & ! Momentum from ionization
+                         + fact_conservative_u &
+                               * BigR**3*((r0+alpha_e*rimp0) * (r0-rimp0) * Srec_T)*(v_x * u0_x + v_y * u0_y)  * xjac * tstep * factor(var_u,10) & ! Momentum lost by recombination
@@ -1740,10 +1740,10 @@
-                           + (1.d0 - delta_n_convection) * (     &
-                           - v *((r0+alpha_e*rimp0) * rn0 * Sion_T) * vpar0 * BB2 * BigR                * xjac * tstep * factor(var_vpar,7)&
-                           + v *((r0+alpha_e*rimp0) * (r0-rimp0) * Srec_T) * vpar0 * BB2 * BigR         * xjac * tstep * factor(var_vpar,8)&
-                           ) &
+                           + (fact_conservative_u*delta_n_convection - (1.d0 - fact_conservative_u)*(1.d0 - delta_n_convection)) &
+                             * v *((r0+alpha_e*rimp0) * rn0 * Sion_T) * vpar0 * BB2 * BigR              * xjac * tstep * factor(var_vpar,7)&
+                           - fact_conservative_u &
+                             * v *((r0+alpha_e*rimp0) * (r0-rimp0) * Srec_T) * vpar0 * BB2 * BigR       * xjac * tstep * factor(var_vpar,8)&
```

**Matching Jacobian (`amat`) updates required:**
- Update the exact same coefficient changes on `Sion_T` and `Srec_T` in `amat(var_u, var_u/rho/Ti/Te/T/rhon/rhoimp)` ([L2504-2506](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2504-L2506), [L2570-2572](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2570-L2572), [L2622-2628](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2622-L2628), [L2653-2662](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2653-L2662)) and `amat(var_vpar, var_psi/rho/Te/T/vpar/rhon/rhoimp)` ([L2910-2913](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2910-L2913), [L2987-2991](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2987-L2991), [L3061-3080](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3061-L3080), [L3112-3116](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3112-L3116)).
- In `var_Ti`/`var_T` friction heating ([L1831-1832](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1831-L1832), [L2028-2029](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2028-L2029)), also multiply `Sion_T` friction heating by `(1.d0 - delta_n_convection)**2` (since co-moving neutrals at $\mathbf{v}_n = \mathbf{v}$ release zero friction heat upon ionization).
- In `model500` (non-conservative, $f_c \equiv 0$), remove the `+R_rec * v` anti-drag terms at [L959](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L959) and [L1116](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L1116) (and their Jacobian counterparts).
