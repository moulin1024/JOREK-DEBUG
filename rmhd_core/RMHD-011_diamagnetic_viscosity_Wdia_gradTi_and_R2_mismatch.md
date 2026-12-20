# RMHD-011: Diamagnetic Viscosity `Wdia` Uses `Ti0_x/y` with `dvisco_dT` AND `BigR**1` vs. `BigR**3` Mismatch (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-011` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** *(re-graded from T2 on 2026-12-19)*. Silent error in an opt-in physics mode (`Wdia`) of the flagship `model600` that no regression test exercises. Under the default `visco_old_setup = .false.` the diamagnetic viscosity carries `BigR**1` where the $E\times B$ viscosity it should cancel carries `BigR**3`, so it supplies only about $1.5\text{–}11\%$ of the intended compensation and the run behaves almost as if `Wdia` were off; plus the wrong temperature gradient with `dvisco_dT`. |
| **Category** | Reduced-MHD Core PDE RHS (`var_u`) + Jacobian |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1594-L1596) vs. [L1573-L1575](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1573-L1575) and [L1159-L1168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1159-L1168), [L1180-L1185](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1180-L1185) |
| **Affected Models** | `model600` for the $R^2$ mismatch (`visco_old_setup` exists only there). The $d\mu/dT\cdot\nabla T_i$ mismatch is also in `model401` ($\mu(T_{e0})$ at `mod_elt_matrix_fft.f90` L627–L628, `Ti0_x` at L931). `model303`, `model307`, `model333` and `model500` are consistent. |
| **Trigger Conditions** | **Opt-in** `Wdia = .true.` (defaults `.false.`, `preset_parameters.f90:526`) with `tauIC /= 0`; `R^2` mismatch occurs whenever default `visco_old_setup = .false.` ([L54](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L54)); `Ti0_x/y` bug occurs whenever `visco_T_dependent = .true.`, which is the default (`preset_parameters.f90` L29), so it is always active when `Wdia` is on. No regression test or `model600` namelist enables `Wdia` (only `namelist/model333/injet_grid` sets it). |
| **Git Provenance** | **$R^2$ mismatch:** [`70895b1f3`](https://github.com/iterorganization/JOREK/commit/70895b1f3b8587182245c4a9b53a883e9eac0357) (2022-12-24, *"Add new terms to the perpendicular viscosity"*). It replaced [`ff0a06a00`](https://github.com/iterorganization/JOREK/commit/ff0a06a00c0ce5c008addb032a2470308e4ef6cd) (2022-12-20), which had scaled `visco_T`/`dvisco_dT` by $R^2$ everywhere (including `W_dia`), with `visco_fact_old` on the $E\times B$ terms only. Branch `bugfix/IMAS-3223-fix_R2_factor_in_visco`, on `develop` by 2023-08-10. Before that the two terms were consistent. **2T species mismatch:** since `model600`'s creation [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23), inherited from `model401` [`39eb3109b`](https://github.com/iterorganization/JOREK/commit/39eb3109b87be226d84a61765092913e1691d6bc) (2020-08-25). **1T factor 2:** [`8a1701402`](https://github.com/iterorganization/JOREK/commit/8a1701402f5ce3ff077f6bd4b5032a90bb578d59) (2021-05-18), which added the 1T branch with `Ti0 = T0/2`. [`a690c3396`](https://github.com/iterorganization/JOREK/commit/a690c339631fd626fefd2a4fcd338e5f3ad518a1) (2021-12) only appended `factor(var_u,8)`. |

---

## 1. Detailed Bug Description

In `model600`, `W_dia` is defined at [L1180-L1182](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1180-L1182) as the diamagnetic toroidal vorticity $\omega^*$:
```fortran
W_dia = + tauIC*2. /r0_corr    * (Pi0_xx + Pi0_x/bigR + Pi0_yy) &
        - tauIC*2. /r0_corr**2 * (r0_x*Pi0_x + r0_y*Pi0_y)
```
Compare how $E\times B$ vorticity `w0` and diamagnetic vorticity `W_dia` enter the perpendicular momentum equation `var_u`:
```fortran
! L1573-1575 (E x B viscosity — default visco_old_setup = .false. => visco_fact_old = 1.d0, visco_fact_new = 1.d0):
- visco_T * BigR**2.0 * (v_x * w0_x + v_y * w0_y) * visco_fact_old * BigR * xjac * tstep  ! scales as BigR**3
- 2.d0 * visco_T * BigR * w0 * v_x                * visco_fact_new * BigR * xjac * tstep  ! scales as BigR**2
- visco_T * (v_x * u0_xpp + v_y * u0_ypp)         * visco_fact_new * BigR * xjac * tstep

! L1594-1596 (Diamagnetic viscosity — BUGGY! The `! BUG` comments are annotations, not in the source):
+ dvisco_dT * bigR * W_dia * (v_x*Ti0_x + v_y*Ti0_y)          * xjac * tstep  ! BUG 1: BigR**1 vs BigR**3! BUG 2: Ti0_x/y with dvisco_dT!
+ visco_T   * bigR * W_dia * (v_xx + v_x/bigR + v_yy)         * xjac * tstep  ! BUG 1: BigR**1 vs BigR**3!
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Origin of the Integration-by-Parts Form
To avoid 3rd derivatives of $p_i$, the diamagnetic viscosity term $-\int \mu(T_{\text{ref}})\, R^k\,(\nabla v\cdot\nabla W_{\text{dia}})\,dR\,dZ$ is integrated by parts:
$$-\int \mu R^k (\nabla v\cdot\nabla W_{\text{dia}})\,dR\,dZ = +\int \nabla_{\text{pol}}\cdot\left(\mu R^{k-1} \nabla_{\text{pol}} v\right) W_{\text{dia}} R\,dR\,dZ$$
$$= +\int \left[ R^{k-1}\frac{d\mu}{dT_{\text{ref}}}(\nabla T_{\text{ref}}\cdot\nabla v) + \mu R^{k-1}\Delta_{\text{pol}} v + (k-1)\mu R^{k-2} v_R \right] W_{\text{dia}}\, R\, dR\, dZ.$$

### 2.2 Bug 1 — $R^2$ Mismatch Under Default `visco_old_setup = .false.` ($k = 3$ vs. $k = 1$)
- Under `visco_old_setup = .true.` (`visco_fact_old = 1/R^2`, `visco_fact_new = 0`, matching legacy `model303`/`model500`), $E\times B$ viscosity has $k = 1$ ($-\mu R\,\nabla v\cdot\nabla w_0$). Setting $k = 1$ above gives $+\frac{d\mu}{dT_{\text{ref}}} R W_{\text{dia}}(\nabla T_{\text{ref}}\cdot\nabla v) + \mu R W_{\text{dia}}\Delta_{\text{pol}} v$ — exact match!
- Under **default** `visco_old_setup = .false.` (`visco_fact_old = 1`, `visco_fact_new = 1`), $E\times B$ viscosity represents the exact cylindrical operator $-\mu\nabla\times(\nabla\times\mathbf{v}_\perp)$ with **$k = 3$**:
  $$-\mu R^3 (\nabla v\cdot\nabla w_0) - 2\mu R^2 w_0 v_R - \mu R (v_R u_{R\phi\phi} + v_Z u_{Z\phi\phi}).$$
  For an axisymmetric stationary pedestal where $\mathbf{v}_{i,\perp} = \mathbf{v}_{E\times B} + \mathbf{v}_{*i} = \mathbf{0}$ (so $w_0 + W_{\text{dia}} = 0$), the corresponding diamagnetic viscosity operator (replacing $w_0 \to W_{\text{dia}}$ in $-\mu R^3\nabla v\cdot\nabla w_0 - 2\mu R^2 w_0 v_R$ and integrating the $R^3$ term by parts) is:
  $$+\int \left[ R^3 \frac{d\mu}{dT_{\text{ref}}}(\nabla T_{\text{ref}}\cdot\nabla v) + \mu R^3 \Delta_{\text{pol}} v + \underbrace{(2\mu R^2 v_R - 2\mu R^2 v_R)}_{= \; 0!} \right] W_{\text{dia}}\, dR\, dZ!$$
  Notice how cleanly the $+2\mu R^2 v_R$ from $\partial_R(R^2 \nabla v)$ cancels the $-2\mu R^2 W_{\text{dia}} v_R$ from `L1574`!
  - The **exact** factor for `visco_old_setup = .false.` is **`BigR**3`** (`BigR**2 * visco_fact_old * BigR`), NOT `BigR`!
  - Because `L1595-L1596` keeps `BigR**1`, `W_dia` viscosity is smaller than `w0` viscosity by **$R^2$** ($\sim 9\times$ at JET $R_0=3\,\text{m}$, $\sim 38\times$ at ITER $R_0=6.2\,\text{m}$; about $14\times$ at the JET outboard pedestal, $R\approx3.8\,\text{m}$, and $67\times$ at the ITER outboard edge, $R\approx8.2\,\text{m}$), so the `W_dia` term supplies only about $1.5\text{–}11\%$ of the intended compensation; the uncancelled $-2\mu R^2 w_0 v_R$ term adds to the residual, leaving an uncompensated spurious viscous force in force-balanced diamagnetic equilibria!

### 2.3 Bug 2 — Wrong Temperature Gradient `Ti0_x/y` Paired with `dvisco_dT`
At [L1167](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1167), `viscosity()` computes $\mu(T_{\text{or\_Te}})$ and `dvisco_dT` $= d\mu / dT_{\text{or\_Te}}$:
- In **1T mode (`with_TiTe = .false.`)**: $T_{\text{or\_Te}} = T_0$, while $T_{i0} = T_0 / 2$. Thus `dvisco_dT * grad(Ti0)` $= \frac{1}{2}\nabla\mu$ — **off by a factor of 2**!
- In **2T mode (`with_TiTe = .true.`)**: $T_{\text{or\_Te}} = T_{e0}$, so `dvisco_dT` $= d\mu/dT_{e0}$, yet `L1595` computes $\frac{d\mu}{dT_e}\nabla T_i \neq \nabla\mu(T_e)$ — **wrong species gradient**!

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_011`).
2. Initialize an axisymmetric `model600` pedestal with `tauIC /= 0`, `Wdia = .true.`, `visco_old_setup = .false.` (default), constant $\mu$, and exact zero-ion-flow balance $\nabla u = -\frac{2\tau_{IC}}{\rho}\nabla p_i$ ($w_0 = -W_{\text{dia}}$). Measure the total viscous RHS (`factor(var_u, 3) + factor(var_u, 8)`): instead of vanishing, it leaves an approximate $(1 - 1/R^2)$ residual of the poloidal $E\times B$ viscosity (and with `visco_T_dependent = .true.`, an additional mismatch from $\nabla T_i$ vs. $\nabla T_{\text{or\_Te}}$; in 1T the Jacobian entries L2649–L2651 are $2\times$ too large relative to the RHS, because `W_dia_Ti` (L2368) is built from the unhalved `T` basis and L2651 uses `T_x`; the 2T Jacobian (L2600–L2602, L2622–L2623) matches the RHS. All Jacobian `W_dia` entries also carry `bigR**1` (e.g. L2559–L2560). The 1T factor is already logged as Finding 3 in `util/equation_codegen/JOREK_FINDINGS.md`).

---

## 4. Impact Analysis

- **Affected studies:** `model600` diamagnetic ELM / pedestal simulations with `Wdia = .true.` and the default `visco_old_setup = .false.` run on `develop` since 2023-08 ($R^2$ mismatch, `70895b1f3`); the $\nabla T_i$ mismatch is older (2T since 2021-03, 1T since 2021-05). No regression test exercises `Wdia` with `model600`.
- **Physical consequences:** Spurious viscous relaxation of the equilibrium pedestal radial electric field $E_r$ and $E\times B$ flow shear even when $\mathbf{v}_i = \mathbf{0}$, altering linear peeling–ballooning growth rates and nonlinear ELM cycles.

---

## 5. Fix Proposal

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -1592,6 +1592,11 @@
                          ! --- Diamagnetic viscosity
-                         + dvisco_dT * bigR * W_dia * (v_x*Ti0_x + v_y*Ti0_y)                               * xjac * tstep * factor(var_u,8) &
-                         + visco_T   * bigR * W_dia * (v_xx + v_x/bigR + v_yy)                              * xjac * tstep * factor(var_u,8) &
+                         + dvisco_dT * BigR**2 * visco_fact_old * BigR * W_dia * (v_x*T_or_Te_x + v_y*T_or_Te_y) * xjac * tstep * factor(var_u,8) &
+                         + visco_T   * BigR**2 * visco_fact_old * BigR * W_dia * (v_xx + v_x/BigR + v_yy)        * xjac * tstep * factor(var_u,8) &
```
where `(T_or_Te_x, T_or_Te_y)` is `(Te0_x, Te0_y)` when `with_TiTe = .true.` and `(T0_x, T0_y)` when `with_TiTe = .false.`. Update the matching `BigR**2 * visco_fact_old` and `T_or_Te_x/y` in the `W_dia` Jacobian entries of `amat(var_u, var_rho/Ti/Te/T)`!

In 1T, also halve the Jacobian `W_dia` entries L2649–L2651 (`W_dia_Ti` and `T_x`) so they match the RHS.
