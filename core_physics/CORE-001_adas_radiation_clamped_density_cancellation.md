# CORE-001: ADAS Impurity Radiation `radiation_function_linear` Cancels $n_e$ Above $10^{21}\,\text{m}^{-3}$ ($10\text{–}100\times$ Underestimate in SPI/MGI), Diverges Below $10^{18}\,\text{m}^{-3}$, and Has $+7.45\%$ Convexity Bias Everywhere

| Field | Value |
|---|---|
| **Bug ID** | `CORE-001` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Silent $10\text{–}100\times$ Radiation Suppression in SPI/MGI Plumes & $+7.45\%$ Bias Everywhere)** |
| **Category** | Shared ADAS Impurity Radiation (`models/mod_impurity.f90`, `tools/mod_coronal.f90`) |
| **Affected File(s)** | [models/mod_impurity.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_impurity.f90#L203-L217) (also [L160-L161](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_impurity.f90#L160-L161)); [tools/mod_coronal.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_coronal.f90#L155-L157), [L188](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_coronal.f90#L188), [L265-L268](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_coronal.f90#L265-L268); [tools/mod_interp_splinear.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_interp_splinear.f90#L84) |
| **Affected Models** | **100% of ADAS fluid-impurity models** (`model500`, `model501`, `model502`, `model600`, `model750`) + `jorek2vtk` radiation diagnostics |
| **Trigger Conditions** | Unconditional whenever OpenADAS coronal impurity radiation is active (`with_impurities = .true.` or `nimp_bg > 0` with `use_imp_adas = .true.`) |
| **Git Provenance** | `2433e68441` (2020-12-13, Di Hu) |

---

## 1. Detailed Bug Description

In [tools/mod_coronal.f90:L155-L157, L188](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_coronal.f90#L155-L157), the coronal equilibrium table builds a 10-point grid in $x = \log_{10}(n_e\,[\text{m}^{-3}]) \in [18, 21]$ ($\Delta x = 1/3$) and stores the **density-multiplied** radiated power per impurity ion:
$$\texttt{cor\%Prad}(m, k) = 10^{x_m} L_{\text{rad}}(10^{x_m}, T_k).$$

At runtime, [models/mod_impurity.f90:L203-L204](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_impurity.f90#L203-L204) interpolates `cor%Prad` via `L2Dinterp` (which **clamps** `xx = min(max(density, 18.d0), 21.d0)` at [mod_interp_splinear.f90:L84](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_interp_splinear.f90#L84)) and then divides by the **unclamped** `10.0**density`:

```fortran
! models/mod_impurity.f90:203-217 (BUGGY on L204!)
call cor%interp_linear(density,temperature,rad_out=rad)
Lrad = rad / (10.0**density) ! BUG: rad is clamped at 10^18..10^21 & linearly interpolated in log10(ne)!
if (present(dLrad_dT)) then
  ...
  if (present(dLrad_dT)) dLrad_dT = dot_product(p_Te,rad_p) + dot_product(p,drad_dT) ! NOT divided by 10**density!
end if
```

*(Note: `models/mod_impurity.f90:37` also checks only `nimp_bg(1) > 0` instead of `any(nimp_bg(1:n_adas) > 0)`, crashing if species 1 is zero and species $\ge 2$ is nonzero; and `L172` writes `dLrad_dTe` instead of `dLrad_dNe`.)*

---

## 2. Mathematical Derivation & Proof

Let $x = \log_{10}(n_e\,[\text{m}^{-3}])$ and $x_{\text{clamped}} = \min(\max(x, 18), 21)$. Three distinct mathematical failures occur simultaneously:

1. **High-density $n_e$ cancellation ($n_e > 10^{21}\,\text{m}^{-3}$ — SPI/MGI ablation clouds):**
   `rad` is clamped to $10^{21} L_{\text{rad}}(10^{21}, T_e)$. Dividing by unclamped $n_e = 10^x$ yields:
   $$L_{\text{rad}}^{\text{code}}(n_e, T_e) = \frac{10^{21}}{n_e}\,L_{\text{rad}}(10^{21}, T_e) \implies P_{\text{rad}}^{\text{code}} = n_e n_{\text{imp}} L_{\text{rad}}^{\text{code}} = \mathbf{10^{21}\, n_{\text{imp}} L_{\text{rad}}(10^{21}, T_e)}!$$
   The electron density $n_e$ **cancels out completely** above $10^{21}\,\text{m}^{-3}$! Because `model600` and `model750` place no upper clamp on `ne_SI`:
   - At $n_e = 3\times 10^{21}\,\text{m}^{-3}$: radiation is **$3\times$ too small** ($-66.7\%$).
   - At $n_e = 10^{22}\,\text{m}^{-3}$: radiation is **$10\times$ too small** ($-90\%$).
   - At $n_e = 10^{23}\,\text{m}^{-3}$ (dense SPI plasmoid core): radiation is **$100\times$ too small** ($-99\%$).
   Meanwhile, `dLrad_dT` (`L206–L216`) does NOT divide by $10^x$, so the Jacobian `dLrad_dT` and RHS `Lrad` disagree by a factor of $n_e / 10^{21}$ ($10\text{–}100\times$)!

2. **Low-density divergence ($n_e < 10^{18}\,\text{m}^{-3}$ — SOL/divertor/far-edge):**
   `rad` is clamped at $10^{18} L_{\text{rad}}(10^{18}, T_e)$, so $L_{\text{rad}}^{\text{code}} = \frac{10^{18}}{n_e} L_{\text{rad}}(10^{18}, T_e)$: **$10\times$ too large** at $10^{17}\,\text{m}^{-3}$, **$100\times$ too large** at $10^{16}\,\text{m}^{-3}$, and $P_{\text{rad}}^{\text{code}} \not\to 0$ as $n_e \to 0$!

3. **In-range convexity bias ($10^{18} \le n_e \le 10^{21}\,\text{m}^{-3}$ — EVERY core/pedestal simulation):**
   Even for constant $L_{\text{rad}}$, linearly interpolating the strictly convex function $f(x) = 10^x$ on uniform grid step $\Delta x = 1/3$ and dividing by $10^x$ gives at every bin midpoint $x = x_i + \Delta x / 2$:
   $$\frac{L_{\text{rad}}^{\text{code}}}{L_{\text{rad}}^{\text{true}}} = \frac{\frac{1}{2}(10^{x_i} + 10^{x_i + 1/3})}{10^{x_i + 1/6}} = \frac{1 + 10^{1/3}}{2\cdot 10^{1/6}} = \mathbf{1.07450} \quad (\mathbf{+7.45\%}\text{ peak, } \mathbf{+4.97\%}\text{ bin-average overestimate everywhere!}).$$

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_001`).

---

## 4. Impact Analysis

- **Widest-impact disruption-mitigation bug discovered in this audit (`2020–2026`):** Affects **100% of ADAS fluid-impurity simulations** (`model501`, `model502`, `model600`, `model750`) since December 2020.
- In **SPI and MGI thermal-quench simulations**, ablation clouds routinely reach $n_e = 10^{21}\text{–}10^{23}\,\text{m}^{-3}$, where radiation cooling is artificially capped at the $10^{21}\,\text{m}^{-3}$ value ($10\text{–}100\times$ underestimate), severely distorting cold-front propagation, radiative collapse time, plasmoid pressure/$\nabla B$ drift, and thermal quench duration!
- Even in attached core/pedestal impurity seeding ($10^{18}\text{–}10^{21}\,\text{m}^{-3}$), every simulation has a systematic $+5\text{–}7.45\%$ radiation overestimate.

---

## 5. Fix Proposal

Compute `Lrad` directly from `dot_product(p, rad_p)` (the exact same `p`, `PRB`, `PLT` already evaluated inside `radiation_function_linear` when `present(dLrad_dT)`!), eliminating all three bugs at once and guaranteeing exact consistency between `Lrad` and `dLrad_dT`:

```diff
--- a/models/mod_impurity.f90
+++ b/models/mod_impurity.f90
@@ -34,7 +34,7 @@
-  if (nimp_bg(1) .gt. 0 .or. with_impurities) then
+  if (any(nimp_bg(1:n_adas) .gt. 0.d0) .or. with_impurities) then
@@ -169,7 +169,7 @@
     if (present(dLrad_dTe)) dLrad_dTe = dot_product(p_Te,rad_p) + dot_product(p,drad_dT)
-    if (present(dLrad_dNe)) dLrad_dTe = dot_product(p_Ne,rad_p) + dot_product(p,drad_dn)
+    if (present(dLrad_dNe)) dLrad_dNe = dot_product(p_Ne,rad_p) + dot_product(p,drad_dn)
@@ -200,17 +200,19 @@
-    call cor%interp_linear(density,temperature,rad_out=rad)
-    Lrad = rad / (10.0**density) ! This is to recover the radiation coefficient
+    call cor%interp_linear(density,temperature,p_out=p,p_Te_out=p_Te)
     if (present(dLrad_dT)) then
-      call cor%interp_linear(density,temperature,p_out=p,p_Te_out=p_Te)
       dradRB_dT = ad%PRB%interp_grad_T(density,temperature) !Loglog gradient still!!!
       dradLT_dT = ad%PLT%interp_grad_T(density,temperature) !Loglog gradient still!!!
-      do iz=0,ad%n_Z
-        radRB     = ad%PRB%interp_linear(iz,density,temperature)
-        radLT     = ad%PLT%interp_linear(iz,density,temperature)
-        rad_p(iz)   = radRB + radLT
-        drad_dT(iz) = dradRB_dT(iz) * radRB / (10.0**temperature) &
-                      + dradLT_dT(iz) * radLT / (10.0**temperature) ! Convert to normal gradient
-      enddo ! radiation emitted by atoms at level iz     
-      if (present(dLrad_dT)) dLrad_dT = dot_product(p_Te,rad_p) + dot_product(p,drad_dT)
     end if
+    do iz=0,ad%n_Z
+      radRB     = ad%PRB%interp_linear(iz,density,temperature)
+      radLT     = ad%PLT%interp_linear(iz,density,temperature)
+      rad_p(iz) = radRB + radLT
+      if (present(dLrad_dT)) then
+        drad_dT(iz) = (dradRB_dT(iz) * radRB + dradLT_dT(iz) * radLT) / (10.d0**temperature)
+      end if
+    end do
+    Lrad = dot_product(p, rad_p)
+    if (present(dLrad_dT)) dLrad_dT = dot_product(p_Te,rad_p) + dot_product(p,drad_dT)
```
