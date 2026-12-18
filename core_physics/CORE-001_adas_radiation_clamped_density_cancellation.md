# CORE-001: ADAS Impurity Radiation `radiation_function_linear` Cancels $n_e$ Above $10^{21}\,\text{m}^{-3}$ (Radiated Power Stops Scaling With $n_e$ in SPI/MGI) and Has $+7.58\%$ Peak Convexity Bias Everywhere

| Field | Value |
|---|---|
| **Bug ID** | `CORE-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (Silent Saturation of Impurity Radiation Above $10^{21}\,\text{m}^{-3}$ in SPI/MGI Plumes — Up to $n_e/10^{21}$ Below Coronal Scaling; In-Range $+5\text{–}7.6\%$ Bias, T3-Level on Its Own)** |
| **Category** | Shared ADAS Impurity Radiation (`models/mod_impurity.f90`, `tools/mod_coronal.f90`) |
| **Affected File(s)** | [models/mod_impurity.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L203-L217) (dead `radiation_function` at [L160-L172](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L160-L172); `nimp_bg(1)` guard at [L37](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L37)); [tools/mod_coronal.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coronal.f90#L155-L157), [L188](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coronal.f90#L188), [L265-L268](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coronal.f90#L265-L268); [tools/mod_interp_splinear.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_splinear.f90#L84) |
| **Affected Models** | **100% of ADAS fluid-impurity models** (`model500`, `model501`, `model502`, `model600`, `model750` — none upper-clamps `ne_SI`) + `jorek2vtk`, `mod_integrals3D`, `new_diag` |
| **Trigger Conditions** | Unconditional whenever OpenADAS coronal impurity radiation is active (`with_impurities = .true.` or `nimp_bg > 0` with `use_imp_adas = .true.`). *(Note: low-$n_e < 10^{18}$ divergence is blocked by default because `ne_SI_min = 1.d18` in `preset_parameters.f90:289` guards all callers unless overridden.)* |
| **Git Provenance** | **Structure since [`013b3664a`](https://github.com/iterorganization/JOREK/commit/013b3664ae18bb8f1381cfeacb14b1b7fa49fca0) (2018-03-16, *"Implemented the radiation function for elt_matrix"*):** a coronal table of $n_e L_{\text{rad}}$ on a 10-point $\log_{10} n_e$ grid, divided by $n_e$ (in-range interpolation bias from this date). [`26c514e2f`](https://github.com/iterorganization/JOREK/commit/26c514e2f51451fb3d67eb8ff2c7e582159ebe4d) (2020-11-15) introduced `radiation_function_linear` with the same structure. **Exact $n_e$ cancellation since [`f4c946f04`](https://github.com/iterorganization/JOREK/commit/f4c946f04c17a81db3c1e01325b542b91a1a00f6) (2022-11-29, *"applied the change to L2Dinterp"*)**, which added the density clamp in `L2Dinterp`; before it, `L2Dinterp` extrapolated linearly in $\log_{10} n_e$ above $10^{21}$, under-estimating relative to coronal scaling by $-26\%$, $-41\%$, $-74\%$ and $-96\%$ at $2\times 10^{21}$, $3\times 10^{21}$, $10^{22}$ and $10^{23}\,\text{m}^{-3}$. *(Corrected 2026-12-18: earlier versions dated the structure to `b2554a26c` (2018-05-25) and the impact to December 2020.)* |

---

## 1. Detailed Bug Description

In [tools/mod_coronal.f90:L155-L157, L188](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coronal.f90#L155-L157), the coronal equilibrium table builds a 10-point grid in $x = \log_{10}(n_e\,[\text{m}^{-3}]) \in [18, 21]$ ($\Delta x = 1/3$) and stores the **density-multiplied** radiated power per impurity ion:
$$\texttt{cor\%Prad}(m, k) = 10^{x_m} L_{\text{rad}}(10^{x_m}, T_k).$$

At runtime, [models/mod_impurity.f90:L203-L204](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L203-L204) interpolates `cor%Prad` via `L2Dinterp` (which **clamps** `xx = min(max(density, 18.d0), 21.d0)` at [mod_interp_splinear.f90:L84](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_splinear.f90#L84)) and then divides by the **unclamped** `10.0**density`:

```fortran
! models/mod_impurity.f90:203-217 (BUGGY on L204!)
call cor%interp_linear(density,temperature,rad_out=rad)
Lrad = rad / (10.0**density) ! BUG: rad is clamped at 10^18..10^21 & linearly interpolated in log10(ne)!
if (present(dLrad_dT)) then
  ...
  if (present(dLrad_dT)) dLrad_dT = dot_product(p_Te,rad_p) + dot_product(p,drad_dT) ! consistent: built from sum p*(PRB+PLT), i.e. the true L_rad, so no 1/n_e is needed
end if
```

*(Note: `models/mod_impurity.f90:37` — and 6 identical call-site guards in `jorek2_main.f90:273`, `jorek2vtk.f90:235`, `exec_commands.f90:206, 3256`, `jorek2_IDS.f90:129`, `kinetic_main.f90:162` — check only `nimp_bg(1) > 0` instead of `any(nimp_bg(1:n_adas) > 0)`, crashing if species 1 is zero and species $\ge 2$ is nonzero. Separately, `radiation_function` at `L160-172` has the same `/ 10**density` bug plus `dLrad_dTe` typo at `L172`, but is **dead code** with 0 active callers in the repository.)*

---

## 2. Mathematical Derivation & Proof

Let $x = \log_{10}(n_e\,[\text{m}^{-3}])$ and $x_{\text{clamped}} = \min(\max(x, 18), 21)$. Three distinct mathematical failures occur simultaneously:

1. **High-density $n_e$ cancellation ($n_e > 10^{21}\,\text{m}^{-3}$ — SPI/MGI ablation clouds):**
   `rad` is clamped to $10^{21} L_{\text{rad}}(10^{21}, T_e)$. Dividing by unclamped $n_e = 10^x$ yields:
   $$L_{\text{rad}}^{\text{code}}(n_e, T_e) = \frac{10^{21}}{n_e}\,L_{\text{rad}}(10^{21}, T_e) \implies P_{\text{rad}}^{\text{code}} = n_e n_{\text{imp}} L_{\text{rad}}^{\text{code}} = \mathbf{10^{21}\, n_{\text{imp}} L_{\text{rad}}(10^{21}, T_e)}!$$
   The electron density $n_e$ **cancels out completely** above $10^{21}\,\text{m}^{-3}$! Because **none** of `model500/501/502/600/750` places an upper clamp on `ne_SI`:
   Radiated power therefore **stops scaling with $n_e$** above $10^{21}\,\text{m}^{-3}$. Relative to continued coronal scaling ($P_{\text{rad}} \propto n_e$), it is:
   - $3\times$ lower at $n_e = 3\times 10^{21}\,\text{m}^{-3}$ ($-66.7\%$);
   - $10\times$ lower at $n_e = 10^{22}\,\text{m}^{-3}$ ($-90\%$);
   - $100\times$ lower at $n_e = 10^{23}\,\text{m}^{-3}$ ($-99\%$, dense SPI plasmoid core).

   **These factors are an upper bound, not a measured error.** The commonly used ADF11 sets end at the table edge (`plt96_ne`: $\log_{10} n_e \le 15.3$ in $\text{cm}^{-3}$, i.e. $2\times 10^{21}\,\text{m}^{-3}$; `plt89_ar`: $\le 15.0$, i.e. $10^{21}\,\text{m}^{-3}$), so above the edge any implementation extrapolates. The code implicitly assumes saturation, the record's factors assume coronal scaling, and at $10^{22}\text{–}10^{23}\,\text{m}^{-3}$ collisional-radiative suppression and opacity put the true emission between the two. What is unambiguously wrong: the saturation is unintended, it contradicts the coronal model used everywhere else, and for sets such as `96_ne` it discards real data between $10^{21}$ and $2\times 10^{21}\,\text{m}^{-3}$ (up to $2\times$).

   `dLrad_dT` (`L206–L216`) is built from $\sum_z p_z\,(\text{PRB}_z + \text{PLT}_z)$, i.e. the true $L_{\text{rad}}$, and is **not** the faulty quantity; but above $10^{21}\,\text{m}^{-3}$ it disagrees with the saturated `Lrad` by a factor $n_e / 10^{21}$, so the Jacobian is inconsistent with the right-hand side.

2. **Low-density divergence ($n_e < 10^{18}\,\text{m}^{-3}$ — only if `ne_SI_min < 1.d18`):**
   Inside `radiation_function_linear`, `rad` is clamped at $10^{18} L_{\text{rad}}(10^{18}, T_e)$, so $L_{\text{rad}}^{\text{code}} = \frac{10^{18}}{n_e} L_{\text{rad}}(10^{18}, T_e)$ ($10\times$ too large at $10^{17}$, $100\times$ at $10^{16}$). *(In default JOREK runs, `ne_SI_min = 1.d18` in `preset_parameters.f90:289` guards every caller, blocking this branch unless the user lowers `ne_SI_min`.)*

3. **In-range convexity bias ($10^{18} \le n_e \le 10^{21}\,\text{m}^{-3}$ — EVERY core/pedestal simulation):**
   Even for constant $L_{\text{rad}}$, linearly interpolating the strictly convex function $f(x) = 10^x$ on uniform grid step $\Delta x = 1/3$ and dividing by $10^x$ gives at every bin midpoint $x = x_i + \Delta x / 2$:
   $$\frac{L_{\text{rad}}^{\text{code}}}{L_{\text{rad}}^{\text{true}}} = \frac{\frac{1}{2}(10^{x_i} + 10^{x_i + 1/3})}{10^{x_i + 1/6}} = \frac{1 + 10^{1/3}}{2\cdot 10^{1/6}} = \mathbf{1.07455} \quad (\mathbf{+7.455\%}\text{ midpoint, } \mathbf{+7.58\%}\text{ true peak at } u=0.437\Delta x,\; \mathbf{+5.01\%}\text{ log-average overestimate!}).$$

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_001`).

---

## 4. Impact Analysis

- **Widest-impact disruption-mitigation bug discovered in this audit (`2020–2026`):** Affects **100% of ADAS fluid-impurity simulations** (`model500`, `model501`, `model502`, `model600`, `model750`). The in-range bias dates to 2018-03-16 (`013b3664a`); the exact high-density saturation dates to 2022-11-29 (`f4c946f04`), with a smaller linear-extrapolation under-estimate before that.
- In **SPI and MGI thermal-quench simulations**, ablation clouds routinely reach $n_e = 10^{21}\text{–}10^{23}\,\text{m}^{-3}$, where radiated power stops scaling with $n_e$ and is held at its $10^{21}\,\text{m}^{-3}$ value (up to $n_e/10^{21}$ below coronal scaling; see §2.1 for why this is an upper bound), severely distorting cold-front propagation, radiative collapse time, plasmoid pressure/$\nabla B$ drift, and thermal quench duration!
- Even in attached core/pedestal impurity seeding ($10^{18}\text{–}10^{21}\,\text{m}^{-3}$), every simulation has a systematic $+5\text{–}7.6\%$ radiation overestimate (small next to ADAS data uncertainty; T3-level on its own).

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
*(Also update all 6 call-site `nimp_bg(1) > 0.d0` guards in `jorek2_main.f90:273`, `jorek2vtk.f90:235`, `exec_commands.f90:206, 3256`, `jorek2_IDS.f90:129`, and `kinetic_main.f90:162` to `any(nimp_bg(1:n_adas) > 0.d0)`; for even faster diagnostic calls when `dLrad_dT` is omitted, alternatively store `cor%Lrad` directly without multiplying by `10**x` in `tools/mod_coronal.f90:188`.)*
