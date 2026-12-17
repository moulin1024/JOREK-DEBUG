# PART-021: Synchrotron Emission Wrong $\gamma^3$ / $1/\gamma_\parallel^2$ Prefactors (`33x`–`109x` Underestimation), Negative Instantaneous Radiance, & Cone-Peak `NaN` / Negative-Hemisphere Acceptance

| Field | Value |
|---|---|
| **Bug ID** | `PART-021` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`POSTPROC` Runaway-Electron Synchrotron Radiation Physics: Instantaneous Schwinger Formula Uses Wrong Exponent `2` vs `3/2` Scaling as $\gamma^3$ Instead of $\gamma^4$ [`33x` Too Small at 20 MeV] & Emits Negative Pixel Radiance Under $1/\gamma$ Truncation; Gyroaveraged Synchrotron Formula Has Spurious $1/\gamma_\parallel^2$ & Wrong $\frac{\pi^2}{12}$ Constant [`109x` Too Small at $\theta_p=0.1$, `30x` at $\theta_p=0.2$] + Pitch-Angle Distortion; Unclamped `cospsi`/`costheta` `NaN` Drops Peak Rays & Missing `abs(sin(theta))` Accepts Negative Hemisphere)** |
| **Category** | Synthetic Synchrotron Radiation Physics (`particles/postprocessors/lights/mod_{full,gyroaverage,}_synchrotron_light*_vertices.f90`) |
| **Affected File(s)** | [particles/postprocessors/lights/mod_full_synchrotron_light_dist_vertices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_full_synchrotron_light_dist_vertices.f90#L87-L107), [L264-L286](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_full_synchrotron_light_dist_vertices.f90#L264-L286), [L350-L406](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_full_synchrotron_light_dist_vertices.f90#L350-L406); [particles/postprocessors/lights/mod_gyroaverage_synchrotron_light_dist_vertices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_gyroaverage_synchrotron_light_dist_vertices.f90#L79-L90), [L246-L280](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_gyroaverage_synchrotron_light_dist_vertices.f90#L246-L280), [L342-L360](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_gyroaverage_synchrotron_light_dist_vertices.f90#L342-L360); [particles/postprocessors/lights/mod_synchrotron_light_vertices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_synchrotron_light_vertices.f90#L54-L55), [L86](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_synchrotron_light_vertices.f90#L86) |
| **Affected Models** | **100% of synthetic runaway-electron synchrotron camera diagnostics** (`camera_RE_example`, `camera_RE_gyroaverage_synchrotron_example`, `find_light_sources_contributing_to_image`) |
| **Trigger Conditions** | Unconditional on every full-orbit or gyroaveraged synthetic synchrotron camera calculation |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & First-Principles Electrodynamic Proofs

### 1.1 `mod_full_synchrotron_light_dist_vertices.f90`: Wrong Exponent `2` vs `3/2` ($\gamma^3$ Instead of $\gamma^4$, `33x` Too Small at 20 MeV) & Negative Cone-Truncated Radiance (`L87-L107, L264-L406`)
1. **Wrong power of $(1 + \gamma^2\psi^2)/\gamma^2$ (`L106-L107`)**: Multiplying `factor_1` by $P_{\text{tot}} = w\frac{(qe)^2 c\beta^4\gamma^4\kappa^2}{6\pi\varepsilon_0}$ yields prefactor $\propto (\gamma^{-2} + \psi^2)^{\mathbf{2}}$ instead of the exact instantaneous Schwinger (1949) exponent **$\mathbf{3/2}$** (needed because $d\chi = \frac{\sqrt{1+\gamma^2\psi^2}}{\gamma}\,dz$ supplies the remaining $\frac{1}{2}$ power when integrating over azimuth $\chi$ to recover Jackson Eq. (14.83)!). Integrating the code's distribution over $(\chi, \psi, \lambda)$ gives:
   $$P_{\text{code}} = \frac{99\pi}{256\,\gamma}\,P_{\text{tot}} \approx \frac{1.2149}{\gamma}\,P_{\text{tot}},$$
   scaling as **$\gamma^3$ instead of $\gamma^4$** (**$33\times$ too small** at 20 MeV / $\gamma = 40$) and distorting the vertical $\psi$-profile by $\sqrt{1+\gamma^2\psi^2}$!
2. **Negative pixel radiance under $1/\gamma$ truncation (`L87-L89, L405-L406`)**: The instantaneous Schwinger kernel $K_{1/3}(\zeta)\cos(\zeta z_{\cos})[\frac{\gamma^2\psi^2}{1+\gamma^2\psi^2} - \frac{1}{2}(1+z^2)] + K_{2/3}(\zeta)z\sin(\zeta z_{\cos})$ is strictly **negative on-axis** ($\psi = \chi = 0 \implies -0.5 K_{1/3}(\zeta) < 0$), becoming non-negative only when integrated over all $\chi \in (-\infty,\infty)$ ($\int_{-\infty}^\infty (1+z^2)\cos(\zeta z_{\cos})\,dz = 0$). Truncating to $|z| \le 1$ yields negative cone-integrated flux for $\zeta \lesssim 0.65$ (e.g., at $\zeta = 0.1, \psi = 0$: $\int_{-1}^1 = \mathbf{-3.272}$ vs exact $+26.085$).
3. **Zero-curvature / zero-velocity `NaN` & `find_RZ` aliasing (`L264, L285-L286, L350-L351, L399-L400`)**: $\kappa = 0$ or $v = 0$ divides by `0`, and `find_RZ(..., p_out%x(1:2), p_out%x(1:2), ...)` aliases `intent(in)` with `intent(out)`.

### 1.2 `mod_gyroaverage_synchrotron_light_dist_vertices.f90`: Missing $\gamma_\parallel^2$ & Wrong $\frac{\pi^2}{12}$ Constant (`109x`–`30x` Too Small) + Peak-Ray `NaN` (`L79-L90, L246-L280, L342-L360`)
1. **Two compounding prefactor errors (`L273-L280`)**: In `properties(9) * properties(10)`, the code computes:
   $$w\,\frac{9\,|q|^5 B^3 \gamma^9 \beta^2}{256\,\pi^3 \varepsilon_0 m^3 c^2 \mathbf{\gamma_\parallel^2}} \quad \text{instead of exact} \quad w\,\frac{\mathbf{27}\,|q|^5 B^3 \gamma^9 \beta^2}{\mathbf{64\,\pi^5}\,\varepsilon_0 m^3 c^2}$$
   (verified against Bekefi 1966 Eq. (6.31) and exact total relativistic Larmor power $P_{\text{Larmor}} = \frac{q^4 B^2 \gamma^2 \beta^2 \sin^2\theta_p}{6\pi\varepsilon_0 m^2 c}$):
   - **Spurious $1/\gamma_\parallel^2 \approx \sin^2\theta_p$** double-counting $(1-\beta_\parallel\cos\mu)$ already in `fact_2` (`L89`),
   - **Wrong constant** $\frac{9}{256\pi^3}$ vs $\frac{27}{64\pi^5}$ (off by $\frac{\pi^2}{12} = 0.82247$, $-17.75\%$).
   For $\gamma = 40, B = 3\text{ T}$: $P_{\text{JOREK}}/P_{\text{Larmor}} = \mathbf{0.00920}$ (**`109×` too small**) at $\theta_p = 0.1$, $\mathbf{0.0334}$ (**`30×` too small**) at $\theta_p = 0.2$, and $\mathbf{0.190}$ (**`5.3×` too small**) at $\theta_p = 0.5$ — severely distorting pitch-angle brightness contrast by $\sin^2\theta_p$!
2. **Unclamped `cosmu`/`cospsi` drops emission peaks (`L79-L90`)**: At exact cone peak $\mu = \theta_p$, `cospsi = 1.0 + 2.22e-16` $\implies$ `sin2psi = -4.44e-16` $\implies$ `sqrt(sin2psi) = NaN`, causing `check_angles_shaded_in_emission_zone` to return `.false.` and zero out peak rays! Also `cospsi == 0` / `beta == 0` div-by-zero, spurious finite emission for $p_\perp = 0$ ($\theta_p = 0$), $90^\circ$ cone jump at banana bounce $p_\parallel = 0$, and `find_RZ` aliasing (`L342-L343`).

### 1.3 `mod_synchrotron_light_vertices.f90`: Cone-Peak `NaN` & Missing `abs(sin(theta))` (`L54-L55, L86`)
- `L54-L55`: Unclamped `costheta` (`1.0 + 2.22e-16` on aligned rays) yields `sqrt(-4.44e-16) = NaN`, rejecting on-axis peak rays.
- `L86`: `((angles(1)*real_param(1)).le.1d0).and.(angles(2).ge.0)` omits `abs(...)` on `angles(1) = sin(theta)`, accepting the **entire negative hemisphere** $\theta \in [-\pi/2, 0)$ regardless of $\gamma$!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_021`).

---

## 3. Patch Proposals

```diff
--- a/particles/postprocessors/lights/mod_full_synchrotron_light_dist_vertices.f90
+++ b/particles/postprocessors/lights/mod_full_synchrotron_light_dist_vertices.f90
@@ -106,2 +106,2 @@
-  factor_1 = ((3.d0*TWOPI*(factor_1**2))/(sqrt3*(light_properties(10)**4)*&
-  (light_properties(11)**8)*(light_properties(12)**3)))
+  factor_1 = ((3.d0*TWOPI*(factor_1**1.5d0))/(sqrt3*(light_properties(10)**4)*&
+  (light_properties(11)**7)*(light_properties(12)**3)))
--- a/particles/postprocessors/lights/mod_gyroaverage_synchrotron_light_dist_vertices.f90
+++ b/particles/postprocessors/lights/mod_gyroaverage_synchrotron_light_dist_vertices.f90
@@ -80,5 +80,6 @@
+  cosmu  = max(-1d0, min(1d0, cosmu))
   ...
+  cospsi = max(-1d0, min(1d0, cospsi))
+  sin2psi = max(0d0, 1d0 - cospsi**2)
@@ -273,8 +274,8 @@
-    light_vert%properties(9,property_id,time_id) = (2.7d1*EL_CHG*charge_r8*mhd_fields(7)*&
-    (light_vert%properties(4,property_id,time_id)**7))/(1.28d2*mass*ATOMIC_MASS_UNIT*&
-    SPEED_OF_LIGHT*((PI*(rel_fact_parallel**2))**2))
-    light_vert%properties(10,property_id,time_id) = (((light_vert%properties(5,property_id,time_id)*&
-                                mhd_fields(7)*rel_fact_parallel*light_vert%properties(4,property_id,time_id)*&
-                                ((EL_CHG*charge_r8)**2))**2)*p_in%weight)/(6d0*PI*EPS_ZERO*SPEED_OF_LIGHT*&
-                                ((mass*ATOMIC_MASS_UNIT)**2))
+    light_vert%properties(9,property_id,time_id) = (8.1d1*EL_CHG*charge_r8*mhd_fields(7)*&
+    (light_vert%properties(4,property_id,time_id)**7))/(3.2d1*mass*ATOMIC_MASS_UNIT*&
+    SPEED_OF_LIGHT*(PI**4))
+    light_vert%properties(10,property_id,time_id) = (((light_vert%properties(5,property_id,time_id)*&
+                                mhd_fields(7)*light_vert%properties(4,property_id,time_id)*&
+                                ((EL_CHG*charge_r8)**2))**2)*p_in%weight)/(6d0*PI*EPS_ZERO*SPEED_OF_LIGHT*&
+                                ((mass*ATOMIC_MASS_UNIT)**2))
--- a/particles/postprocessors/lights/mod_synchrotron_light_vertices.f90
+++ b/particles/postprocessors/lights/mod_synchrotron_light_vertices.f90
@@ -55,1 +55,1 @@
-  in_range = (costheta.ge.0d0).and.((sqrt(1d0-(costheta**2))*real_param(4)).le.1d0)
+  in_range = (costheta.ge.0d0).and.((sqrt(max(0d0,1d0-(costheta**2)))*real_param(4)).le.1d0)
@@ -86,1 +86,1 @@
-  in_range = ((angles(1)*real_param(1)).le.1d0).and.(angles(2).ge.0)
+  in_range = ((abs(angles(1))*real_param(1)).le.1d0).and.(angles(2).ge.0d0)
```
*(Update `compute_particle_from_gyroaverage_synchrotron_light:358-360` to match the removed `gamma_parallel` denominator, zero emission for $p_\perp \le 0$ / $\kappa \le 0$, and use non-aliased `R_out, Z_out` in `find_RZ`.)*
