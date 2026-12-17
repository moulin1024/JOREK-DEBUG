# PART-006: Homma Distorted-Maxwellian `sign()` Hemisphere Folding ($+95.7\%$ Heat-Flux Bias) & Takizuka–Abe Collision Non-Isotropy / $9\times$ Energy Violation

| Field | Value |
|---|---|
| **Bug ID** | `PART-006` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Silent $+48\text{–}96\%$ Ion Thermal-Force Heat-Flux Bias & $-25\%$ Large-Angle Pitch Scattering / $9\times$ Energy Jump)** |
| **Category** | Kinetic Coulomb Collisions (`particles/mod_collisions.f90`) |
| **Affected File(s)** | [particles/mod_collisions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L62-L77), [L339-L341](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L339-L341) |
| **Affected Models** | Kinetic impurity (`ics`) & binary Coulomb collision simulations (`use_kin_bg_collisions = .true.`, Homma2012/2013/2020) |
| **Trigger Conditions** | **Bug A:** Any Homma thermal-force collision run where $|\alpha(w)| > 1$ (e.g. SOL/pedestal heat flux, default `homma2020_alpha = 1.5`). **Bug B:** Large-angle Takizuka–Abe collisions ($D_u \Delta t \ge 1$, routine for high-$Z$ impurities in divertor/SOL) & $v_\perp < 10^{-14}$ with $v_3 < 0$ |
| **Git Provenance** | [`b173b5757a`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) (2025-03-05) |

---

## 1. Detailed Bug Description

### Bug A: Fortran `sign()` Translates `(2*sqrt(R) - 1) * sgn(alpha)` Into `|2*sqrt(R) - 1| * sgn(alpha)` ([mod_collisions.f90:L339-L341](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L339-L341))
```fortran
! particles/mod_collisions.f90:334, 340 (BUGGY!)
! Comment L334: (2 Sqrt[R] - 1) * Sign[alpha]
where(abs(alpha) .gt. 1.d0) cos_theta_2 = sign(2.d0*sqrt(R)-1.d0, alpha) ! BUG: Fortran sign(A,B) = |A|*sgn(B)!
```

### Bug B: Takizuka–Abe Non-Isotropic Large-Angle Scattering & Energy Violation at $v_\perp \approx 0$ ([mod_collisions.f90:L62-L77](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L62-L77))
```fortran
! particles/mod_collisions.f90:62-77 (BUGGY on L65 and L77!)
if (Du * dt .lt. 1d0) then
  xi = boxmueller_transform(u(1:2))*sqrt(Du*dt)
else
  xi = tan(u(1) * PI/2.d0)       ! BUG 1: uniform in Theta (not cos Theta!) -> -25% E[sin^2 Theta]!
endif
...
if (nvp .lt. 1d-14) then
  delta_v = [nv*sin_theta*cos_phi, nv*sin_theta*sin_phi, -nv*one_minus_cos_theta] ! BUG 2: -nv instead of -v(3)!
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Homma Distorted-Maxwellian Hemisphere Folding (Bug A)
For $|\alpha| > 1$, Homma & Hatayama (JCP 2012 Sec. 4.2.4) clip $|\alpha| \to 1$, giving $p(\mu) = \frac{1 + \text{sgn}(\alpha)\mu}{2}$ on $\mu \in [-1, 1]$ with inverse CDF $\mu = (2\sqrt{R} - 1)\,\text{sgn}(\alpha)$ and $\mathbb{E}[\mu \mid |\alpha| > 1] = \frac{1}{3}\,\text{sgn}(\alpha)$.
Because Fortran `sign(A, B)` returns $|A|\,\text{sgn}(B)$, the 25% of draws with $R \in [0, 0.25)$ ($2\sqrt{R} - 1 < 0$) are folded into the forward hemisphere:
$$\mathbb{E}\big[|2\sqrt{R} - 1|\big] = \int_0^{1/4}(1 - 2\sqrt{R})\,dR + \int_{1/4}^1(2\sqrt{R} - 1)\,dR = \frac{1}{12} + \frac{5}{12} = \mathbf{\frac{1}{2}} \neq \frac{1}{3} \quad (\mathbf{+50\%}\text{ mean bias on clipped draws!}).$$
For $\hat{q} = |A\mathbf{q}| \in \{0.5, 1.0, 1.5\}$, this inflates the sampled heat flux $\langle \frac{1}{2} w^2 w_\parallel\rangle$ by **$+47.6\%$**, **$+95.7\%$**, and **$+78.6\%$** respectively **relative to Homma's intended clipped distribution** ($q_{\text{clip}} = 0.232, 0.183, 0.126$, rather than unclipped Chapman–Enskog $\hat{q}$), and zeroes the opposite hemisphere completely for the $62.6\%$ of draws hitting $|\alpha| > 1$ at $\hat{q} = 1.5$, directly corrupting the ion thermal force and impurity friction balance!

### 2.2 Takizuka–Abe Non-Isotropy & $9\times$ Energy Jump (Bug B)
1. When $D_u \Delta t \ge 1$, Takizuka & Abe (1977) require isotropic $\cos\Theta \sim U(-1, 1)$ ($\mathbb{E}[\cos^2\Theta] = 1/3$, $\mathbb{E}[\sin^2\Theta] = 2/3$). Setting $\xi = \tan(\pi u/2)$ produces $\Theta = \pi u \sim U(0, \pi)$:
   $$\mathbb{E}[\cos^2\Theta] = \frac{1}{2} \; (\mathbf{+50\%}), \qquad \mathbb{E}[\sin^2\Theta] = \frac{1}{2} \; (\mathbf{-25\%}\text{ pitch-angle scattering!}).$$
   For $\text{W}^{10+}$ in a $10\,\text{eV}, 10^{20}\,\text{m}^{-3}$ divertor plasma, $D_u \Delta t \ge 1$ triggers for any $\Delta t \ge 3.4\,\text{ns}$!
2. When $v_\perp < 10^{-14}$ and $v_3 = -|\mathbf{v}| < 0$, exact elastic rotation needs $\Delta v_3 = -v_3(1-\cos\Theta) = +|\mathbf{v}|(1-\cos\Theta)$. Using `-nv` gives $v_3' = -v(2-\cos\Theta)$, so $|\mathbf{v}'|^2 = v^2(5 - 4\cos\Theta) \in [v^2, \mathbf{9 v^2}]$ (**up to $9\times$ kinetic energy creation**!). *(Note: in continuous 3D thermal sampling the measure of $v_\perp < 10^{-14}$ is $\sim 10^{-36}$, so this branch mainly triggers in 1D/aligned beam or unit-test configurations.)*

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_006`).

---

## 4. Fix Proposal

```diff
--- a/particles/mod_collisions.f90
+++ b/particles/mod_collisions.f90
@@ -62,15 +62,18 @@
   if (Du * dt .lt. 1d0) then
     xi = boxmueller_transform(u(1:2))*sqrt(Du*dt)
+    sin_theta = 2.d0*xi(1)/(1.d0+xi(1)**2)
+    one_minus_cos_theta = 2.d0*xi(1)**2/(1.d0+xi(1)**2)
   else
-    xi = tan(u(1) * PI/2.d0)
+    one_minus_cos_theta = 2.d0*u(1)
+    sin_theta = 2.d0*sqrt(u(1)*(1.d0 - u(1)))
   endif
-  sin_theta = 2.d0*xi(1)/(1.d0+xi(1)**2)
-  one_minus_cos_theta = 2.d0*xi(1)**2/(1.d0+xi(1)**2)
   ...
   if (nvp .lt. 1d-14) then
-    delta_v = [nv*sin_theta*cos_phi, nv*sin_theta*sin_phi, -nv*one_minus_cos_theta]
+    delta_v = [nv*sin_theta*cos_phi, nv*sin_theta*sin_phi, -v(3)*one_minus_cos_theta]
@@ -337,5 +340,5 @@
-  where(abs(alpha) .gt. 1.d0) cos_theta_2 = sign(2.d0*sqrt(R)-1.d0,alpha)
+  where(abs(alpha) .gt. 1.d0) cos_theta_2 = (2.d0*sqrt(R) - 1.d0) * sign(1.d0, alpha)
```
