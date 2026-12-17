# PART-002: Kinetic Neutral VHS Elastic Scattering Missing `sqrt()` (`+33.3%` Momentum-Transfer Bias)

| Field | Value |
|---|---|
| **Bug ID** | `PART-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — Tier 1 (Silent Converged-Physics Transport Bias)** |
| **Category** | Kinetic Neutral–Neutral Collisions (`particles/`) |
| **Affected File(s)** | [particles/mod_neutral_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L395) (also secondary typo at [L721](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L721)) |
| **Trigger Conditions** | Kinetic neutral simulations with neutral–neutral elastic collisions enabled |
| **Git Provenance** | [`96b763947`](https://github.com/iterorganization/JOREK/commit/96b76394746d90e88cb2591e2d0c0495e13a08ca) (**2024-12-16**, already had `PI - 2*asin(RN(2))`); [`24e5d8aef`](https://github.com/iterorganization/JOREK/commit/24e5d8aef12d31b03191cf9deda1a802c95d577f) (2025-05-27) only renamed `RN(2)` to `RN(4)` |

---

## 1. Detailed Bug Description

In [particles/mod_neutral_collision.f90:L395](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L395), the Variable Hard Sphere (VHS) center-of-mass polar deflection angle $\Theta \in [0, \pi]$ is sampled from uniform random number $U = \texttt{RN(4)} \in [0, 1]$ as:

```fortran
! particles/mod_neutral_collision.f90:395-396 (BUGGY: missing sqrt!)
Theta = PI - 2*asin(RN(4))
alpha = TWOPI*RN(5)
```

*(Also at [L721](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L721): checks `abs(dp(1))` three times instead of `dp(1), dp(2), dp(3)` in a momentum-conservation diagnostic check.)*

---

## 2. Mathematical Derivation & Proof

### 2.1 Exact VHS Isotropic Scattering Distribution
In Bird's Variable Hard Sphere (VHS) model, scattering in the center-of-mass frame is **isotropic** in solid angle:
$$p(\cos\Theta) = \frac{1}{2} \quad \text{on } \cos\Theta \in [-1, 1] \quad\Longleftrightarrow\quad p(\Theta) = \frac{1}{2}\sin\Theta \quad \text{on } \Theta \in [0, \pi].$$

Using the standard impact-parameter relation $b/d = \cos(\Theta/2) = \sin\!\left(\frac{\pi - \Theta}{2}\right)$:
- Because the geometric cross-sectional area element is $d\sigma = 2\pi b\,db \propto d(b^2)$, the uniform random variable $U \sim \text{Uniform}(0,1)$ represents **$(b/d)^2$**, NOT $b/d$!
- Therefore:
  $$\cos\!\left(\frac{\Theta}{2}\right) = \sqrt{U} \quad\Longrightarrow\quad \Theta = 2\arccos(\sqrt{U}) = \pi - 2\arcsin(\sqrt{U}) \quad\Longleftrightarrow\quad \cos\Theta = 2U - 1.$$
- Check exact VHS moments:
  $$\mathbb{E}[\cos\Theta] = 0, \qquad \sigma_M = \sigma_{\text{tot}}\,\mathbb{E}[1 - \cos\Theta] = \sigma_{\text{tot}}, \qquad \sigma_\mu = \sigma_{\text{tot}}\,\mathbb{E}[\sin^2\Theta] = \frac{2}{3}\sigma_{\text{tot}}.$$

### 2.2 Exact Moments of the Buggy Formula $\Theta = \pi - 2\arcsin(U)$
With $\Theta = \pi - 2\arcsin(U)$ where $U \sim \text{Uniform}(0, 1)$:
$$\cos\Theta = -\cos(2\arcsin U) = -(1 - 2\sin^2(\arcsin U)) = 2 U^2 - 1.$$
Computing the exact moments analytically:
1. **Mean cosine (forward/backward asymmetry):**
   $$\mathbb{E}[\cos\Theta]_{\text{bug}} = \int_0^1 (2 U^2 - 1)\,dU = \frac{2}{3} - 1 = \mathbf{-\frac{1}{3}} \neq 0!$$
   Scattering is strongly biased **backward**!
2. **Momentum-transfer (diffusion) cross section $\sigma_M = \sigma_{\text{tot}}\,\mathbb{E}[1 - \cos\Theta]$:**
   $$\frac{\sigma_{M,\text{bug}}}{\sigma_{M,\text{exact}}} = 1 - \left(-\frac{1}{3}\right) = \mathbf{\frac{4}{3} = +33.33\%}!!$$
3. **Viscosity cross section $\sigma_\mu = \sigma_{\text{tot}}\,\mathbb{E}[1 - \cos^2\Theta]$:**
   $$\mathbb{E}[\cos^2\Theta]_{\text{bug}} = \int_0^1 (4 U^4 - 4 U^2 + 1)\,dU = \frac{4}{5} - \frac{4}{3} + 1 = \frac{7}{15},$$
   $$\mathbb{E}[\sin^2\Theta]_{\text{bug}} = 1 - \frac{7}{15} = \frac{8}{15} \quad\Longrightarrow\quad \frac{\sigma_{\mu,\text{bug}}}{\sigma_{\mu,\text{exact}}} = \frac{8/15}{2/3} = \mathbf{\frac{4}{5} = -20.0\%}!!$$

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_part_002`).
2. Sample $10^6$ values of `Theta = PI - 2*asin(U)` vs `Theta = PI - 2*asin(sqrt(U))`: the buggy formula yields $\langle\cos\Theta\rangle = -0.3333$, $\langle 1 - \cos\Theta\rangle = 1.3333$ ($+33.3\%$), and $\langle\sin^2\Theta\rangle = 0.5333$ ($-20.0\%$).

---

## 4. Impact Analysis

- **Physical consequences:** Systematic **$-25\%$ underestimate of neutral self-diffusion** ($D_{nn} \propto 1/\sigma_M = 3/4$) and **$+25\%$ overestimate of neutral viscosity** ($\eta_{nn} \propto 1/\sigma_\mu = 5/4$) in dense divertor / detachment neutral clouds where neutral–neutral collisions govern neutral trapping and pressure balance.
- **Potentially affected publications (`Dec 2024–2026` — introduced 2024-12-16 in `96b763947`):**
  - D. Maris et al. (2026), *"JOREK transient detachment simulations with kinetic neutral collisions: initial results for ASDEX Upgrade"*.
  - M. Hoelzl et al., *Nucl. Fusion* (2026) (kinetic neutral collision sections).
  - Older 2019–2024 neutral studies (van Vugt 2019, Korving 2023/2024) are **unaffected**.

---

## 5. Fix Proposal

```diff
--- a/particles/mod_neutral_collision.f90
+++ b/particles/mod_neutral_collision.f90
@@ -392,7 +392,7 @@
                 E_i = w1*m1*dot_product(v1i,v1i) + w2*m2*dot_product(v2i,v2i)
 
-                Theta = PI - 2*asin(RN(4))
+                Theta = acos(2.d0*RN(4) - 1.d0)  ! Equivalent to PI - 2*asin(sqrt(RN(4))), avoids sqrt+asin
                 alpha = TWOPI*RN(5)
```
*(Also fix `L721` to check `abs(dp(1)), abs(dp(2)), abs(dp(3))`.)*
