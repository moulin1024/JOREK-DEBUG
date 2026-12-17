# RMHD-012: Mach-1 Sheath BC $E\times B$ Correction Has Dimensionally Wrong `/ Btot` (All Reduced-MHD Models)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-012` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Medium–High — Tier 2 (Dimensionally Wrong Boundary Condition for Non-Dirichlet $u$)** |
| **Category** | Reduced-MHD Boundary Conditions (`mod_boundary_conditions.f90`) |
| **Affected File(s)** | [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_conditions.f90#L540-L543), [L557-L558](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_conditions.f90#L557-L558); [models/model303/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_boundary_conditions.f90#L511-L514); [models/model500/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model500/mod_boundary_conditions.f90) (plus `model305`, `model401`, `model501`, `model502`) |
| **Affected Models** | **All reduced-MHD models** |
| **Trigger Conditions** | Pointwise Mach-1 BC (`mach_one_bnd_integral = .false.`, `bcs(i)%mach1 = .true.`) AND non-uniform stream function $u$ along the target ($u_b \neq 0$, e.g., sheath-potential or floating $u$ BC; masked when `bcs(i)%dirichlet%u = .true.` sets $u \equiv 0 \Rightarrow u_b = 0$) |
| **Git Provenance** | `c2618c1573` (2022-10-23 in `model600`; inherited from legacy `model303`/`model500`) |

---

## 1. Detailed Bug Description

In [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_conditions.f90#L540-L543), the pointwise Bohm–Chodura Mach-1 boundary condition (including the $E\times B$ normal drift correction) is coded as:

```fortran
! models/model600/mod_boundary_conditions.f90:540-543 (BUGGY: spurious `/ Btot` on U0_b/ps0_b!)
Mach1BC   = - Vpar0 + direction / Btot * factor * cs0 + factor / Btot * BigR**2 * U0_b/ps0_b
Mach1BC_v = - 1.0
Mach1BC_T =         + direction / Btot * factor * cs0_T
Mach1BC_u =                                           + factor / Btot * BigR**2 * element_size_0/ps0_b
```
(and identically in `dMach1BC` / `dMach1BC_ubb` at [L557-L558](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_conditions.f90#L557-L558)).

---

## 2. Mathematical Derivation & Proof

In JOREK reduced-MHD ([docs/physics/base_fluid_models/RMHD/rmhd_model.md:L71](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/docs/physics/base_fluid_models/RMHD/rmhd_model.md#L71)):
$$\mathbf{B}_{\text{pol}} = +\frac{1}{R}(\psi_Z \hat{R} - \psi_R \hat{Z}), \qquad \mathbf{v}_{E\times B} = -R(u_Z \hat{R} - u_R \hat{Z}), \qquad \mathbf{v} = \mathbf{v}_{E\times B} + v_\parallel \mathbf{B}.$$

Along a boundary curve parameterized by boundary coordinate $b$ with tangent $\mathbf{t} = (R_b, Z_b)/dl$ and outward unit normal $\mathbf{n} = \pm (-Z_b, R_b)/dl$:
- $(\psi_Z, -\psi_R)\cdot(-Z_b, R_b) = -(\psi_R R_b + \psi_Z Z_b) = -\psi_b$,
- $(u_Z, -u_R)\cdot(-Z_b, R_b) = -(u_R R_b + u_Z Z_b) = -u_b$.

Therefore:
$$\mathbf{B}_{\text{pol}}\cdot\mathbf{n} = \frac{1}{R}\left(\mp\frac{\psi_b}{dl}\right), \qquad \mathbf{v}_{E\times B}\cdot\mathbf{n} = -R\left(\mp\frac{u_b}{dl}\right) = -R^2 \frac{u_b}{\psi_b} (\mathbf{B}_{\text{pol}}\cdot\mathbf{n}).$$

The total normal velocity entering the sheath is:
$$\mathbf{v}\cdot\mathbf{n} = \left(v_\parallel - R^2\frac{u_b}{\psi_b}\right)(\mathbf{B}_{\text{pol}}\cdot\mathbf{n}).$$

Enforcing the Bohm–Chodura sonic outflow condition $\mathbf{v}\cdot\mathbf{n} = c_s |\hat{\mathbf{b}}\cdot\mathbf{n}| = \text{direction}\cdot\frac{c_s}{B}(\mathbf{B}_{\text{pol}}\cdot\mathbf{n})$ (where $\text{direction} = \text{sign}(\mathbf{B}\cdot\mathbf{n})$) and dividing both sides by $\mathbf{B}_{\text{pol}}\cdot\mathbf{n}$ yields:
$$v_\parallel - R^2\frac{u_b}{\psi_b} = \frac{\text{direction}}{B}\, c_s \quad\Longrightarrow\quad v_\parallel = \frac{\text{direction}}{B}\, c_s + R^2\frac{u_b}{\psi_b}!!$$

### Dimensional Check
- $[v_\parallel] = [\text{velocity}/B]$.
- $[\text{direction}\cdot c_s / B] = [\text{velocity}/B]$.
- $[R^2 u_b / \psi_b] = [R^2 u / \psi] = [(R u) / (\psi / R)] = [v_{E\times B} / B_{\text{pol}}] = [\text{velocity}/B]$.
- **Code's term `[R^2 u_b / (B * psi_b)]` has dimensions `[\text{velocity} / B^2]` — dimensionally inconsistent and off by a factor of $B$** (e.g., $2.5\times\text{–}6\times$ too small in tokamaks)!

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_012`).
2. Set `bcs(i)%dirichlet%u = .false.` with a prescribed target potential gradient $u_b \neq 0$ at $B = 5\,\text{T}$: the resulting total normal velocity $\mathbf{v}\cdot\mathbf{n}$ misses $c_s |\hat{\mathbf{b}}\cdot\mathbf{n}|$ by $\left(1 - \frac{1}{B}\right)\mathbf{v}_{E\times B}\cdot\mathbf{n}$ ($80\%$ error on the $E\times B$ drift compensation at $5\,\text{T}$!).

---

## 4. Impact Analysis

- **Unaffected:** Standard simulations with grounded targets (`bcs(i)%dirichlet%u = .true.`, $u = 0 \Rightarrow u_b = 0$).
- **Affected:** Any reduced-MHD divertor/sheath-potential study where $\Phi = F_0 u$ varies along the divertor target (e.g., biased targets or self-consistent sheath potential $u \sim 3 T_e / (e F_0)$ driving poloidal $E\times B$ drifts into/out of the target).

---

## 5. Fix Proposal

Remove `/ Btot` from the $E\times B$ term in `Mach1BC`, `Mach1BC_u`, `dMach1BC`, and `dMach1BC_ubb` across all reduced-MHD `mod_boundary_conditions.f90` files:

```diff
--- a/models/model600/mod_boundary_conditions.f90
+++ b/models/model600/mod_boundary_conditions.f90
@@ -537,10 +537,10 @@
-          Mach1BC     = - Vpar0   + direction / Btot * factor  * cs0               + factor / Btot * BigR**2 * U0_b/ps0_b 
+          Mach1BC     = - Vpar0   + direction / Btot * factor  * cs0               + factor * BigR**2 * U0_b/ps0_b
           Mach1BC_v   = - 1.0
           Mach1BC_T   =           + direction / Btot * factor  * cs0_T 
-          Mach1BC_u   =                                                            + factor / Btot * BigR**2 * element_size_0/ps0_b 
+          Mach1BC_u   =                                                            + factor * BigR**2 * element_size_0/ps0_b
@@ -554,8 +554,8 @@
           if (n_order .ge. 5) then
-            dMach1BC     = dMach1BC + factor / Btot * BigR**2 * U0_bb/ps0_b
-            dMach1BC_ubb = + factor / Btot * BigR**2 * element_size_3/ps0_b
+            dMach1BC     = dMach1BC + factor * BigR**2 * U0_bb/ps0_b
+            dMach1BC_ubb = + factor * BigR**2 * element_size_3/ps0_b
```
*(Note: for exact consistency on `dMach1BC`, note that $d/db(R^2 u_b/\psi_b)$ also involves $R_b$ and $\psi_{bb}$ if $n_{\text{order}} \ge 5$, and `U0_b` should be multiplied by `1.d0` rather than `factor` if pure $E\times B$ normal flow is to be canceled even at grazing angles.)*
