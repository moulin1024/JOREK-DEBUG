# RMHD-012: Mach-1 Sheath BC $E\times B$ Correction Has Dimensionally Wrong `/ Btot` (Eight Reduced-MHD Models)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-012` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2 (Dimensionally Wrong Boundary Condition; Zero Unless $u_b \neq 0$ on the Target, i.e. Opt-In `tauIC /= 0` Under the Default Dirichlet $u$; About a Few % in the Target Mach Number)** |
| **Category** | Reduced-MHD Boundary Conditions (`mod_boundary_conditions.f90`) |
| **Affected File(s)** | [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L540-L543), [L557-L558](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L557-L558); [models/model303/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L511-L514); [models/model500/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_boundary_conditions.f90) (plus `model305`, `model306`, `model307`, `model401`, `model502`; **`model501` is NOT affected** — `model501:L415` retains the exact form) |
| **Affected Models** | `model303`, `model305`, `model306`, `model307`, `model401`, `model500`, `model502`, `model600` (`model501` and `model333` use the correct form; `model199`, `model180`, `model183` and the `7xx` models have no such term) |
| **Trigger Conditions** | Pointwise Mach-1 BC (`mach_one_bnd_integral = .false.`, `bcs(i)%mach1 = .true.`) whenever $u_b \neq 0$ along the target — i.e. the default Dirichlet-$u$ BC combined with opt-in `tauIC /= 0` (default `0`, `preset_parameters.f90` L525) (since [initial_conditions.f90:L160-L163](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initial_conditions.f90#L160-L163) initializes $u = -\tau_{IC}\,p$, so Dirichlet $u$ freezes $u_b \neq 0$ wherever $p'(\psi) \neq 0$ on targets!), or `bcs(i)%dirichlet%u = .false.` (no regression test or doc uses that; `U_sheath` exists only in the unaffected `model333`). The pointwise form is the default on X-point targets (`mach_one_bnd_integral = .false.`, `with_vpar = .true.` in `model600`). Regression tests that reach it with $u_b \neq 0$: `inxflow_600_vpar_T_all`, `inxflow_600_vpar_TiTe_all(_famil)` and `inxflow_600_n_order_5` ($\tau_{IC} = 10^{-3}$, $F_0 = 3$, so $B \approx 1\,\text{T}$ where the error nearly vanishes), and `rmp_single_303` ($B \approx 3\,\text{T}$). The SPI regression tests run with `tauIC = 0`, where the term is exactly zero. |
| **Git Provenance** | [`57da210e4`](https://github.com/iterorganization/JOREK/commit/57da210e4b49a0c0abbdb862160eeab81a56f5da) (2020-09-08, `model500`, *"add smoothing of Vpar…"*) put `/Btot` around the $E\times B$ term in the `t`-side branch only; on `develop` by 2020-09-26. [`bca152903`](https://github.com/iterorganization/JOREK/commit/bca152903d4e443e04839cf803fa80eee8717d40) (2020-09-24) merged the `s`/`t` branches and so applied it at every boundary node; copied to `model303` by [`ddbb2c765`](https://github.com/iterorganization/JOREK/commit/ddbb2c765f3bd6c0abf0c499ef284faf2beb740a) (2020-09-24). The Jacobian `/Btot` came later: [`7b8977205`](https://github.com/iterorganization/JOREK/commit/7b8977205eef0bceeb9f9b6f35c27c8f4e5e505c) (2021-02-17, `model303`/`model401`) and [`305054f3b`](https://github.com/iterorganization/JOREK/commit/305054f3b0e2c23e0064f87b727ca86a050bda6a) (2021-02-18, `model500`). `model600` has had it since its creation [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23); [`c2618c157`](https://github.com/iterorganization/JOREK/commit/c2618c1573d9d8c234381463ce6b62eaedd75e54) (2022-10-23) only reformatted it into the `Mach1BC_*` form. |

---

## 1. Detailed Bug Description

In [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L540-L543), the pointwise Bohm–Chodura Mach-1 boundary condition (including the $E\times B$ normal drift correction) is coded as:

```fortran
! models/model600/mod_boundary_conditions.f90:540-543 (BUGGY: spurious `/ Btot` on U0_b/ps0_b!)
Mach1BC   = - Vpar0 + direction / Btot * factor * cs0 + factor / Btot * BigR**2 * U0_b/ps0_b
Mach1BC_v = - 1.0
Mach1BC_T =         + direction / Btot * factor * cs0_T
Mach1BC_u =                                           + factor / Btot * BigR**2 * element_size_0/ps0_b
```
(and identically in `dMach1BC` / `dMach1BC_ubb` at [L557-L558](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L557-L558)).

---

## 2. Mathematical Derivation & Proof

In JOREK reduced-MHD ([docs/physics/base_fluid_models/RMHD/rmhd_model.md:L71](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/base_fluid_models/RMHD/rmhd_model.md#L71)):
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
- **Code's term `[R^2 u_b / (B * psi_b)]` has dimensions `[\text{velocity} / B^2]` — dimensionally inconsistent and off by a factor of $B$** (too small by a factor of $B$ in tesla, about $8\times$ at the ITER inner target; too large where $B < 1\,\text{T}$, e.g. MAST-U)!

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_012`).
2. Set `bcs(i)%dirichlet%u = .false.` with a prescribed target potential gradient $u_b \neq 0$ at $B = 5\,\text{T}$: the resulting total normal velocity $\mathbf{v}\cdot\mathbf{n}$ misses $c_s |\hat{\mathbf{b}}\cdot\mathbf{n}|$ by $\left(1 - \frac{1}{B}\right)\mathbf{v}_{E\times B}\cdot\mathbf{n}$ ($80\%$ error on the $E\times B$ drift compensation at $5\,\text{T}$!).

---

## 4. Impact Analysis

- **Unaffected:** Pure MHD runs with `tauIC = 0` and grounded targets (`bcs(i)%dirichlet%u = .true.`, initial $u \equiv 0 \Rightarrow u_b = 0$).
- **Affected:** Both (a) **default Dirichlet-`u` diamagnetic runs (`tauIC /= 0`)** where $u$ is initialized to $-\tau_{IC}\,p$ (`initial_conditions.f90:160-163`) and $p$ varies across targets, and (b) runs with `bcs(i)%dirichlet%u = .false.` where $u$ varies along the target.
- **Size (estimate, not simulated):** the error in the imposed $v_\parallel$, relative to $c_s/B$, is $(1 - 1/B)\,M_E$ with $M_E = \mathbf{v}_E\cdot\mathbf{n}/(c_s\,\hat{\mathbf{b}}\cdot\mathbf{n})$. In the `tauIC`/Dirichlet case $M_E \approx (n/n_0)(\rho_s/L_p)(B/B_{\text{pol}}) \sim 0.02\text{–}0.1$ near an ITER-like separatrix, independent of the grazing angle, i.e. a few % in the target Mach number. The `inxflow_600` regression tests run at $B \approx 1\,\text{T}$, so they cannot catch it. The 600 family also omits the ion-diamagnetic term that `model333` includes, so an $E\times B$-only correction is incomplete when `tauIC /= 0`.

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
