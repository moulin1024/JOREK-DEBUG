# RMHD-010: Inward Pinch Advection in `var_vpar` Omits `* BB2` (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-010` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — Tier 2 (Dimensionally Wrong; Off by $B^2 \sim 4\text{–}36\times$)** |
| **Category** | Reduced-MHD Core PDE RHS (`var_vpar`) + Jacobian |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1766-L1770) (+ Jacobians [L3007-L3008](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3007-L3008), [L3143-L3144](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3143-L3144)) |
| **Affected Models** | `model600` ONLY |
| **Trigger Conditions** | **Opt-in:** `with_vpar = .true.` and non-zero inward particle pinch (`V_prof_pinch /= 0`, defaults to `0`) |
| **Git Provenance** | [`7c9342e9f8`](https://github.com/iterorganization/JOREK/commit/7c9342e9f84c2e2ff751779b74efcf3848a066bf) (2026-03-09, *"first go at adding V_pinch to momentum equation too"*) |

---

## 1. Detailed Bug Description

In `model600`, an inward radial density pinch $\mathbf{v}_{\text{pinch}} = -V_{\text{pinch}}\frac{\nabla\psi}{|\nabla\psi|}$ is added to `var_rho` ([L1687](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1687)) and coupled to `var_vpar` at [L1766-L1770](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1766-L1770):

```fortran
! models/model600/mod_elt_matrix_fft.f90:1766-1770 (BUGGY: missing * BB2!)
! --- Inward pinch: advection of v_par by V_pinch = -V_prof_pinch * ∇ψ/|∇ψ|
!     Adds ρ V_pinch · ∇v_par to the v_par equation (momentum-conserving coupling to density pinch)
rhs_ij(var_vpar) = rhs_ij(var_vpar) &
                   + V_prof_pinch / sqrt(psi_grad2) * (ps0_x * vpar0_x + ps0_y * vpar0_y) &
                           * r0 * v * BigR * xjac * tstep * factor(var_vpar,13)
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Dimensional Analysis
In JOREK reduced-MHD, the physical parallel velocity is $\mathbf{v}_\parallel = v_\parallel \mathbf{B}$, so `[vpar0] = [velocity] / [B]`.
Every term in the projected parallel momentum equation $\mathbf{B}\cdot(\rho\partial_t(v_\parallel\mathbf{B}) + \dots)$ has units of $[\mathbf{B}\cdot\text{force density}] = [\rho \cdot v^2 / L \cdot B] = [\rho \cdot \texttt{vpar} \cdot B^2 \cdot v / L]$ (e.g., `L1706, L1709-1711, L1722-1725, L1741-1742, L1747` all carry `* BB2`).

Adding $-\rho (\mathbf{v}_{\text{pinch}}\cdot\nabla)(v_\parallel \mathbf{B})$ to the momentum equation and dotting with $\mathbf{B}$ gives:
$$-\mathbf{B}\cdot\left[\rho (\mathbf{v}_{\text{pinch}}\cdot\nabla)(v_\parallel \mathbf{B})\right] = -\rho B^2 (\mathbf{v}_{\text{pinch}}\cdot\nabla v_\parallel) - \frac{1}{2}\rho v_\parallel (\mathbf{v}_{\text{pinch}}\cdot\nabla B^2).$$
Even neglecting the $\nabla B^2$ metric term, the leading advection term $-\rho B^2 (\mathbf{v}_{\text{pinch}}\cdot\nabla v_\parallel)$ multiplied by $v\, R\, x_{\text{jac}}$ is:
$$+v\,\rho\, \mathbf{\texttt{BB2}}\, \frac{V_{\text{pinch}}}{|\nabla\psi|} (\nabla\psi\cdot\nabla v_\parallel)\, R\, x_{\text{jac}}.$$

Because `L1768-L1770` omits `* BB2`, its units are $[\rho \cdot v \cdot \texttt{vpar} / L] = [\text{required units} / B^2]$ — **dimensionally wrong** and off by $1/B^2$!
- At $B = 2.5\,\text{T}$ (AUG): **$6.25\times$ too small**.
- At $B = 5.3\,\text{T}$ (ITER): **$28.1\times$ too small**.

### 2.2 Subtle Interaction with Conservative Mode (`fact_conservative_u = 1`)
Notice also what happens in conservative form (`fact_conservative_u = 1`): `var_rho` adds $-\nabla\cdot(\rho\mathbf{v}_{\text{pinch}})$ to $\partial_t\rho$, so the conservative LHS $\partial_t(\rho v_\parallel) B^2 = \rho B^2 \partial_t v_\parallel + v_\parallel B^2 \partial_t\rho$ gets an uncompensated $+v_\parallel B^2 (-\nabla\cdot(\rho\mathbf{v}_{\text{pinch}}))$ unless the **conservative** pinch flux $-\nabla\cdot(\rho v_\parallel \mathbf{v}_{\text{pinch}}) B^2$ (integrated by parts just like `var_rho` [L1687](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1687)!) is added to `var_vpar`!
- In conservative form (`fact_conservative_u = 1`), adding $-\nabla\cdot(\rho v_\parallel \mathbf{v}_{\text{pinch}}) B^2$:
  - Weak form (holding $B^2$ outside or inside): `- V_prof_pinch / sqrt(psi_grad2) * (v_x * ps0_x + v_y * ps0_y) * r0 * vpar0 * BB2 * BigR * xjac * tstep`
  - Conserves the pinch flux contribution to $\int \rho v_\parallel B^2 dV$ identically (test function $v = 1 \implies \nabla v = 0$; total momentum conservation also depends on the inertia convention in `RMHD-004`).
- In non-conservative form (`fact_conservative_u = 0`), adding $-\rho B^2 \mathbf{v}_{\text{pinch}}\cdot\nabla v_\parallel$ requires `* BB2`!

*(Also note the Jacobian sign at [L3007](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3007) and [L3143](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3143): `amat` must have the **negative** of $\partial(\text{rhs})/\partial x$, i.e. **`- V_prof_pinch`** instead of **`+ V_prof_pinch`** — both `L3007` and `L3143` have the **wrong sign** `+` on top of missing `* BB2`!)*

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_010`).
2. In `model600`, prescribe a uniform $V_{\text{pinch}} > 0$ and a radial profile $v_\parallel(\psi)$ with zero viscosity and $B = 5\,\text{T}$: the measured radial advection velocity of $v_\parallel(\psi)$ is $V_{\text{pinch}} / 25$ instead of $V_{\text{pinch}}$, AND Newton convergence slows/diverges because `amat(var_vpar, var_rho/vpar)` (`L3007`, `L3143`) has the opposite sign!

---

## 4. Impact Analysis

- **Affected studies:** Brand-new feature merged 2026-03-09 (`7c9342e9f8`); affects any future `model600` run using radial density pinch `V_pinch` with parallel flows (`with_vpar = .true.`).

---

## 5. Fix Proposal

Add `* BB2` to `L1769-L1770` (or, for exact momentum conservation when `fact_conservative_u = 1`, use the conservative flux form matching `var_rho`), and fix both `* BB2` and the inverted Jacobian signs at `L3007` and `L3143`:

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -1766,11 +1766,16 @@
-              ! --- Inward pinch: advection of v_par by V_pinch = -V_prof_pinch * ∇ψ/|∇ψ|
-              !     Adds ρ V_pinch · ∇v_par to the v_par equation (momentum-conserving coupling to density pinch)
-              rhs_ij(var_vpar) = rhs_ij(var_vpar) &
-                                 + V_prof_pinch / sqrt(psi_grad2) * (ps0_x * vpar0_x + ps0_y * vpar0_y) &
-                                         * r0 * v * BigR * xjac * tstep * factor(var_vpar,13)
+              ! --- Inward pinch: -∇·(ρ v_par V_pinch) B^2 in conservative form, or -ρ B^2 V_pinch·∇v_par in non-conservative form
+              rhs_ij(var_vpar) = rhs_ij(var_vpar) &
+                                 - fact_conservative_u * V_prof_pinch / sqrt(psi_grad2) * (v_x * ps0_x + v_y * ps0_y) &
+                                         * r0 * vpar0 * BB2 * BigR * xjac * tstep * factor(var_vpar,13) &
+                                 + (1.d0 - fact_conservative_u) * V_prof_pinch / sqrt(psi_grad2) * (ps0_x * vpar0_x + ps0_y * vpar0_y) &
+                                         * r0 * v * BB2 * BigR * xjac * tstep * factor(var_vpar,13)
```
And update `amat(var_vpar, var_rho)` (`L3007`) and `amat(var_vpar, var_vpar)` (`L3143`) with the exact negated derivatives (`+ fact_conservative_u * ... - (1.d0 - fact_conservative_u) * ...`, including `* BB2`).
