# RMHD-004: Parallel Inertia Drops $B_{\text{pol}}^2$ (`F0**2 / BigR` vs. `BB2 * BigR`) in `var_vpar` Time Derivatives (All Reduced-MHD Models)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-004` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Medium — Tier 2 (Known Shared RMHD Approximation; Broken Conservative-Form Cancellation in `model600`)** |
| **Category** | Reduced-MHD Core PDE LHS/RHS (`var_vpar`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1715-L1726), [L2980](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2980), [L3086](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L3086); [models/model303/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_elt_matrix_fft.f90#L988-L989), [L1734](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_elt_matrix_fft.f90#L1734); [models/model500/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model500/mod_elt_matrix_fft.f90#L1104-L1105), [L1955](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model500/mod_elt_matrix_fft.f90#L1955) (plus `model305`, `model306`, `model307`, `model401`, `model501`, `model502`) |
| **Affected Models** | **All reduced-MHD models with `v_par`** (`model303`, `model305`, `model306`, `model307`, `model401`, `model500`, `model501`, `model502`, `model600`); broken conservative cancellation specifically in `model600` (`fact_conservative_u = 1.d0`) |
| **Trigger Conditions** | Unconditional whenever `with_vpar = .true.`; genuinely broken continuity cancellation occurs in conservative `model600` (`tauIC = 0`, default `fact_conservative_u = 1.d0`) |
| **Git Provenance** | Long-standing shared reduced-MHD $\mathcal{O}(B_{\text{pol}}^2/B^2)$ convention (already documented as **Finding 6** in [util/equation_codegen/JOREK_FINDINGS.md](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/util/equation_codegen/JOREK_FINDINGS.md#L244-L280)), which breaks continuity cancellation when combined with conservative `fact_conservative_u = 1.d0` in `model600` |

---

## 1. Detailed Bug Description

In all reduced-MHD JOREK models, the parallel momentum equation is obtained by projecting $\frac{\partial(\rho\mathbf{v})}{\partial t} + \nabla\cdot(\rho\mathbf{v}\mathbf{v}) = -\nabla p + \mathbf{j}\times\mathbf{B} + \dots$ onto the **total magnetic field** $\mathbf{B} = \frac{F_0}{R}\hat{\phi} + \frac{1}{R}\nabla\psi\times\hat{\phi}$.

The advective, conservative-divergence, Taylor–Galerkin, and source terms in `var_vpar` use the **full magnetic field squared** `BB2` $= (F_0^2 + |\nabla\psi|^2)/R^2$ (e.g., [L1706](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1706), [L1709-L1711](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1709-L1711), [L1722-L1725](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1722-L1725), [L1728-L1747](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1728-L1747); note that `visco_par` uses `F0**2/R**2`), AND [L1716](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1716)/[L2881](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2881) explicitly includes the poloidal magnetic-field time derivative $\rho v_\parallel \mathbf{B}_{\text{pol}}\cdot\partial_t\mathbf{B}_{\text{pol}}$.

**While using `F0**2 / BigR` in the non-conservative inertia term is a known $\mathcal{O}(B_{\text{pol}}^2/B^2)$ reduced-MHD approximation (already catalogued as Finding 6 in [util/equation_codegen/JOREK_FINDINGS.md](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/util/equation_codegen/JOREK_FINDINGS.md#L244-L280)), carrying `F0**2 / BigR` into the conservative-form $\partial_t\rho$ term while $\nabla\cdot(\rho\mathbf{v})$ uses full `BB2` genuinely breaks continuity cancellation in `model600`:**

```fortran
! models/model600/mod_elt_matrix_fft.f90
! L1715-1716 (BDF2 RHS):
+ zeta * v * delta_g(mp,var_vpar,ms,mt) * r0_corr * F0**2 / BigR * xjac                ! BUG: F0**2/R instead of BB2*R
+ zeta * v * r0_corr * vpar0 * (ps0_x * delta_ps_x + ps0_y * delta_ps_y) / BigR * xjac ! keeps B_pol * d(B_pol)/dt!

! L1721-1725 (conservative momentum RHS):
+ fact_conservative_u * ( &
    + zeta * v * delta_rho_g * vpar0 * F0**2 / BigR * xjac &                           ! BUG: B_phi^2 * d(rho)/dt
    + v * (r0_x_hat * u0_y - r0_y_hat * u0_x) * vpar0 * BB2 * xjac * tstep &           ! uses FULL BB2 * div(rho*v_ExB)!
    - v * F0 / BigR * (r0 * vpar0_p + r0_p * vpar0) * vpar0 * BB2 * xjac * tstep &     ! uses FULL BB2 * div(rho*v_par)!
    - v * r0 * (vpar0_x * ps0_y - vpar0_y * ps0_x) * vpar0 * BB2 * xjac * tstep &
    - v * vpar0 * (r0_x * ps0_y - r0_y * ps0_x) * vpar0 * BB2 * xjac * tstep &
  )

! L2980 & L3086 (LHS mass matrix):
+ v * rho  * vpar0   * F0**2 / BigR * xjac * (1.d0 + zeta)                             ! BUG: F0**2/R instead of BB2*R
+ v * Vpar * r0_corr * F0**2 / BigR * xjac * (1.d0 + zeta)                             ! BUG: F0**2/R instead of BB2*R
```

*(Note: `util/equation_codegen/JOREK_FINDINGS.md` Finding 6 already flags this inconsistency; note also that the 2026 codegen tool writes $\partial_t(\rho v_\parallel B^2)$ as a single functional, which implies doubling the $\partial_t\psi$ column, whereas the physical projection $\mathbf{B}\cdot\partial_t(\rho v_\parallel \mathbf{B})$ retains factor `1` on $\partial_t\psi$ as derived below.)*

---

## 2. Mathematical Derivation & Proof

### 2.1 Exact Projection of $\partial_t(\rho v_\parallel \mathbf{B})$
Given $\mathbf{v}_\parallel = v_\parallel \mathbf{B}$ with $\mathbf{B} = \frac{F_0}{R}\hat{\phi} + \frac{1}{R}(\psi_Z\hat{R} - \psi_R\hat{Z})$ and $\partial_t F_0 = 0$:
$$\mathbf{B}\cdot\frac{\partial(\rho v_\parallel \mathbf{B})}{\partial t} = \rho B^2 \frac{\partial v_\parallel}{\partial t} + v_\parallel B^2 \frac{\partial \rho}{\partial t} + \rho v_\parallel \mathbf{B}\cdot\frac{\partial\mathbf{B}}{\partial t},$$
where:
$$B^2 = \frac{F_0^2 + \psi_R^2 + \psi_Z^2}{R^2} = B_\phi^2 + B_{\text{pol}}^2, \qquad \mathbf{B}\cdot\frac{\partial\mathbf{B}}{\partial t} = \frac{\psi_R \partial_t \psi_R + \psi_Z \partial_t \psi_Z}{R^2}.$$

Multiplying by $v\, dV = v\, R\, x_{\text{jac}}$ yields:
$$v\,\rho\,(\texttt{BB2}\cdot R)\,\partial_t v_\parallel + v\,v_\parallel\,(\texttt{BB2}\cdot R)\,\partial_t\rho + v\,\rho v_\parallel \frac{\nabla\psi\cdot\nabla\partial_t\psi}{R}.$$

### 2.2 Acoustic Dispersion Error (All Reduced-MHD Models)
Linearizing the parallel acoustic wave in a uniform plasma with $\partial_t \rho = -\rho \mathbf{B}\cdot\nabla v_\parallel$, $\partial_t p = -\gamma p \mathbf{B}\cdot\nabla v_\parallel$, and the implemented inertia $\rho B_\phi^2 \partial_t v_\parallel = -\mathbf{B}\cdot\nabla p$:
$$-\omega^2 \rho B_\phi^2 = -k_\parallel^2 B^2 \gamma p \quad\Longrightarrow\quad \frac{\omega_{\text{code}}}{\omega_{\text{true}}} = \frac{B}{B_\phi} = \sqrt{1 + \frac{B_{\text{pol}}^2}{B_\phi^2}}.$$

### 2.3 Broken Continuity Cancellation in Conservative Mode (`model600`, `fact_conservative_u = 1`)
Consider a spatially uniform parallel velocity $v_\parallel = v_0 = \text{const}$, uniform pressure ($\nabla p = 0$), static field ($\partial_t \psi = 0$), and pure incompressible density advection ($\partial_t \rho = -\nabla\cdot(\rho\mathbf{v})$). Physically, $\partial_t v_\parallel \equiv 0$.
In `model600` (`L1721-L1725`, `L2980`, `L3086`):
$$\rho B_\phi^2 \frac{\partial v_\parallel}{\partial t} + v_0 B_\phi^2 \frac{\partial\rho}{\partial t} = -v_0 B^2 \nabla\cdot(\rho\mathbf{v}) = +v_0 (B_\phi^2 + B_{\text{pol}}^2)\frac{\partial\rho}{\partial t}$$
$$\Longrightarrow\quad \rho B_\phi^2 \frac{\partial v_\parallel}{\partial t} = +v_0 B_{\text{pol}}^2 \frac{\partial\rho}{\partial t} \neq 0!!$$
Any density fluctuation or $E\times B$ advection of a density gradient drives a **spurious parallel acceleration** proportional to $B_{\text{pol}}^2 / B_\phi^2$ and violates total kinetic + thermal energy conservation (since `var_Ti`/`var_T` uses full `BB2` in $\frac{1}{2}\rho v_\parallel^2 B^2$!).

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_004`).
2. **JOREK Spherical-Tokamak Acoustic Test:**
   - Initialize a 1D field-aligned sound wave or uniform-$v_\parallel$ density pulse in a spherical tokamak equilibrium (MAST-U / NSTX / STEP where $B_{\text{pol}} / B_\phi \approx 0.6\text{–}1.0$ at the outboard midplane).
   - Measure the parallel acoustic phase velocity $v_{\text{ph}} = \omega / k_\parallel$ vs. $c_s = \sqrt{\gamma T}$: current code gives $v_{\text{ph}} = c_s \sqrt{1 + B_{\text{pol}}^2 / B_\phi^2}$ ($+17\%$ to $+41\%$ too fast!).
   - In `model600` (`fact_conservative_u = 1`), advect a density perturbation across a constant $v_\parallel$ background with zero pressure gradient: observe spurious $\Delta v_\parallel / v_\parallel \approx (B_{\text{pol}}^2 / B_\phi^2) (\Delta\rho / \rho)$.

---

## 4. Impact Analysis

- **Conventional tokamaks (AUG, JET, ITER, DIII-D):** $B_{\text{pol}}/B_\phi \sim 0.2\text{–}0.35$ at the outboard pedestal/SOL $\implies$ $\mathcal{O}(B_{\text{pol}}^2/B^2)$ inertia difference of **4%–11%** (sound speed $+2\text{–}6\%$, same order as other RMHD approximations), while the **broken conservative-form cancellation** ($+v_\parallel B_{\text{pol}}^2 \partial_t\rho$) introduces a genuine spurious force during fast ELM/disruption density transients in `model600`.
- **Spherical tokamaks (MAST, MAST-U, NSTX, STEP):** $B_{\text{pol}}/B_\phi \sim 0.6\text{–}1.0$ $\implies$ $+17\text{–}41\%$ sound-speed shift and $\mathcal{O}(1)$ conservative cancellation error (though reduced-MHD ordering itself already degrades at $B_{\text{pol}} \sim B_\phi$).

---

## 5. Fix Proposal

Replace `F0**2 / BigR` with `BB2 * BigR` in the time-derivative terms of `var_vpar` (both RHS BDF2 `zeta` terms and LHS mass-matrix entries `amat(var_vpar, var_vpar)` and `amat(var_vpar, var_rho)`), across `model600`, `model500`, `model303` (and `model401`/`501`/`502`).

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -1712,13 +1712,13 @@
-                                 + zeta * v * delta_g(mp,var_vpar,ms,mt) * r0_corr * F0**2 / BigR                       * xjac         * factor(var_vpar,5)  &
+                                 + zeta * v * delta_g(mp,var_vpar,ms,mt) * r0_corr * BB2 * BigR                         * xjac         * factor(var_vpar,5)  &
                                  + zeta * v * r0_corr * vpar0 * (ps0_x * delta_ps_x + ps0_y * delta_ps_y) / BigR        * xjac         * factor(var_vpar,5)  &
 
                                  ! New terms coming from -(\partial_t \rho + \nabla \cdot (\rho \mathbf{v})) \mathbf{v} in RHS of momentum equation
                                  ! (see wiki: https://www.jorek.eu/wiki/doku.php?id=model500_501_555#equations):
                                  + fact_conservative_u * (                                                 &
-                                     + zeta * v * delta_rho_g               * vpar0 * F0**2 / BigR * xjac  &
+                                     + zeta * v * delta_rho_g               * vpar0 * BB2 * BigR   * xjac  &
@@ -2977,7 +2977,7 @@
                               + fact_conservative_u * ( & 
-                                  + v * rho * vpar0 * F0**2 / BigR * xjac * (1.d0 + zeta)  &
+                                  + v * rho * vpar0 * BB2 * BigR   * xjac * (1.d0 + zeta)  &
@@ -3083,7 +3083,7 @@
-                    amat(var_vpar,var_vpar) = v * Vpar * r0_corr * F0**2 / BigR * xjac * (1.d0 + zeta) &
+                    amat(var_vpar,var_vpar) = v * Vpar * r0_corr * BB2 * BigR   * xjac * (1.d0 + zeta) &
```

*(Note: when changing `F0**2/BigR` to `BB2*BigR`, verify the sign/factor of the existing $\partial_t\psi$ term `v * r0_corr * vpar0 / BigR * (ps0_x*psi_x + ps0_y*psi_y)` at `L1716`/`L2881`: $\mathbf{B}\cdot\partial_t(v_\parallel\mathbf{B}) = B^2 \partial_t v_\parallel + \frac{1}{2} v_\parallel \partial_t(B^2) = B^2\partial_t v_\parallel + v_\parallel \frac{\nabla\psi\cdot\nabla\partial_t\psi}{R^2}$, so `L1716`/`L2881` is already exact with factor `1`! Also verify that `model600` regression tests with low aspect ratio account for the corrected acoustic frequency.)*
