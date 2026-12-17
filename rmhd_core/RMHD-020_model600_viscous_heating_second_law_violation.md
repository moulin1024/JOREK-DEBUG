# RMHD-020: `model600` Parallel & Perpendicular Viscous Heating Violate the Second Law of Thermodynamics Pointwise (Local Cooling $Q < 0$, 90° Phase Inversion, & Missing $F_0^2/R^2$)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-020` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **Critical — Tier 1 (Pointwise Second-Law Violation $Q_{\text{visc}} < 0$ in `var_Ti`/`var_T`, $6\text{–}30\times$ Parallel Under-Heating, & 90° Toroidal Phase Flip)** |
| **Category** | Core Reduced-MHD Energy Equations (`models/model600/mod_elt_matrix_fft.f90`, `models/model600/mod_boundary_matrix_open.f90`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1839-L1847), [L2036-L2044](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2036-L2044), [L3478-L3479](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L3478-L3479), [L4352-L4353](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L4352-L4353), [L5313](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L5313); [models/model600/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_matrix_open.f90#L350-L357); [models/model502/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model502/mod_elt_matrix_fft.f90#L1488-L1489) |
| **Affected Models** | `model600` (1T & 2T); `model502` (Bug 1) |
| **Trigger Conditions** | Any `model600` (or `model502`) run with `visco_par_heating > 0` or `visco_heating > 0` |
| **Git Provenance** | [`c274bed719`](https://github.com/iterorganization/JOREK/commit/c274bed71927bb8b8eb02c61e8599f903f3b4921) (2023-07-23) |

---

## 1. Detailed Bug Description & Mathematical Proofs

In compressible MHD, the viscous force $\mathbf{F}_{\text{visc}} = -\nabla\cdot\boldsymbol{\Pi}$ does kinetic-energy work
$$\mathbf{v}\cdot(-\nabla\cdot\boldsymbol{\Pi}) = -\nabla\cdot(\boldsymbol{\Pi}\cdot\mathbf{v}) + \underbrace{\boldsymbol{\Pi}:\nabla\mathbf{v}}_{-\Phi \le 0}.$$
Only the **strictly non-negative irreversible dissipation** $\Phi = -\boldsymbol{\Pi}:\nabla\mathbf{v} \ge 0$ enters the internal energy / pressure equation; the divergence term $-\nabla\cdot(\boldsymbol{\Pi}\cdot\mathbf{v})$ is a purely spatial **kinetic-energy flux** that must **not** be placed into the thermal energy equation.

Both parallel and perpendicular viscous heating in `model600` erroneously insert $-\mathbf{v}\cdot\mathbf{F}_{\text{visc}}$ (including the kinetic-energy spatial flux) directly into `var_Ti` and `var_T`:

### Bug 1: Parallel Viscous Heating Gives Strong Form $-\mu_{\text{par,h}} v_\parallel \nabla_{\text{pol}}^2 v_\parallel$ & Drops $F_0^2/R^2$
In [models/model600/mod_elt_matrix_fft.f90:L1840-L1841](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1840-L1841) (identical in 1T `var_T` at `L2037-L2038` and in `model502:L1488-L1489`):
```fortran
+ (GAMMA - 1.) * v * BigR * visco_par_heating * (vpar0_x * vpar0_x + vpar0_y * vpar0_y) * xjac * tstep
+ (GAMMA - 1.) * vpar0 * BigR * visco_par_heating * (v_x * vpar0_x + v_y * vpar0_y)     * xjac * tstep
```
paired with the open-boundary term `- v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl` at [mod_boundary_matrix_open.f90:L350, L357](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_boundary_matrix_open.f90#L350-L357).

**Proof:** Integrating the second term by parts cancels both the $|\nabla_{\text{pol}} v_\parallel|^2$ term **and** the boundary integral identically:
$$\int_\Omega \mu_{\text{par,h}}\left[v|\nabla_{\text{pol}} v_\parallel|^2 + v_\parallel \nabla_{\text{pol}} v\cdot\nabla_{\text{pol}} v_\parallel\right] dV - \oint_{\partial\Omega} \mu_{\text{par,h}} v v_\parallel (\nabla_{\text{pol}} v_\parallel\cdot\mathbf{n})\,dS = -\int_\Omega v\,\mu_{\text{par,h}}\,v_\parallel\,\nabla_{\text{pol}}^2 v_\parallel\,dV.$$
- **Second-Law violation:** For a 1D Gaussian parallel jet $v_\parallel(x) = e^{-x^2/(2\sigma^2)}$:
  - True heating $Q_{\text{true}}(x) = \mu_{\text{par,h}}(x^2/\sigma^4)e^{-x^2/\sigma^2} \ge 0$ is **zero at $x=0$** (zero shear) and peaks on the flanks $|x|=\sigma$.
  - Coded heating $Q_{\text{code}}(x) = -\mu_{\text{par,h}} v_\parallel v_\parallel'' = \mu_{\text{par,h}}\frac{\sigma^2 - x^2}{\sigma^4}e^{-x^2/\sigma^2}$ puts **maximum heating at zero shear ($x = 0$)** and produces **strict viscous cooling ($Q_{\text{code}} < 0$) across the entire high-shear flanks $|x| > \sigma$**! The exact integrated negative cooling fraction is
    $$\frac{\int_{|x|>\sigma}|Q_{\text{code}}|\,dx}{\int_{-\infty}^\infty Q_{\text{true}}\,dx} = \frac{2}{\sqrt{\pi}\,e} - \operatorname{erfc}(1) = \mathbf{25.78\%}$$
    of total dissipation.
- **Missing $F_0^2/R^2$ when `normalized_velocity_profile = .false.`:** `var_vpar` (`L1755-L1756`) scales `visco_par` by $F_0^2/R^2 = B_\phi^2$, whereas `L1840-L1841`/`L2037-L2038` omit $F_0^2/R^2$ completely — under-heating by **$6.25\times$** at $B_\phi = 2.5\,\text{T}$ and **$28.1\times$** at $5.3\,\text{T}$ even in the **global** integral!

### Bug 2: Perpendicular Viscous Heating Violates the Second Law Pointwise & Has 90° Toroidal Phase Inversion
In [models/model600/mod_elt_matrix_fft.f90:L1844-L1846](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1844-L1846) (identical in 1T `var_T` at `L2041-L2043`):
```fortran
-(GAMMA-1.) * v * visco_T_heating * BigR**2.0 * (u0_x * w0_x + u0_y * w0_y) * visco_fact_old * BigR * xjac * tstep
-(GAMMA-1.) * v * visco_T_heating * 2.d0 * BigR * w0 * u0_x                 * visco_fact_new * BigR * xjac * tstep
-(GAMMA-1.) * v * visco_T_heating * (u0_x * u0_xpp + u0_y * u0_ypp)         * visco_fact_new * BigR * xjac * tstep
```

**Proof:** In `var_u` (`L1573-L1575`), testing with $v = -u$ gives total kinetic dissipation $-\int \mu_T(R^2 w^2 + |\nabla_{\text{pol}} u_\phi|^2)\,dV \le 0$ **only after integration by parts over the full volume**. Copy-pasting the pre-IBP `var_u` integrand with `v -> u0` into `var_Ti`/`var_T` yields local strong-form heating:
$$Q_{\text{code},\perp} = \mu_{T,h}\left[R^2 w^2 + |\nabla_{\text{pol}} u_\phi|^2 - \nabla_{\text{pol}}\cdot(R^2 w\nabla_{\text{pol}} u) - \partial_\phi(\nabla_{\text{pol}} u\cdot\nabla_{\text{pol}} u_\phi)\right].$$
- **Poloidal Second-Law violation:** For a 1D Gaussian $E_r$ potential well $u(x) = u_0 e^{-x^2/(2\sigma^2)}$ (large-$R$ limit, $w = u''$), true dissipation $Q_{\text{true}}(x) = \mu R^2 w^2 \ge 0$ peaks at $x = 0$, whereas coded heating is
  $$Q_{\text{code},\perp}(x) = -\mu R^2 u' w' = -\mu R^2 u_0^2 \frac{x^2(x^2 - 3\sigma^2)}{\sigma^8} e^{-x^2/\sigma^2},$$
  which gives **$Q_{\text{code},\perp}(0) = 0$ at peak vorticity** and **strict viscous cooling $Q_{\text{code},\perp}(x) < 0$ for all $|x| > \sqrt{3}\,\sigma$** (exact cooling fraction $\frac{2\sqrt{3}}{\sqrt{\pi}\,e^3} - \operatorname{erfc}(\sqrt{3}) = \mathbf{8.30\%}$ of total dissipation). The same violation occurs for `visco_old_setup = .true.`.
- **Toroidal 90° phase inversion & multi-mode cooling:** For a single mode $u \propto \cos(n\phi)$, `-(u0_x*u0_xpp + u0_y*u0_ypp)` $\propto n^2\cos^2(n\phi)$, which is **90° out of phase** with the true dissipation $|\nabla_{\text{pol}} u_\phi|^2 \propto n^2\sin^2(n\phi)$. For two modes $u_x = \cos\phi + 0.5\cos 3\phi$, the coded toroidal heating reaches **$-0.88 < 0$** (net local cooling) where true dissipation is strictly $\ge 0$.
- **Shock-capturing mismatch (`L5313`):** `calculate_sc_quantities()` adds shock-capturing viscosity to `visco_T` without updating `visco_T_heating`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_020`).

---

## 3. Fix Proposals

1. **Parallel viscous heating:** Remove the IBP-contaminating `v_x*vpar0_x + v_y*vpar0_y` term (`L1841`, `L2038`, `model502:L1489`), the matching open-BC boundary flux (`mod_boundary_matrix_open.f90:L350, L357`), and their Jacobian lines (`L3478-3479`, `L4352-4353`). Keep strictly positive-semidefinite `+(GAMMA - 1.) * v * BigR * visco_par_heating * (vpar0_x**2 + vpar0_y**2)` for `normalized_velocity_profile = .true.`, and `+(GAMMA - 1.) * v * BigR**3 * visco_par_heating * (omega_x**2 + omega_y**2)` matching the corrected cylindrical viscosity (`RMHD-021`) for `.false.`.
2. **Perpendicular viscous heating:** Replace `L1844-L1846` and `L2041-L2043` (and corresponding Jacobians) with the strictly positive-semidefinite curl-squared dissipation:
   ```fortran
   + (GAMMA - 1.d0) * v * visco_T_heating * (BigR**2 * w0**2 * visco_fact_old &
     + (u0_xp**2 + u0_yp**2) * visco_fact_new) * BigR * xjac * tstep
   ```
   (computing `u0_xp`, `u0_yp` from `eq_sp`, `eq_tp` analogous to `eq_spp`, `eq_tpp`).
