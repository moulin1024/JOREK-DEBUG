# CORE-017: Missing `pprime_fact = (psi_bnd - psi_axis) / delta_psi_GS` in `current.f90`, `equilibrium.f90`, & `element_matrix_projection.f90` Breaks $t = 0$ Force Balance & Drives Perpetual Spurious Ohmic Current

| Field | Value |
|---|---|
| **Bug ID** | `CORE-017` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) — **Live Binary Reproduced on `jorek_model600`**) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. Silent, but only in opt-in setups: free-boundary equilibrium is off by default (`freeboundary_equil = .false.`), and the mismatch needs $\alpha = (\psi_{\text{bnd}} - \psi_{\text{axis}})/\texttt{delta\_psi\_GS} \neq 1$, i.e. the default `newton_GS_freebnd = .true.` free-boundary path (where $\alpha = \Delta\psi_{\text{free}}/\Delta\psi_{\text{fixb}}$) or an explicitly set `delta_psi_GS` (required for Newton fixed-boundary solves). 11 of the 12 free-boundary regression tests run with `newton_GS_freebnd = .false.` ($\alpha = 1$). The error scales with $|\alpha - 1|$; the `34.7%`/`85.5%` figures in §1.2 are for $\alpha = 0.8$. At $t = 0$, $\mathbf{J}_{\text{GS}}\times\mathbf{B}_{\text{GS}} = \alpha\nabla p_{\text{prof}} \neq \nabla p_{\text{prof}}$ launches an immediate $(1-\alpha)\nabla p$ Alfvénic force-imbalance transient, and under `keep_current_prof = .true.` (intended to hold the GS equilibrium $j_{\text{GS}}(\psi)$ and $q(\psi)$ fixed against resistive decay) `current.f90` instead drives $j_\phi$, $\beta_p$, Shafranov shift, and $q(\psi)$ away from the solved GS equilibrium toward the unscaled $p'_{\text{prof}}$. The rubric lists `freeboundary` among the opt-in modes graded `T1`. |
| **Category** | Shared Equilibrium Force Balance & Ohmic Current Source (`models/current.f90`, `models/equilibrium.f90`, `models/element_matrix_projection.f90`) |
| **Affected File(s)** | [models/current.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/current.f90#L50-L60); [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L216-L223), [L473-L495](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L473-L495); [models/element_matrix_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_projection.f90#L204-L210); [models/element_matrix_GS_perturbation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L50-L54), [L150-L156](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L150-L156) |
| **Affected Models** | **All tokamak RMHD & Full-MHD models** (`model199`, `303`, `305`–`307`, `333`, `401`, `500`–`502`, `600`, `710`–`712`, `750`) |
| **Trigger Conditions** | **Default-On in Free-Boundary Equilibria:** `freeboundary_equil = .true.` with default `newton_GS_freebnd = .true.` (`equilibrium.f90:216-221` locks `delta_psi_GS` to the preliminary fixed-boundary $\Delta\psi_{\text{fixb}} < 10000$), **or** any fixed/free-boundary run specifying `delta_psi_GS < 10000.d0` |
| **Git Provenance** | [`8d7639503`](https://github.com/iterorganization/JOREK/commit/8d76395034b4d6645f4cf921c3cd2e69e6958086) (J. Artola, *"Newton method implementation for GS equation"*; written 2018-10-25, committed 2021-04-06) introduced `pprime_fact` in `element_matrix_GS_perturbation.f90` and the free-boundary lock of `delta_psi_GS` to the fixed-boundary $\Delta\psi$ in `equilibrium.f90`; [`f1932035b`](https://github.com/iterorganization/JOREK/commit/f1932035b15cae817b24f2527333773c48aa1e03) (written 2018-10-24) made `newton_GS_freebnd = .true.` the default. Both reached `develop` around 2021-05-06, when `develop` was fast-forwarded to the `feature/IMAS-1819-newton-method-for-GS_clean` branch ([`a2078ed56`](https://github.com/iterorganization/JOREK/commit/a2078ed564e294ef56fbcc95fe13c079a8f8792f)). `current.f90`, `equilibrium.f90:L473` and `element_matrix_projection.f90:L208` never received the factor. Still present at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). |

---

## 1. Detailed Bug Description, Proof, & Live Binary Evidence

*(Strictly distinct from [DIAG-011](../fem_vacuum_and_diagnostics/DIAG-011_live_psi_minmax_integral_current_flux_surface_add_point_and_jorek2help_bugs.md) §1.2, which covers only post-equilibrium diagnostic `diagnostics/integral_current.f90:102`, and [CORE-008](CORE-008_f_profile_fb_force_balance_xpoint_overwrite_and_neutral_dz.md) §1.1, which covers Full-MHD `F_profile` `current_FB_fact`.)*

### 1.1 Grad–Shafranov Includes `pprime_fact`, While `equilibrium.f90`, `element_matrix_projection.f90`, and `current.f90` Omit It

In [models/equilibrium.f90:L216-L221](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L216-L221) (active by default because `preset_parameters.f90` sets `newton_GS_freebnd = .true.` and `delta_psi_GS = 10000.d0`), free-boundary equilibrium solves lock `delta_psi_GS` to the preliminary fixed-boundary flux swing $\Delta\psi_{\text{fixb}}$:
```fortran
if ((delta_psi_GS >= 10000.d0) .and. newton_GS_freebnd) then
  write(*,*) ' Taking target delta_psi_GS=psi_bnd-psi_axis from fixed boundary equilibrium'
  delta_psi_GS = ES%psi_bnd - ES%psi_axis
endif
```
During Grad–Shafranov iteration, [models/element_matrix_GS_perturbation.f90:L50-L53, L154](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L50-L54) rescales the pressure-gradient term by $\alpha \equiv \texttt{pprime\_fact} = (\psi_{\text{bnd}} - \psi_{\text{axis}})/\texttt{delta\_psi\_GS}$ so that $\frac{dp}{d\psi} = \frac{1}{\texttt{delta\_psi\_GS}}\frac{dp_{\text{prof}}}{d\psi_N}$ remains invariant as $\Delta\psi = \psi_{\text{bnd}} - \psi_{\text{axis}}$ relaxes:
```fortran
if (delta_psi_GS < 10000.d0) then
  pprime_fact = (psi_bnd - psi_axis)/delta_psi_GS
else
  pprime_fact = 1.d0
endif
...
rhs_ij = zFFprime / x_g(ms,mt) - (zn * dT_dpsi + dn_dpsi * zT) * x_g(ms,mt) * pprime_fact
```
The converged poloidal flux $\psi_{\text{eq}}(R, Z)$ therefore satisfies:
$$\Delta^*\psi_{\text{eq}} = FF'(\psi_N) - R^2\,\alpha\,\frac{dp_{\text{prof}}}{d\psi}, \qquad \alpha \equiv \frac{\psi_{\text{bnd}} - \psi_{\text{axis}}}{\texttt{delta\_psi\_GS}} \neq 1.$$

However, **all three** downstream consumers of the equilibrium pressure gradient omit `pprime_fact`:
1. **Initial nodal `var_zj` for `n_order <= 3` ([models/equilibrium.f90:L473-L494](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L473-L495)):**
   ```fortran
   zjz = zFFprime - R*R * (dn_dpsi * zT + zn * dT_dpsi)
   ```
   (along with all 9 Hermite derivatives `dj_dpsi`, `dj_dR`, `dj_dZ`, `dj_dR_dR`, `dj_dZ_dZ`, `dj_dpsi2`, `dj_dR_dZ`, `dj_dR_dpsi`, `dj_dZ_dpsi`), violating $j_{\text{init}} = \Delta^*\psi_{\text{eq}}$ at $t = 0$ by $\delta j_0 = R^2(\alpha - 1)\frac{dp_{\text{prof}}}{d\psi}$.
2. **Initial projected `var_zj` for `n_order >= 5` ([models/element_matrix_projection.f90:L208](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_projection.f90#L204-L210)):**
   ```fortran
   var_RHS = zFFprime - x_g(ms,mt)**2 * (dn_dpsi * zT + zn * dT_dpsi)
   ```
3. **Initial pressure $p(R, Z, 0)$ & every-timestep `keep_current_prof` Ohmic current source ([models/current.f90:L56](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/current.f90#L50-L60)):**
   `initial_conditions.f90` initializes unscaled $p(R, Z, 0) = \rho(\psi_N)T(\psi_N)$, leaving an unbalanced $t = 0$ radial MHD force:
   $$\bigl(\mathbf{J}_{\text{eq}}\times\mathbf{B}_{\text{eq}} - \nabla p\bigr)_{t=0} = (\alpha - 1)\,\nabla p|_{t=0} \neq \mathbf{0}.$$
   And on **every subsequent timestep** under default `keep_current_prof = .true.`, `models/current.f90:56` (called in `model199..600` and Full-MHD `model710..750` `current_source_Jp`) computes:
   ```fortran
   zjz = zFFprime - R*R * (zn * dT_dpsi + dn_dpsi * zT)
   ```
   injecting a permanent spurious Ohmic drive $\eta(\Delta^*\psi_{\text{eq}} - j_{\text{source}}) = \eta R^2(1 - \alpha)\frac{dp_{\text{prof}}}{d\psi} \neq 0$ across the entire simulation.

### 1.2 Live Binary Reproduction on `jorek_model600` (`exit = 0`)

We compared two 2-step `jorek_model600` runs (`tstep_n = 1.0`, `exit = 0` on both) solving the **exact same Grad–Shafranov equation** ($\Delta\psi_{\text{eq}} = 0.2663262$):
- **Reference (`delta_psi_GS = 10000.d0`, $\alpha = 1.00$):** `Ti_0 = Te_0 = 0.75d-2`, `Ti_1 = Te_1 = 1.5d-4`.
- **Target-scaled (`delta_psi_GS = 1.25 * 0.2663262 = 0.3329078`, $\alpha = 0.80$):** `(Ti_0, Te_0, Ti_1, Te_1)` scaled by $1.25\times$ so $\alpha \cdot (1.25\,p'_{\text{prof}}) \equiv 1.00\,p'_{\text{prof}}$ in Grad–Shafranov.
- **Live HDF5 comparison:**
  - **Step 0 (`jorek000000.h5`):** `var_psi` agrees to `0.08%`, yet initial `var_zj` already differs by **`21.13` out of `60.95` (`34.7%` initial current mismatch)**.
  - **Step 2 (`jorek000002.h5`):** The unbalanced $+25\%$ $\nabla p$ and mismatched `current.f90` drive launch a massive radial Alfvénic shock with `exit = 0` — **`var_zj` diverges by `117.11` (`85.5%` of `136.89`)**, vorticity **`var_w` diverges by `15.62` (`> 100%` of `15.14`)**, and potential **`var_u` jumps `3.4×` (`1.166e-2` vs `2.65e-3`)**.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_017`).

---

## 3. Fix Proposals

1. Define `pprime_fact = merge((psi_bnd - psi_axis) / delta_psi_GS, 1.d0, delta_psi_GS < 10000.d0)` and multiply the pressure-gradient term (and its derivatives) by `pprime_fact` in [models/current.f90:L56](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/current.f90#L56), [models/equilibrium.f90:L473-L494](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L473-L494), and [models/element_matrix_projection.f90:L208](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_projection.f90#L208).
2. To ensure exact $t = 0$ MHD force balance ($\nabla p = \alpha \frac{dp_{\text{prof}}}{d\psi}\nabla\psi_{\text{eq}}$), rescale `T_0, T_1` (`Ti_0, Ti_1, Te_0, Te_1` and numerical temperature profiles) by `pprime_fact` at the end of `equilibrium()` once $\Delta\psi$ converges and reset `delta_psi_GS = ES%psi_bnd - ES%psi_axis` (saving `delta_psi_GS` in HDF5 restarts if retained).
