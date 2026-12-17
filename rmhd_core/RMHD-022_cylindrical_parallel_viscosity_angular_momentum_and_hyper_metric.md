# RMHD-022: Cylindrical Parallel Viscosity Creates Toroidal Angular Momentum ($+4\mu_\parallel\int\omega\,dV$) & Is Energy-Indefinite; Hyper-Resistivity/Viscosity Missing Cylindrical $R$ Metric

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-022` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — Tier 1 (Spontaneous Angular Momentum Creation & Indefinite KE Dissipation in Cylindrical `visco_par`; $R\times$/$R^3\times$ Metric Errors in Hyper-Transport)** |
| **Category** | Core Reduced-MHD Viscosity & Hyper-Dissipation (`models/model600/mod_elt_matrix_fft.f90`, `models/model303/mod_elt_matrix_fft.f90`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1177), [L1554](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1554), [L1580](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1580), [L1752-L1757](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1752-L1757), [L2398](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2398), [L2527](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2527); [models/model303/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L826), [L845](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L845), [L999-L1004](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L999-L1004), [L1183](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L1183), [L1266](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L1266) |
| **Affected Models** | Bug 1: `model303`, `model307`, `model333`, `model401`, `model500`, `model600` *(not present in `305`, `306`, `501`, `502`, which lack the `normalized_velocity_profile = .false.` viscosity branch)*; Bugs 2–3: All tokamak RMHD models (`model199`, `model303`, `model305–307`, `model333`, `model401`, `model500–502`, `model600`) |
| **Trigger Conditions** | Bug 1: `with_vpar = .true.`, `visco_par > 0` with `normalized_velocity_profile = .false.` (and $B_\phi^2$ mismatch vs `.true.`); Bug 2–3: any run with `eta_num > 0` or `visco_num > 0` |
| **Git Provenance** | [`9b7fd8a25d`](https://github.com/iterorganization/JOREK/commit/9b7fd8a25d0d0ac7bfa687dabb5b10304e4050e2) (2022-01-19) & [`a690c33963`](https://github.com/iterorganization/JOREK/commit/a690c339631fd626fefd2a4fcd338e5f3ad518a1) (2021-12-13) / legacy RMHD |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### Bug 1: Cylindrical Parallel Viscosity (`normalized_velocity_profile = .false.`) Violates Angular Momentum Conservation & Is Energy-Indefinite
In [models/model600/mod_elt_matrix_fft.f90:L1752-L1757](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1752-L1757) (and [models/model303/mod_elt_matrix_fft.f90:L999-L1004](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L999-L1004), plus `model307`, `model333`, `model401`, and `model500`):
```fortran
if (normalized_velocity_profile) then
  rhs_ij(var_vpar) = rhs_ij(var_vpar) - (visco_par + visco_par_sc_num * tau_sc) &
                     * (v_x * (vpar0_x-Vt0_x) + v_y * (vpar0_y-Vt0_y)) * BigR * xjac * tstep
else
  rhs_ij(var_vpar) = rhs_ij(var_vpar) - (visco_par + visco_par_sc_num * tau_sc) &
                     * (v_x * (vpar0_x * F0**2 / BigR**2 - 2.d0 * vpar0 * F0**2 / BigR**3 - 2.d0 * PI * F0 * Omega_tor0_x) &
                      + v_y * (vpar0_y * F0**2 / BigR**2                                  - 2.d0 * PI * F0 * Omega_tor0_y)) * BigR * xjac * tstep
endif
```
Define toroidal angular velocity $\omega \equiv 2\pi\Omega_{\text{tor}} = \frac{F_0}{R^2} v_\parallel$ (so $v_\phi = R\omega = \frac{F_0}{R} v_\parallel$). Notice $\nabla_{\text{pol}}\omega = \frac{F_0}{R^2}\nabla_{\text{pol}} v_\parallel - \frac{2 F_0}{R^3} v_\parallel \hat{\mathbf{e}}_R$, so the `.false.` branch (at $\Omega_{\text{tor},0} = 0$) is:
$$-\int_\Omega \mu_\parallel F_0 (\nabla_{\text{pol}} v \cdot \nabla_{\text{pol}} \omega)\,dV = +\int_\Omega v\,\mu_\parallel F_0 \left(\omega_{RR} + \frac{1}{R}\omega_R + \omega_{ZZ}\right) dV.$$

**Exact cylindrical Navier–Stokes toroidal viscosity** for $v_\phi = R\omega$ has $(\nabla\cdot\boldsymbol{\Pi})_\phi = \frac{1}{R^2}\nabla_{\text{pol}}\cdot(\mu_\parallel R^3 \nabla_{\text{pol}}\omega)$ (with $dV = R\,dR\,dZ\,d\phi$). Projecting with $v\mathbf{B} \approx v\frac{F_0}{R}\hat{\mathbf{e}}_\phi$ gives:
$$\int_\Omega v \frac{F_0}{R} \cdot \frac{1}{R^2}\nabla_{\text{pol}}\cdot(\mu_\parallel R^3 \nabla_{\text{pol}}\omega)\,R\,dR\,dZ\,d\phi = -\int_\Omega \mu_\parallel R^2 \nabla_{\text{pol}}\!\left(\frac{v F_0}{R^2}\right)\cdot\nabla_{\text{pol}}\omega\,dV,$$
whose strong form is $+\mu_\parallel F_0\!\left(\omega_{RR} + \frac{\mathbf{3}}{R}\omega_R + \omega_{ZZ}\right)$ — the code **omits the cylindrical metric term $+\frac{2}{R}\mu_\parallel F_0\omega_R$**!

**Mathematical Consequences (constant $\mu_\parallel$, compactly supported $\omega$):**
1. **Spontaneous toroidal angular momentum creation:** Total toroidal angular momentum is $L_z = \int \rho R v_\phi\,dV = \int \rho F_0 v_\parallel\,dV$, obtained by testing `var_vpar` with $v = R^2/F_0$:
   $$\frac{d L_z}{dt}\Big|_{\text{code}} = \mu_\parallel \int_\Omega R^2 \nabla_{\text{pol}}^2\omega\,dV = \mu_\parallel \int_\Omega (\nabla_{\text{pol}}^2 R^2)\,\omega\,dV = \mathbf{+4\mu_\parallel \int_\Omega \omega\,dV > 0}$$
   (exact cylindrical viscosity conserves $L_z$ identically: $\frac{d L_z}{dt}\big|_{\text{exact}} = 0$).
2. **Non-self-adjoint & energy-indefinite:** Testing with $v = v_\parallel = \frac{R^2}{F_0}\omega$:
   $$\frac{d E_{\text{kin},\parallel}}{dt}\Big|_{\text{code}} = -\int_\Omega \mu_\parallel \nabla_{\text{pol}}(R^2\omega)\cdot\nabla_{\text{pol}}\omega\,dV = -\int_\Omega \mu_\parallel \left(R^2|\nabla_{\text{pol}}\omega|^2 - 2\omega^2\right) dV.$$
   Compared to exact dissipation $-\int \mu_\parallel R^2|\nabla_{\text{pol}}\omega|^2\,dV$, this under-dissipates kinetic energy by **$8\text{–}23\%$** in standard tokamaks ($R_2/R_1 \in [2, 6]$) and turns **strictly anti-diffusive ($> 0$)** for $R_2/R_1 > e^\pi \approx 23.14$ (Hardy inequality) or locally wherever $R|\nabla\omega| < \sqrt{2}|\omega|$.
3. **$B_\phi^2$ viscosity jump between `.true.` and `.false.`:** `normalized_velocity_profile = .true.` omits `F0**2/BigR**2` relative to `.false.`, `visco_par_par` (`L1744`), and the mass matrix `r0*F0**2/BigR`, changing effective kinematic viscosity $\nu_{\text{eff}}$ by $B_\phi^2 = F_0^2/R^2$ (**$6.25\text{–}28.1\times$** for $B_\phi \in [2.5, 5.3]\,\text{T}$) when toggling the flag.

### Bug 2: Hyper-Resistivity `eta_num_T` Missing Cylindrical `/ BigR` Weight
In [models/model600/mod_elt_matrix_fft.f90:L1554, L2398](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1554) and [models/model303/mod_elt_matrix_fft.f90:L826, L1183](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L826):
```fortran
+ eta_num_T * (v_x * zj0_x + v_y * zj0_y) * xjac * tstep
```
In `var_psi`, the test weight is $v/R$ (`L1550`: `v * eta_T * zj0 / BigR * xjac`). The exact weak form of $-\eta_{\text{num}}\Delta^* j$ is $+\int \frac{\eta_{\text{num}}}{R}(\nabla_{\text{pol}} v\cdot\nabla_{\text{pol}} j)\,dR\,dZ$. Omitting `/ BigR` solves $\partial_t\psi = \dots - \eta_{\text{num}} R(j_{RR} + j_{ZZ})$, inflating hyper-resistivity by **$R$ ($3\times$ JET, $6.2\times$ ITER)**, giving wrong dimensions ($L^3/T$ vs $L^4/T$), and dropping the $-\frac{1}{R}j_R$ cylindrical metric term.

### Bug 3: Hyper-Viscosity `visco_num_T` Missing Cylindrical `* BigR` (and Unused `dvisco_num_dT`)
In [models/model600/mod_elt_matrix_fft.f90:L1580, L2527](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1580) and [models/model303/mod_elt_matrix_fft.f90:L845, L1266](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L845):
```fortran
- visco_num_T * (v_xx + v_x/Bigr + v_yy) * (w0_xx + w0_x/Bigr + w0_yy) * xjac * tstep
```
Without `* BigR`, $\Delta_{\text{pol}} = \partial_{RR} + \frac{1}{R}\partial_R + \partial_{ZZ}$ is **not self-adjoint** under unweighted $dR\,dZ$:
$$\int (\Delta_{\text{pol}} v)\,g\,dR\,dZ = \int v \left(\Delta_{\text{pol}} g - \frac{2}{R} g_R + \frac{g}{R^2}\right) dR\,dZ.$$
This introduces spurious metric terms and weakens effective hyper-viscosity by $R$ in `model303` and by **$R^3$ ($27\times$ JET, $238\times$ ITER)** relative to `model600`'s default `visco_old_setup = .false.` (`BigR**3`) viscosity. Additionally, `model600:L1177` computes `dvisco_num_dT` and never assembles it into `amat(var_u, var_Te/T)`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_022`).

---

## 3. Fix Proposals

1. Replace the `normalized_velocity_profile = .false.` parallel viscosity weak form (and its Jacobian) in `model303`, `307`, `333`, `401`, `500`, and `600` with the exact self-adjoint, angular-momentum-conserving cylindrical operator $-\int \mu_\parallel R^2 \nabla_{\text{pol}}(v F_0 / R^2)\cdot\nabla_{\text{pol}}(\omega - 2\pi\Omega_{\text{tor},0})\,R\,dR\,dZ = -\mu_\parallel [ (v_x - \frac{2}{R}v) \omega_x + v_y \omega_y ] F_0 R\,dR\,dZ$, and document or normalize the `F0**2/BigR**2` factor consistently with `.true.`.
2. Add `/ BigR` to `eta_num_T` RHS and Jacobians (`var_psi`), and add `* BigR` (or `* BigR**3` matching `visco_fact_old`) to `visco_num_T` RHS and Jacobians (`var_u`) plus `dvisco_num_dT` in `amat(var_u, var_Te/T)`.
