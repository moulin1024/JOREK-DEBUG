# RMHD-026: `model600` Open-Boundary Sheath Matrix Completely Omits Impurities (`var_rhoimp`) & Multiplies Sheath Heat Fluxes by Total Mass Density `r0` ($10\text{–}20\times$ Divertor Heat-Loss Inflation)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-026` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Zero Open-BC Outflow/Reflection Assembled for `var_rhoimp`, Unphysical $\rho_D = \rho - \rho_{\text{imp}} < 0$ Drain, & $10\text{–}20\times$ Sheath Heat-Flux Inflation in Impurity Clouds)** |
| **Category** | Core Reduced-MHD Impurity Open-Boundary Sheath Physics (`models/model600/`) |
| **Affected File(s)** | [models/model600/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L133-L140), [L297-L301](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L297-L301), [L342-L369](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L342-L369); [models/model600/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L20-L120); [models/preset_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L89), [L514-L519](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L514-L519) |
| **Affected Models** | `model600` (`with_impurities = .true.`) *(distinct from [RMHD-003](RMHD-003_grazing_sheath_ion_heating.md), [RMHD-024](RMHD-024_model600_303_open_bc_2t_floor_corner_mach1_rmp_and_no_mach1.md), and Full-MHD [FMHD-009](../full_mhd/FMHD-009_model750_open_bc_rho0_spontaneous_impurity_creation.md))* |
| **Trigger Conditions** | `model600` with `with_impurities = .true.` and `bc_natural_open = .true.` |
| **Git Provenance** | [`d1652f0a2`](https://github.com/iterorganization/JOREK/commit/d1652f0a2793468fb2681bebef9e0c7893124227) (2022-04-07, `model600/mod_boundary_matrix_open.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `var_rhoimp` Is Completely Omitted From `model600` Open-Boundary Matrix & `/in1/` Namelist
Although [models/preset_parameters.f90:L89, L514-L519](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L514-L519) defines `imp_reflection = 0.d0` and enables `bcs(1:4)%natural%rho_imp = .true.` by default:
1. [models/model600/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L20-L120) omits `imp_reflection` from `namelist /in1/`, making it impossible to configure in `model600` input files.
2. [models/model600/mod_boundary_matrix_open.f90:L133-L140, L342-L369](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L342-L369) never interpolates `var_rhoimp`, never checks `bcs(bnd_type)%natural%rho_imp`, and assembles **zero** boundary terms for `rhs_ij(var_rhoimp)` or `amat(var_rhoimp, :)`!
3. **Physical violation ($\rho_D < 0$):** In `model600`, `var_rho` evolves **total** mass density $\rho = \rho_D + \rho_{\text{imp}}$. At grazing wall segments (`L344`), `rhs_ij(var_rho) = - v * r0 * cs0 * BigR * dl * c_angle * tstep` drains total $\rho$ exponentially at rate $\nu_{\text{wall}} = c_{s0} c_{\text{angle}} / \Delta_{\perp}$, while $\partial_t \rho_{\text{imp}}|_{\text{open-BC}} \equiv 0$. Starting from any impurity-dominated radiative divertor layer ($\rho_{\text{imp},0} = f_{\text{imp}}\rho_0$), total $\rho(t) = \rho_0 e^{-\nu_{\text{wall}} t}$ drops below $\rho_{\text{imp},0}$ for $t > \nu_{\text{wall}}^{-1}\ln(1/f_{\text{imp}})$, driving main-ion density $\rho_D = \rho - \rho_{\text{imp}} < 0$! Likewise, setting `imp_reflection > 0` injects zero reflected neutrals/impurities into `var_rhon`/`var_rhoimp`.

### 1.2 Sheath Heat Fluxes & Target Sound Speed Multiply `Ti0, Te0, T0` by Total Mass Density `r0` Instead of Species Pressures `Pi0, Pe0` (`L298-L300, L348-L356`)
In `model600/mod_elt_matrix_fft.f90:5654-5660`, species pressures are $P_{i0} = (r_0 + \alpha_i r_{\text{imp},0}) T_{i0}$ ($n_{\text{tot,ion}} = n_D + n_{\text{imp}}$) and $P_{e0} = (r_0 + \alpha_e r_{\text{imp},0}) T_{e0}$ ($n_e = n_D + Z_{\text{imp}} n_{\text{imp}}$), where $\alpha_i = \frac{2}{A_{\text{imp}}} - 1 < 0$ and $\alpha_e = \frac{2 Z_{\text{imp}}}{A_{\text{imp}}} - 1 \le 0$.

Yet [models/model600/mod_boundary_matrix_open.f90:L298-L300, L348-L356](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L348-L356) computes:
```fortran
cs0 = sqrt(gamma * (Ti0_corr + Te0_corr))                                       ! L298: ignores m_eff & Z_imp!
rhs_ij(var_Ti) = - v * (gamma_sheath_i - 1.d0) * r0 * Ti0 * vpar0 * ps0_s ...   ! L348: r0*Ti0 instead of Pi0!
rhs_ij(var_Te) = - v * (gamma_sheath_e - 1.d0) * r0 * Te0 * vpar0 * ps0_s ...   ! L352: r0*Te0 instead of Pe0!
```
**Quantitative Impact in Radiative Divertor / SPI Clouds:**
Consider a cold $\text{Ar}^{2+}$ divertor plasma ($A_{\text{imp}} = 40, Z_{\text{imp}} = 2 \implies \alpha_i = -0.95, \alpha_e = -0.90$) with $n_D = 1, n_{\text{imp}} = 1$:
- True particle densities (in JOREK units): $n_i = n_D + n_{\text{imp}} = 2.0$, $n_e = n_D + 2 n_{\text{imp}} = 3.0$, whereas total mass density is $r_0 = 1 + 20(1) = \mathbf{21.0}$.
- Replacing $P_{i0} = n_i T_{i0}$ and $P_{e0} = n_e T_{e0}$ by $r_0 T_{i0}$ and $r_0 T_{e0}$ inflates ion sheath heat flux by **$r_0 / n_i = 10.5\times$** and electron sheath heat flux by **$r_0 / n_e = 7.0\times$**!
- Simultaneously, target sound speed $c_{s,\text{true}} = \sqrt{\gamma(P_{i0} + P_{e0}) / \rho_0} = \sqrt{\gamma(2 T_i + 3 T_e)/21}$ is overestimated by `cs0 = sqrt(gamma*(Ti + Te))` by **$\sqrt{42/5} = 2.90\times$**, compounding grazing heat-loss inflation to **$20.3\text{–}30.4\times$** (and over $50\times$ in Tungsten clouds)!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_026`).

---

## 3. Fix Proposals

1. Add `imp_reflection` to `namelist /in1/` in `models/model600/initialise_parameters.f90`.
2. In `models/model600/mod_boundary_matrix_open.f90`: interpolate `rimp0 = eq_g(var_rhoimp)` when `with_impurities`, assemble grazing sink `- v * rimp0 * cs0 * BigR * dl * c_angle * tstep` on `var_rhoimp` (matching `var_rho`) plus impurity reflection proportional to **`rimp0`** (not `r0`), evaluate $\alpha_i, \alpha_e$ from `impurities_Point_Modeling`, replace `r0 * Ti0` / `r0 * Te0` / `r0 * T0` with `Pi0 = (r0 + alpha_i*rimp0)*Ti0` and `Pe0 = (r0 + alpha_e*rimp0)*Te0`, and use `cs0 = sqrt(gamma * (Pi0_corr + Pe0_corr) / max(r0_corr, 1.d-12))` (with matching `var_rhoimp` Jacobians).
