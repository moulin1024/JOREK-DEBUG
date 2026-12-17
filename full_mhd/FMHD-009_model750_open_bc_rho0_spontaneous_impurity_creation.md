# FMHD-009: `model750` Open-Boundary Impurity Reflection Multiplies `rho0` Instead of `rhoimp0` (Spontaneous Impurity Creation From Pure Deuterium Plasma)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-009` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Spontaneous Impurity Mass Creation From Pure Deuterium Outflow $\rho_{\text{imp}} \equiv 0$, & Unbounded Impurity Exponential Growth When $R_{\text{imp}} \rho_0 > \rho_{\text{imp}}$)** |
| **Category** | Full-MHD Impurity Open-Boundary Physics (`models/model750/mod_boundary_matrix_open.f90`) |
| **Affected File(s)** | [models/model750/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_matrix_open.f90#L398-L404), [L607-L619](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_matrix_open.f90#L607-L619) |
| **Affected Models** | `model750` (`with_impurities = .true.`) *(distinct from [FMHD-006](FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md), [FMHD-008](FMHD-008_fullmhd_centrifugal_ohmic_hall_eta_araz_and_bc_bugs.md), and RMHD [RMHD-026](../rmhd_core/RMHD-026_model600_open_bc_missing_rhoimp_and_mass_density_sheath_heatflux.md))* |
| **Trigger Conditions** | Any `model750` open-boundary run with `with_impurities = .true.`, `bc_natural_open = .true.`, and `imp_reflection > 0.d0` |
| **Git Provenance** | [`1a3d38441`](https://github.com/iterorganization/JOREK/commit/1a3d38441c09d6012e28a64e83ce31dcd3868cc7) (2023-04-12, `model750/mod_boundary_matrix_open.f90`) |

---

## 1. Detailed Bug Description & Mathematical Proof

In [models/model750/mod_boundary_matrix_open.f90:L398-L404](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_matrix_open.f90#L398-L404) (copy-pasted from main-ion neutral recycling `Qbnd(var_rhon)` ten lines earlier at `L391`), the open-boundary impurity reflection source and its Jacobian (`L607-L619`) multiply by **total plasma mass density `rho0`** instead of **impurity mass density `rhoimp0`**:
```fortran
! models/model750/mod_boundary_matrix_open.f90:399-403 (BUGGY!)
if (bcs(bnd_type)%natural%rho_imp) then
  Qbnd(var_rhoimp) = + v * imp_reflection * rho0 * cs_direction * c_s * B_dot_n / sqrt(BB2)  ! BUG: rho0 instead of rhoimp0!
endif
```
and at `L607-L619`, the linearized density sensitivity is assembled into **`Qjac(var_rhoimp, var_rho)`** (`+ v * imp_reflection * bf * cs_direction * c_s * ...`) while `Qjac(var_rhoimp, var_rhoimp)` is left **identically zero**!

**Mathematical & Conservation Violation:**
An impurity wall reflection coefficient $R_{\text{imp}} \in (0, 1]$ represents the fraction of **incident impurity efflux** $\Gamma_{\text{imp},\text{out}} = \rho_{\text{imp}} c_s |\mathbf{b}\cdot\mathbf{n}|$ reflected back into the domain:
$$\Gamma_{\text{imp},\text{refl}}^{\text{exact}} = R_{\text{imp}}\,\rho_{\text{imp}}\,c_s |\mathbf{b}\cdot\mathbf{n}|, \qquad \Gamma_{\text{imp},\text{net}}^{\text{exact}} = -(1 - R_{\text{imp}})\,\rho_{\text{imp}}\,c_s |\mathbf{b}\cdot\mathbf{n}| \le 0.$$
Replacing $\rho_{\text{imp}}$ by $\rho_0 = \rho_D + \rho_{\text{imp}}$ yields net boundary impurity flux:
$$\Gamma_{\text{imp},\text{net}}^{\text{code}} = \bigl(R_{\text{imp}}\rho_0 - \rho_{\text{imp}}\bigr) c_s |\mathbf{b}\cdot\mathbf{n}| = \bigl[R_{\text{imp}}\rho_D - (1 - R_{\text{imp}})\rho_{\text{imp}}\bigr] c_s |\mathbf{b}\cdot\mathbf{n}|.$$
1. **Spontaneous impurity creation from pure Deuterium ($\rho_{\text{imp}}(0) \equiv 0$):** At $t = 0$ before any SPI/MGI valve fires, $\Gamma_{\text{imp},\text{net}}^{\text{code}} = +R_{\text{imp}}\rho_D c_s |\mathbf{b}\cdot\mathbf{n}| > 0$ continuously **transmutes main-ion Deuterium outflow into Argon/Neon/Tungsten impurity mass** at every divertor strike point!
2. **False steady-state floor & total-mass divergence:** Impurity density cannot decay below $\rho_{\text{imp}}^{\infty} = \frac{R_{\text{imp}}}{1 - R_{\text{imp}}}\rho_D$ (and for $R_{\text{imp}} = 1.0$, $\Gamma_{\text{imp},\text{net}}^{\text{code}} = +\rho_D c_s |\mathbf{b}\cdot\mathbf{n}| > 0$ grows **without bound**!). For trace seeding $\rho_{\text{imp}} / \rho_0 = 10^{-3}$ with $R_{\text{imp}} = 0.5$, the boundary reflection source is **$1{,}000\times$ too large**.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_009`).

---

## 3. Fix Proposal

In `models/model750/mod_boundary_matrix_open.f90`:
1. At `L401`, replace `rho0` with `rhoimp0` (`+ v * imp_reflection * rhoimp0 * cs_direction * c_s * B_dot_n / sqrt(BB2)`), and also add the reflected impurity mass contribution `+ Qbnd(var_rhoimp)` into total mass density `Qbnd(var_rho)` so $\rho = \rho_D + \rho_{\text{imp}}$ remains consistent.
2. At `L607-L619`, move the density Jacobian from `Qjac(var_rhoimp, var_rho)` to `Qjac(var_rhoimp, var_rhoimp)` (retaining only the `c_s(rho)` sensitivity in `Qjac(var_rhoimp, var_rho)` and scaling `L612-L619` by `rhoimp0` instead of `rho0`).
