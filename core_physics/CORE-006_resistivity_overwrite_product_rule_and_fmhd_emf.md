# CORE-006: `resistivity()` Overwrites `eta_T` Before Product-Rule Differentiation + `model750` Induction Omits $\nabla_{\rho,\rho_{\text{imp}}}\eta \times \mathbf{B}$

| Field | Value |
|---|---|
| **Bug ID** | `CORE-006` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`; escalated from `RMHD-TIER3` item 5.1) |
| **Severity** | **Critical — T0** *(re-graded to T1, then restored to T0 on 2026-12-18 under the flagship-workflow rule)*. The default-on path (pure D, `eta_coul_log_dep = .true.` since `245250aa6`, 2023-11-24) makes $\eta$ depend on density only through $\ln\Lambda$ ($\partial\ln\eta/\partial\ln n_e = -0.5/\ln\Lambda \approx -0.03$), so the missing $\nabla_\rho\eta$ term and the extra $\ln\Lambda/\ln\Lambda_0$ factor amount to about $1\text{–}4\%$ of $\nabla\eta$ in a resistive-order, perpendicular EMF term of the `model750` induction RHS (T3 on its own). In `model600` every derivative enters only the Jacobian (T3–T4). The `T0` rating rests on `model750` impurity SPI/MGI runs (`with_impurities = .true.`), a flagship workflow: there $\nabla\eta$ omits the impurity-density gradient and inflates the $Z_{\text{eff}}(T)$ term by `eta_coef` ($1.7\text{–}3.5\times$ for plume $Z_{\text{eff}} = 2\text{–}5$; $6.5\text{–}11\times$ only for $Z_{\text{eff}} = 10\text{–}18$), an $O(1)$ error in $\nabla\eta$ inside SPI/MGI plumes where resistivity dominates. |
| **Category** | Shared Resistivity Derivatives (`models/mod_plasma_functions.f90`) & Full-MHD Induction (`models/model750/`) |
| **Affected File(s)** | [models/mod_plasma_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L198-L231); [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1597-L1605), [L1754](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1754), [L1768](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1768), [L1784](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1784) |
| **Affected Models** | Converged PDE RHS in **`model750`** (even for pure D!); Newton Jacobians in **`model600`** and **`model750`** (`model501`/`model502` are **NOT affected** — neither calls `resistivity()`) |
| **Trigger Conditions** | **DEFAULT-ON in 100% of `model600` and `model750` runs** (`eta_coul_log_dep = .true.` and `eta_T_dependent = .true.` by default in [preset_parameters.f90:L27-L28](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L27-L28)); amplified further when `with_impurities = .true.` |
| **Git Provenance** | [`7b97e1087d`](https://github.com/iterorganization/JOREK/commit/7b97e1087d5f0cf67edb5b25225c4b3889ccab91) (2023-07-27 — `L199`) & [`4432c7b6ea`](https://github.com/iterorganization/JOREK/commit/4432c7b6eafea90a95eaf1891af28a923d6239d5) (2023-11-09 — `L218`) in `mod_plasma_functions.f90`; [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) / [`7ae7f462b5`](https://github.com/iterorganization/JOREK/commit/7ae7f462b57d81c572cde4be2fba92c4231ca2f4) (2023) in `model750` |

---

## 1. Detailed Bug Description

1. **In [models/mod_plasma_functions.f90:L198-L231](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L198-L231):**
   `eta_T` is overwritten with `eta_T * eta_coef` (`L199`) and `eta_T * lnA / lnA_center` (`L218`) **before** being used as the undifferentiated base resistivity in `deta_dr0`, `deta_drimp0`, and `deta_dT` — AND `deta_dT` is likewise overwritten (`L207`, `L220`) **before** being used in `d2eta_d2T` (`L210`, `L223`, consumed by `model750:2645-2647`)!
   ```fortran
   eta_T       = eta_T * eta_coef                                                ! BUG: mutates eta_T first!
   deta_dr0    = eta_T * deta_coef_dZeff * dZ_eff_dr0 * dr0_corr_dn              ! Extra factor of eta_coef!
   deta_drimp0 = eta_T * deta_coef_dZeff * dZ_eff_drimp0 * drimp0_corr_dn        ! Extra factor of eta_coef!
   deta_dT     = deta_dT * eta_coef + eta_T * deta_coef_dZeff * dZ_eff_dT        ! Extra factor of eta_coef!
   ...
   eta_T       = eta_T * lnA / lnA_center                                        ! BUG: mutates eta_T again!
   deta_dT     = (deta_dT * lnA + eta_T * dlnA_dT) / lnA_center                  ! Extra factor of lnA/lnA_center!
   ```
2. **In Full-MHD [models/model750/mod_elt_matrix_fft.f90:L1597-L1605](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1597-L1605):**
   Unlike reduced-MHD (where `deta_dT` enters only Jacobians), Full-MHD integrates $-\int \eta\,\mathbf{v}\cdot(\nabla\times\mathbf{B})\,dV$ by parts directly in the **PDE RHS** (`L1754, L1768, L1784`) using `eta_R, eta_Z, eta_p` — which BOTH uses the buggy `deta_dT` AND completely omits the density-gradient terms `+ deta_drho0 * rho0_{R,Z,p} + deta_drhoimp0 * rhoimp0_{R,Z,p}`!

---

## 2. Mathematical Derivation & Proof

1. Let $\eta = \eta_0(T)\, f(Z_{\text{eff}}(T, \rho, \rho_{\text{imp}}))\, \frac{\ln\Lambda}{\ln\Lambda_0}$. By the product rule:
   $$\frac{\partial\eta}{\partial T} = \left(\eta_0' f + \eta_0 f'\frac{\partial Z_{\text{eff}}}{\partial T}\right)\frac{\ln\Lambda}{\ln\Lambda_0} + \eta_0 f \frac{(\ln\Lambda)'}{\ln\Lambda_0}.$$
   Because `L199` overwrites $\eta_0 \to \eta_0 f$, `L207` computes $\eta_0 f^2$ on the $Z_{\text{eff}}$-derivative term — amplifying it by an extra factor of **`eta_coef` $\approx 6.5\text{–}11\times$** in Argon plasmas! Similarly `L218` amplifies the $\ln\Lambda$-derivative term by an extra factor of $\ln\Lambda / \ln\Lambda_0$.
2. In Full-MHD induction:
   $$\int\left[-\eta\nabla\times\mathbf{v} - (\nabla\eta_{\text{coded}})\times\mathbf{v}\right]\cdot\mathbf{B}\,dV = -\int\eta\mathbf{v}\cdot(\nabla\times\mathbf{B})\,dV + \int\left[(\nabla\eta_{\text{coded}} - \nabla\eta_{\text{true}})\times\mathbf{B}\right]\cdot\mathbf{v}\,dV.$$
   Any error in $\nabla\eta_{\text{coded}}$ (both the missing $\nabla_{\rho,\rho_{\text{imp}}}\eta$ terms and the $f\times$-inflated $\partial\eta/\partial T$) injects a **spurious non-conservative volumetric EMF** $(\nabla\eta_{\text{coded}} - \nabla\eta_{\text{true}})\times\mathbf{B}$ into all three components of $\partial_t\mathbf{A}$! Because `eta_coul_log_dep = .true.` by default, `deta_drho0 /= 0` via $\ln\Lambda(n_e, T_e)$ even in pure-D runs (`with_impurities = .false.`)!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_006`).

---

## 4. Impact Analysis

- **Full-MHD `model750` (`with_impurities = .true.` or `eta_coul_log_dep = .true.`):** Converged magnetic evolution is directly corrupted by spurious volumetric EMF across every impurity plume or density gradient!
- **Reduced-MHD (`model600`):** Degrades Newton convergence (Jacobian-only).

---

## 5. Fix Proposal

1. In [models/mod_plasma_functions.f90:L198-L231](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L198-L231), save **both** `eta_base = eta_T` and `deta_dT_base = deta_dT` before mutating `eta_T` and `deta_dT` (or compute `d2eta_d2T` first, then `deta_dT`/`deta_dr*`, then `eta_T`) in both the `with_impurities` (`L199-L212`) and `eta_coul_log_dep` (`L218-L231`) blocks; also add `**2` on `dTe_corr_eV_dT` in `coulomb_log_ei` (`L117, L121`).
2. In [models/model750/mod_elt_matrix_fft.f90:L1597-L1605](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1597-L1605), include `+ deta_drho0 * rho0_{R,Z,p} + deta_drhoimp0 * rhoimp0_{R,Z,p}` in `eta_R, eta_Z, eta_p` (`rhoimp0_{R,Z,p}` are zero-initialized at `L1223`, so this is safe with or without impurities; also linearize the $\rho$/$\rho_{\text{imp}}$ terms in `L2645-2648`).
