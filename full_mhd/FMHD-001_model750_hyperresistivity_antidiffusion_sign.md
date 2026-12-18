# FMHD-001: Hyper-Resistivity Sign Reversal (`+ eta_num` Anti-Diffusion!) in All 3 Induction Equations (`model750`)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. An unambiguous, silent sign reversal, but of an opt-in numerical stabiliser: `eta_num` defaults to `0` and no `model750` regression input sets it. At $\eta_{\text{num}} \ll \eta / k_\perp^2$ resistive damping $\eta k_\perp^2$ outweighs $\eta_{\text{num}} k_\perp^4$ (producing weaker grid-scale damping — the opposite of what the user requested), whereas in the low-$\eta$ core/X-point current-sheet regimes where users actually enable `eta_num` ($\eta \sim 10^{-8}\text{–}10^{-7}$, sub-element $k_\perp^2 \sim 10^7\text{–}10^8\,\text{m}^{-2}$, typical `eta_num = 1e-13..1e-11`), $+\eta_{\text{num}}k_\perp^4 > \eta k_\perp^2$ drives genuine short-wavelength anti-diffusion ($\gamma > 0$). The `+` sign is the pre-2023 full-MHD convention (negative `eta_num` input for damping) that `model710`–`712` dropped on 2023-01-13 (`a2b0c241d`) and `model750` kept because it was split from the earlier `model712`. `model750` is a flagship model, but `eta_num` is a numerical stabiliser outside its flagship workflows, and the rubric grades silent errors in such non-flagship opt-ins as `T1`. |
| **Category** | Full-MHD Induction Equations (`models/model750/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1758), [L1772](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1772), [L1786](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1786), [L2833](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2833), [L2908](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2908), [L2985](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2985) |
| **Affected Models** | `model750` ONLY (`model710`, `model711`, `model712` all use the correct `-` sign) |
| **Trigger Conditions** | `eta_num > 0` in `model750` |
| **Git Provenance** | [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09) |

---

## 1. Detailed Bug Description

In [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1758-L1786), all three components of the induction equation (`var_AR`, `var_AZ`, `var_A3`) and their matching Jacobians (`L2833, L2908, L2985`) carry **`+ eta_num`** instead of **`- eta_num`**:

```fortran
! models/model750/mod_elt_matrix_fft.f90:1758, 1772, 1786 (BUGGY: + instead of -!)
Qvec_p(var_AR) = ... + eta_ARAZ * eta_num * lap_Vstar * lap_AR
Qvec_p(var_AZ) = ... + eta_ARAZ * eta_num * lap_Vstar * lap_AZ
Qvec_p(var_A3) = ... +            eta_num * lap_Vstar * lap_A3
```

Compare [models/model712/mod_elt_matrix_fft.f90:L1438, L1452, L1466](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1438-L1466) and every other hyper-diffusive operator inside `model750` itself (`- visco_num`, `- D_perp_num`, `- ZK_*_perp_num`), all of which use `-`.

---

## 2. Mathematical Derivation & Proof

Dissipative fourth-order hyper-resistivity in the induction equation is:
$$\frac{\partial \mathbf{A}}{\partial t} = \dots - \eta_{\text{num}} \nabla_{\text{pol}}^4 \mathbf{A}, \qquad \eta_{\text{num}} > 0.$$
Integrating by parts twice against test function $v$ with vanishing boundary terms gives a **negative-definite** operator:
$$\int v\left(-\eta_{\text{num}} \nabla_{\text{pol}}^4 A\right) dV = -\int \eta_{\text{num}} (\nabla_{\text{pol}}^2 v)(\nabla_{\text{pol}}^2 A)\,dV.$$
With the `+` sign, setting $v = A$ yields $\frac{1}{2}\frac{d}{dt}\int A^2\,dV = +\eta_{\text{num}}\int (\nabla_{\text{pol}}^2 A)^2\,dV > 0$, solving the **ill-posed backward biharmonic equation** with exponential growth rate $\gamma(k_\perp) = +\eta_{\text{num}} k_\perp^4 > 0$!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_001`).

---

## 4. Impact Analysis

- Any `model750` run enabling positive hyper-resistivity `eta_num > 0` amplifies grid-scale magnetic modes as $e^{+\eta_{\text{num}} k_{\max}^4 t}$ instead of damping them, driving explosive numerical instability.

---

## 5. Fix Proposal

Change `+` to `-` in **both** `Qvec_p` ([L1758](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1758), `L1772`, `L1786`) and `Qjac_p` (`L2833`, `L2908`, `L2985`) — matching `model712` (`L1438/1452/1466` and `L2271/2335/2401`), since `ELM = (1+zeta)*Pjac - tstep*theta*Qjac_p` (`L4484`) automatically negates `Qjac_p` into a positive-definite damping matrix.
