# FMHD-004: All Diamagnetic, Hall ($\nabla_\parallel p_e$), and Neoclassical ($V_{\text{neo}}$) Terms Cut in Half (`tau_IC = tauIC` Instead of `2*tauIC`) (`model711`, `model712` & `model750`)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-004` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (50% Reduction in All Two-Fluid / Diamagnetic / Hall / Neoclassical Physics)** |
| **Category** | Full-MHD Two-Fluid Physics (`models/model711/`, `models/model712/`, `models/model750/`) |
| **Affected File(s)** | [models/model711/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model711/mod_elt_matrix_fft.f90#L1095-L1122), [mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model711/mod_boundary_matrix_open.f90#L284-L285); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_elt_matrix_fft.f90#L1151-L1178), [mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_boundary_matrix_open.f90#L281-L282); [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L1464-L1491), [mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_boundary_matrix_open.f90#L348-L349) |
| **Affected Models** | `model711`, `model712`, `model750` (both 1T and 2T; `model710` uses total `p0`/`T0` so `tauIC` is exact there) |
| **Trigger Conditions** | Any `model711`, `model712`, or `model750` simulation with `tauIC /= 0` |
| **Git Provenance** | Originated in `model711` commit [`9e36098ce`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280), inherited into `model712` and `model750` ([`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520), 2023-02-09) |

---

## 1. Detailed Bug Description

In [models/model750/mod_elt_matrix_fft.f90:L1464-L1491](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L1464-L1491) (and identically in `model712:L1151-L1178`):

```fortran
tau_IC = tauIC                                                              ! BUG: should be 2.d0 * tauIC!
VdiaR0 = tau_IC*F0 / (R * rho0_corr * BB2) * (  BZ0*pi0_p - R*Bp0*pi0_Z)    ! Uses ion pressure pi0 = p0/2!
VdiaZ0 = tau_IC*F0 / (R * rho0_corr * BB2) * (R*BP0*pi0_R -   BR0*pi0_p)
VdiaP0 = tau_IC*F0 / (    rho0_corr * BB2) * (  BR0*pi0_Z -   BZ0*pi0_R)
...
Vneo   = +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2 / Btht * ( BR0*Bp0*Ti0_Z - BZ0*Bp0*Ti0_R) ! Uses Ti0 = T0/2!
...
Qvec_p(var_AR) = ... + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe           ! Uses pe0 = p0/2!
```

---

## 2. Mathematical Derivation & Proof

By JOREK's standard input convention (`models/mod_plasma_functions.f90:45`, `docs/howto/physics_options/physical_terms/diamag.md`), the diamagnetic parameter `tauIC` includes a factor of **2 in the denominator** specifically so that single-$T$ models using total pressure $p = 2 p_i$ can write `tauIC * grad(p)`:
$$\tau_{\text{IC}} \equiv \frac{m_i}{2 e F_0 \sqrt{\mu_0 \rho_0}} \quad\Longrightarrow\quad \mathbf{v}_i^* = \frac{m_i}{e\sqrt{\mu_0 \rho_0}}\frac{\mathbf{B}\times\nabla p_i}{\rho B^2} = \frac{\mathbf{2}\,\tau_{\text{IC}} F_0}{\rho B^2}\,\mathbf{B}\times\nabla p_i.$$

Single-$T$ `model710` uses total `p0` ($= 2 p_i$) and `T0` ($= 2 T_i$), so `tauIC * F0 * grad(p0)` gives the exact $2\tau_{\text{IC}} F_0 \nabla p_i$. Two-$T$ RMHD models (`model401`, `model600`) explicitly write `2.d0 * tauIC` wherever `Pi0`, `Pe0`, or `Ti0` appear. When `model712` and `model750` switched to `pi0`, `pe0`, and `Ti0` (including 1T `model750`, which sets `pi0 = 0.5*p0`, `pe0 = 0.5*p0`, `Ti0 = 0.5*T0`!), they kept `tau_IC = tauIC`, halving **every** diamagnetic velocity, Hall EMF, neoclassical poloidal flow, and open-boundary diamagnetic flux by **$0.5\times$**!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_004`).

---

## 4. Impact Analysis

- Every `model712` and `model750` simulation with `tauIC /= 0` (ELM stabilization, pedestal $E_r$ well, tearing/kink diamagnetic rotation, neoclassical poloidal rotation) gets **50% weaker** diamagnetic stabilization, Hall reconnection, and neoclassical rotation than physical units and than `model600`/`model710` for the identical input `tauIC`.

---

## 5. Fix Proposal

Set `tau_IC = 2.d0 * tauIC` at [model711/mod_elt_matrix_fft.f90:L1095](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model711/mod_elt_matrix_fft.f90#L1095), [model712/mod_elt_matrix_fft.f90:L1151](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_elt_matrix_fft.f90#L1151), and [model750/mod_elt_matrix_fft.f90:L1464](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L1464), and multiply `tauIC` by `2.d0` in the open-boundary diamagnetic density flux terms (`model711:284-285, 387-403`, `model712:281-282, 387-403`, `model750:348-349, 461-477`). *(Also check 1T `model750` temperature Jacobians `VdiaR0_Ti__p`, `BgradPe_Te__p`, `rhoVdiaR0_Ti` at `L2213, 2299` & open BC `L468, 575`, which use `Ti = bf` rather than `0.5*bf`.)*
