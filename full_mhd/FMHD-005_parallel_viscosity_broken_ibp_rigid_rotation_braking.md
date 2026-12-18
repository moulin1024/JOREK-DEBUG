# FMHD-005: Broken Integration by Parts of Viscosity in Parallel Momentum (`var_Up`) Creates Spurious Volumetric Braking Torque on Rigid Rotation (All Full-MHD Models `model710`–`model750`)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-005` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2** *(re-graded from T0 on 2026-12-18)*. Silent, on by default (`visco = 1.d-5`) and present in all four full-MHD models, and the rigid-rotation derivation in §2 holds. In conventional aspect ratio ($a = R/3$), the spurious sink $2\mu/(\rho R^2)$ is about $2\text{–}5.6\%$ of the physical viscous diffusion rate of a sheared core rotation profile ($\nabla_\perp^2 u_\phi \sim -(4\text{ to }\pi^2)u_\phi/a^2$), giving braking times of about $88\,\text{ms}$ ($R = 1.65\,\text{m}$) to $1.2\,\text{s}$ ($R = 6.2\,\text{m}$) at the default viscosity ($10\times$ shorter at `visco = 1.d-4`), longer than typical full-MHD transients; in **spherical tokamaks** (MAST-U/NSTX-U, $a/R \approx 0.76, R \approx 0.85\,\text{m}$), the ratio rises to **$20\text{–}29\%$** with braking times of $2.3\text{–}23\,\text{ms}$. For general flows the error scales as $O(L_u/R)$ relative to the viscous force. |
| **Category** | Full-MHD Parallel Momentum Weak Form (`models/model710/`, `711/`, `712/`, `750/`) |
| **Affected File(s)** | [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1494-L1503); [models/model711/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L1327-L1336); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1512-L1523); [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1844-L1853), [L1699-L1706](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1699-L1706) |
| **Affected Models** | **All 4 Full-MHD models** (`model710`, `model711`, `model712`, `model750`) |
| **Trigger Conditions** | Unconditional whenever `visco > 0` |
| **Git Provenance** | [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09 in `model750`; inherited from `model712`) |

---

## 1. Detailed Bug Description

In Full-MHD `model712` and `model750`, equation 6 (`var_Up`) is the magnetic-field projection $\int (v\mathbf{B})\cdot(\mu\nabla^2\mathbf{u})\,dV$. Instead of differentiating the full vector test function $\mathbf{w} = v\mathbf{B}$ during integration by parts, the code pulls `BR0, BZ0, Bp0` **outside** the already-integrated-by-parts scalar component operators `Qvisc_UR/UZ/Up`:

```fortran
! models/model750/mod_elt_matrix_fft.f90:1844-1853 (BUGGY; identical in model712:1512-1523!)
Qvec_p(var_Up) = ... + BR0 * visco_T * Qvisc_UR__p &
                     + BZ0 * visco_T * Qvisc_UZ__p &
                     + Bp0 * visco_T * Qvisc_Up__p &
! where Qvisc_Up__p = -v_Z/R*(R*Up0_Z - UZ0_p) + (v_R + v/R)/R*(UR0_p - Up0 - R*Up0_R)
```

---

## 2. Mathematical Derivation & Proof

Take **stress-free rigid toroidal rotation** $\mathbf{u} = \Omega R\,\hat{\mathbf{e}}_\phi$ ($\Omega = \text{const}$) in a pure vacuum toroidal magnetic field $\mathbf{B} = (F_0 / R)\,\hat{\mathbf{e}}_\phi$ with constant viscosity $\mu$.
- **Exact physics:** $\nabla\cdot\mathbf{u} = 0$, $\nabla\times\mathbf{u} = -2\Omega\,\hat{\mathbf{e}}_Z = \text{const}$ (in JOREK's right-handed $(R, Z, \phi)$ coordinates) $\implies \mu\nabla^2\mathbf{u} \equiv \mathbf{0}$ identically everywhere! Zero viscous force!
- **Exact IBP with $\mathbf{w} = v\mathbf{B} = (v F_0 / R)\hat{\mathbf{e}}_\phi$:**
  $$\partial_R w_\phi + \frac{w_\phi}{R} = \frac{F_0}{R}\partial_R v \implies \int \mu\left(\partial_R w_\phi + \frac{w_\phi}{R}\right)(-2\Omega)\,R\,dR\,dZ\,d\phi = -2\mu\Omega F_0 \int \partial_R v\,dR\,dZ\,d\phi \equiv 0$$
  for every interior test function $v \in C_c^\infty$!
- **Coded weak form (pulling $B_\phi = F_0/R$ outside `Qvisc_Up__p`):**
  $$Q_{\text{visc},U_\phi}^{\text{p}} = -2\Omega\left(\partial_R v + \frac{v}{R}\right) \implies \int B_\phi \mu Q_{\text{visc},U_\phi}^{\text{p}}\,R\,dR\,dZ\,d\phi = -2\mu\Omega F_0 \int \left(\partial_R v + \frac{v}{R}\right) dR\,dZ\,d\phi = \mathbf{-2\mu\Omega F_0 \int \frac{v}{R}\,dR\,dZ\,d\phi} \neq 0!!$$
  Dividing out $B_\phi = F_0 / R$ reveals a **spurious volumetric braking force**:
  $$\rho\frac{\partial u_\phi}{\partial t} = -\frac{2\mu}{R^2}\,u_\phi,$$
  which artificially brakes stress-free rigid toroidal rotation and violates toroidal angular momentum conservation!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_005`).

---

## 4. Impact Analysis

- Unconditional in every `model710`, `model711`, `model712`, and `model750` run with `visco > 0`: imposes artificial braking rate $\gamma_{\text{spur}} = 2\mu / (\rho R^2)$ on toroidal rotation and corrupts parallel viscous forces wherever $\nabla\mathbf{B} \neq 0$ (sheared poloidal fields, X-points).

---

## 5. Fix Proposal

Evaluate the parallel-projected viscous weak form directly with vector test function $\mathbf{w} = v\mathbf{B}$ (using the already-computed derivatives $B_{R,R} \dots B_{\phi,\phi}$ at `model750:1612-1623` / `model712:1313-1324` — **fixing `Bp0_R`/`Bp0_Z` in `FMHD-006 §1.3.4` first!**), replacing `v_R -> (v*B)_R`, `v_Z -> (v*B)_Z`, `v_p -> (v*B)_p`, and update the matching Jacobians across all four models `model710`–`model750`.
