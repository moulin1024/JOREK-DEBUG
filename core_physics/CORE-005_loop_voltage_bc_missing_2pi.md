# CORE-005: `loop_voltage` Boundary Condition Missing Factor $1/(2\pi)$ ($6.283\times$ Too Large) (`model600` & `model183`)

| Field | Value |
|---|---|
| **Bug ID** | `CORE-005` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Silent $2\pi = +528\%$ Loop-Voltage / Ohmic-Drive Overestimate)** |
| **Category** | Boundary Conditions — Toroidal Loop Voltage (`models/model600/`, `models/model183/`) |
| **Affected File(s)** | [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L355-L366); [models/model183/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L97-L108) |
| **Affected Models** | `model600`, `model183` |
| **Trigger Conditions** | **Opt-in** `loop_voltage /= 0.d0` (default `0.d0`, `preset_parameters.f90:387`) with fixed-boundary $n=0$ $\psi$ (`.not. is_freebound(1, var_psi)`) |
| **Git Provenance** | **[`29f7a92e18`](https://github.com/iterorganization/JOREK/commit/29f7a92e18756d10744672de62250472e7de6654)** (**2024-02-01** — removed `/(2.d0*PI)` from [`7feb436e`](https://github.com/iterorganization/JOREK/commit/7feb436e00cbbbfc6a15e9ba8e666ef1e0073bde) in `model600`; [`c445e08a52`](https://github.com/iterorganization/JOREK/commit/c445e08a52130a84ea5fdbbfe176d70f294c6945) in Aug 2025 only renamed `MASS_PROTON`); copied to `model183` in [`90415cdd`](https://github.com/iterorganization/JOREK/commit/90415cdd6c7495c3fd570e540e034fa078408ef9) (2026-05-07) |

---

## 1. Detailed Bug Description

In both [models/model600/mod_boundary_conditions.f90:L355-L366](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L355-L366) and [models/model183/mod_boundary_conditions.f90:L97-L108](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L97-L108), the boundary poloidal-flux ramp driving a prescribed toroidal loop voltage $V_{\text{loop}}$ (in Volts) is implemented as:

```fortran
! models/model600/mod_boundary_conditions.f90:359-363 (BUGGY: missing / (2.d0 * PI)!)
call boundary_conditions_add_RHS(       &
          index_node, k, in,     &
          index_min, index_max,  &
          RHS_loc, ZBIG*(loop_voltage*sqrt(MU_ZERO*central_density*central_mass*ATOMIC_MASS_UNIT*1.d20))* tstep, &
          a_mat%i_tor_min, a_mat%i_tor_max)
```

---

## 2. Mathematical Derivation & Proof

In JOREK's coordinate and normalization convention (`docs/physics/normalization.md:L22, L38`):
- $\mathbf{B} = F_0\nabla\phi + \nabla\psi\times\nabla\phi$, so $\psi = R A_\phi = \Phi_{\text{pol}} / (2\pi)$ has SI units $[\text{T}\cdot\text{m}^2] = [\text{Wb}\,\text{rad}^{-1}]$.
- Physical time is $t_{\text{SI}} = t_{\text{norm}}\, t_{\text{JOREK}}$ with $t_{\text{norm}} = \sqrt{\mu_0 \rho_0}$.

By Faraday's law integrated around a full toroidal loop $\oint R\,d\phi = 2\pi R$:
$$V_{\text{loop}} = \oint E_{\phi,\text{SI}}\,R\,d\phi = 2\pi R E_{\phi,\text{SI}} = -\frac{d\Phi_{\text{pol}}}{dt_{\text{SI}}} = -2\pi\frac{\partial\psi}{\partial t_{\text{SI}}}.$$

Therefore, the exact poloidal-flux increment per JOREK time step $\Delta t_{\text{JOREK}}$ is:
$$|\Delta\psi| = \frac{|V_{\text{loop}}|}{2\pi}\,\Delta t_{\text{SI}} = \frac{|V_{\text{loop}}|}{\mathbf{2\pi}}\sqrt{\mu_0 \rho_0}\,\Delta t_{\text{JOREK}}.$$

Omitting $1/(2\pi)$ drives an actual toroidal loop voltage of **$V_{\text{loop}}^{\text{actual}} = 2\pi V_{\text{loop}}^{\text{input}} \approx 6.2832\, V_{\text{loop}}^{\text{input}}$** (**$+528.3\%$ error**)!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_005`).

---

## 4. Impact Analysis

- Every `model600` simulation since **February 2024** (`29f7a92e18`) and `model183` simulation since May 2026 (`90415cdd`) specifying `loop_voltage /= 0` (current ramp-up, Ohmic current maintenance, runaway-electron electric field studies) applies **$6.283\times$ the requested loop voltage**, inflating inductive electric fields $E_\phi$, Ohmic heating, and $dI_p/dt$ by $2\pi$.

---

## 5. Fix Proposal

```diff
--- a/models/model600/mod_boundary_conditions.f90
+++ b/models/model600/mod_boundary_conditions.f90
@@ -359,7 +359,7 @@
                 call boundary_conditions_add_RHS(       &
                           index_node, k, in,     &
                           index_min, index_max,  &
-                          RHS_loc, ZBIG*(loop_voltage*sqrt(MU_ZERO*central_density*central_mass*ATOMIC_MASS_UNIT*1.d20))* tstep, &
+                          RHS_loc, ZBIG*(loop_voltage/(2.d0*PI)*sqrt(MU_ZERO*central_density*central_mass*ATOMIC_MASS_UNIT*1.d20))* tstep, &
                           a_mat%i_tor_min, a_mat%i_tor_max)
```
Apply the identical `/ (2.d0 * PI)` fix to [models/model183/mod_boundary_conditions.f90:L105](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L105) **AND add `PI` to `use constants, only: PI, MU_ZERO, ATOMIC_MASS_UNIT` at [L40](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L40)** (otherwise `model183` will fail to compile under `implicit none`!).
