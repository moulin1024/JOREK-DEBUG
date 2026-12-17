# RMHD-019: `model305` & `model306` Mach-1 `Vpar` Overwriting `var_jec/jec2` + Guaranteed `NaN` for `n_tor >= 2`, Hard Compile Failures, & Broken `Vt0` Rotation Source

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-019` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Compile Failure, `var_jec` Corruption + Guaranteed `NaN` in 3D Open-Field-Line Runs, & Wrong Parallel Velocity Source)** |
| **Category** | ECCD Reduced-MHD (`models/model305/`, `models/model306/`) |
| **Affected File(s)** | [models/model305/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/initial_conditions.f90#L62-L63), [L115-L136](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/initial_conditions.f90#L115-L136), [L240-L248](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/initial_conditions.f90#L240-L248); [models/model306/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/initial_conditions.f90#L61-L62), [L114-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/initial_conditions.f90#L114-L135), [L264-L272](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/initial_conditions.f90#L264-L272); [models/model305/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_boundary_matrix_open.f90#L134); [models/model306/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix.f90#L7), [L262-L354](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix.f90#L262-L354), [L1309-L1380](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix.f90#L1309-L1380); [models/model306/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix_fft.f90#L7-L8); [models/model305/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix.f90#L257-L349), [L1278-L1349](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix.f90#L1278-L1349) |
| **Affected Models** | `model305` (8-var ECCD), `model306` (9-var dual-ECCD) |
| **Trigger Conditions** | **Live Default** for Bugs 1–2 (build + open-boundary init); **Live Opt-In** for Bugs 3–4 (`normalized_velocity_profile = .false.`, `tgnum(6) /= 0`) |
| **Git Provenance** | Legacy `model305` & `model306` ECCD branches ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **Mach-1 Initialization Overwrites `var_jec`/`var_jec2` & Evaluates `Inf * 0 = NaN` for All `n_tor >= 2` (`model305:240-248`, `model306:264-272`):**
   ```fortran
   do in=1,n_tor
     T0   = node_list%node(i)%values(in,1,6)
     node_list%node(i)%values(in,1,n_var) = direction / Btot * sqrt(GAMMA * T0)
     T0_s = node_list%node(i)%values(in,2,6)
     node_list%node(i)%values(in,2,n_var) = BigR_s/(BigR*Btot)*sqrt(GAMMA*T0) + 0.5d0/Btot*sqrt(GAMMA/T0)*T0_s
   ```
   - Copied from 7-variable `model303` where `n_var == var_Vpar == 7`. In `model305` (`n_var = 8 = var_jec`) and `model306` (`n_var = 9 = var_jec2`), this writes Mach-1 flow into the **ECCD current variable** while leaving `var_Vpar` (`7`) equal to `0.d0`, causing downstream `0.0/0.0 = NaN` at `mod_boundary_matrix_open.f90:134` (`normal = (Vpar0*ps0_s)/abs(Vpar0*ps0_s)`).
   - Because `values(2:n_tor, :, 6)` are zeroed earlier (`305:184`, `306:208`), every non-axisymmetric harmonic `in >= 2` evaluates `sqrt(GAMMA / 0.0) * 0.0 = Inf * 0.0 = NaN`, poisoning initialization before step 1!
2. **Hard Compile-Time Build Failures (`model305`/`306/initial_conditions.f90` & `model306/mod_elt_matrix*.f90`):**
   - `Omega, dOmega_dpsi, dOmega_dz, dOmega_dpsi2, dOmega_dz2, dOmega_dpsi_dz` are used under `implicit none` without declaration in both `model305` and `model306`.
   - `construct_matrix_mod.f90:66-80` passes `aux_nodes` to `element_matrix` / `element_matrix_fft` via explicit interface, whereas `model306/mod_elt_matrix.f90:7` omits `aux_nodes` and `model306/mod_elt_matrix_fft.f90:7-8` puts `ELM_pnn` (`real*8`) in that positional slot.
3. **Parallel Velocity Source `Vt0` Ignores `normalized_velocity_profile = .false.` (`model305:257-349`, `model306:262-354`):**
   Sets `Vt0 = V_source` directly instead of $\frac{2\pi R^2}{F_0}\Omega(\psi)$ (and omits $\frac{4\pi R}{F_0}\Omega$ from `Vt0_x`), driving viscous parallel-momentum relaxation toward a completely wrong target profile (off by $\frac{2\pi R^2}{F_0}$).
4. **Taylor–Galerkin `TG_num6` Uses `BigR**2` Instead of `BigR**3` (`model305:1278-1349`, `model306:1309-1380`):**
   All 8 $E\times B$ TG energy Jacobians (`amat_62/65/66`) are off by factor $R$ ($3\times$ JET, $6.2\times$ ITER) relative to the $R^3$ RHS.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_019`).

---

## 3. Fix Proposals

1. Replace `n_var` with `var_Vpar` (`7`), restrict Mach-1 initialization to `in = 1`, and zero `values(2:n_tor, :, var_Vpar)`.
2. Declare `Omega, dOmega_*` in `model305`/`306/initial_conditions.f90`, and add `type(type_node), optional :: aux_nodes(n_vertex_max)` to `model306/mod_elt_matrix*.f90`.
3. Scale `Vt0` and `Vt0_x/y` by $\frac{2\pi R^2}{F_0}$ when `.not. normalized_velocity_profile`, and change `BigR**2` to `BigR**3` in `TG_num6` `amat_62/65/66`.
