# RMHD-018: Classic `model303` & `model401` Open-BC Closed-Wall Corruption, `NEO` Unreset `amat(7,2)` & Unregularized `1/Btheta2**2` NaN, Uncapped `eta_T_ohm`, `bn_b` Sign Flip, & `TG_num6/8` $R$-Error

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-018` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Closed-Wall `Zbig=1e12` Mach-1 Corruption, Unreset `NEO` Jacobian Matrix Blow-Up, `1/0=Inf` at Axis/X-Point, & $3\times 10^4\times$ Uncapped Ohmic Heating)** |
| **Category** | Classic Reduced-MHD (`models/model303/`, `models/model401/`) |
| **Affected File(s)** | [models/model303/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_matrix_open.f90#L193-L290); [models/model401/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_boundary_matrix_open.f90#L233-L345); [models/model401/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L607-L623), [L1326](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L1326), [L1573-L1656](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L1573-L1656), [L1756-L1765](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L1756-L1765); [models/model303/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L618-L634), [L1222-L1229](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L1222-L1229), [L1327](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L1327), [L1499-L1575](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L1499-L1575), [L1689](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L1689), [L1800](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_elt_matrix_fft.f90#L1800); [models/model303/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L453-L479); [models/model401/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_boundary_conditions.f90#L453-L481); [models/model303/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/initial_conditions.f90#L125-L137); [models/model401/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initial_conditions.f90#L139-L151) |
| **Affected Models** | `model303`, `model401` |
| **Trigger Conditions** | **Live Opt-In:** `bc_natural_open = .true.` (Bug 1); `NEO = .true.` (Bug 2); `eta_ohmic > 0` in X-point runs (Bug 3); `vpar_smoothing = .true.` (Bug 4); `tgnum(6/8) /= 0` (Bug 5); `normalized_velocity_profile = .false.` (Bug 6) |
| **Git Provenance** | Legacy `model303` & `model401` implementations ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **Unfiltered `boundary_matrix_open` Imposes Random-Sign `Zbig=1e12` Mach-1 Flow on Closed Walls (`model303:193-290`, `model401:233-345`):**
   `construct_matrix_mod.f90:159-189` calls `boundary_matrix_open` on ALL boundary edges including closed flux-surface walls (`bnd = 2`). Neither `model303` nor `model401` filters by `nodes(vertex(:))%boundary`. Under `mach_one_bnd_integral = .true.`, `Zbig = 1.d12` is written into `RHS(ij7)` and off-diagonal `ELM(ij7, kl*)` with random `normal_sign = ±1` (from roundoff $\mathbf{b}\cdot\mathbf{n} \sim \pm 10^{-16}$), and `mod_boundary_conditions.f90:355-357` only overwrites the diagonal without clearing `RHS` or off-diagonals — imposing **random-sign Mach-1 flow on closed walls**. Moreover, `model303:193` hardcodes `max(T0, 1.d-6)` (inflating $c_s$ up to **$10\times$** at `T_1 = 1e-8`), and both hardcode `direction(2)` / `* 3.d0` (OOB / wrong derivative for `n_order >= 5`).
2. **`NEO = .true.` Matrix Blow-Up & `1/0 = Inf` (`model401:1763` & `model303:1327, 1689, 1800`):**
   - **`model401:1763`:** `amat(7,2) = amat(7,2) - ...` is **never reset** inside the `(i,j,ms,mt,mp,im,k,l,in)` loops (only zeroed once at `L195`), accumulating across $\ge 4096\,n_{\text{plane}}$ iterations ($O(10^3\text{–}10^5)\times$ matrix corruption!). Plus wrong sign `-Btheta2_psi` at `L1326`.
   - **`model303:1689`:** Divides by unregularized `Btheta2**2` (missing `+ epsil`), producing **`Inf`/`NaN`** at magnetic axis and X-point ($B_\theta^2 \to 0$); `amat_27` (`L1327`) omits `Btheta2/(Btheta2+epsil)` (**$1000\times$** error for `epsil = 1e-3`), and `amat_77` (`L1800`) omits `Btheta2/(Btheta2+epsil)`.
3. **Uncapped `eta_T_ohm` in Cold X-Point SOL (`model303:618-634`, `model401:607-623`):**
   While `eta_T` is capped at `T_min` when `xpoint2 .and. T0 < T_min`, `eta_T_ohm` has no `T_min` cap. At `T_min = 1e-5` and edge `T_1 = 1e-8`, Ohmic heating $\eta_{T,\text{ohm}}(j/R)^2$ exceeds magnetic dissipation $\eta_T(j/R)^2$ by **$(T_{\min}/T_1)^{3/2} = 31{,}623\times$**, violating energy conservation in cold SOL/divertor regions.
4. **`bn_b` Missing Edge-Orientation Sign Flip (`model303:453-479`, `model401:453-481`):**
   `bn_1` flips sign on `s=0` (`iv=1,4`) and `t=1` (`iv=3,4`), whereas `bn_b` does not — **inverting `factor_b` by $-1.000$** on 50% of boundary edges when `vpar_smoothing = .true.`.
5. **Taylor–Galerkin `TG_num6`/`TG_num8` $R$-Error (`model303:1499-1575`, `model401:1573-1656, 1918-2004`) & Initial $\partial_s\partial_t(R^2\Omega)$ Typos (`model303:125, 136-137`, `model401:139, 150-151`):**
   All $E\times B$ TG energy Jacobians use `BigR**2` instead of `BigR**3` ($3\text{–}10\times$ error); `initial_conditions.f90` writes `x(1,2,1)**2` (should be `x(1,2,1)*x(1,3,1)`) and `x(1,3,2)*x(1,3,2)` (should be `x(1,3,2)*x(1,2,2)`), plus dropped `deta_num_dT`/`dvisco_num_dT` Jacobians (`303:1195,1304`; `401:1420`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_018`).

---

## 3. Fix Proposals

1. Filter boundary types in `model303`/`401` `mod_boundary_matrix_open.f90` matching `model600`, replace hardcoded `1.d-6` with `T_min`, and generalize to `n_degrees_1d`.
2. Reset `amat(7,2) = 0.d0` inside the loop in `model401:1763`; add `+ epsil` at `model303:1689` and multiply `amat_27`/`amat_77` by `Btheta2/(Btheta2+epsil)`.
3. Apply the `xpoint2 .and. T < T_min` cap to `eta_T_ohm` in `model303`/`401`, apply the edge sign flip to `bn_b`, replace `BigR**2` with `BigR**3` in `TG_num6/8`, and fix the 3 cross-derivative typos in `initial_conditions.f90`.
