# RMHD-038: `model002`/`003` Uninitialized 2D `node%deltas`, Missing `* BigR` Hyper-Viscosity, Missing `model003` `T_corr` & Overwritten `(u,T)` Jacobians, & Unguarded `Z_xpoint(2)` Across `temperature_{i,e}` and `model{305,306,333}`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-038` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (2D `n_tor = 1` `model002`/`003` Never Initialize `node%deltas` [`sNaN` Crash under `DEBUG=1`] & 3D Overwrites `deltas` Inside `Poisson`; Missing Cylindrical `* BigR` on `visco_num[_T]`; `model003` Drops `dT_or_Te_corr_dT` & Overwrites `amat(var_u, var_T)`; & Unguarded `Z_xpoint(2)` Reads Before `xcase2` Check Across 5 Shared/Model Files)** |
| **Category** | Reduced-MHD Slab/Tokamak PDE Operators, Initial Conditions & Shared Temperature Profiles (`models/model{002,003,199,305,306,333}/*`, `models/temperature_{i,e}.f90`) |
| **Affected File(s)** | [models/model002/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initial_conditions.f90#L128-L149); [models/model003/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/initial_conditions.f90#L180-L201); [models/model002/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/mod_elt_matrix_fft.f90#L392), [L516](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/mod_elt_matrix_fft.f90#L516); [models/model003/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/mod_elt_matrix_fft.f90#L480-L502), [L560](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/mod_elt_matrix_fft.f90#L560), [L706](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/mod_elt_matrix_fft.f90#L706), [L713-L718](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/mod_elt_matrix_fft.f90#L713-L718); [models/temperature_i.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_i.f90#L102-L123); [models/temperature_e.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_e.f90#L102-L123); [models/model305/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_sources.f90#L44-L53), [L127-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_sources.f90#L127-L135); [models/model306/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_sources.f90#L44-L53), [L127-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_sources.f90#L44-L53); [models/model333/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_sources.f90#L45-L54), [L137-L145](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_sources.f90#L137-L145); [models/model199/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_sources.f90#L59-L84) |
| **Affected Models** | `model002`, `model003`, `model199`, `model305`, `model306`, `model333`, plus all 2T models calling `temperature_i` / `temperature_e` (`401`, `502`, `600`, `711`, `712`, `750`) |
| **Trigger Conditions** | **Bug 1:** Every 2D (`n_tor = 1`) or 3D `Gears` Step-1 run of `model002`/`003`; **Bug 2:** `visco_num > 0` (`002`/`003`) or `visco_T_dependent = .true.` (`003`); **Bug 3:** Single-null (`LOWER_XPOINT`/`UPPER_XPOINT`) runs under `-ffpe-trap=invalid` (`DEBUG=1`) when `Z_xpoint(2)` is uninitialized; **Bug 4:** `model199::velocity` callers |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `model002` & `model003` Never Initialize `node%deltas` for 2D (`n_tor == 1`) & Corrupt `deltas` for 3D (`initial_conditions.f90`)

In [models/model002/initial_conditions.f90:L128-L149](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initial_conditions.f90#L128-L149) and [models/model003/initial_conditions.f90:L180-L201](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/initial_conditions.f90#L180-L201), `node%deltas` is never zeroed before:
```fortran
do in = 2, n_tor
  call Poisson(..., i_harm=in)
  do i=1, node_list%n_nodes
    node_list%node(i)%values(in,:,var_w) = node_list%node(i)%deltas(1,:,1)
    node_list%node(i)%deltas = 0.d0
  enddo
enddo
```
- **2D (`n_tor == 1`):** The `do in = 2, n_tor` loop executes **zero iterations**, leaving `node%deltas` (`tr_allocate`d without initialization in `data_structure.f90`) 100% uninitialized (`sNaN` crash on Step 1 when `mod_elt_matrix_fft.f90` reads `deltas` for `zeta`, or heap garbage under `Gears`).
- **3D (`n_tor >= 2`):** Each `Poisson` iteration overwrites `deltas` before all nodes/harmonics are cleanly reset if `Poisson` exits early or `i_harm > 1`.

### 1.2 Missing Cylindrical `* BigR` Weight on `visco_num` (`model002`/`003`) & Missing `dT_or_Te_corr_dT` + Overwritten `amat(var_u, var_T)` in `model003`

1. **Missing `* BigR` on Biharmonic Hyper-Viscosity (`model002:392, 516`, `model003:560, 706`):** Every term in the `model002` and `model003` weak forms carries the cylindrical volume factor `BigR * xjac`, except biharmonic hyper-viscosity:
   ```fortran
   - visco_num_T * (v_xx + v_yy)*(w0_xx + w0_yy) * xjac * tstep
   ```
   (and its Jacobian `amat(var_u, var_w)`), omitting `* BigR` (`R_geo` error, e.g., `3×–6×` on tokamak/curved-slab aspect ratios).
2. **`model003` Temperature-Dependent Viscosity Chain-Rule & Overwrite (`model003/mod_elt_matrix_fft.f90:480-502, 713-718`):**
   - `L480-L502` differentiates `visco_T = visco * (T_0 / T0_corr)**1.5` and `visco_num_T` without multiplying `dvisco_dT`, `d2visco_dT2`, or `dvisco_num_dT` by `dT_or_Te_corr_dT` (creating a non-zero tangent slope inside the clamped `T < T_min` region where `T0_corr` is constant!).
   - `L713-L718` first assigns `amat(var_u, var_T) = ... - dvisco_num_dT * ...` (`L713-L715`) and immediately **overwrites** `amat(var_u, var_T) = ...` without `amat(var_u, var_T) +` on `L716-L718`, silently discarding the `dvisco_num_dT` Jacobian contribution!

### 1.3 Unguarded `Z < Z_xpoint(2)` Evaluation Before `xcase2` Check (`temperature_{i,e}.f90`, `model{305,306,333}/mod_sources.f90`) & Unassigned `model199::velocity` Outputs

- In [models/temperature_i.f90:L102-L123](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_i.f90#L102-L123), [models/temperature_e.f90:L102-L123](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_e.f90#L102-L123), and `heat_source` / `particle_source` in [models/model305/mod_sources.f90:L44-L53, L127-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_sources.f90#L44-L53), [models/model306/mod_sources.f90:L44-L53, L127-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_sources.f90#L44-L53), and [models/model333/mod_sources.f90:L45-L54, L137-L145](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_sources.f90#L45-L54), `in_pf_low = (Z < Z_xpoint(1))` and `in_pf_up = (Z > Z_xpoint(2))` are evaluated unconditionally **before** checking `xcase2`. In single-null `LOWER_XPOINT` runs where `Z_xpoint(2)` is uninitialized (`sNaN` under `DEBUG=1`), `Z > Z_xpoint(2)` immediately traps `FE_INVALID` (`SIGFPE`).
- In [models/model199/mod_sources.f90:L59-L84](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_sources.f90#L59-L84), `subroutine velocity` declares `dV_dpsi, d2V_dpsi2, d3V_dpsi3` as `intent(out)` but never assigns `d2V_dpsi2` or `d3V_dpsi3` (leaving caller variables undefined per ISO Fortran).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_038`).

---

## 3. Fix Proposals

1. Zero `node_list%node(i)%deltas = 0.d0` across all nodes unconditionally at the start of `model002/initial_conditions.f90` and `model003/initial_conditions.f90`.
2. Multiply the `visco_num[_T]` RHS and Jacobian terms by `* BigR` in `model002` and `model003`; multiply `dvisco_dT`, `d2visco_dT2`, and `dvisco_num_dT` by `dT_or_Te_corr_dT` (`**2` on second derivative) and accumulate `amat(var_u, var_T) = amat(var_u, var_T) + ...` at `model003/mod_elt_matrix_fft.f90:716`.
3. Guard `in_pf_low` and `in_pf_up` behind `xcase2` checks (`LOWER_XPOINT` / `UPPER_XPOINT` / `DOUBLE_NULL`) in `temperature_{i,e}.f90` and `model{305,306,333}/mod_sources.f90`, and assign `d2V_dpsi2` and `d3V_dpsi3` in `model199/mod_sources.f90`.
