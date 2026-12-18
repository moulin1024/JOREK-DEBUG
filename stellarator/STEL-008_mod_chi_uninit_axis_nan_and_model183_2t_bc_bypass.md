# STEL-008: Stellarator `mod_chi.f90` Uninitialized `V_ml` / `l_pol_domm=0` OOB / Axis `xjac=0` NaN, `model183` 2T `dirichlet%Ti/Te` & `natural%Ti/Te` Guard Bypass, & `model180` Premature `T_0` Print

| Field | Value |
|---|---|
| **Bug ID** | `STEL-008` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`LIVE` Stellarator `mod_chi.f90` Uninitialized `V_ml` `sNaN` Crash, `l_pol_domm=0` Negative-Shift OOB, & Axis `xjac=0` `0/0=NaN`; `model183` 2T Silently Ignores `dirichlet%Ti/Te=.false.` & Bypasses `check_sbc_settings` `FATAL` Guard)** |
| **Category** | Stellarator Vacuum Field (`mod_chi.f90`), `model183` 2T Boundary Conditions & `model180` Init (`models/`) |
| **Affected File(s)** | [models/mod_chi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L270-L330), [L400-L450](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L400-L450); [models/model183/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L112-L118); [models/model183/mod_boundary_ndotB.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_ndotB.f90#L311-L316); [models/model180/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/initial_conditions.f90#L86-L100) |
| **Affected Models** | `model183`, `model180`, and all stellarator postprocessors calling `mod_chi` (`mod_energy3D`, `jorek2_poincare`, `jorek2_connection_flux_aligned`) |
| **Trigger Conditions** | **Bug 1a:** Any `mod_chi` call with `max_ord < n_order - 1` (e.g. `max_ord = 1` in `mod_energy3D`, `jorek2_poincare`, `jorek2_connection_flux_aligned`). **Bug 1b:** Any `mod_chi` call with `l_pol_domm == 0`. **Bug 1c:** Any `get_chi_corr` call at the magnetic axis `s == 0` (`xjac == 0`). **Bug 2:** `model183` compiled with `with_TiTe = .true.` (`2T`) using `bcs(bt)%dirichlet%Ti/%Te = .false.` or `bcs(bt)%natural%Ti/%Te = .true.`. **Bug 3:** Every `model180` initialization. |
| **Git Provenance** | Dommaschk/FE vacuum-potential & 2T stellarator BC modules ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `models/mod_chi.f90`: Uninitialized `V_ml` (`sNaN` Crash), `(-1)/2 == 0` OOB at `l_pol_domm = 0`, & Axis `xjac = 0` `0/0 = NaN`
*(Distinct from [STEL-003](STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md), which covers `L443` missing `2.d0*`, `L487`, and `L531`.)*
1. **Uninitialized `V_ml(n_ord+1:n_order-1)` (`L274`, `L285-287`, `L312-326`):** `get_chi_domm` populates `V_ml` only up to `max_ord`, leaving higher derivative slots uninitialized (`sNaN` under `DEBUG=1` `-finit-real=snan`) while downstream expressions and return unpacking touch the full `0:n_order-1` slice whenever `max_ord < n_order - 1` (such as `max_ord = 1` in `mod_energy3D`, `jorek2_poincare`, and `jorek2_connection_flux_aligned`).
2. **Fortran integer division `(-1)/2 == 0` OOB when `l_pol_domm == 0` (`L285-287`):** The Dommaschk recurrence indexes `N(..., (l-1)/2 + 1, i)` — for `l = 0`, Fortran truncates `(-1)/2` toward zero to `0`, reading index `1` instead of skipping the empty lower term (`l >= 1`), causing an out-of-bounds / wrong-coefficient read whenever `l_pol_domm == 0`!
3. **Unchecked `xjac == 0` divisions in `get_chi_corr` (`L405-447`):** At the polar magnetic axis (`s = 0`), `xjac = R_s Z_t - R_t Z_s = 0`. `get_chi_corr` guards `xjac == 0` ONLY for the first derivatives `chi_x` and `chi_y` (`L405-413`), and then **unconditionally divides by `xjac` and `xjac**2` on lines 415–447** (`chi_xx`, `chi_yy`, `chi_xy`, `chi_corr_px`, `chi_corr_py`, `chi_pp`, `chi_xp`, `chi_yp`), producing `0/0 = NaN` (`SIGFPE` under `DEBUG=1`) at every magnetic-axis evaluation!

### 1.2 `model183` 2T (`with_TiTe = .true.`): Silently Ignores `dirichlet%Ti/Te = .false.` & Bypasses `check_sbc_settings` `FATAL` Guard
1. **`models/model183/mod_boundary_conditions.f90:115-117`:**
   ```fortran
   115: if (k .eq. var_rho  .and. .not. bcs(bt)%dirichlet%rho) cycle
   116: if (k .eq. var_T    .and. .not. bcs(bt)%dirichlet%T  ) cycle
   117: if (k .eq. var_Vpar .and. .not. (bcs(bt)%mach1 .or. bcs(bt)%dirichlet%vpar)) cycle
   ```
   When compiled with `with_TiTe = .true.`, `var_T == 0` while the active temperature indices are `var_Ti` and `var_Te`. Because `L116` checks **only** `var_T` and never checks `var_Ti`/`var_Te` against `bcs(bt)%dirichlet%Ti` / `bcs(bt)%dirichlet%Te`, **setting `bcs(bt)%dirichlet%Ti = .false.` or `%Te = .false.` is 100% silently ignored**, forcibly imposing Dirichlet BCs on both $T_i$ and $T_e$!
2. **`models/model183/mod_boundary_ndotB.f90:313`:**
   ```fortran
   313: if (with_TiTe .and. ((bcs(t)%mach1 .and. with_vpar) .or. bcs(t)%natural%rho .or. bcs(t)%natural%T)) then
   314:   write(*,'(A,I3,A)') "FATAL: model 183 sheath BC on boundary type", t, " is not implemented for with_TiTe (2T)."
   ```
   Because `L313` checks only `bcs(t)%natural%T` and omits `bcs(t)%natural%Ti` and `bcs(t)%natural%Te`, a 2T user enabling `bcs(t)%natural%Ti = .true.` / `bcs(t)%natural%Te = .true.` **bypasses the `FATAL` guard completely** and runs with silently missing 2T sheath heat-flux integrals! *(Distinct from [STEL-005](STEL-005_model183_ndotb_mpi_skewed_average_sbc_divzero_and_model180_rtree_eq_bugs.md), which covers `vpar_smoothing_coef(1)` at `L317-328`.)*

### 1.3 `models/model180/initial_conditions.f90:91-92`: Prints Uncalibrated Preset `T_0` Before Equilibrium Computation
`model180/initial_conditions.f90:91-92` logs `T_0` to stdout **before** computing the actual equilibrium central temperature from the GVEC pressure/density profiles, misleading users and scripts parsing `T_0` from `model180` logs.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_008`), which verifies the `(-1)/2 == 0` indexing fault, the `xjac == 0` division producing `NaN`, and the 2T `var_T == 0` / `natural%Ti/%Te` guard bypasses.

---

## 3. Fix Proposals

1. In `models/mod_chi.f90`: zero-initialize `V_ml = 0.d0` on entry, guard the `l = 0` lower recurrence branch explicitly, and extend the `if (abs(xjac) < 1.d-14)` axis guard in `get_chi_corr` to cover `L415-447` (computing axis-regularized limits or returning zero 2nd-order correction derivatives cleanly).
2. In `models/model183/mod_boundary_conditions.f90:116`: add `if (with_TiTe)` checks for `k == var_Ti .and. .not. bcs(bt)%dirichlet%Ti` and `k == var_Te .and. .not. bcs(bt)%dirichlet%Te`.
3. In `models/model183/mod_boundary_ndotB.f90:313`: include `.or. bcs(t)%natural%Ti .or. bcs(t)%natural%Te` in the `with_TiTe` `FATAL` guard.
4. In `models/model180/initial_conditions.f90:91-92`: move the `T_0` printout after equilibrium `T_0` is calculated.
