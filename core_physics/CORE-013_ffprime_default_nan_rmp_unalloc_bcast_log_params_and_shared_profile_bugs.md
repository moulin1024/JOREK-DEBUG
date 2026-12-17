# CORE-013: `ffprime.f90` Default `0/0 = NaN` & `cosh^4` Overflow, `read_RMP_profiles` Unallocated `MPI_BCAST` Segfault, `mod_log_params` Format Crash & Mis-Indexing, & Shared Profile/Codegen Bugs

| Field | Value |
|---|---|
| **Bug ID** | `CORE-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (Default `ffprime` `0/0 = NaN` & `cosh^4` Overflow, `read_RMP_profiles` `MPI_BCAST` Segfault, `mod_log_params` `n_jropes=10` Crash & Group Mis-Indexing, `corr_neg_include` `0/0` NaN, `algexpr2fort` >132-Col Truncation, & `model180` Default `cosh(-3940)^2` Overflow)** |
| **Category** | Shared Profile, Logging, RMP I/O, & Codegen Utilities (`models/ffprime.f90`, `read_RMP_profiles.f90`, `mod_log_params.f90`, `corr_neg_include.f90`, `algexpr2fort.f90`, `model180/mod_elt_matrix.f90`) |
| **Affected File(s)** | [models/ffprime.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/ffprime.f90#L77-L81); [models/read_RMP_profiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_RMP_profiles.f90#L17-L29), [L58-L74](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_RMP_profiles.f90#L58-L74); [models/mod_log_params.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L33), [L930-L938](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L930-L938), [L1100-L1218](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L1100-L1218); [models/corr_neg_include.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L37-L46), [L189-L199](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L189-L199); [models/algexpr2fort.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/algexpr2fort.f90#L80-L98); [models/model180/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_elt_matrix.f90#L262-L265); [models/neo_coef.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/neo_coef.f90#L74); [models/potential_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/potential_source.f90#L54-L86); [models/mod_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_parameters.f90#L28-L31) |
| **Affected Models** | **All models** (shared profiles/logging), `model180`/`model183` (codegen & Heaviside cutoff) |
| **Trigger Conditions** | Default `FF_coef(8)=0` or narrow bump `|u| > 178.14`; missing/short RMP file; `n_jropes == 10` or non-contiguous `part_groups_in_use`; `T_min_neg = 0` or `rho_min_neg = 0`; `make generate_code`; default `model180` (`j_cutoff_rcoord = 99.0`) under `-ffpe-trap=overflow` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`models/ffprime.f90:L77-L81` (Default `0/0 = NaN` & `cosh^4` Overflow):** Under `preset_parameters.f90:551` default `FF_coef(6) = 0.d0, FF_coef(8) = 0.d0` (`num_ffprime = .false.`), `d_pert..d3_pert` divide by `FF_coef(8) = 0.d0` (`0.d0 / cosh(±Inf)**2 / 0.d0 = NaN`). Even with `FF_coef(8) > 0`, $u = (\psi_n - c_7)/c_8$ is unclamped (unlike `psi_star` clamped to $\pm 40$ at `L95`): $\cosh(u)^4$ overflows binary64 for $|u| > 178.14$ ($\frac{1}{4}\ln(\text{DBL\_MAX}) + \ln 2$), and for $|u| > 355.59$ `d3_pert` produces `(c6 / Inf) * (-2 + Inf) = 0 * Inf = NaN`.
2. **`models/read_RMP_profiles.f90:L17-L29, L58, L74` (Unallocated `MPI_BCAST` Segfault):** On open/size errors, rank 0 prints an error and `return`s (leaking unit 87/88) leaving `psi_RMP_cos..dpsi_RMP_sin_dZ` unallocated; the immediately following `broadcast_RMP_profiles` then passes unallocated arrays into `MPI_BCAST` $\implies$ `SIGSEGV`. *(Note: omission of `RMP_start_time` in `broadcast_RMP_profiles` is tracked in [SOLV-009](../solvers_and_timestepping/SOLV-009_broadcast_phys_num_fprofile_fullmhd_split_altcs_rmp_and_live_data.md).)*
3. **`models/mod_log_params.f90:L33, L930-L938, L1100-L1218` (`n_jropes == 10` Format Crash & Group Mis-Indexing):** `REA3_FMT` defines `9ES12.4`, yet `L932-L937` omit `min(9, n_jropes)` — valid maximum `n_jropes = 10` triggers Fortran format reversion back to `A`, aborting with a fatal REAL-to-CHARACTER I/O error! At `L1107-L1216`, logs `part_group_configs(group_num)` instead of `part_group_configs(matching_part_config_indices(group_num))`.
4. **`models/corr_neg_include.f90:L37..L374` (`0/0 = NaN` When `T_min_neg = 0` or `rho_min_neg = 0`):** All 10 functions test `if (T_min_neg .ge. 0.d0)` instead of `.gt. 0.d0` (contradicting `preset_parameters.f90:294` `!< only used if T_min_neg>0`), giving `L1 = L2 = 0` $\implies$ `exp(-Inf)/0.d0 = 0/0 = NaN` in `d2corr_neg_temp_dT21/22` and zero floor (`T**(-1.5) = +Inf`).
5. **`models/algexpr2fort.f90:L23, L80-L98` (Off-by-One >132-Col Line Wrapping):** With `line_length = 130`, `n = length / 130 = 1` for all `length` in `[131, 259]`, so `if (n .gt. 1)` emits unwrapped lines violating the Fortran 132-column standard (already present in committed `models/model180/aux_automatic.h:1` [153 chars] and `models/model183/amat_automatic.h:274` [183 chars]!).
6. **`models/model180/mod_elt_matrix.f90:L262-L265` (Unconditional `cosh(-3940)**2` Overflow Under Defaults):** Default `j_cutoff_rcoord = 99.0, j_cutoff_sig = 0.025` gives $x = (\psi_{\text{norm}} - 99)/0.025 \approx -3940$, overflowing `cosh(x)**2` (`|x| > 355.6`) on every Gauss point (`SIGFPE` under `-ffpe-trap=overflow`).
7. **Three minor shared defects:** `models/neo_coef.f90:L74` checks global `xcase` instead of dummy `xcase2`; `models/potential_source.f90:L54-L86` never assigns `intent(out) dPhi_dz`; `models/mod_parameters.f90:L28-L31` `return`s on out-of-range `i_var` without assigning function result `variable_names`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_013`).

---

## 3. Patch Proposals

```diff
--- a/models/ffprime.f90
+++ b/models/ffprime.f90
@@ -76,6 +76,12 @@
-  d_pert  = + FF_coef(6)/cosh((psi_n - FF_coef(7))/FF_coef(8))**2 / (2.d0 * FF_coef(8)) / delta_psi * no_delta_psi
-  d2_pert = - FF_coef(6)/cosh((psi_n - FF_coef(7))/FF_coef(8))**2 / (FF_coef(8)**2) &
-            * tanh((psi_n - FF_coef(7))/FF_coef(8)) / delta_psi**2 * no_delta_psi
-  d3_pert = + FF_coef(6)/cosh((psi_n - FF_coef(7))/FF_coef(8))**4 / (FF_coef(8)**3) &
-            * (-2.d0 + cosh(2.d0*(psi_n-FF_coef(7))/FF_coef(8)) ) / delta_psi**3 * no_delta_psi
+  if (FF_coef(6) /= 0.d0 .and. FF_coef(8) /= 0.d0) then
+    u_pert  = min(max((psi_n - FF_coef(7)) / FF_coef(8), -40.d0), 40.d0)
+    d_pert  = + FF_coef(6) / cosh(u_pert)**2 / (2.d0 * FF_coef(8)) / delta_psi * no_delta_psi
+    d2_pert = - FF_coef(6) / cosh(u_pert)**2 / (FF_coef(8)**2) * tanh(u_pert) / delta_psi**2 * no_delta_psi
+    d3_pert = + FF_coef(6) / cosh(u_pert)**4 / (FF_coef(8)**3) * (-2.d0 + cosh(2.d0*u_pert)) / delta_psi**3 * no_delta_psi
+  else
+    d_pert = 0.d0; d2_pert = 0.d0; d3_pert = 0.d0
+  end if
--- a/models/algexpr2fort.f90
+++ b/models/algexpr2fort.f90
@@ -87,1 +87,1 @@
-  if (n .gt. 1) then
+  if (length .gt. line_length) then
--- a/models/model180/mod_elt_matrix.f90
+++ b/models/model180/mod_elt_matrix.f90
@@ -262,4 +262,6 @@
-     eq(var_heaviside,0,0,0,1) = 0.5-0.5*tanh((psi_norm-j_cutoff_rcoord)/j_cutoff_sig)
-     eq(var_heaviside,1,0,0,1) = -psi_norm_R/(2*j_cutoff_sig * (cosh((psi_norm-j_cutoff_rcoord)/j_cutoff_sig)**2))
-     eq(var_heaviside,0,1,0,1) = -psi_norm_Z/(2*j_cutoff_sig * (cosh((psi_norm-j_cutoff_rcoord)/j_cutoff_sig)**2))
-     eq(var_heaviside,0,0,1,1) = -psi_norm_p/(2*j_cutoff_sig * (cosh((psi_norm-j_cutoff_rcoord)/j_cutoff_sig)**2))
+     th_cut    = tanh((psi_norm - j_cutoff_rcoord) / j_cutoff_sig)
+     sech2_cut = 1.d0 - th_cut * th_cut
+     eq(var_heaviside,0,0,0,1) =  0.5d0 * (1.d0 - th_cut)
+     eq(var_heaviside,1,0,0,1) = -0.5d0 * psi_norm_R * sech2_cut / j_cutoff_sig
+     eq(var_heaviside,0,1,0,1) = -0.5d0 * psi_norm_Z * sech2_cut / j_cutoff_sig
+     eq(var_heaviside,0,0,1,1) = -0.5d0 * psi_norm_p * sech2_cut / j_cutoff_sig
```
Additionally: abort on file/size errors in `read_RMP_profiles.f90`; use `REAL_FMT` for `n_jropes` and `matching_part_config_indices(group_num)` in `mod_log_params.f90`; change `.ge. 0.d0` $\to$ `.gt. 0.d0` in all 10 functions of `corr_neg_include.f90`; fix `xcase2`, `dPhi_dz = 0.d0`, and remove premature `return` in `mod_parameters.f90:31`.
