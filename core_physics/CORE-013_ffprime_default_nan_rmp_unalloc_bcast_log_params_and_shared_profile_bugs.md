# CORE-013: `ffprime.f90` Default `0/0 = NaN` & `cosh^4` Overflow, `read_RMP_profiles` Unallocated `MPI_BCAST` Segfault, `mod_log_params` Format Crash & Mis-Indexing, & Shared Profile/Codegen Bugs

| Field | Value |
|---|---|
| **Bug ID** | `CORE-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2** *(confirmed on 2026-12-19)*. No item silently corrupts physics or multi-rank state: every runtime item stops the run, affects only the log or portability, or is latent. The item that sets the grade: the default `FF_coef(8) = 0` makes the analytic FF′ bump `0/0 = NaN`, and the equilibrium solver stops ("Equilibrium diff is NaN - stop here", `equilibrium.f90` L179–L181). That is fail-loud, so `T1` at most under the rubric, but it is immediate, clearly reported, has a trivial workaround (set `FF_coef(8)` or use `FFprime_file`), and no test or shipped input reaches it. |
| **Category** | Shared Profile, Logging, RMP I/O, & Codegen Utilities (`models/ffprime.f90`, `read_RMP_profiles.f90`, `mod_log_params.f90`, `corr_neg_include.f90`, `algexpr2fort.f90`, `model180/mod_elt_matrix.f90`) |
| **Affected File(s)** | [models/ffprime.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/ffprime.f90#L77-L81); [models/read_RMP_profiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_RMP_profiles.f90#L17-L29), [L58-L74](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_RMP_profiles.f90#L58-L74); [models/mod_log_params.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L33), [L930-L938](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L930-L938), [L1100-L1218](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L1100-L1218); [models/corr_neg_include.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L37-L46), [L189-L199](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L189-L199); [models/algexpr2fort.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/algexpr2fort.f90#L80-L98); [models/model180/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_elt_matrix.f90#L262-L265); [models/neo_coef.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/neo_coef.f90#L74); [models/potential_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/potential_source.f90#L54-L86); [models/mod_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_parameters.f90#L28-L31) |
| **Affected Models** | **All models** (shared profiles/logging); `model180` (Heaviside cutoff, DEBUG builds only); `model180`/`model183` (long generated lines) |
| **Trigger Conditions** | Default `FF_coef(8)=0` or a narrow bump (NaN for `|u| > 355.24`; DEBUG builds trap from `|u| > 178.14`); missing/short RMP file; `n_jropes == 10` or non-contiguous `part_groups_in_use`; `T_min_neg = 0` or `rho_min_neg = 0`; `make generate_code`; default `model180` (`j_cutoff_rcoord = 99.0`) under `-ffpe-trap=overflow` (DEBUG builds only) |
| **Git Provenance** | **FF′ bump:** [`779aa2f00`](https://github.com/iterorganization/JOREK/commit/779aa2f008156e6fd1b62ce8640b57e0a42d139d) (2008-07-22), removed in [`d2345802e`](https://github.com/iterorganization/JOREK/commit/d2345802ec330db0e1c021e1aed8e99d9de0460e) (2017-05-04) and reintroduced in [`658f3e5fc`](https://github.com/iterorganization/JOREK/commit/658f3e5fca2232826947aa6fa99c866437e1746c) (2019-11-25); current L77–L81 from [`c68020584`](https://github.com/iterorganization/JOREK/commit/c68020584c10f4341f02b30ec02d48726b44f873) (2020-03-09); `FF_coef = 0` default from [`5b3ba711b`](https://github.com/iterorganization/JOREK/commit/5b3ba711be0b7e7a6c769f2cfe4392dd4121f56e) (2011-07-22). **RMP:** [`5535d610f`](https://github.com/iterorganization/JOREK/commit/5535d610f833963137b26d763b922c74f3e855ae) (2012-03-28), size-check returns [`cda5f54bd`](https://github.com/iterorganization/JOREK/commit/cda5f54bd3f5b7319eace279cec7af55c2db694c) (2017-01-09). **`n_jropes` log:** [`9f9e67ba7`](https://github.com/iterorganization/JOREK/commit/9f9e67ba7c520254397f6892f27fea20237f51d3) (2021-11-08); particle-group mis-indexing [`c65d86d34`](https://github.com/iterorganization/JOREK/commit/c65d86d348025c019a21addd6806c6d5e03f13f6) (2025-02-10). **`corr_neg`:** [`73dadadc6`](https://github.com/iterorganization/JOREK/commit/73dadadc620a2f8f8bf33ea7b5217e228cfcb4f7) (2022-03-10). **`algexpr2fort`:** [`bdded7fe4`](https://github.com/iterorganization/JOREK/commit/bdded7fe41b19cff09cdbfbb8392e8c20c6ea62c) (2020-01-28). **`model180` cutoff:** [`20136f4c7`](https://github.com/iterorganization/JOREK/commit/20136f4c7f398e02bddcdda5e7b28efd352f91ff) (2025-08-06). The record previously cited only the baseline `963d5790a`. |

---

## 1. Detailed Bug Cluster & Proofs

1. **`models/ffprime.f90:L77-L81` (Default `0/0 = NaN` & `cosh^4` Overflow):** Under `preset_parameters.f90:551` default `FF_coef(6) = 0.d0, FF_coef(8) = 0.d0` (`num_ffprime = .false.`), `d_pert..d3_pert` divide by `FF_coef(8) = 0.d0` (`0.d0 / cosh(±Inf)**2 / 0.d0 = NaN`). Even with `FF_coef(8) > 0`, $u = (\psi_n - c_7)/c_8$ is unclamped (unlike `psi_star` clamped to $\pm 40$ at `L95`): $\cosh(u)^4$ overflows binary64 for $|u| > 178.14$ ($\frac{1}{4}\ln(\text{DBL\_MAX}) + \ln 2$), which is harmless in release builds (the result goes to the correct limit $\approx 0$) and only traps in DEBUG builds (`-ffpe-trap=overflow`); for $|u| > 355.24$ (where $\cosh 2u$ overflows) `d3_pert` produces `(c6 / Inf) * (-2 + Inf) = 0 * Inf = NaN`. Both NaN cases are fail-loud: `equilibrium.f90` L179–L181 stops the run ("Equilibrium diff is NaN - stop here"). Every regression test sets `FF_coef(8)` or uses `FFprime_file`.
2. **`models/read_RMP_profiles.f90:L17-L29, L58, L74` (Unallocated `MPI_BCAST` Segfault):** On open/size errors, rank 0 prints an error and `return`s (leaking unit 87/88) leaving `psi_RMP_cos..dpsi_RMP_sin_dZ` unallocated; the immediately following `broadcast_RMP_profiles` then passes unallocated arrays into `MPI_BCAST` $\implies$ a crash (fail-loud; not executed). This needs the opt-in `RMP_on` and an untested error path (`rmp_single_303` only runs with the files present). *(Note: omission of `RMP_start_time` in `broadcast_RMP_profiles` is tracked in [SOLV-009](../solvers_and_timestepping/SOLV-009_broadcast_phys_num_fprofile_fullmhd_split_altcs_rmp_and_live_data.md).)*
3. **`models/mod_log_params.f90:L33, L930-L938, L1100-L1218` (`n_jropes == 10` Format Crash & Group Mis-Indexing):** `REA3_FMT` defines `9ES12.4`, yet `L932-L937` omit `min(9, n_jropes)` — valid maximum `n_jropes = 10` triggers Fortran format reversion back to `A`, printing a garbage line in the log. **Correction:** a test build with gfortran 15.2 (`-O2` and `-fcheck=all`) does not abort, so this is log-only. At `L1107-L1216`, logs `part_group_configs(group_num)` instead of `part_group_configs(matching_part_config_indices(group_num))`.
4. **`models/corr_neg_include.f90:L37..L374` (`0/0 = NaN` When `T_min_neg = 0` or `rho_min_neg = 0`):** All 10 functions test `if (T_min_neg .ge. 0.d0)` instead of `.gt. 0.d0` (contradicting `preset_parameters.f90:294` `!< only used if T_min_neg>0`), giving `L1 = L2 = 0` $\implies$ `exp(-Inf)/0.d0 = 0/0 = NaN` in `d2corr_neg_temp_dT21/22` and zero floor (`T**(-1.5) = +Inf`). Edge case: the tests use `4e-4` and `1e-3`, and the origin commit `73dadadc6` says `>= 0` was intended, contradicting the preset comment.
5. **`models/algexpr2fort.f90:L18, L80-L98` (Off-by-One >132-Col Line Wrapping):** With `line_length = 130`, `n = length / 130 = 1` for all `length` in `[131, 259]`, so `if (n .gt. 1)` emits unwrapped lines beyond the Fortran 132-column limit (they compile because of `-ffree-line-length-none`, `defaults.mk` L49; portability only) (already present in committed `models/model180/aux_automatic.h:1` [153 chars] and `models/model183/amat_automatic.h:274` [183 chars]!).
6. **`models/model180/mod_elt_matrix.f90:L262-L265` (Unconditional `cosh(-3940)**2` Overflow Under Defaults):** Default `j_cutoff_rcoord = 99.0, j_cutoff_sig = 0.025` gives $x = (\psi_{\text{norm}} - 99)/0.025 \approx -3940$, overflowing `cosh(x)**2` (`|x| > 355.6`) on every Gauss point (`SIGFPE` under `-ffpe-trap=overflow`). Release builds give the correct limit $-0$, so this is a DEBUG-only crash, and there is no `model180` test.
7. **Three minor shared defects:** `models/neo_coef.f90:L74` checks global `xcase` instead of dummy `xcase2`; `models/potential_source.f90:L54-L86` never assigns `intent(out) dPhi_dz`; `models/mod_parameters.f90:L28-L31` `return`s on out-of-range `i_var` without assigning function result `variable_names`. All three are latent: `xcase2` equals `xcase` at every call, all callers ignore `dPhi_dz`, and callers only pass `1..n_var`.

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
