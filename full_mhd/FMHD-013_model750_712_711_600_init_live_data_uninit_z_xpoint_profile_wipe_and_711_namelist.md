# FMHD-013: `model750`/`712`/`711`/`600`/`500` `init_live_data_model` Uninitialized Variables, Upper-X-Point Profile Wipe, & Header Crashes + `model600` Term Names & `model711` Namelist Omissions

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-19)*. Every item affects only the live-data printout, postprocessing or the namelist, or is latent; none changes the solved equations, the initial state or restart data. The item that sets the grade: in `model750`/`712` upper-single-null or double-null runs, `Z_xpoint = (/-99,-99/)` silently flattens the input-profile block written to `macroscopic_vars.dat`; the real initial conditions use `ES%Z_xpoint` and are correct. "Live default" was wrong: `model750` defaults to 2T with neutrals, and both headline bugs need opt-in settings. |
| **Category** | Flagship Full-MHD & RMHD Live-Data Initialization, RHS Diagnostics, & Namelists (`models/model{750,712,711,600,500,401}/`) |
| **Affected File(s)** | [models/model750/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/init_live_data_model.f90#L8-L64); [models/model712/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/init_live_data_model.f90#L19-L46); [models/model711/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/init_live_data_model.f90#L19-L45); [models/model600/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/init_live_data_model.f90#L20-L64); [models/model500/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/init_live_data_model.f90#L18-L45); [models/model401/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/init_live_data_model.f90#L39); [models/model600/mod_model_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L96-L114), [L213-L214](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L213-L214); [models/model711/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/initialise_parameters.f90#L19-L138), [L206-L216](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/initialise_parameters.f90#L206-L216) |
| **Affected Models** | `model750`, `model712`, `model711`, `model600`, `model500`, `model401`, `model502` *(strictly distinct from [FMHD-011](FMHD-011_model750_double_d_ionization_hardcoded_imp1_hall_ne_and_missing_zk_namelist.md))* |
| **Trigger Conditions** | **Bug 1 (opt-in):** `model750` built with `with_TiTe=.false.` or `with_neutrals=.false.` (defaults `.true.`, `mod_model_settings.f90` L8–L9); `model750`/`712` with `xpoint = .t.` and `xcase = 2` or `3` (`UPPER_XPOINT`/`DOUBLE_NULL`; defaults `.false.` and `LOWER_XPOINT`). **Bug 2 (postprocessing):** running `util/plot_live_data.py -q input_profiles` (the default plot is `energies`) on `model600`, `711`, `712`, `750`, or `500`. The 13-argument `FFprime` call is harmless at runtime; an ifort interface-check failure is not verified. **Bug 3:** `model600` RHS term diagnostic (`aux_jre_ind` / 2T). **Bug 4:** `model711` setting 2T Stangeby, `Mach1_fix_B`, `bootstrap`, `T_max_eta*`, numerical profiles, or particle groups (fail-loud: `read(42,in1)` aborts; `model712` has the same omissions) |
| **Git Provenance** | **`-99,-99`:** [`9e36098ce`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280) (2020-10-09, `model711`), copied into `model712` by [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (2020-10-10); [`20832a39e`](https://github.com/iterorganization/JOREK/commit/20832a39e200d7dde22f89e6d9b6c1f36e1acce2) (2022-05-31) fixed `305`/`306`/`710`/`711` but missed `712`, from which `model750` inherited it. **Uninitialised `S_T`/`rhon`:** [`35cfab764`](https://github.com/iterorganization/JOREK/commit/35cfab7641ad21e0536228873c979e996cf8b348) (2022-12-28, `model712`); `zk_perp`: [`b447b184d`](https://github.com/iterorganization/JOREK/commit/b447b184d8a1ee645272b5399bcdb75f0f3106f8) (2023-01-11); both moved to `model750` in [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09). **`model600` header count:** [`6fb9b700a`](https://github.com/iterorganization/JOREK/commit/6fb9b700a50511ed65ecc4ecf72c1723dcb8f0bf) (2021-05-19), current value 14 from [`90a1aec1d`](https://github.com/iterorganization/JOREK/commit/90a1aec1daa9d0ce517808572e69ea53c92c71eb) (2026-04-01). **`model500` swapped headers:** [`410fc048b`](https://github.com/iterorganization/JOREK/commit/410fc048be519133772aafb0dd494881989842ff) (2021-03-18). **`FFprime` 14th argument:** [`594cafc43`](https://github.com/iterorganization/JOREK/commit/594cafc43ad5b11723fc1c21be6ee2cad1821b2a) (2020-03-19); the 13-argument call came into `model401` with [`85bbcac5c`](https://github.com/iterorganization/JOREK/commit/85bbcac5c3ac767e3ceb45d59084a2b63d4e0010) (2020-09-21) and into `model600` with [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23). **`aux_jre_ind` factor:** [`b310f2c95`](https://github.com/iterorganization/JOREK/commit/b310f2c95de15c83b3585ebf788269743758018f) (2025-05-22). **`Te_term_names(11)`:** [`a690c3396`](https://github.com/iterorganization/JOREK/commit/a690c339631fd626fefd2a4fcd338e5f3ad518a1) (2021-12-13). The record previously cited only the baseline `963d5790a`. |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `model750` & `model712` `init_live_data_model.f90`: Uninitialized `S_T`/`zk_perp`/`rhon` (`SIGFPE`) & Upper-X-Point Profile Wipe (`L8, L28-L64`; `model712:L35-L39`)
1. **Uninitialized `S_T`, `zk_perp`, and `rhon` in `model750` (`L8, L49-L63`)**:
   - Line `49` unconditionally calls 2T `sources(..., S_rho, S_Ti, S_Te)`, never calling 1T `sources(..., S_rho, S_T)`; line `8` omits `get_zkperp`, and `L55-L56` compute only `zki_perp`/`zke_perp`. When `with_TiTe = .false.`, line `63` writes uninitialized `S_T` and `zk_perp` to the live-data file only (`communication/live_data.f90` L719). Release builds write garbage; whether a `DEBUG=1` build traps when formatting the signalling NaN was not verified.
   - Lines `51-53` guard `neutral_density(..., rhon, ...)` under `if (with_neutrals)`, yet `L60/L63` unconditionally write uninitialized `rhon` when `with_neutrals = .false.`.
2. **Upper-X-point / double-null profile wipe (`model750:L42-L50`, `model712:L35-L39`)**: Both pass `Z_xpoint = (/-99.d0, -99.d0/)` (instead of `(/-99.d0, +99.d0/)`) with `Z = 0.d0` to `density`, `temperature*`, `sources`, and `FFprime`. In `UPPER_XPOINT` and `DOUBLE_NULL` equilibria, $Z_{\text{star,u}} = (0 - (-99))/\sigma_z \to +40 \implies \tanh(40) = 1 \implies \texttt{atn\_z\_u} = \frac{1}{2}(1 - \tanh 40) = 0.0$, flattening the printed input-profile block (`FF'`, `rho`, `Ti`, `Te`, `T`) in `macroscopic_vars.dat` to its edge constant. **Printout only:** the real initial conditions use `ES%Z_xpoint` (`model750/initial_conditions.f90` L58–L72, L150) and are correct, and `sources` reads only `Z_xpoint(1)`.

### 1.2 Flagship `@n_input_profiles` Header Mismatches, Swapped Columns, & Missing 14th `FFprime` Argument
- **`@n_input_profiles` crashes `util/plot_live_data.py -q input_profiles` & truncates `plot_live_data.sh` (postprocessing only; the default plot is `energies`):**
  - `model600` (`L20`): writes `14` vs **11** columns in default 1T (`IndexError`) and **15** in 2T (`ValueError` / drops `V_pinch`).
  - `model750` (`L20`): writes `10` vs **11** (1T) or **15** (2T).
  - `model712` (`L19`): writes `10` vs **15**.
  - `model711` (`L19`): writes `10` vs **14**.
  - `model500` (`L18, L27, L43`): writes `10` vs **11** (drops `ZK_perp`) **and swaps `"rhon"` / `"S_T"` headers vs data values**!
- **Missing mandatory 14th argument in `call FFprime(...)` (`model600:L54`, `model401`/`502:L39`)**: Calls external `FFprime` (`models/ffprime.f90:1-2, 18`, 14 non-optional arguments) with only 13 arguments — non-conforming, but harmless at runtime: the 14th argument is read only under `#ifdef fullmhd` (`ffprime.f90` L37–L38), which is defined only for `model710`–`750`. An Intel `-warn-interfaces` failure is not verified. *(Note also stray unopened `write(63,*)` creating `fort.63` in `model180/183/199/307/333/401/500/501/502`.)*

### 1.3 `model600/mod_model_settings.f90`: Dropped `aux_jre_ind` Term & Duplicate `Te_term_names(11)` (`L96-L114, L213-L214`)
- `model600/mod_elt_matrix_fft.f90:1562` multiplies `-v*eta_T*aux_jre_ind/BigR*xjac*tstep` by `factor(var_psi, 6)`, but `n_terms_psi = 5` leaves `term_names(var_psi, 6) == ''`, causing `exec_commands.f90:3637` to silently skip induction term 6 in the RHS-term diagnostic only (the solver uses `factor = 1`, L1543, so the equations are intact; the term is nonzero only with `use_rep`).
- `Te_term_names(11)` (`L214`) is `'Ti_Eq__TiTe_energy_exch'`, duplicating `Ti_term_names(11)` (`L193`) and colliding in VTK exports (and `L213` has the typo `'Te_Eq__zeta_timevol_ter'` in the source).

### 1.4 `model711/initialise_parameters.f90`: Omitted Active 2T & Full-MHD Namelist Parameters (`L19-L138, L206-L216`)
- `L207-L216` actively convert `gamma_e_stangeby` and `gamma_i_stangeby` into `gamma_sheath_e/i`, yet `/in1/` omits both and lists unused 1T `gamma_stangeby` instead. Setting the omitted parameters in the input aborts the namelist read (`read(42,in1)`, L156), so this is fail-loud, and the conversion branches at L207–L216 do run. `model712`'s `/in1/` has the same omissions.
- Also omits actively consumed `Mach1_fix_B`, `bootstrap`, `bootstrap_psin_cutoff`, `T_max_eta`, `T_max_eta_ohm`, `D_perp_file`, `ZK_i_perp_file`, `ZK_e_perp_file`, `rot_file`, `part_group_configs`, `part_groups_in_use`, `mach_one_bnd_integral`, `Vpar_smoothing`, `Vpar_smoothing_coef`, `force_central_node`; and exposes `time_evol_theta`/`time_evol_zeta` which `update_time_evol_params()` immediately overwrites.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_013`).

---

## 3. Patch Proposals

```diff
--- a/models/model750/init_live_data_model.f90
+++ b/models/model750/init_live_data_model.f90
@@ -8,1 +8,1 @@
-  use diffusivities, only: get_dperp, get_zk_iperp, get_zk_eperp
+  use diffusivities, only: get_dperp, get_zkperp, get_zk_iperp, get_zk_eperp
@@ -20,1 +20,1 @@
-  write(file_handle,'(A,I5)') '@n_input_profiles: ', 10
+  write(file_handle,'(A,I5)') '@n_input_profiles: ', merge(15, 11, with_TiTe)
@@ -42,16 +42,20 @@
-    call density        (xpoint,xcase,0.d0,(/-99.d0,-99.d0/),psin,0.d0,1.d0,dens,dn_dpsi,d,d1,d2,d3,d4,d5,d6)
+    call density        (xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,dens,dn_dpsi,d,d1,d2,d3,d4,d5,d6)
     if(with_TiTe)then
-      call temperature_i  (xpoint,xcase,0.d0,(/-99.d0,-99.d0/),psin,0.d0,1.d0,temp_i,dTi_dpsi,d,d1,d2,d3,d4,d5,d6)
-      call temperature_e  (xpoint,xcase,0.d0,(/-99.d0,-99.d0/),psin,0.d0,1.d0,temp_e,dTe_dpsi,d,d1,d2,d3,d4,d5,d6)
+      call temperature_i  (xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,temp_i,dTi_dpsi,d,d1,d2,d3,d4,d5,d6)
+      call temperature_e  (xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,temp_e,dTe_dpsi,d,d1,d2,d3,d4,d5,d6)
+      call sources        (xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,S_rho,S_Ti,S_Te)
+      zki_perp = get_zk_iperp(psin); zke_perp = get_zk_eperp(psin)
     else
-      call temperature    (xpoint,xcase,0.d0,(/-99.d0,-99.d0/),psin,0.d0,1.d0,temp,dT_dpsi,d,d1,d2,d3,d4,d5,d6)
+      call temperature    (xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,temp,dT_dpsi,d,d1,d2,d3,d4,d5,d6)
+      call sources        (xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,S_rho,S_T)
+      zk_perp = get_zkperp(psin)
     endif
-    call sources        (xpoint,xcase,0.d0,(/-99.d0,-99.d0/),psin,0.d0,1.d0,S_rho,S_Ti,S_Te)
-    call FFprime        (xpoint,xcase,0.d0,(/-99.d0,-99.d0/),psin,0.d0,1.d0,FFp,dFFp_dpsi,d,d1,d2,d3, .true.)
+    call FFprime        (xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,FFp,dFFp_dpsi,d,d1,d2,d3, .true.)
+    rhon = 0.d0
     if(with_neutrals)then
       call neutral_density(xpoint,xcase,0.d0,(/-99.d0,+99.d0/),psin,0.d0,1.d0,rhon,drhon_dpsi,d,d1,d2,d3,d4,d5,d6)
     endif
     d_perp  = get_dperp (psin)
-    zki_perp = get_zk_iperp(psin)
-    zke_perp = get_zk_eperp(psin)
```
*(Apply the corresponding `@n_input_profiles`, `Z_xpoint`, 14th `FFprime` arg, `rhon`/`S_T` column-order, `model600` `n_terms_psi = 6` + `Te_term_names(11)`, and `model711` `/in1/` namelist fixes across `model712`, `model711`, `model600`, `model500`, and `model401`.)*
