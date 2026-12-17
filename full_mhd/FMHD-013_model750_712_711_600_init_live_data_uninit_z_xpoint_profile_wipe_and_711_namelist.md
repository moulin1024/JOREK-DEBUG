# FMHD-013: `model750`/`712`/`711`/`600`/`500` `init_live_data_model` Uninitialized Variables, Upper-X-Point Profile Wipe, & Header Crashes + `model600` Term Names & `model711` Namelist Omissions

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`LIVE DEFAULT` Startup Live-Data & Flagship Configuration Bugs: `model750` Writes Uninitialized `S_T`/`zk_perp` [1T] & `rhon` [No-Neutrals] Triggering `DEBUG=1` `SIGFPE`; `model750`/`712` `Z_xpoint=(/-99,-99/)` Flattens All Upper-X-Point / Double-Null Profiles to Edge Constants; `@n_input_profiles` Mismatches Crash `plot_live_data.py` in `model600`/`711`/`712`/`750`/`500` + Swapped `rhon`/`S_T` in `500` + Missing 14th `FFprime` Arg in `600`/`401`/`502`; `model600` Drops `aux_jre_ind` & Duplicates `Te_term_names(11)`; `model711` Omits 2T Stangeby, `Mach1_fix_B`, `bootstrap`, & Active Namelist Params)** |
| **Category** | Flagship Full-MHD & RMHD Live-Data Initialization, RHS Diagnostics, & Namelists (`models/model{750,712,711,600,500,401}/`) |
| **Affected File(s)** | [models/model750/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/init_live_data_model.f90#L8-L64); [models/model712/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/init_live_data_model.f90#L19-L46); [models/model711/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/init_live_data_model.f90#L19-L45); [models/model600/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/init_live_data_model.f90#L20-L64); [models/model500/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/init_live_data_model.f90#L18-L45); [models/model401/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/init_live_data_model.f90#L39); [models/model600/mod_model_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L96-L114), [L213-L214](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L213-L214); [models/model711/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/initialise_parameters.f90#L19-L138), [L206-L216](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/initialise_parameters.f90#L206-L216) |
| **Affected Models** | `model750`, `model712`, `model711`, `model600`, `model500`, `model401`, `model502` *(strictly distinct from [FMHD-011](FMHD-011_model750_double_d_ionization_hardcoded_imp1_hall_ne_and_missing_zk_namelist.md))* |
| **Trigger Conditions** | **Bug 1 (`LIVE DEFAULT`):** `model750` configured with `with_TiTe=.false.` or `with_neutrals=.false.`; `model750`/`712` with `UPPER_XPOINT` or `DOUBLE_XPOINT`. **Bug 2 (`LIVE DEFAULT`):** Running `util/plot_live_data.py` / `.sh` on `model600`, `711`, `712`, `750`, or `500`, or strict Fortran interface checks (`ifort DEBUG=1`). **Bug 3:** `model600` RHS term diagnostic (`aux_jre_ind` / 2T). **Bug 4:** `model711` setting 2T Stangeby, `Mach1_fix_B`, `bootstrap`, `T_max_eta*`, numerical profiles, or particle groups |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `model750` & `model712` `init_live_data_model.f90`: Uninitialized `S_T`/`zk_perp`/`rhon` (`SIGFPE`) & Upper-X-Point Profile Wipe (`L8, L28-L64`; `model712:L35-L39`)
1. **Uninitialized `S_T`, `zk_perp`, and `rhon` in `model750` (`L8, L49-L63`)**:
   - Line `49` unconditionally calls 2T `sources(..., S_rho, S_Ti, S_Te)`, never calling 1T `sources(..., S_rho, S_T)`; line `8` omits `get_zkperp`, and `L55-L56` compute only `zki_perp`/`zke_perp`. When `with_TiTe = .false.`, line `63` writes uninitialized `S_T` and `zk_perp` (`SIGFPE` under `DEBUG=1`).
   - Lines `51-53` guard `neutral_density(..., rhon, ...)` under `if (with_neutrals)`, yet `L60/L63` unconditionally write uninitialized `rhon` when `with_neutrals = .false.`.
2. **Upper-X-point / double-null profile wipe (`model750:L42-L50`, `model712:L35-L39`)**: Both pass `Z_xpoint = (/-99.d0, -99.d0/)` (instead of `(/-99.d0, +99.d0/)`) with `Z = 0.d0` to `density`, `temperature*`, `sources`, and `FFprime`. In `UPPER_XPOINT` and `DOUBLE_XPOINT` equilibria, $Z_{\text{star,u}} = (0 - (-99))/\sigma_z \to +40 \implies \tanh(40) = 1 \implies \texttt{atn\_z\_u} = \frac{1}{2}(1 - \tanh 40) = 0.0$, **flattening every equilibrium profile (`FF'`, `rho`, `Ti`, `Te`, `T`) to its edge constant and zeroing every derivative**!

### 1.2 Flagship `@n_input_profiles` Header Mismatches, Swapped Columns, & Missing 14th `FFprime` Argument
- **`@n_input_profiles` crashes `util/plot_live_data.py` & truncates `plot_live_data.sh` (`LIVE DEFAULT`):**
  - `model600` (`L20`): writes `14` vs **11** columns in default 1T (`IndexError`) and **15** in 2T (`ValueError` / drops `V_pinch`).
  - `model750` (`L20`): writes `10` vs **11** (1T) or **15** (2T).
  - `model712` (`L19`): writes `10` vs **15**.
  - `model711` (`L19`): writes `10` vs **14**.
  - `model500` (`L18, L27, L43`): writes `10` vs **11** (drops `ZK_perp`) **and swaps `"rhon"` / `"S_T"` headers vs data values**!
- **Missing mandatory 14th argument in `call FFprime(...)` (`model600:L54`, `model401`/`502:L39`)**: Calls external `FFprime` (`models/ffprime.f90:1-2, 18`, 14 non-optional arguments) with only 13 arguments — violates Fortran 15.5.2.1 and fails Intel `-gen-interfaces -warn-interfaces` (`DEBUG=1`). *(Note also stray unopened `write(63,*)` creating `fort.63` in `model199/307/333/401/500/501/502`.)*

### 1.3 `model600/mod_model_settings.f90`: Dropped `aux_jre_ind` Term & Duplicate `Te_term_names(11)` (`L96-L114, L213-L214`)
- `model600/mod_elt_matrix_fft.f90:1562` multiplies `-v*eta_T*aux_jre_ind/BigR*xjac*tstep` by `factor(var_psi, 6)`, but `n_terms_psi = 5` leaves `term_names(var_psi, 6) == ''`, causing `exec_commands.f90:3637` to silently skip induction term 6.
- `Te_term_names(11)` (`L214`) is `'Ti_Eq__TiTe_energy_exch'`, duplicating `Ti_term_names(11)` (`L193`) and colliding in VTK exports (and `L213` truncates `'Te_Eq__zeta_timevol_ter'`).

### 1.4 `model711/initialise_parameters.f90`: Omitted Active 2T & Full-MHD Namelist Parameters (`L19-L138, L206-L216`)
- `L207-L216` actively convert `gamma_e_stangeby` and `gamma_i_stangeby` into `gamma_sheath_e/i`, yet `/in1/` omits both and lists unused 1T `gamma_stangeby` instead (dead code + silent no-op).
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
