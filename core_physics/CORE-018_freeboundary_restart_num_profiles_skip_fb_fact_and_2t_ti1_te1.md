# CORE-018: `freeboundary = .true.` Restarts Skip `* current_FB_fact` Across All Numerical `temperature*` / `ffprime` Splines While Adding Scaled `T_1`/`FF_1`, & 2T Numerical Equilibria Leave `Ti_1`/`Te_1` Unscaled

| Field | Value |
|---|---|
| **Bug ID** | `CORE-018` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — T0 (`100%` Silent `exit = 0` Production Profile & Current-Source Corruption: Gating `* current_FB_fact` Behind `freeboundary_equil` Instead of Unconditional Application Drops $dT/d\psi$, $FF'$, and `current.f90` $j_0$ by $1/C_{\text{FB}}$ [`-25.9%` at $C_{\text{FB}} = 1.35$] on Every Standard `freeboundary = .true., freeboundary_equil = .false.` Numerical-Profile Restart, While 2T Numerical Equilibria Never Scale `Ti_1`/`Te_1`)** |
| **Category** | Shared Numerical Equilibrium Profiles & Free-Boundary Restarts (`models/temperature*.f90`, `models/ffprime.f90`, `models/mod_F_profile.f90`, `models/equilibrium.f90`, `communication/mod_import_restart.f90`) |
| **Affected File(s)** | [models/temperature.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature.f90#L156-L170); [models/temperature_i.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_i.f90#L154-L168); [models/temperature_e.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_e.f90#L154-L168); [models/ffprime.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/ffprime.f90#L187-L198); [models/mod_F_profile.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_F_profile.f90#L291-L303); [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L309-L315); [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L544-L548), [L1999-L2003](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1999-L2003) |
| **Affected Models** | **All free-boundary tokamak models** (`model303`–`750`) using numerical EQDSK/IMAS profiles (`T_file`, `Ti_file`, `Te_file`, `ffprime_file`) |
| **Trigger Conditions** | **Bug 1:** Standard production free-boundary time-evolution restart (`restart = .true., freeboundary = .true., freeboundary_equil = .false.`) with any numerical `T_file`/`Ti_file`/`Te_file`/`ffprime_file` after $I_p$ feedback (`current_FB_fact /= 1`). **Bug 2:** Any 2T free-boundary equilibrium or restart (`num_Ti = .true.` or `num_Te = .true.`) with non-zero edge `Ti_1`/`Te_1` and `current_FB_fact /= 1` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

*(Strictly distinct from [SOLV-014](../solvers_and_timestepping/SOLV-014_model307_variable_dt_gears_lost_fb_fact_kinetic_psibnd_and_rmp_restart.md) §1.2, which covers `freeboundary_equil = .true., freeboundary = .false.` failing to save `current_FB_fact` — here **`freeboundary = .true.`**, so `current_FB_fact` **is** restored from HDF5! Also distinct from [CORE-004](CORE-004_equilibrium_limiter_psibnd_2T_fb_and_jropes.md) Bug B [analytical `Ti_0`/`Te_0`] and [CORE-008](CORE-008_f_profile_fb_force_balance_xpoint_overwrite_and_neutral_dz.md) §1.1 [`F_prof` vs `FFprime_prof` during `freeboundary_equil = .true.`].)*

### 1.1 `if (freeboundary_equil .and. num_*)` Drops `current_FB_fact` on Every Standard `freeboundary = .true.` Restart (`temperature*.f90`, `ffprime.f90`, `mod_F_profile.f90`)

When JOREK reads numerical EQDSK/IMAS profiles (`models/read_num_profiles.f90:35-70`), it shifts each array by its edge offset (`T_1 = num_T_y0(len); num_T_y0 = num_T_y0 - T_1`, and likewise for `Ti_1`, `Te_1`, `FF_1`). In [models/temperature.f90:L156-L170](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature.f90#L156-L170) (and identically in [models/temperature_i.f90:L154-L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_i.f90#L154-L168), [models/temperature_e.f90:L154-L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_e.f90#L154-L168), [models/ffprime.f90:L187-L198](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/ffprime.f90#L187-L198), and [models/mod_F_profile.f90:L291-L303](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_F_profile.f90#L291-L303)):
```fortran
if (freeboundary_equil .and. num_T) then
  temperature_profile = temperature_profile * current_FB_fact
  dT_dpsi             = dT_dpsi             * current_FB_fact
  ...
end if

temperature_profile = temperature_profile + T_1
```
In the standard production free-boundary restart workflow (`restart = .true., freeboundary = .true., freeboundary_equil = .false.`, default `freeboundary_equil = .false.` in `preset_parameters.f90:72`):
1. `import_HDF5_restart_vacuum` (`vacuum/vacuum.f90:815`) restores the converged feedback factor `current_FB_fact` $\equiv C_{\text{FB}} \neq 1$.
2. `mod_import_restart.f90:1999-2002` multiplies `T_0, T_1, FF_0, FF_1` by $C_{\text{FB}}$.
3. Because `freeboundary_equil` is `.false.`, **all five profile routines skip multiplying the numerical spline $(f_{\text{file}}(\psi_N) - f_1)$ and all its $\psi$-derivatives by $C_{\text{FB}}$**, and then add the **already-scaled** $C_{\text{FB}} T_1$ / $C_{\text{FB}} FF_1$:
   $$T_{\text{restart}}(\psi_N) = T_{\text{file}}(\psi_N) + (C_{\text{FB}} - 1)\,T_1 \neq C_{\text{FB}}\,T_{\text{file}}(\psi_N), \qquad \frac{dT_{\text{restart}}}{d\psi} = \frac{1}{C_{\text{FB}}}\,\frac{dT_{\text{eq}}}{d\psi},$$
   $$FF'_{\text{restart}}(\psi_N) = FF'_{\text{file}}(\psi_N) + (C_{\text{FB}} - 1)\,FF_1 \neq C_{\text{FB}}\,FF'_{\text{file}}(\psi_N).$$
- **Quantitative Impact (`exit = 0`):** On Step 1 of every `freeboundary = .true.` restart with numerical profiles, `current.f90:56` evaluates $j_{0,\text{restart}} \approx j_{\text{eq}} / C_{\text{FB}}$ — for $C_{\text{FB}} = 1.35$, an instantaneous **`-25.9%` drop in equilibrium Ohmic current source $j_0$** that drives spurious resistive $I_p$ decay, while adapted perpendicular diffusivities $D_\perp, \kappa_\perp \propto (dT/d\psi)^{-1}$ (`diffusivities.f90`) and bootstrap spline coefficients (`mod_bootstrap_functions.f90`) jump by $C_{\text{FB}}$ (`+35%`).

### 1.2 Unscaled `Ti_1` & `Te_1` in 2T Numerical Profiles Even During `equilibrium()` (`temperature_i.f90:168`, `temperature_e.f90:168`)

Even while `freeboundary_equil = .true.` during `equilibrium()` ([models/equilibrium.f90:L309-L315](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L309-L315)) and on restart ([communication/mod_import_restart.f90:L544-L548, L1999-L2003](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L544-L548)), JOREK scales `T_0, T_1, FF_0, FF_1` by $C_{\text{FB}}$ but **never scales `Ti_1` or `Te_1`**. Consequently, `temperature_i.f90:156, 168` and `temperature_e.f90:156, 168` evaluate:
$$T_s(\psi_N) = C_{\text{FB}}\bigl(T_{s,\text{file}}(\psi_N) - T_{s,1}\bigr) + T_{s,1} = C_{\text{FB}}\,T_{s,\text{file}}(\psi_N) + (1 - C_{\text{FB}})\,T_{s,1} \quad (s \in \{i, e\}),$$
violating $T_i(1) + T_e(1) = T_{i,1} + T_{e,1} \neq C_{\text{FB}}(T_{i,1} + T_{e,1}) = T_1$ at the separatrix and corrupting the Grad–Shafranov pressure gradient $p'(\psi) = n(T_i' + T_e') + n'(T_i + T_e)$ by $\delta p'(\psi) = (1 - C_{\text{FB}})(T_{i,1} + T_{e,1})\frac{dn}{d\psi}$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_018`).

---

## 3. Fix Proposals

1. Remove `freeboundary_equil .and.` from [models/temperature.f90:L156](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature.f90#L156), [models/temperature_i.f90:L154](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_i.f90#L154), [models/temperature_e.f90:L154](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/temperature_e.f90#L154), [models/ffprime.f90:L187](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/ffprime.f90#L187), and [models/mod_F_profile.f90:L291](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_F_profile.f90#L291) so `current_FB_fact` scales numerical splines unconditionally whenever `num_*` is `.true.` (`current_FB_fact == 1.0d0` identically when unadjusted).
2. Save `Ti_0_old, Ti_1_old, Te_0_old, Te_1_old` and scale `Ti_0, Ti_1, Te_0, Te_1` by `current_FB_fact` in [models/equilibrium.f90:L309-L315](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L309-L315) and [communication/mod_import_restart.f90:L544-L548, L1999-L2003](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L544-L548).
