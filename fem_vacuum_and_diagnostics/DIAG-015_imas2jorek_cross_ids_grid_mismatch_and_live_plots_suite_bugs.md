# DIAG-015: `imas2jorek.py` Cross-IDS Grid Mismatch & Unramped SOL `ffprime` + Live `plots/` Suite Bugs (`plot_flux_surfaces`, `plot_solution`, `plot_povray_3d`, `plot_profiles`, `plot_coils`, `plot_velocity_profile`)

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-015` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC` IMAS Importer & `LIVE DEFAULT` `write_ps=.true.` Plotting Suite: `imas2jorek.py` Never Interpolates Between `core_profiles` & `equilibrium` Radial Grids [Silently Corrupting 68% of Core `rho`/`T` or Crashing] & Leaves Unramped SOL `ffprime`; `plot_flux_surfaces` Inverted for $\psi_{\text{axis}} > \psi_{\text{bnd}}$ & `every_nth=4` Skips Transitions; `plot_solution` Drops DOFs `5..9` at `n_order>=5` & 75% of Every Element Under `GAUSS_ORDER=8`; `plot_povray_3d` Uninit `np` & `real(4)` Compile Error; `plot_profiles` OOB `yp(:,5:7)`)** |
| **Category** | IMAS Equilibrium/Profile Importer & Plotting Suite (`communication/IMAS/imas2jorek.py`, `plots/plot_{flux_surfaces,solution,povray_3d,profiles,coils,velocity_profile}.f90`) |
| **Affected File(s)** | [communication/IMAS/imas2jorek.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/imas2jorek.py#L19-L23), [L134-L137](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/imas2jorek.py#L134-L137), [L345-L464](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/imas2jorek.py#L345-L464), [L554](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/imas2jorek.py#L554); [plots/plot_flux_surfaces.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_flux_surfaces.f90#L70-L88), [L151-L180](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_flux_surfaces.f90#L151-L180); [plots/plot_solution.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_solution.f90#L19-L20), [L37](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_solution.f90#L37), [L50-L84](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_solution.f90#L50-L84), [L148-L207](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_solution.f90#L148-L207); [plots/plot_povray_3d.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_povray_3d.f90#L31-L185); [plots/plot_profiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_profiles.f90#L36), [L74-L76](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_profiles.f90#L74-L76); [plots/plot_coils.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_coils.f90#L23-L43); [plots/plot_velocity_profile.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_velocity_profile.f90#L39-L103) |
| **Affected Models** | All IMAS-imported simulations; all models with default `write_ps = .true.`; `model180` (`plot_povray_3d`); `jorek2_diagno` (`plot_profiles`) |
| **Trigger Conditions** | Importing IMAS IDS where `core_profiles` & `equilibrium` radial grids differ or edge $FF' \ne 0$; `write_ps=.true.` with $\psi_{\text{axis}} > \psi_{\text{bnd}}$, `freeboundary_equil` (`every_nth=4`), `n_order>=5`, or `GAUSS_ORDER=8`; `model180` `initialise_equilibrium`; `jorek2_diagno` on `n_var < 7` or 2T/Full-MHD |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `communication/IMAS/imas2jorek.py`: Cross-IDS Radial Grid Mismatch & Unramped SOL `ffprime` (`L345-L464, L554`)
1. **Cross-IDS radial grid mismatch (`L369, L408, L416, L425`)**: `psi_norm`, `qprof`, `pressure_1d`, `ffprime_1d` come from `equilibrium.profiles_1d` (length $N_{\text{eq}}$), while `psi_norm2`, `rho_unit` come from `core_profiles` (length $N_{\text{prof}}$). No interpolation is ever performed:
   - `L369` (`np.savetxt(..., [psi_norm2, Te_ids, n_tot, qprof])`) crashes with `ValueError` whenever $N_{\text{prof}} \ne N_{\text{eq}}$.
   - `L408` (`rho_1d_ext[0:n_core] = rho_unit[0:n_core]`) crashes when $N_{\text{prof}} < N_{\text{eq}}$, and when $N_{\text{prof}} > N_{\text{eq}}$ (standard ITER scenarios e.g. $201$ vs $65$) **silently maps only the inner $65/201 = 32.3\%$ of `rho_unit` across the entire core $\psi_N \in [0, 1]$**, corrupting both `jorek_density` and `jorek_temperature = pressure_1d_ext * mu0 / rho_1d_ext` (`L425`)! Even when $N_{\text{prof}} == N_{\text{eq}}$, uniform $\rho_{\text{tor,norm}} \approx \sqrt{\psi_N}$ vs uniform $\psi_N$ divides $p(\psi_N)$ by $\rho(\sqrt{\psi_N})$.
2. **`ffprime_1d_ext` never ramped down in the SOL (`L414-L432`)**: Fills the SOL with constant `ffprime_1d[n_core-1]` without multiplying by `ramp_down` (unlike `eqdsk2jorek.f90:553`), injecting unphysical constant edge toroidal current $j_\phi = -FF'(\psi_{\text{sep}})/(\mu_0 R)$ across the entire SOL and PFR out to $\psi_N = 2$.
3. **Additional crash bugs (`L19-L23, L134-L137, L354-L361, L384, L464`)**: Empty `ions[0].density` broadcast crash, `griddata` `NaN` written silently to `jorek_namelist`, `coils[i].current.data[it]` `IndexError`, unknown `--tokamak` `UnboundLocalError`, and `coulomb_log` array branch leaving `Te == 10` untouched (`10.0`).

### 1.2 `LIVE DEFAULT` `plots/plot_flux_surfaces.f90` & `plots/plot_solution.f90`
1. **`plot_flux_surfaces.f90:L70-L88, L151-L180`**:
   - Hardcodes `psi_values(j) > psi_bnd` / `< psi_values(j-1)` assuming `ES%axis_is_psi_minimum == .true.`; for standard positive-$I_p$ COCOS 8 equilibria ($\psi_{\text{axis}} > \psi_{\text{bnd}}$), triggers `found = 1..4` inside the core (`j = 3..5`), erasing the core/SOL on `DOUBLE_NULL`!
   - `every_nth = 4` (`equilibrium.f90:674,677`) jumps right over single-index Double-Null transitions (`3/4` of cases!), leaving `found` permanently stuck; `UPPER_XPOINT` uses `maxval(zplot)` instead of `minval(zplot)` (`L156`) and splits against `0.d0` instead of `ES%Z_axis` (`L168-L177`).
2. **`plot_solution.f90:L19-L20, L37, L50-L84, L148-L207`**:
   - Hardcoded `do kf = 1, 4` silently drops DOFs `5..9` at `n_order >= 5` (breaking partition of unity for both $(R, Z)$ and `PS`).
   - Hardcoded `4x4` Gauss grid (`Xgauss(1:4) = [0.020..0.408]`) covers only $[0, 0.41]^2$ (**drops ~75% of every element**) when `GAUSS_ORDER=8`!
   - `iharm .ge. 0` (`L37`) allows `iharm = 0` OOB read `values(0, kf, ivar)`; ignores 3D `n_coord_tor > 1`.

### 1.3 `plots/plot_povray_3d.f90`, `plot_profiles.f90`, `plot_coils.f90`, & `plot_velocity_profile.f90`
- **`plot_povray_3d.f90` (`LIVE OPT-IN` `model180/initialise_equilibrium.f90:54`)**: Uninitialized `np` passed to `tr_allocate` (`395 MB` waste in `DEBUG=1` or OOM), `real(4)` `1.0`/`0.0` failing gfortran explicit `interp_RZP`, missing `+ x_2 h_2 + x_3 h_3` collapsing 4th interior Bézier CP to corner, spurious `dt_factor = 2*PI/n_tht` shrinking poloidal tangents by $2.55\text{–}10\times$, `do i2 = i, 4` emitting 3× duplicate patches, hardcoded `n_order = 3`.
- **`plot_profiles.f90:L36, L74-L76` (`jorek2_diagno`)**: OOB read `yp(i,5)*yp(i,6)*yp(i,7)` for `n_var < 7` and wrong physics for 2T/Full-MHD; unclosed unit `21`.
- **`plot_coils.f90` (`LATENT`)**: Dereferences never-allocated `R_coils/Z_coils/dR_coils/dZ_coils` (immediate crash).
- **`plot_velocity_profile.f90` (`LATENT`)**: `tr_deallocate(xp, "stmp", ...)` double-deallocs `xp` & leaks `stmp`, divides by `xjac` before guard, mutates global `xr1/xr2/sig1/sig2`, reads `var_AR` instead of velocity in Full-MHD, unclosed unit `21`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_015`).

---

## 3. Patch Proposals

```diff
--- a/communication/IMAS/imas2jorek.py
+++ b/communication/IMAS/imas2jorek.py
@@ -368,2 +368,3 @@
-np.savetxt('profiles_ids.txt', np.transpose( [psi_norm2, Te_ids, n_tot, qprof] ) )
+q_on_core = np.interp(psi_norm2, psi_norm, qprof)
+np.savetxt('profiles_ids.txt', np.transpose( [psi_norm2, Te_ids, n_tot, q_on_core] ) )
@@ -407,10 +408,12 @@
+rho_on_eq = np.interp(psi_norm, psi_norm2, rho_unit)
 pressure_1d_ext[0:n_core] = pressure_1d[0:n_core]
-rho_1d_ext     [0:n_core] = rho_unit [0:n_core]
+rho_1d_ext     [0:n_core] = rho_on_eq[0:n_core]
 ...
 ffprime_1d_ext  [n_core:n_prof] = np.full( n_sol,  ffprime_1d[n_core-1] )
 pressure_1d_ext [n_core:n_prof] = np.full( n_sol, pressure_1d[n_core-1] )
-rho_1d_ext      [n_core:n_prof] = np.full( n_sol,    rho_unit[n_core-1] )
+rho_1d_ext      [n_core:n_prof] = np.full( n_sol,   rho_on_eq[n_core-1] )
 ramp_down   = 0.5*(1 - np.tanh((psi_norm_ext - 1.01)/0.01) )
+ffprime_1d_ext = ffprime_1d_ext * ramp_down
--- a/plots/plot_solution.f90
+++ b/plots/plot_solution.f90
@@ -37,1 +37,1 @@
-if ((iharm .ge. 0) .and. (iharm .le. n_tor)) all_harmonics = .false.
+if ((iharm .ge. 1) .and. (iharm .le. n_tor)) all_harmonics = .false.
@@ -50,4 +50,4 @@
-  do ms = 1, 4
-    do mt = 1, 4
+  do ms = 1, n_gauss
+    do mt = 1, n_gauss
       do kv = 1, 4
-        do kf = 1, 4
+        do kf = 1, n_degrees
```
*(In `plot_flux_surfaces.f90`, express all `psi_values` comparisons using `s * psi` with `s = merge(1.d0, -1.d0, ES%axis_is_psi_minimum)`, advance `found` on every index `j`, fix `minval(zplot)` on `L156`, and replace `0.d0` with `ES%Z_axis`; apply the remaining fixes to `plot_povray_3d.f90`, `plot_profiles.f90`, `plot_coils.f90`, and `plot_velocity_profile.f90`.)*
