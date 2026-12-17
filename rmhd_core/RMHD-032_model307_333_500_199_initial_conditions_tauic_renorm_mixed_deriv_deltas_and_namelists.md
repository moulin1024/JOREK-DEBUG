# RMHD-032: `model307`/`333`/`500`/`199` Initial-Conditions Defects (`10^6\times` `tauIC` Renorm, Mixed-Partial $\partial_{st}(R^2\Omega)$, Stale Gears `deltas`, `n_order>=5` Zero `u`, `0/0` Target `Vpar`) & `model199`/`303`–`333` BC/Namelist Bugs

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-032` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`LIVE OPT-IN` Across 7 RMHD Models `199`, `303`, `305`–`307`, `333`, `500`: `model333` Unrenormalized `tauIC` Off by $1.54\times 10^6\times$, 3 Clairaut-Asymmetric $\partial_{st}(R^2\Omega)$ Terms in `307`/`333`/`500`, Stale Gears Step-1 `deltas` in `199`/`500`, Zero `var_u` at `n_order>=5` in `307`/`500`, `ps0_x/abs(ps0_x)=0/0` in `307`/`333`, Missing Extended Wall BCs in `199`, & Ignored `RMP_har_cos/sin` / Missing Active Namelist Params in `303`–`333`/`199`)** |
| **Category** | Reduced-MHD Initialization, Boundary Conditions & Namelists (`models/model{199,303,305,306,307,333,500}/`) |
| **Affected File(s)** | [models/model333/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/initial_conditions.f90#L93-L100), [L131-L143](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/initial_conditions.f90#L131-L143), [L250-L293](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/initial_conditions.f90#L250-L293); [models/model307/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/initial_conditions.f90#L39), [L126-L138](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/initial_conditions.f90#L126-L138), [L158-L171](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/initial_conditions.f90#L158-L171), [L243-L260](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/initial_conditions.f90#L243-L260); [models/model500/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/initial_conditions.f90#L142-L226); [models/model199/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/initial_conditions.f90#L97-L131); [models/model199/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_boundary_conditions.f90#L86-L145); [models/model305/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/initialise_parameters.f90#L98-L100); [models/model306/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/initialise_parameters.f90#L99-L101); [models/model303/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/initialise_parameters.f90#L26-L90); [models/model307/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/initialise_parameters.f90#L26-L90); [models/model333/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/initialise_parameters.f90#L19-L135); [models/model199/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/initialise_parameters.f90#L23-L136) |
| **Affected Models** | `model199`, `model303`, `model305`, `model306`, `model307`, `model333`, `model500` *(strictly distinct from [CORE-007](../core_physics/CORE-007_mod_poiss_perturbation_overwrite_amix_and_iharm1.md), [RMHD-023](RMHD-023_3d_sources_psi_phi0_symmetry_breaking_and_rotation_overflow.md), [RMHD-025](RMHD-025_model600_diamagnetic_init_gyroviscous_metric_hall_imp_and_jacobians.md))* |
| **Trigger Conditions** | `model333` with `renormalise=.true.` & `tauIC/=0`; `307`/`333`/`500` with `normalized_velocity_profile=.false.`; `307`/`500` with `n_order>=5` & `tauIC/=0`; `199`/`500` with `time_evol_scheme='Gears'`; `307`/`333` horizontal target (`ps0_x == 0`); `199` with `grid_to_wall=.true.`; `305`/`306` setting `RMP_har_cos/sin` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `model333` Ignores `renormalise = .true.` for `tauIC` Diamagnetic Init ($1.54\times 10^6\times$ Too Small) (`L93-L100`)
Both `models/model333/construct_variables.f90:611-629` and `mod_boundary_conditions.f90:535-543` convert SI `tauIC` into JOREK units via `tau_IC = tauIC / sqrt(mu_zero * rho_norm)` ($\sqrt{\mu_0\rho_{\text{norm}}} \approx 6.48\times 10^{-7}$ for $n_0 = 10^{20}\,\text{m}^{-3}$ D $\implies 1.54\times 10^6\times$ larger!). Yet `model333/initial_conditions.f90:L93-L100` uses raw unscaled `tauIC`, initializing $u$ and $\omega$ **`1.54e6x` too small** and destroying $\mathbf{v}_E + \mathbf{v}_i^* = 0$ even at uniform $\rho$.

### 1.2 Three Clairaut-Asymmetric Terms in Mixed Partial $\partial_{st}(R^2\Omega)$ (`model307:L126,137-138`, `model333:L131,142-143`, `model500:L142,153-154`)
For $f(s,t) = R^2\Omega(\psi, Z)$, exact differentiation requires symmetry under $s \leftrightarrow t$ (DOF `2` $\leftrightarrow$ `3`):
$$f_{st} = 2 R_s R_t \Omega + 2 R R_{st} \Omega + \dots + R^2 \Omega_{\psi Z}(\psi_s Z_t + \psi_t Z_s) + R^2 \Omega_{ZZ} Z_t Z_s + \dots$$
All three models compute three wrong, asymmetric terms:
1. `2.d0 * x(1,2,1)**2 * Omega` ($2 R_s^2 \Omega$) instead of $2 R_s R_t \Omega$ (wrong even for rigid-body rotation $\Omega = \text{const}$!),
2. `R**2 * dOmega_dpsi_dz * values(1,3,1) * x(1,3,2)` ($R^2 \Omega_{\psi Z}\psi_t Z_t$) instead of $R^2\Omega_{\psi Z}\psi_t Z_s$,
3. `R**2 * dOmega_dz2 * x(1,3,2) * x(1,3,2)` ($R^2 \Omega_{ZZ} Z_t^2$) instead of $R^2\Omega_{ZZ} Z_t Z_s$.

### 1.3 Stale Gears/BDF2 Step-1 `deltas` (`model199:L97-L131`, `model500:L164-L226`) & Zero `var_u` at `n_order >= 5` (`model307:L39,158-171`, `model500:L174-L189`)
1. **Stale `deltas` injected into step 1**: Both `model199` and `model500` zero `node%deltas` **before** `Poisson(..., itype=1, ivar_out=var_u)` (and in `model199` / `model500` with `n_order>=5`, skip zeroing completely for `n_tor == 1`!). `mod_poiss.f90:786,811` leaves the last GS step in `deltas(1,:,var_psi)` and `-u_perturb` in `deltas(n_tor,:,var_u)`, injecting spurious `zeta = 0.5` BDF2/Gears kicks on timestep 1 (and breaking cos/sin symmetry on the highest harmonic).
2. **`n_order >= 5` skips `var_u` diamagnetic init**: Both `model307` and `model500` project only `rho`, `T`, `Vpar` (and `rhon` in `500`) inside `if (n_order >= 5)` and then run inverse Poisson on zero `values(1,:,var_u)`, silently producing $u = \omega = 0$ when `tauIC /= 0`.

### 1.4 Target `ps0_x / abs(ps0_x) = 0/0` (`model307`/`333`), Unconstrained Extended Walls (`model199`), & Namelist Bugs (`model303`–`333`, `199`)
- **`model307:L243-L260` & `model333:L250-L293`**: Computes `ps0_x / abs(ps0_x)` (`0/0 = NaN`/`SIGFPE` on vertical-field targets, even when `grid_to_wall = .true.` immediately overrides `direction = 0.d0`!); `model307` also omits open-field-line types `5, 9`.
- **`model199/mod_boundary_conditions.f90:L86-L145`**: Only checks `boundary == 1, 2, 3`, silently leaving **all** extended wall boundary types `{4, 5, 9, 11, 12, 15, 19, 20, 21}` completely unconstrained during time evolution!
- **`model305`/`306` `initialise_parameters.f90`**: Expose only legacy `RMP_har_cos`/`RMP_har_sin`, omitting `Number_RMP_harmonics`, `RMP_har_cos_spectrum`, `RMP_har_sin_spectrum` (the **only** variables read by `mod_boundary_conditions.f90`!), so user RMP harmonic settings are silently ignored while RMPs stay locked on `(2, 3)`! Plus omitted active params (`no_mach1_bc`, `mach_one_bnd_integral`, `Vpar_smoothing*`, `T_max_eta*`, `T_min_ZKpar`, `pellet_theta/ellipse`, `treat_axis` in `303`/`305`/`306`/`307`/`333`/`199`) and F2008-illegal duplicate namelist objects (`fix_axis_nodes`, `eqdsk_psi_fact` in `303`/`307`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_032`).

---

## 3. Patch Proposals

```diff
--- a/models/model333/initial_conditions.f90
+++ b/models/model333/initial_conditions.f90
@@ -93,4 +93,9 @@
+    tau_IC = tauIC
+    if (renormalise) then
+      rho_norm = merge(central_density, central_density*1.d20, central_density > 1.d10) * central_mass * ATOMIC_MASS_UNIT
+      tau_IC = tau_IC / sqrt(mu_zero * rho_norm)
+    end if
-    node_list%node(i)%values(1,1,2) = - tauIC * zp 
+    node_list%node(i)%values(1,1,2) = - tau_IC * zp
@@ -131,13 +136,13 @@
-     node_list%node(i)%values(1,4,7) =   2.d0 *     node_list%node(i)%x(1,2,1)**2  * Omega &
+     node_list%node(i)%values(1,4,7) =   2.d0 * node_list%node(i)%x(1,2,1) * node_list%node(i)%x(1,3,1) * Omega &
 ...
-                                       + R**2 * dOmega_dpsi_dz * node_list%node(i)%values(1,3,1) * node_list%node(i)%x(1,3,2) &
-                                       + R**2 * dOmega_dz2     * node_list%node(i)%x(1,3,2)        * node_list%node(i)%x(1,3,2) &
+                                       + R**2 * dOmega_dpsi_dz * node_list%node(i)%values(1,3,1) * node_list%node(i)%x(1,2,2) &
+                                       + R**2 * dOmega_dz2     * node_list%node(i)%x(1,3,2)        * node_list%node(i)%x(1,2,2) &
```
*(Apply the identical 3-line $\partial_{st}(R^2\Omega)$ fix to `model307/initial_conditions.f90:126,137-138` and `model500/initial_conditions.f90:142,153-154`; zero `node%deltas = 0.d0` AFTER all `Poisson` calls in `model199` and `model500`; use `sign(1.d0, ps0_x)` inside `.not. grid_to_wall` in `model307`/`333`; match `mod_poiss.f90:668-700` boundary codes in `model199/mod_boundary_conditions.f90`; and add `RMP_har_*_spectrum` + omitted active parameters to `/in1/` across `model303`–`333` & `199`.)*
