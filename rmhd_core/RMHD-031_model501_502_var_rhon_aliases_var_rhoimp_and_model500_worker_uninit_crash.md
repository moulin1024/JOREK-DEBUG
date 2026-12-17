# RMHD-031: `model501`/`502` `var_rhon = 8` Aliasing `var_rhoimp = 8` (20× IMAS/Diagnostic Impurity Corruption), `model500` Multi-Rank Uninitialized Worker Crash, & `model500`–`502` Namelist / OOB Bugs

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-031` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE DEFAULT` in `model501`/`model502` & Multi-Rank `model500`: `var_rhon = 8` Shadows `var_rhoimp = 8` Corrupting IMAS Export by $A_{\text{imp}}/A_D$ [$20\times$ Ar, $10\times$ Ne] & All `new_diag`/VTK/Live Diagnostics; Premature `endif` in `model500/initialise_parameters.f90` Reads Uninitialized Worker State [`SIGFPE` Under `DEBUG=1`]; `index_main_imp = 0` & `spi_abl_model` OOB Crashes; Missing 2T `heatsource_gauss_{i,e}` & Active Namelist Params)** |
| **Category** | Impurity/Neutral RMHD Model Settings & Parameter Initialization (`models/model501/mod_model_settings.f90`, `models/model502/mod_model_settings.f90`, `models/model500/501/502/initialise_parameters.f90`) |
| **Affected File(s)** | [models/model501/mod_model_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_model_settings.f90#L18-L19), [L56](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_model_settings.f90#L56), [L63](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_model_settings.f90#L63); [models/model502/mod_model_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_model_settings.f90#L18-L19), [L56](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_model_settings.f90#L56), [L62](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_model_settings.f90#L62); [models/model500/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/initialise_parameters.f90#L252-L296); [models/model501/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/initialise_parameters.f90#L246-L296); [models/model502/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/initialise_parameters.f90#L97), [L258-L310](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/initialise_parameters.f90#L258-L310) |
| **Affected Models** | `model500`, `model501`, `model502` |
| **Trigger Conditions** | **Bug 1 (`LIVE DEFAULT`):** Every `model501` and `model502` simulation using IMAS export, `new_diag`, VTK, live data, Fourier, or Catalyst. **Bug 2 (`LIVE DEFAULT`):** Every multi-rank (`n_mpi > 1`) `model500` run under `DEBUG=1`. **Bug 3:** `index_main_imp = 0` (`501`/`502`), `n_inj > n_inj_max` (`500`–`502`), 2T `heatsource_gauss_{i,e}` / `no_mach1_bc` / `rhon_*` (`502`), `T_min_ZKpar` / `pellet_*` (`500`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT` `model501` & `model502`: `var_rhon = 8` Aliases `var_rhoimp = 8` (`mod_model_settings.f90:L18-L19, L56, L62-L63`)
Both `model501` and `model502` set `with_neutrals = .false., with_impurities = .true.`, yet declare **both** `var_rhon = 8` (`L56`) and `var_rhoimp = 8` (`L63`/`L62`):
1. `models/mod_parameters.f90:59-64` tests `else if (i_var == var_rhon)` **before** `else if (i_var == var_rhoimp)`, so `variable_names(8)` unconditionally returns **`'rho_n'`** instead of **`'rho_imp'`**!
2. `communication/IMAS/mod_jorek2IMAS.f90:255-286` dispatches on `variable_names(i)`: it **completely drops the impurity ion species** and exports the impurity mass density field as **main-ion deuterium neutrals** scaled by `n_0` instead of `n_0 * A_D / A_imp` — wrong by a factor of $A_{\text{imp}} / A_D$ (**$20\times$ for Ar**, **$10\times$ for Ne**)!
3. `diagnostics/new_diag/mod_expression.f90:956-973, 1465, 1587, 1817, 2160-2173` populates `rn0` from `vv(var_rhon)` (= impurity mass density), silently computing bogus deuterium neutral density, wall flux, and D line radiation from impurities; live data, VTK, Fourier, 3D integrals, and Catalyst all mislabel impurity density as `'rho_n'`.

### 1.2 `LIVE DEFAULT` `model500/initialise_parameters.f90`: Premature `endif` Reads Uninitialized Worker-Rank State (`L260-L274`)
Line `260` closes `if (my_id .eq. 0)` prematurely and line `274` immediately reopens `if (my_id == 0)`. Lines `262-272` (`keep_n0_const = (keep_n0_const .or. linear_run)`, `read_num_profiles(my_id)`, `derive_num_profiles(my_id)`, and `spi_quantity_bg = spi_quantity; pellet_density_bg = pellet_density`) therefore execute on **all worker ranks (`my_id >= 1`) BEFORE `broadcast_phys`** (`initialise_and_broadcast_parameters.f90:45`). Under `DEBUG=1` (`-finit-real=snan -ffpe-trap=invalid`), lines `270-271` immediately crash with **`SIGFPE`** on every multi-rank `model500` run!

### 1.3 `model500`/`501`/`502` `initialise_parameters.f90`: `index_main_imp = 0` OOB, `spi_abl_model` Check-After-Use OOB, & Missing Active Namelist Parameters
1. **`index_main_imp = 0` OOB (`model501:L287-L296`, `model502:L301-L310`)**: Checks `if (index_main_imp < 0 .or. index_main_imp > n_adas)` (and omits `n_adas < 1`), permitting `index_main_imp = 0` which immediately crashes on 1-based `imp_adas(0)` / `imp_type(0)` in `mod_impurity.f90:30` and `mod_elt_matrix*.f90`.
2. **Check-after-use `spi_abl_model(2:n_inj)` OOB (`model500:L252-L256 vs L284`, `model501:L246-L250 vs L275`, `model502:L258-L262 vs L289`)**: Indexes `spi_abl_model(1:n_inj_max)` up to `n_inj` **before** checking `if (n_inj > n_inj_max .or. n_inj < 1) stop`.
3. **Missing active namelist parameters & dead `t_now > minval(t_ns)` check**:
   - `model502:L97`: exposes unused 1T `heatsource_gauss` while omitting `heatsource_gauss_i, heatsource_gauss_e` (read by `model502/mod_sources.f90:52,54`), plus omits `no_mach1_bc`, `extend_existing_grid`, `corner_block`, and `rhon_0/1/coef/file` (also missing in `model501`, where `initial_conditions.f90` calls `neutral_density()` for `var_rhoimp`).
   - `model500`: omits `T_min_ZKpar`, `pellet_ellipse`, `pellet_theta`, `rhon_file`.
   - All three models check `if (t_now > minval(t_ns)) stop` when `t_now == 0.d0` (before `import_restart` loads `t_start`), list duplicate `fix_axis_nodes` (F2008 C597 violation), and leak `UNIT=243` without `CLOSE(243)`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_031`).

---

## 3. Patch Proposals

```diff
--- a/models/model501/mod_model_settings.f90
+++ b/models/model501/mod_model_settings.f90
@@ -56,1 +56,1 @@
-  integer, parameter :: var_rhon = 8                       ! place of variable neutral or impurity density (rn)
+  integer, parameter :: var_rhon = 0                       ! no neutrals in model501 (impurities use var_rhoimp = 8)
--- a/models/model502/mod_model_settings.f90
+++ b/models/model502/mod_model_settings.f90
@@ -56,1 +56,1 @@
-  integer, parameter :: var_rhon = 8                       ! place of variable neutral or impurity density (rn)
+  integer, parameter :: var_rhon = 0                       ! no neutrals in model502 (impurities use var_rhoimp = 8)
--- a/models/model500/initialise_parameters.f90
+++ b/models/model500/initialise_parameters.f90
@@ -251,10 +251,14 @@
+  if (n_inj > n_inj_max .or. n_inj < 1) then
+    write(*,*) "ERROR! Do not support n_inj larger than n_inj_max or smaller than 1, EXITING!"
+    stop
+  end if
   do i = 2,n_inj
     if (spi_abl_model(i) < 0) then
       spi_abl_model(i) = spi_abl_model(1)
     end if
   end do
   call allocate_live_data()
-endif
   keep_n0_const  = ( keep_n0_const .or. linear_run )
   call read_num_profiles(my_id)
   call derive_num_profiles(my_id)
 #if (defined WITH_Neutrals) && (!defined WITH_Impurities)
   spi_quantity_bg   = spi_quantity
   pellet_density_bg = pellet_density
 #endif
-if ( my_id == 0 ) then
```
*(Update legacy `var_rhon` references in `model501/502/initial_conditions.f90`, `model502/mod_boundary_conditions.f90:344`, and `element_matrix_projection.f90:171` to `var_rhoimp`; enforce `n_adas >= 1` and `index_main_imp >= 1` in `model501/502`; move `n_inj` validation before `spi_abl_model`, add missing `/in1/` params, remove duplicate `fix_axis_nodes`, and add `CLOSE(243)` across `model500/501/502`.)*
