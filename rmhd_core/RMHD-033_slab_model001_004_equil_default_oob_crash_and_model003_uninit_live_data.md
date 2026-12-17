# RMHD-033: Slab Models `001`–`004` Default `equil = .true.` OOB Crash (`invortex`), `model003` Uninitialized `S_rho`/`S_T` Live-Data `SIGFPE`, Profile Header Crash, & Namelist/Dead-File Bugs

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-033` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE DEFAULT` in Slab Models `001`–`004`: Official `namelist/model001/invortex` Enters `equilibrium()` and Reads/Writes `values(:,:,3)` OOB Past `n_var = 2`; `model003/init_live_data_model.f90` Writes Uninitialized `S_rho`/`S_T` Causing Startup `SIGFPE` Under `DEBUG=1`; Wrong `@n_input_profiles: 10` Crashes `util/plot_live_data.py`; `spi_abl_model` OOB & Missing `wall_file` Loader)** |
| **Category** | Slab / Hydrodynamic Models Initialization & Live Data (`models/model001`–`004/`) |
| **Affected File(s)** | [models/model001/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model001/initialise_parameters.f90#L101-L106); [models/model002/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initialise_parameters.f90#L197-L240), [L272-L310](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initialise_parameters.f90#L272-L310); [models/model003/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/initialise_parameters.f90#L197-L237), [L270-L308](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/initialise_parameters.f90#L270-L308); [models/model004/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/initialise_parameters.f90#L200-L240), [L273-L310](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/initialise_parameters.f90#L273-L310); [models/model003/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/init_live_data_model.f90#L14-L34); [models/model002/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/init_live_data_model.f90#L16); [models/model004/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/init_live_data_model.f90#L16); [models/model003/boundary_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/boundary_matrix.f90#L21-L174) *(dead legacy file)* |
| **Affected Models** | `model001`, `model002`, `model003`, `model004` *(strictly distinct from [RMHD-029](RMHD-029_slab_models_001_004_periodic_singular_matrix_zero_radial_hermite_and_fft_stub.md))* |
| **Trigger Conditions** | **Bug 1:** Running official `namelist/model001/invortex` (or any `model001`–`004` namelist omitting `equil = .f.`). **Bug 2 (`LIVE DEFAULT`):** Every `model003` run at startup (`produce_live_data = .true.`). **Bug 3 (`LIVE DEFAULT`):** Plotting `macroscopic_vars.dat` for `model002`–`004` via `util/plot_live_data.py`. **Bug 4:** `n_inj > 10`, `R_Z_psi_bnd_file /= 'none'`, or `wall_file` in `model002`–`004` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `LIVE DEFAULT` Non-MHD `model001`–`004` Fail to Preset `equil = .false.` $\implies$ Immediate Heap OOB Crash on `namelist/model001/invortex` (`initialise_parameters.f90`)
`models/preset_parameters.f90:708` sets `equil = .true.`, and none of the four non-MHD hydrodynamic/slab models (`model001`–`004`, which have `var_psi = 0, var_zj = 0`) overrides `equil = .false.` under `! --- Model-specific presets`:
- **`model001` (`n_var = 2`: `var_u = 1, var_w = 2`)**: Running the sole official example namelist `namelist/model001/invortex` (which omits `equil = .f.`) enters `equilibrium()` (`jorek2_main.f90:420`), which reads `nodes(i)%values(i_harm, j, 3)` (`element_matrix_GS_perturbation.f90:83-85`) and writes `node_list%node(i)%values(1, 1:4, 3)` (`equilibrium.f90:496-517`) **out of bounds past `n_var = 2`** (heap corruption + `1/R` singularity at `R = 0` on `[-5, 5]`)!
- **`model002`–`004` (`var_psi = 0, var_zj = 0`)**: Entering `equilibrium()` solves Grad–Shafranov into `var_u`, overwrites `var_rho` with `zjz`, and for `n_order >= 5` calls `Poisson(..., var_psi = 0, var_zj = 0)` (`equilibrium.f90:590-591`) $\implies$ **0-index OOB crash** in `element_matrix_projection.f90:70,81`.

### 1.2 `LIVE DEFAULT` `model003/init_live_data_model.f90`: Missing `call sources(...)` Writes Uninitialized `S_rho`/`S_T` (`L14, L28-L34`)
Executed unconditionally on rank 0 at startup (`produce_live_data = .true.` default). Lines `6-7` import `xpoint, xcase` and `use mod_sources`, and line `14` declares `real*8 :: psin, S_rho, S_T`, yet the loop (`L28-L34`) writes `psin, S_rho, S_T, d_perp(1), zk_perp(1)` to `macroscopic_vars.dat` **without ever calling `sources(...)`**. Under `DEBUG=1` (`-finit-real=snan -ffpe-trap=invalid`), `S_rho`/`S_T` are signaling NaNs $\implies$ immediate startup `SIGFPE`!

### 1.3 `LIVE DEFAULT` Wrong `@n_input_profiles: 10` Header Crashes `util/plot_live_data.py` (`model002:L16`, `model003:L17`, `model004:L16`)
All three write `@n_input_profiles: 10`, whereas `model002` and `model004` emit only **2** profile columns (`S_rho, D_perp`) and `model003` emits **4** (`S_rho, S_T, D_perp, ZK_perp`). `util/plot_live_data.py:140-153` crashes with `IndexError: index 2 is out of bounds for axis 1 with size 2` (or `index 4` for `model003`).

### 1.4 `model002`–`004/initialise_parameters.f90`: `spi_abl_model` OOB, Leaked `UNIT=243`, & Missing `wall_file` Reader + Dead Legacy `boundary_matrix.f90`
- Check-after-use OOB on `spi_abl_model(2:n_inj)` (`L272-L276` vs `L307`, before validating `n_inj <= n_inj_max`).
- `OPEN(UNIT=243, FILE=R_Z_psi_bnd_file)` is unguarded by `n_boundary /= 0` and never closed (`CLOSE(243)` missing); `wall_file`/`n_limiter` are exposed in `/in1/` without any `wall_file` reader, silently leaving `R_limiter`/`Z_limiter` zero.
- *(Dead legacy note: `models/model003/boundary_matrix.f90` — along with sibling 0-caller dead files in `model303/305/306/307/333/401/500/501/502` — is unlinked from `jorek_model*` but compiles under `make objs` with hard OOB `eq_g(:, 5:7, :)` past `n_var = 4` and broken `element%size(i,j)` indexing; recommend removing all dead `boundary_matrix.f90` files.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_033`).

---

## 3. Patch Proposals

```diff
--- a/models/model001/initialise_parameters.f90
+++ b/models/model001/initialise_parameters.f90
@@ -105,2 +105,2 @@
   ! --- Model-specific presets
-  ! -none-
+  equil = .false.
--- a/models/model003/init_live_data_model.f90
+++ b/models/model003/init_live_data_model.f90
@@ -17,1 +17,1 @@
-  write(file_handle,'(A,I5)') '@n_input_profiles: ', 10
+  write(file_handle,'(A,I5)') '@n_input_profiles: ', 4
@@ -30,3 +30,4 @@
     psin = real(i) / real(200) * 1.2d0
+    call sources(xpoint, xcase, 0.d0, (/-99.d0, +99.d0/), psin, 0.d0, 1.d0, S_rho, S_T)
     write(file_handle,'(a,20es13.4e3)') '@input_profiles: ', psin, S_rho, S_T, d_perp(1), zk_perp(1)
```
*(Set `equil = .false.`, move `n_inj` validation before `spi_abl_model`, add `CLOSE(243)` and the `wall_file` reader in `models/model00{2,3,4}/initialise_parameters.f90`; set `@n_input_profiles: 2` in `models/model00{2,4}/init_live_data_model.f90`.)*
