# CORE-019: `d_perp_imp_file` Validation Bypass (`num_d_perp` Copy-Paste Typo), Omitted `model600`/`750` `/in1/` Namelist & Premature `my_id == 0` Worker Race, & Unbroadcast `phys_module` / `n_ics` Parameters

| Field | Value |
|---|---|
| **Bug ID** | `CORE-019` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`check_num_prof(num_d_perp, ...)` Copy-Paste Typo Completely Bypasses `d_perp_imp_file` Validation [`SIGSEGV` or Silent Negative/`NaN` $D_{\perp,\text{imp}}$]; Flagship `model600` & `750` Omit `d_perp_imp_file` From `/in1/` & Close `if (my_id == 0)` Prematurely Before `read_num_profiles`/`derive_num_profiles`/`spi_quantity_bg`; Plus Unbroadcast `use_marker`/`phi_file`/`use_particles`/`n_ics` & `mod_log_params` `n_boundary < 4` OOB)** |
| **Category** | Shared Numerical Profile Ingestion, Namelists, MPI Parameter Broadcast & Logging (`models/read_num_profiles.f90`, `models/model*/initialise_parameters.f90`, `communication/broadcast_phys.f90`, `particles/mod_coupling_settings.f90`, `models/mod_log_params.f90`) |
| **Affected File(s)** | [models/read_num_profiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_num_profiles.f90#L134-L138), [L224-L230](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_num_profiles.f90#L224-L230); [models/model600/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L227-L236), [L326-L343](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L326-L343); [models/model750/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L153-L168), [L284-L300](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L284-L300); [models/model002/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initialise_parameters.f90#L298-L320); [models/model003/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/initialise_parameters.f90#L296-L318); [models/model004/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/initialise_parameters.f90#L298-L320); [models/model180/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/initialise_parameters.f90#L230-L260); [models/model183/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/initialise_parameters.f90#L230-L260); [communication/broadcast_phys.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_phys.f90#L1-L80); [particles/mod_coupling_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L11), [L23](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L23), [L48](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L48); [models/mod_log_params.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L748-L752) |
| **Affected Models** | **All impurity models** (`read_num_profiles.f90`, `model600`, `model750`, `model501`, `model502`), `model002`–`004`, `model180`/`183`, & **all multi-rank MPI runs** (`broadcast_phys`, `mod_coupling_settings`, `mod_log_params`) |
| **Trigger Conditions** | **Bug 1:** Setting `d_perp_imp_file` (with `d_perp_file = 'none'`); **Bug 2:** Multi-rank (`n_mpi > 1`) runs of `model600`, `750`, `002`–`004`, `180`, `183` (mirrors [RMHD-031](../rmhd_core/RMHD-031_model501_502_var_rhon_aliases_var_rhoimp_and_model500_worker_uninit_crash.md) in `model500`); **Bug 3:** Multi-rank runs using `use_marker`, `phi_file`, `export_polar_boundary`, `use_particles`, or multi-species `n_ics > 1`; **Bug 4:** `1 <= n_boundary <= 3` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `check_num_prof(num_d_perp, ...)` Copy-Paste Typo Completely Bypasses `d_perp_imp_file` Validation (`models/read_num_profiles.f90:136, 226`)

In [models/read_num_profiles.f90:L134-L138](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_num_profiles.f90#L134-L138):
```fortran
call read_num_prof(d_perp_imp_file, 'd_perp_imp', num_d_perp_imp, num_d_perp_imp_len, num_d_perp_imp_x0, num_d_perp_imp_y0)
call check_num_prof(num_d_perp,     'd_perp_imp', num_d_perp_imp_len, num_d_perp_imp_x0, num_d_perp_imp_y0, &
                    strictly_positive=.true.)
```
`check_num_prof` tests `if (.not. flag) return` (`L226`), where `flag` was passed as **`num_d_perp` instead of `num_d_perp_imp`**!
1. Whenever `d_perp_file == 'none'` (`num_d_perp == .false.`) and `d_perp_imp_file /= 'none'` (`num_d_perp_imp == .true.`), `check_num_prof` returns immediately without checking:
   - Missing or empty `d_perp_imp_file` (`num_d_perp_imp_len == 0`, leaving `num_d_perp_imp_x0/y0` unallocated $\to$ `SIGSEGV` in `derive_num_profiles` / `diffusivities_imp`),
   - Non-monotonic $\psi_N$ knots, `NaN`/`Inf` entries, or **negative impurity diffusivities $D_{\perp,\text{imp}}(\psi_N) \le 0$** (silently admitting exponentially unstable anti-diffusion with `exit = 0` despite `strictly_positive=.true.`!).
2. Conversely, if `d_perp_file /= 'none'` (`num_d_perp == .true.`) and `d_perp_imp_file == 'none'`, `check_num_prof` reads **unallocated `num_d_perp_imp_x0` / `num_d_perp_imp_y0`** with `num_d_perp_imp_len == 0` (`num_d_perp_imp_x0(1)` OOB abort / `SIGSEGV`!).
3. Furthermore, flagship impurity models **`model600`** ([models/model600/initialise_parameters.f90:L227-L236](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L227-L236)) and **`model750`** ([models/model750/initialise_parameters.f90:L153-L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L153-L168)) **omit `d_perp_imp_file` from `/in1/`** altogether (even though both models consume `num_d_perp_imp` in `diffusivities_imp.f90`!).

### 1.2 Premature `endif` (`if (my_id == 0)`) Across `model600`, `750`, `002`–`004`, `180`, `183` Executes Rank-0 Initialization & File I/O on Unbroadcast Worker Ranks

In `initialise_parameters.f90` of **`model600`** (`L326-L343`), **`model750`** (`L284-L300`), **`model002`** (`L298-L320`), **`model003`** (`L296-L318`), **`model004`** (`L298-L320`), **`model180`** (`L230-L260`), and **`model183`** (`L230-L260`), `if (my_id == 0)` closes **immediately after `read(5, in1)`**, *before* `broadcast_phys` has run! As a result, all worker MPI ranks (`my_id > 0`) execute:
- `if (keep_n0_const) keep_current_prof = .false.`, `spi_quantity_bg = nimp_bg / central_density / 1.d20` (dividing by unbroadcast worker `central_density`!),
- **`call read_num_profiles()` and `call derive_num_profiles()` concurrently across all MPI ranks** before `broadcast_num_profiles` is called (contending on the same profile files and attempting `broadcast_num_profiles` onto already-allocated worker arrays if worker defaults are non-`'none'`).

### 1.3 Unbroadcast `phys_module` & `mod_coupling_settings` Variables + `mod_log_params` `n_boundary < 4` OOB

1. **`communication/broadcast_phys.f90`:** Never packs or unpacks `use_marker`, `phi_file` (`num_phi`), `export_polar_boundary`, or `use_particles` — on all worker MPI ranks (`my_id > 0`), `use_marker` reverts to `.false.` (disabling marker-impurity mode on `(n_mpi - 1)/n_mpi` of the domain!).
2. **`particles/mod_coupling_settings.f90:11, 23, 48`:** `n_ics` is computed from `count(...)` on Rank 0 during namelist setup (`mod_particle_sim`) or read from settings, but `bcast_coupling_settings` (`L48`) broadcasts `use_ics` without broadcasting `n_ics` (leaving worker `n_ics` at its default `1` even when multi-species `n_ics > 1` is active!).
3. **`models/mod_log_params.f90:748-752`:** When `1 <= n_boundary <= 3`, `mod_log_params` unconditionally indexes `R_boundary(1:4)` and `Z_boundary(1:4)` before looping `5..n_boundary`, reading past allocated bounds if `R_boundary` has size `< 4`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_019`).

---

## 3. Fix Proposals

1. In [models/read_num_profiles.f90:L136](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_num_profiles.f90#L136), change `check_num_prof(num_d_perp, ...)` to `check_num_prof(num_d_perp_imp, ...)`, and add `d_perp_imp_file` to `namelist /in1/` in `model600/initialise_parameters.f90` and `model750/initialise_parameters.f90`.
2. Move `endif` (`if (my_id == 0)`) to the end of `initialise_parameters` in `model600`, `750`, `002`–`004`, `180`, and `183` (matching `model303`), and add `linear_run` to `model180`/`183` `/in1/`.
3. Pack/unpack `use_marker`, `phi_file`, `export_polar_boundary`, and `use_particles` in `broadcast_phys.f90`, broadcast `n_ics` in `mod_coupling_settings.f90`, and slice `1:min(4, n_boundary)` in `mod_log_params.f90:749-751`.
