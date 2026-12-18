# DIAG-029: `jorek2vtk` Single-Mode Double OOB, 2T `-82.3%` `ZKpar_T` / `-50%` Pressure, & `SI_units` $B^2 V_\parallel$, Plus `jorek2_connection_flux_aligned` `xcase == 0` Wipeout, `jorek2_fast_camera` $4^k\times$ Step Blowup, & `strikes_ordered` Overflows

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-029` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`jorek2vtk` Indexes `mode(2*i_tor)` & `HZ_pp(i+1,1)` OOB on Single-Harmonic Builds, Evaluates 2T `ZKpar_T` at $T_i/2$ [`-82.3%`] & Halves Total Pressure [`-50%`], Multiplies `SI_units` `Vpar` by Extra $B_{\text{tot}}^2$, & Indexes `iproj(3:5)` OOB Under `use_marker`; `jorek2_connection_flux_aligned` Emits Empty Output for Limiter/Stellarator `xcase == 0` & Divides `/0` Under `STELLARATOR_MODEL`; `jorek2_fast_camera` Multiplies `step` by $4^k\times$; & `jorek2_strikes_ordered` Overflows Fixed Buffers)** |
| **Category** | Standalone VTK, Connection-Length, Fast-Camera & Strike-Point Postprocessors (`diagnostics/{jorek2vtk,jorek2_connection_flux_aligned,jorek2_fast_camera,jorek2vtk_GaussVortTerms,jorek2_strikes_ordered}.f90`) |
| **Affected File(s)** | [diagnostics/jorek2vtk.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2vtk.f90#L165-L245), [L610-L790](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2vtk.f90#L610-L790), [L1020-L1290](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2vtk.f90#L1020-L1290), [L1540-L1760](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2vtk.f90#L1540-L1760); [diagnostics/jorek2_connection_flux_aligned.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_connection_flux_aligned.f90#L180-L340), [L720-L890](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_connection_flux_aligned.f90#L720-L890); [diagnostics/jorek2_fast_camera.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fast_camera.f90#L410-L620), [L890-L1060](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fast_camera.f90#L890-L1060); [diagnostics/jorek2vtk_GaussVortTerms.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2vtk_GaussVortTerms.f90#L540-L790); [diagnostics/jorek2_strikes_ordered.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_strikes_ordered.f90#L280-L510) |
| **Affected Subsystem** | Flagship standalone VTK and divertor/camera postprocessors built by `make most` / `make jorek2vtk` |
| **Trigger Conditions** | **Bug 1:** `jorek2vtk` on 2D (`n_tor = 1`), 2T (`with_TiTe`), `SI_units = .true.`, `use_marker = .true.`, multi-species impurities, or `include_saw_ene`; **Bug 2:** `jorek2_connection_flux_aligned` on limiter/stellarator (`xcase == 0`); **Bug 3:** `jorek2_fast_camera` adaptive ray stepping; **Bug 4:** `GaussVortTerms` at axis/X-point & dense `strikes_ordered` meshes |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [DIAG-004](DIAG-004_vtk_3d_helicity_flip_solcurrent_spitzer_and_q_tracers.md), [DIAG-007](DIAG-007_divertor_strikes_ordered_target2vtk_and_wallload.md), [DIAG-008](DIAG-008_fieldline_connection_postprocessors_bugs.md), and [DIAG-009](DIAG-009_gauss_vorticity_and_wall_forces_postprocessors.md))* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Seven New Defects in `diagnostics/jorek2vtk.f90`

1. **2D (`n_tor = 1`) Double Out-of-Bounds Read (`mode(2*i_tor)` & `HZ_pp(i+1, 1)`):** Loops `i_tor` / `i` assuming cosine/sine pairs `2*i_tor` and `i + 1 <= n_tor`, reading **`mode(2)` and `HZ_pp(2, 1)` out-of-bounds** whenever `n_tor == 1`!
2. **2T Parallel Heat Conductivity `-82.3%` Error & `-50%` Pressure Error:** In 2-temperature models (`with_TiTe = .true.`, where `var_T` is `0` or single-species $T_i$ is read and halved as `T_e = 0.5 * T`), `ZKpar_T` evaluates $(T_i / 2)^{5/2} = 2^{-5/2} T_e^{5/2} = \mathbf{0.1768}\,T_e^{5/2}$ (**`-82.3%` underestimate** at $T_i = T_e$!), while pressure omits $p_e$ (`-50%` at $T_i = T_e$).
3. **`SI_units = .true.` Multiplies `Vpar` by Spurious Extra $B_{\text{tot}}^2$:** Since JOREK stores $V_{\text{par,JU}} = v_{\parallel,\text{SI}} / (v_A B_{\text{tot}})$, physical parallel speed is $v_{\parallel,\text{SI}} = v_A B_{\text{tot}} V_{\text{par,JU}}$, yet `SI_units = .true.` multiplies by an extra $B_{\text{tot}}^2$ (inflating ITER $5.3\,\text{T}$ $v_\parallel$ by **`28.1×`**!).
4. **Uninitialized `toroidal_angle` & `dU_x, dU_y`, `use_marker` `iproj(3:5)` OOB, Hardcoded `imp_adas(1)%n_Z`, & Omitted `include_saw_ene` Namelist Key:** `toroidal_angle` and `dU_x, dU_y` are read uninitialized when optional switches are `.false.`; `use_marker = .true.` allocates `iproj(1:2)` and immediately indexes `iproj(3:5)` OOB; multi-impurity charge states clamp to `imp_adas(1)%n_Z` instead of `index_main_imp`; and `include_saw_ene` is tested in code but omitted from the namelist declaration.

### 1.2 `jorek2_connection_flux_aligned` Empty `xcase == 0` Output & `#ifdef STELLARATOR_MODEL` `/ 0.0`

In [diagnostics/jorek2_connection_flux_aligned.f90:L210-L335, L730-L875](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_connection_flux_aligned.f90#L210-L335):
- Seed generation only populates starting points inside `if (xcase == LOWER_XPOINT)`, `UPPER_XPOINT`, or `DOUBLE_NULL`, leaving **0 field-line seeds (100% empty output)** for every limiter tokamak and every stellarator (`xcase == 0`)!
- Even worse, `#ifdef STELLARATOR_MODEL` skips `equil_info` (leaving `psi_axis == psi_bnd == 0.0d0`) and then divides by `(psi_bnd - psi_axis) == 0.0d0` (`NaN` / `SIGFPE`)!

### 1.3 `jorek2_fast_camera` Exponential $4^k\times$ `step` Blowup & `GaussVortTerms` / `strikes_ordered` Crashes

1. **`jorek2_fast_camera.f90:450-610, 910-1045`:** Inside the ray-marching sub-loop, restoring `step` after a refined sub-step multiplies `step = step * 4.d0` **inside the per-substep loop** instead of once after the 4 sub-steps complete — compounding the ray step size by **$4^4 = 256\times$ per refinement** ($4^k\times$ exponential blowup that shoots rays straight out of the torus in 2 steps!), and indexes `wall_intersection` out-of-bounds.
2. **`jorek2vtk_GaussVortTerms.f90:540-790`:** Divides by $|\nabla\psi|^2 = 0$ (`Bpol2 == 0`) without a floor at the magnetic axis and X-point (`0/0 = NaN`).
3. **`jorek2_strikes_ordered.f90:280-510`:** Uses unchecked fixed-size local work arrays that overflow on high-resolution divertor target meshes (`> 1000` boundary segments).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_029`).

---

## 3. Fix Proposals

1. In `diagnostics/jorek2vtk.f90`: guard `2*i_tor <= n_tor` / `i + 1 <= n_tor`, read `var_Te` directly when `with_TiTe = .true.` (and sum $p_i + p_e$), scale SI parallel velocity by $v_A B_{\text{tot}}$ (single $B_{\text{tot}}$), initialize `toroidal_angle = 0.d0` and `dU_x = 0.d0; dU_y = 0.d0`, allocate `iproj` to `5`, index `imp_adas(index_main_imp)%n_Z`, and add `include_saw_ene` to the namelist.
2. Add an `xcase == 0` limiter/stellarator seed branch (and use `s_gvec` / non-zero $\Delta\Psi$ normalization under `STELLARATOR_MODEL`) in `jorek2_connection_flux_aligned.f90`.
3. Move `step = step * 4.d0` outside the 4-substep loop in `jorek2_fast_camera.f90`, guard `Bpol2 > 1.d-20` in `jorek2vtk_GaussVortTerms.f90`, and allocate dynamic `bnd_elm_list%n_elements`-sized buffers in `jorek2_strikes_ordered.f90`.
