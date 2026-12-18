# SOLV-014: `model307` Variable-$\Delta t$ `Gears` Zeroth-Order Consistency Failure, Lost/Unbroadcast `current_FB_fact` Under `freeboundary_equil`, Step-2 `ES%psi_bnd_init = 0` Wipeout in `kinetic_main`, & Unsaved `RMP_start_time` / `coil_current_source` Restart State

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-014` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a` — **Live 3D Binary Reproduced on `jorek_model600`**) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. All four defects are genuine, silent (`exit = 0`) time-integration, MPI-state, or restart corruptions, but each requires a non-flagship model or an opt-in mode that the rubric places at `T1`: Bug 1 (`Gears` variable-$\Delta t$ $\frac{2r}{3r-1}$ consistency failure) affects `model307` and `model501` flux BCs; Bug 2 (unbroadcast and unsaved `current_FB_fact` when `freeboundary = .false.`) requires opt-in `freeboundary_equil = .true.`; Bug 3 (`kinetic_main` Step-2 wipeout of `ES%psi_bnd_init = 0.0d0`) requires coupling `kinetic_main` to Full-MHD (`model710`); and Bug 4 (live-reproduced `16,509×` `establish_RMP` collapse on HDF5 restart) requires opt-in `RMP_on = .true.` together with restarting in a clean directory without the sidecar `RMP_start_time.dat` file (or active feedback coils `vert_FB_amp_ts`/`rad_FB_amp_ts`). |
| **Category** | Time Integration (`Gears` BDF2), MPI Equilibrium State, & HDF5 Restart Fidelity (`models/model307/`, `vacuum/`, `jorek2_main.f90`, `core/`, `models/`) |
| **Affected File(s)** | [models/model307/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L175-L178), [L281-L284](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L281-L284); [models/model307/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_boundary_matrix_open.f90#L62-L64); [models/model501/boundary_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/boundary_matrix.f90#L47-L86); [vacuum/vacuum.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L674-L678), [L815](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L815), [L913-L918](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L913-L918), [L982](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L982); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L545-L551); [core/mod_jorek_timestepping.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L442-L460); [models/equil_info.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L364-L375); [models/read_RMP_profiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/read_RMP_profiles.f90#L110-L134); [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2425-L2485) |
| **Affected Models** | **Bug 1:** `model307` (& `model501` flux BC). **Bug 2:** All tokamak models (`303`–`750`) using `freeboundary_equil = .true., freeboundary = .false.`. **Bug 3:** `kinetic_main` coupled to Full-MHD (`710`–`750`), plus multi-rank restarts of Full-MHD from `jorek00001.h5`. **Bug 4:** All RMP models (`RMP_on = .true.`) and STARWALL active PF-coil feedback (`coil_current_source`). |
| **Trigger Conditions** | **Bug 1:** `time_evol_scheme = 'Gears'` (`namelist/model307/itpa:10`) with any `tstep_n` step change or `adaptive_time = .true.`. **Bug 2:** `freeboundary_equil = .true., freeboundary = .false.` (`n_mpi > 1` or any HDF5 restart). **Bug 3:** `kinetic_main` reaching Step 2 (`index_now == 2`) in Full-MHD. **Bug 4:** HDF5 restart in a clean job directory under `RMP_on = .true.`, or any HDF5 restart with `vert_FB_amp_ts` / `rad_FB_amp_ts`. |
| **Git Provenance** | [`5535d610f8`](https://github.com/iterorganization/JOREK/commit/5535d610f833963137b26d763b922c74f3e855ae) (2012-03-28), [`a6f5f9e2ee`](https://github.com/iterorganization/JOREK/commit/a6f5f9e2ee6eaca8c38952ec7e52c444e5630ce1) (2017-02-03), [`65211acc2c`](https://github.com/iterorganization/JOREK/commit/65211acc2c3a10a5829cef98dac54489dcf6b0d2) (2017-05-16), [`88f871fd0a`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08), [`61ccf9e891`](https://github.com/iterorganization/JOREK/commit/61ccf9e8911d52ab004e8c7055c23f016cdd4608) (2020-10-17) |

---

## 1. Detailed Bug Cluster, Proofs, & Live Binary Evidence

*(Strictly distinct from [SOLV-001](SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md) [`jorek2_main:299` step-1 `tstep_prev`], [VAC-003](../fem_vacuum_and_diagnostics/VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) [`vacuum_response` resistive-wall Gears], [VAC-004](../fem_vacuum_and_diagnostics/VAC-004_active_pid_feedback_coil_controller_dt_blowup_and_double_integral.md) [PID `1/tstep` & Newton mutation], [CORE-004](../core_physics/CORE-004_equilibrium_limiter_psibnd_2T_fb_and_jropes.md) [2T `Ti_0/Te_0` `current_FB_fact`], and [CORE-009](../core_physics/CORE-009_equil_info_lcfs_mpi_split_inf_fmhd_divzero_and_xpoint.md) [`bench_without_plot` `0/0`].)*

### 1.1 `model307` Variable-$\Delta t$ `Gears` Omits `zeta` & `delta_*` Step-Ratio Scaling — Zeroth-Order $O(1)$ Consistency Failure (`model307/mod_elt_matrix_fft.f90:177, 281-283`, `mod_boundary_matrix_open.f90:63`)

In [models/model307/boundary_matrix.f90:L48, L95-L96](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/boundary_matrix.f90#L48), `model307`'s natural flux boundary routine properly applies variable-step BDF2 (`zeta = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)`, `delta_g = delta_g * tstep / tstep_prev`). Yet **both** `model307`'s main volume element matrix ([models/model307/mod_elt_matrix_fft.f90:L177, L281-L283](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L177)) and open-boundary matrix ([models/model307/mod_boundary_matrix_open.f90:L63](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_boundary_matrix_open.f90#L63)) — as well as [models/model501/boundary_matrix.f90:L48, L83-L84](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/boundary_matrix.f90#L48) — use constant-step **`zeta = time_evol_zeta` (`0.5`)** and **unscaled `delta_g, delta_s, delta_t`**!

**Taylor consistency proof:**
For a smooth trajectory $u(t)$ with step ratio $r \equiv \Delta t_n / \Delta t_{n-1}$, $\delta u^n = \Delta t_n \dot{u}(t_{n+1}) - \frac{1}{2}\Delta t_n^2 \ddot{u} + O(\Delta t^3)$ and $\delta u^{n-1} = \frac{\Delta t_n}{r}\dot{u}(t_{n+1}) + O(\Delta t^2)$. Exact variable-step BDF2 uses $\zeta(r) = \frac{r}{r+1}$ and scales $\delta u^{n-1}$ by $r$, yielding $(1 + \zeta)\delta u^n - \zeta r\,\delta u^{n-1} = \Delta t_n \dot{u}(t_{n+1}) + O(\Delta t_n^3)$. Using constant $\zeta = \frac{1}{2}$ and unscaled $\delta u^{n-1}$ evaluates instead:
$$\frac{3}{2}\delta u^n - \frac{1}{2}\delta u^{n-1} = \left(\frac{3}{2} - \frac{1}{2r}\right)\Delta t_n \dot{u}(t_{n+1}) + O(\Delta t_n^2) = \Delta t_n\,Q(u^{n+1}) \implies \dot{u}_{\text{code}} = \mathbf{\frac{2r}{3r - 1}}\,Q(u^{n+1})!$$
This is a **zeroth-order ($O(1)$, non-vanishing as $\Delta t \to 0$!) consistency failure** on every step-size change:
- **Step-up $r = 10$** (standard `tstep_n` ramp `0.1 -> 1.0`): $\dot{u}_{\text{code}} = \frac{20}{29} Q = \mathbf{0.6897\,Q}$ (**$-31.0\%$ under-advancement**).
- **Step-down $r = 0.5$** (`adaptive_time` halving): $\dot{u}_{\text{code}} = \frac{1.0}{0.5} Q = \mathbf{2.00\,Q}$ (**$+100\%$ ($2\times$) overshoot**).
- **Step-down $r = 1/3$**: denominator $3r - 1 = 0$ (**infinite time-derivative amplification**); **$r = 0.2$**: $\dot{u}_{\text{code}} = \mathbf{-1.0\,Q}$ (**evolves backward in time!**).

---

### 1.2 `freeboundary_equil = .true., freeboundary = .false.` Neither Broadcasts `current_FB_fact` Across MPI Nor Saves/Loads It in HDF5 Restarts (`jorek2_main.f90:547`, `vacuum/vacuum.f90:677, 815, 917, 982`)

A standard production JOREK workflow solves a free-boundary Grad–Shafranov equilibrium with Ip feedback (`freeboundary_equil = .true.`, which converges `current_FB_fact` $\equiv C_{\text{FB}} \neq 1$ to match `current_ref`) and then evolves MHD stability with fixed boundary (`freeboundary = .false.`). In every physics model (`models/model600/mod_elt_matrix_fft.f90`, `models/model750/mod_elt_matrix_fft.f90`, `models/diffusivities.f90`, `models/temperature.f90`, `models/current.f90`, `models/mod_bootstrap_functions.f90`), `current_FB_fact` **unconditionally** scales $T_0, \eta_T, \kappa_{\parallel,T}, j_0$, and $J_{b,0}$ regardless of `freeboundary`!
1. **Multi-rank MPI split-brain on initial run ([jorek2_main.f90:L547-L550](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L547-L550)):**
   `if ( freeboundary ) call broadcast_vacuum(my_id, resistive_wall)` skips `broadcast_vacuum` when `freeboundary = .false.`! Because `equilibrium()` runs only on `my_id == 0`, Rank 0 holds the converged $C_{\text{FB}}$ while **all worker ranks `1..n_mpi-1` retain the preset `current_FB_fact = 1.0d0`**, assembling different $\eta_T, \kappa_\parallel, j_0, J_b$ on different finite-element subdomains of the same global matrix!
2. **100% reset to `1.0d0` on every HDF5 restart ([vacuum/vacuum.f90:L677, L815, L917, L982](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L677)):**
   Both `export_restart_vacuum` (`L917`) and `import_restart_vacuum` (`L677`) guard `HDF5_real_saving`/`reading(..., current_FB_fact, 'current_FB_fact')` inside `if ( freeboundary )`. Restarting a `freeboundary_equil = .true., freeboundary = .false.` simulation resets `current_FB_fact` from $C_{\text{FB}}$ to `1.0d0` on **all** ranks, discontinuously jumping Spitzer resistivity $\eta_T \propto C_{\text{FB}}^{-3/2}$, parallel thermal conductivity $\kappa_\parallel \propto C_{\text{FB}}^{+5/2}$, and equilibrium current source $j_0 \propto C_{\text{FB}}^{-1}$ (e.g. for $C_{\text{FB}} = 1.35$: **$\eta_T$ jumps $+56.9\%$, $\kappa_\parallel$ drops $-52.8\%$, and $j_0$ drops $-25.9\%$** at the restart step with `exit = 0`!).

---

### 1.3 `kinetic_main` Step-2 Wipeout `ES%psi_bnd_init = 0.0d0` in Full-MHD (`core/mod_jorek_timestepping.f90:444-459`, `models/equil_info.f90:364-374`)

In Full-MHD (`model710`–`750`), element assembly evaluates equilibrium current and $F(\psi)$ profiles at $\psi_{\text{norm}} = (\psi - \texttt{ES\%psi\_axis\_init}) / (\texttt{ES\%psi\_bnd\_init} - \texttt{ES\%psi\_axis\_init})$. In [models/equil_info.f90:L364-L374](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L364-L374):
```fortran
if (my_id .eq. 0) then
  if (index_now .gt. 1) then
    ES%psi_axis_init    = psi_axis_t(1)
    ES%psi_bnd_init     = psi_bnd_t(1)
    ES%Z_xpoint_init(:) = Z_xpoint_t(1,:)
```
1. In `kinetic_main`, [core/mod_jorek_timestepping.f90:L456-L459](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L456-L459) writes `R_axis_t(index_now)`, `Z_axis_t(index_now)`, and `psi_axis_t(index_now)`, but **never populates `psi_bnd_t(index_now)` or `Z_xpoint_t(index_now, :)`** (which remain `0.0d0` from `live_data` initialization)! Thus at **Step 2 (`index_now == 2 > 1`)** of every `kinetic_main` run, `ES%psi_bnd_init` silently jumps from true $\psi_{\text{bnd}}$ to **`0.0d0`**, corrupting $\Delta\psi_{\text{init}}$ across the entire Full-MHD plasma!
2. Furthermore, in multi-rank `jorek2_main` runs restarted from `jorek00001.h5` (`index_start == 1`), `broadcast_equil_state` runs at startup while `index_now == 1` (`ES%psi_*_init = ES(t_1)` on all ranks), and at Step 2 (`index_now == 2`) **only `my_id == 0`** executes `L365-368` (`ES%psi_*_init = psi_*_t(1) = ES(t_0)`), desynchronizing Rank 0 from worker ranks `1..n_mpi-1`!

---

### 1.4 Unsaved `RMP_start_time` & `coil_current_source` State Breaks HDF5 Restart Invariance (`models/read_RMP_profiles.f90:110-133`, `vacuum/vacuum_response.f90:2425-2485`) — **Live Reproduced on `jorek_model600`**

1. **`RMP_start_time` omitted from HDF5 restart files (`models/read_RMP_profiles.f90:110-133`):**
   `read_RMP_profiles` stores `RMP_start_time` only in a sidecar text file `RMP_start_time.dat`; if absent (any standard clean-directory restart copying `jorek00001.h5 -> jorek_restart.h5`), `L128` silently resets `RMP_start_time = t_start`, restarting the sigmoid RMP ramp (`establish_RMP`) from $t - t_{\text{start}} = 0$!
   - **Live 3D `jorek_model600` reproduction (`n_tor = 3, n_plane = 4, RMP_growth_rate = 2.5, RMP_ramp_up_time = 8.0, tstep = 2.0`, `exit = 0` on both runs):**
     - Unbroken 2-step run (`t = 0 -> 2 -> 4`): Step-2 `establish_RMP = 3.3018322117281243E-02`.
     - Clean-directory HDF5 restart at Step 2 from `jorek000001.h5`: `Does RMP_start_time file exist? F` $\to$ Step-2 `establish_RMP = 2.0000000000000000E-06` (**a `16,509×` (`-99.994%`) silent collapse in applied RMP drive**, diverging Step-2 `/values` by **`max_abs_diff = 1.998508e+02`** with `exit = 0`!).
2. **`coil_current_source` `save` variables `t_last, Z_p, R_p` lost on HDF5 restart (`vacuum/vacuum_response.f90:2425-2485`):**
   On restart, `t_last` reinitializes to `-1e3` and `L2441` sets `t_last = t_now`, so at `L2462` `(t_now - t_last) > pos_FB_tact` evaluates `0.d0 > 0.d0 == .false.`, **silently skipping vertical feedback coil actuation on the restart step even when `pos_FB_tact == 0.d0`**, while `R_p = 1.d10 -> R_n` (`L2475, 2479`) zeroes radial derivative damping (`(R_n - R_p)/tstep == 0.d0`, **$-100\%$ D-term loss**)!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_014`), which proves all four defects quantitatively, including the exact `16,509×` `establish_RMP` collapse reproduced live on `jorek_model600`.

---

## 3. Fix Proposals

1. In [models/model307/mod_elt_matrix_fft.f90:L177, L281-L284](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L177), [models/model307/mod_boundary_matrix_open.f90:L63](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_boundary_matrix_open.f90#L63), and [models/model501/boundary_matrix.f90:L48, L83-L85](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/boundary_matrix.f90#L48), set `zeta = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)` and scale `delta_g, delta_s, delta_t` by `tstep / tstep_prev`.
2. Save and load `current_FB_fact` unconditionally in `export_restart_vacuum` / `import_restart_vacuum` (`vacuum/vacuum.f90`, with `H5Lexists_f` backward-compatibility check on import) and broadcast `current_FB_fact` across `MPI_COMM_WORLD` even when `freeboundary = .false.` (`jorek2_main.f90:547`).
3. In `core/mod_jorek_timestepping.f90:456-459`, record `psi_bnd_t(index_now) = this%es%psi_bnd` and `Z_xpoint_t(index_now, :) = this%es%Z_xpoint(:)`, and broadcast `ES%psi_axis_init, ES%psi_bnd_init, ES%Z_xpoint_init` across all ranks when initialized.
4. Save/load `RMP_start_time` (when `RMP_on`) and `t_last, Z_p, R_p` (in `export_restart_vacuum` / `import_restart_vacuum`) inside HDF5 restart files.
