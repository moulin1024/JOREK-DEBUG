# SOLV-015: `keep_n0_const = .true.` / `linear_run = .true.` Never Zeroes `node%deltas(1,:,:)`, Perpetually Injecting Stale 2D $\Delta U_{n=0}$ Into 3D BDF2 Modes, Resistive Walls, & Coupled Particle $E_\phi$

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-015` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) — **Live 3D Binary Reproduced on `jorek_model600`**) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. Silent (`exit = 0`) and live-reproduced on 3D `jorek_model600` (`15.07%` `Ti`, `13.09%` `Te`, `11.71%` `Vpar` $n = 1$ divergence in 4 steps), but only in opt-in frozen-$n=0$ modes (`keep_n0_const = .true.` or `linear_run = .true.`, both `.false.` by default at `preset_parameters.f90:L624-L625`) restarted from a 2D checkpoint with nonzero `/deltas` ($\Delta U_{n=0}^{\text{2D}} \neq 0$), together with either opt-in `Gears` ($\zeta = 0.5$; default Crank–Nicolson has $\zeta = 0$), opt-in `freeboundary = .true.` resistive-wall coupling, or `kinetic_main` linear-field interpolation (`E_phi` phantom loop voltage). |
| **Category** | 3D Frozen-Equilibrium Time Stepping, Vacuum Wall Coupling, & Linear Field Interpolation (`communication/update_values.f90`, `models/*/mod_elt_matrix_fft.f90`, `vacuum/vacuum_response.f90`, `particles/mod_fields_linear.f90`) |
| **Affected File(s)** | [communication/update_values.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_values.f90#L32-L35), [L68-L77](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_values.f90#L68-L77), [L90-L99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_values.f90#L90-L99); [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L400-L418); [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1957-L1972), [L2570-L2576](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2570-L2576); [particles/mod_fields_linear.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L73-L90); [core/mod_jorek_timestepping.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L480-L495); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L867-L880) |
| **Affected Models** | **All 3D JOREK models** (`model180`–`750`) and coupled `kinetic_main` runs |
| **Trigger Conditions** | Restarting any 3D run from a 2D ($n = 0$) relaxation checkpoint (`jorek_restart.h5` where `/deltas` has $\Delta U_{n=0}^{\text{2D}} \neq 0$) with `keep_n0_const = .true.` or `linear_run = .true.` (which sets `keep_n0_const = .true.` at `jorek2_main.f90:247`) |
| **Git Provenance** | Legacy `if (keep_n0_const) i_tor_min = 2` skip in `communication/update_values.f90` (present across [`5315df05c`](https://github.com/iterorganization/JOREK/commit/5315df05c398446e46048cf4349ed392400ae6a0), [`6ba733e02`](https://github.com/iterorganization/JOREK/commit/6ba733e02097fec47a28169bd9ff0152beeb5318), [`4e18ca76f`](https://github.com/iterorganization/JOREK/commit/4e18ca76f8c83ffb91448c508199e243b39493c7)); confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster, Proofs, & Live 3D Binary Evidence

*(Strictly distinct from [SOLV-004](SOLV-004_construct_matrix_keep_n0_treat_axis_and_direct_const.md) [`construct_matrix_mod.f90` `keep_n0_const` harmonic preconditioner overwrite & `treat_axis` `P(m)` compounding], [SOLV-001](SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md) / [SOLV-014](SOLV-014_model307_variable_dt_gears_lost_fb_fact_kinetic_psibnd_and_rmp_restart.md), and [PART-015](../particles_and_rng/PART-015_kinetic_main_step1_double_tnow_and_variable_dt_inductive_ephi.md).)*

### 1.1 `update_values.f90` Leaves `node%deltas(1, :, :)` Frozen at $\Delta U_{n=0}^{\text{last 2D}} \neq 0$ Forever

In the standard 3D JOREK workflow (relax a 2D axisymmetric $n = 0$ state so `jorek_restart.h5` contains non-zero `/deltas` $\Delta U_{n=0}^{\text{2D}} \neq 0$, then restart in 3D with `keep_n0_const = .true.` or `linear_run = .true.`), [communication/update_values.f90:L32-L33, L90-L99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_values.f90#L90-L99) executes:
```fortran
i_tor_min = 1
if ( keep_n0_const ) i_tor_min = 2 ! Keep equilibrium unchanged during the run
...
do k=1,n_var
  ivar_store = var_index(k)
  do in=i_tor_min,n_tor
    ...
    node_list%node(i)%values(in,j,ivar_store) = node_list%node(i)%values(in,j,ivar_store) + rhs_vec%val(index)
    node_list%node(i)%deltas(in,j,ivar_store) = rhs_vec%val(index)
  end do
end do
```
Because `in = 1` is skipped without setting `node_list%node(i)%deltas(1, j, ivar_store) = 0.d0`, **`node%deltas(1, :, :)` remains frozen bit-for-bit at $\Delta U_{n=0}^{\text{2D}} \neq 0$ for every step $k = 1, 2, \dots, N_{\text{step}}$**, silently corrupting three subsystems (`exit = 0`):

1. **Nonlinear `keep_n0_const = .true.` (`linear_run = .false.`) under BDF2 (`Gears`, $\zeta = 0.5$):**
   Every `mod_elt_matrix_fft.f90` sums `delta_g(mp, k, ms, mt)` across **all `in = 1..n_tor`** ([models/model600/mod_elt_matrix_fft.f90:L400-L416](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L400-L418)). In every equation with a state-dependent mass matrix (vorticity $R^2\rho\nabla\partial_t u$, momentum $\rho\partial_t v_\parallel$ / $\rho\partial_t\mathbf{u}$, and energy $\rho\partial_t T + T\partial_t\rho$), multiplying $\rho(\phi) = \rho_0 + \sum_{m\ge 2}\tilde{\rho}_m H_m(\phi)$ by $\Delta U_{n=0}^{\text{2D}}$ injects a non-vanishing 3D BDF2 source onto **every harmonic $m \ge 2$ ($n \ge 1$) on every timestep $k \ge 1$**:
   $$\text{RHS}_m^{\text{spurious}}(t_k) = +\zeta\,\frac{\Delta t_k}{\Delta t_{k-1}} \int \tilde{\rho}_m(s,t)\,\Delta U_{n=0}^{\text{2D}}(s,t)\,\phi_{ij}(s,t)\,R\,\mathcal{J}\,ds\,dt \neq 0,$$
   introducing an artificial perpetual growth/damping rate $\Delta\gamma \sim \zeta\,\Delta T_{n=0}^{\text{2D}} / (T_0\,\Delta t_{\text{3D}})$ (and in 3D stellarators `model183`, $R(\phi)\mathcal{J}(\phi)$ couples `in = 1` directly into $n = N_{\text{fp}}$ harmonics even when $\tilde{\rho} = 0$).
2. **Free-Boundary Resistive Wall ([vacuum/vacuum_response.f90:L1957, L1971, L2571](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2570-L2576)):**
   `det_psibnd_vec(..., i_tor=1)` reads `dpsibnd_vec` from `node%deltas(1, jdir, var_psi)` on every step, so `evolve_wall_currents` pumps a constant fake flux increment $\Delta\psi_{n=0}^{\text{2D}}$ per step into `wall_curr` (and via non-axisymmetric 3D STARWALL/CARIDDI blocks into $n \ge 1$, contaminating linear $e^{\gamma t}$ eigenvalue runs).
3. **Coupled Kinetic Particles ([particles/mod_fields_linear.f90:L73-L90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L73-L90)):**
   `interp_PRZ(..., deltas=.true.)` includes `in = 1`, injecting a **perpetual phantom axisymmetric loop voltage** $E_{\phi,n=0} = -\Delta\psi_{n=0}^{\text{2D}} / (R\,\Delta t_{\text{3D}})$ (amplified $10\text{–}100\times$ whenever $\Delta t_{\text{3D}} \ll \Delta t_{\text{2D}}$) and sawtoothing background $n = 0$ fields by $-df\,\Delta U_{n=0}^{\text{2D}}$ on every fluid macro-step.

### 1.2 Live 3D Binary Reproduction on `jorek_model600` (`exit = 0`)

Starting from a 2-step 2D-relaxed `jorek_model600` checkpoint (`n_tor = 3, n_plane = 4, tstep_2D = 2.0`, `max |deltas(n=0)| = 1.5505560451e+01`) with a seeded $n = 1$ perturbation, we executed 4 steps of `keep_n0_const = .true., time_evol_scheme = 'Gears', tstep_3D = 0.2` (`exit = 0` on both runs):
- **Standard restart (`s15_bug`):** At Step 6 (`jorek000006.h5`, 4 steps after enabling `keep_n0_const = .true.`), `max |deltas(n=0)|` is still **`1.5505560451e+01` (unchanged to 11 digits!)**.
- **Clean reference (`s15_clean`, zeroing only `n = 0` `/deltas` in `jorek_restart.h5` while keeping all `/values` and `n = 1` `/deltas` 100% identical):** Axisymmetric `n = 0` `/values` match identically (`diff = 0.0000e+00` across all 9 variables), yet in just **4 steps** the converged 3D $n = 1$ modes diverge by **`15.07%` on `var_Ti`**, **`13.09%` on `var_Te`**, and **`11.71%` on `var_Vpar`**.

*(Companion note: [core/mod_jorek_timestepping.f90:L482-L493](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L480-L495) also evaluates `log(abs(energies(..., index_now) / energies(..., index_now-1)))` with zero `0.d0` guard across all 4 growth rates — and [jorek2_main.f90:L868, L874](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L867-L880) omits the guard on `Growth_mag`/`Growth_mag0` — causing `0.d0/0.d0 = NaN` / `SIGFPE` whenever `W_mag(n_tor) == 0` or `W_kin(1) == 0`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_015`).

---

## 3. Fix Proposals

1. In [communication/update_values.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_values.f90#L68-L99) (in both the `treat_axis` loop `L68-L77`, main unconstrained loop `L90-L99`, and constrained-node loop below `L120`), explicitly zero frozen $n = 0$ increments:
   ```fortran
   if (keep_n0_const) node_list%node(i)%deltas(1, j, ivar_store) = 0.d0
   ```
2. Guard all four `energies(..., index_now) > 0.d0 .and. energies(..., index_now-1) > 0.d0` ratios before `log(...)` in `core/mod_jorek_timestepping.f90:482-494` and `jorek2_main.f90:868-879`.
