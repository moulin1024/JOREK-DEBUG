# VAC-004: Radial coil feedback bypasses the controller period and matrix rebuilds advance feedback state

| Field | Value |
|---|---|
| **Bug ID** | `VAC-004` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Free-Boundary Vacuum & Active PF-Coil Feedback Control (`vacuum/vacuum_response.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90:2410-2497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2410-L2497), [matrix/construct_matrix_mod.f90:799-803](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L799-L803), [solvers/mod_newton_solver.f90:72-94](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_newton_solver.f90#L72-L94) |
| **Affected Models** | Free-boundary models exposing `vert_FB_amp_ts` or `rad_FB_amp_ts` with STARWALL PF coils and n=0 |
| **Trigger Conditions** | Time-dependent free-boundary PF control with axisymmetric response, active coil amplitudes and a finite action period, step-size change or repeated assembly. |
| **Git Provenance** | [`9059e01c87`](https://github.com/iterorganization/JOREK/commit/9059e01c87d8287f3ab78ad3ac34245e199ad896) (2020-11-18), [`5d11557c22`](https://github.com/iterorganization/JOREK/commit/5d11557c229ca4d375bb1a34cb18f5246e834455) (2020-12-04), [`8f2dc1e462`](https://github.com/iterorganization/JOREK/commit/8f2dc1e462170afd673da93adfb1791a4f464061) (2023-03-01), [`76b3e3908b`](https://github.com/iterorganization/JOREK/commit/76b3e3908b8a94f183cfe83e32c7b39816eedbb8) (2026-08-21) |

---

## 1. Findings

### 1.1 Control law and timing

The [implementation equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/model_extensions/freebound/freebnd_tools.md#L59-L76) explicitly add a PID increment to current. They give a periodic action option and describe radial control as equivalent. There is no prescribed trace-plus-instantaneous-output baseline or timestep warning at line 111. Replacing the incremental controller would change the control law.

[Free-boundary assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L799-L803) requires a nonempty response. [The source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1947-L1965) requires STARWALL coils. Each [feedback branch](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2458-L2485) requires `sr%i_tor(1)==1`, time past `start_PFB_ts` and the sum of absolute PF amplitudes above $10^{-6}$. [Gains and amplitudes default to zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L493-L503). Model 600 [exposes both](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L201-L203). No supplied regression sets either time-dependent amplitude.

Only vertical control checks `t_now-t_last > pos_FB_tact`. For unit amplitude, unit proportional gain and fixed 0.02 m error, each action adds 20 A. With an initial call at time 0, start time 0, unit steps through time 6 and period 2, vertical acts at 3 and 6 for 40 A. Radial acts six times for 120 A.

For constant JOREK step $h$, $N$ consecutive unsaturated actions and zero initial integral, the accumulated terms at unit amplitude are
$$10^3 K_P\sum e_k + 10^5 K_D(x_N-x_1)/h + 10^{-3}K_I h\sum_{k=1}^N(N-k+1)e_k.$$
The first active derivative is zero. This demonstrates cadence sensitivity for prescribed trajectories. Neither a universal 589-fold error nor closed-loop instability follows. At a step change the derivative divides by the [upcoming step](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L680-L685) despite sampling the previous interval. Doubling the step halves the estimate for uniform motion.

### 1.2 Reassembly

[Unconverged Newton iterations after the first](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_newton_solver.f90#L72-L94) rebuild the matrix. Each extra call at unchanged time updates both active integrals and radial increments. A nonnegative period suppresses duplicate vertical actions. [Failure exits the loop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L775-L789) without an automatic retry.

### 1.3 Bounds

The [eight-column array](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2450-L2457) covers normal [nonnegative schedules](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L307-L315). The index advances before assembly. Neither a demonstrated overrun nor a delay buffer supports the former bounds claim.

## 2. Repair

Evaluate once per physical time level, commit on success, share the action clock, and use elapsed sample time. Test step changes and repeated assemblies with fixed axis histories.

## 3. Git history

[`9059e01c87`](https://github.com/iterorganization/JOREK/commit/9059e01c87d8287f3ab78ad3ac34245e199ad896) (2020-11-18) introduced vertical accumulation. [`bc88f1a3e9`](https://github.com/iterorganization/JOREK/commit/bc88f1a3e9171f95e88c1d91cebc470d19f54016) removed extra normalization the next day. [`5d11557c22`](https://github.com/iterorganization/JOREK/commit/5d11557c229ca4d375bb1a34cb18f5246e834455) (2020-12-04) added the saved previous axis. The vertical recurrence exists in [`9f4a1a6456`](https://github.com/iterorganization/JOREK/commit/9f4a1a6456df7c85c342b73d36c4e7d323a8ca1c) and [`6aca44f3a1`](https://github.com/iterorganization/JOREK/commit/6aca44f3a1790c27e5018c95b097af6cebf9f4b5). [`8f2dc1e462`](https://github.com/iterorganization/JOREK/commit/8f2dc1e462170afd673da93adfb1791a4f464061) (2023-03-01) added Newton reassembly. [`76b3e3908b`](https://github.com/iterorganization/JOREK/commit/76b3e3908b8a94f183cfe83e32c7b39816eedbb8) (authored 2026-08-18, committed August 21) added ungated radial actions. [`d95ee6e18f`](https://github.com/iterorganization/JOREK/commit/d95ee6e18f7d8f3f4ce444200c7e4c3e06ce294f) renamed timing parameters.
