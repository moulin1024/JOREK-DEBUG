# PART-015: Coupled `kinetic_main` Step-1 Double-Increment of Fluid `t_now` (`+2*dt_1`) & Single-Transition-Step Variable-$\Delta t$ Inductive $E_\phi$ Distortion ($\Delta t_{m-1}/\Delta t_m$ Error)

| Field | Value |
|---|---|
| **Bug ID** | `PART-015` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2** *(re-graded from T0 on 2026-12-18)*. `kinetic_main` is flagship, but both bugs are bounded to one fluid step per run/restart or step-size transition. Bug 1: `t_now` leads `sim%time` by the first fluid step $\Delta t_1$, and the lead grows by one step per restart (`sim%time` is reset from `t_now` at `mod_fields_linear.f90:L413`). It shifts the fluid output timestamps (`xtime`), makes the SPI trigger `t_now >= t_ns` fire one step early, and shifts `t_now`-dependent inputs; the particle–field coupling uses `sim%time` throughout and stays consistent. Bug 2 holds because the `kinetic_main` field reader (`i = -1`) sets `f%static = .true.` (`mod_fields_linear.f90:L405`) and nothing resets it, so `do_interp_PRZ` always takes the `dt = 1/t_jorek` branch with the already-updated `tstep` (whereas the non-static path divides by `time_now − time_prev`). The $E_\phi$ scaling by $\Delta t_{m-1}/\Delta t_m$ affects both coupled kinetic impurity ions (`ics`) and coupled runaway electrons (`rep`, e.g. `particle_rep_600`, whose restart jumps `tstep_n` $50\times$ from `0.01` to `0.5`) across all particle substeps of the single transition fluid step after each `tstep_n` or restart step-size change (kinetic neutrals `ncs` are unaffected by $E$). |
| **Category** | Coupled Fluid-Kinetic Time-Stepping & Electromagnetic Field Interpolation (`particles/kinetic_main.f90`, `core/mod_jorek_timestepping.f90`, `particles/mod_fields_linear.f90`) |
| **Affected File(s)** | [particles/kinetic_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L281-L283), [L354](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L354), [L419](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L419); [core/mod_jorek_timestepping.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L333-L334), [L427](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L427); [particles/mod_fields_linear.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L65), [L86-L89](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L86-L89), [L210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L210), [L231](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L231) |
| **Affected Models** | **100% of coupled fluid-kinetic simulations** (`kinetic_main` across RMHD, Full-MHD, and stellarator models) |
| **Trigger Conditions** | **Bug 1:** Step 1 of every `kinetic_main` run and every `kinetic_main` restart (`t_now` advances one extra $\Delta t_1$). **Bug 2:** The single fluid transition step after any `tstep_n` or restart step-size change in `kinetic_main` (`ics` ions and `rep` runaway electrons, e.g. `particle_rep_600`). |
| **Git Provenance** | [`aa3b12a59`](https://github.com/iterorganization/JOREK/commit/aa3b12a59c780f6432f304aa3103c5afa5bc4bb1) (2024-12-13, *"Fixed timestepping"*, `particles/examples/kinetic_neutrals.f90`, renamed `kinetic_main` on 2025-03-10): moved the `sim%time` advance before the fluid step and added the per-step `tstep = get_tstep_n(...)` update before the particle push, creating both bugs. It combines with the older `t_now` initialisation/increment in `mod_jorek_timestepping.f90` ([`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6), 2020-10-08), the static single-file field reader ([`160b59b2b`](https://github.com/iterorganization/JOREK/commit/160b59b2b301beedead17f32e4bf789cf7fa153e), 2017-08-17) and the `dt = 1/t_jorek` branch ([`dcdc13d05`](https://github.com/iterorganization/JOREK/commit/dcdc13d05c7dab3e6d1ea0d399f3a34f4e520543), 2020-02-05) *(corrected 2026-12-18; previously `7069fe793` / `acce65f5a` / `4b2dc8da6`, recent commits that only touched these files)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Step-1 Double-Increment Advances Fluid `t_now` by $+2\,\Delta t_1$ on Every Run & Restart
Trace the exact clock sequence on step `i_step = 1` starting from initial fluid time $t_0$:
1. At the top of the timestep loop, [particles/kinetic_main.f90:L281-L283](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L281-L283) advances `sim%time` to the **end** of step 1:
   ```fortran
   tstep    = dt_jorek
   sim%dt   = dt_jorek * sim%t_norm
   sim%time = sim%time + sim%dt          ! sim%time is now (t_0 + dt_1) * t_norm!
   ```
2. At `kinetic_main.f90:L419`, `do_jorek_timestep` is called. On step 1 (`first_step == .true.`), [core/mod_jorek_timestepping.f90:L333-L334](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L333-L334) initializes `t_now` from the **already-incremented** `sim%time`:
   ```fortran
   if (present(sim)) t_now = sim%time / sim%t_norm   ! L334: sets t_now = t_0 + dt_1 BEFORE step 1!
   ```
3. At the end of `do_jorek_timestep` ([L427](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L427)), JOREK increments `t_now` **a second time**:
   ```fortran
   t_now = t_now + dt_jorek                          ! L427: t_now = t_0 + 2 * dt_1 after ONLY ONE fluid step!
   ```
- **Consequences:** After $K$ steps across $R$ restarts, fluid `t_now`, `xtime(index_now)` in all exported HDF5 restart files, time-dependent RMP coil ramps, and MGI/SPI trigger times `ns_t_start`/`spi_t_start` lead true physical time (and `sim%time / sim%t_norm`) by **$+\sum_{r=1}^{R} \Delta t_{1,r}$**, permanently desynchronizing fluid and kinetic clocks!

### 1.2 `LIVE DEFAULT` (Variable $\Delta t$): Overwriting `tstep` Before Particle Push Distorts Inductive $E_\phi = -\frac{1}{R}\frac{\Delta\psi}{\Delta t}$ by $\Delta t_{m-1} / \Delta t_m$
In JOREK's staggered fluid-kinetic loop (`kinetic_main.f90:281-419`):
- During step $m$, particles are pushed at `L354` **before** the step-$m$ fluid solve (`L419`), so `node%deltas` still holds $\Delta\psi_{m-1} = \psi(t_{m-1}) - \psi(t_{m-2})$ produced over the **previous** fluid step $\Delta t_{m-1}$.
- However, `kinetic_main.f90:281` has **already overwritten** global `phys_module::tstep = dt_jorek` with the **new** step $\Delta t_m$!
- When [particles/mod_fields_linear.f90:L65, L86-L89, L210, L231](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L86-L89) (and `mod_fields.f90`) computes the inductive toroidal electric field:
  ```fortran
  dpsi_dt = P_delta(1) / (tstep * t_norm)
  E(3)    = - dpsi_dt / R
  ```
  it divides $\Delta\psi_{m-1}$ by $\Delta t_m$ instead of $\Delta t_{m-1}$:
  $$E_\phi^{\text{code}} = -\frac{1}{R}\frac{\Delta\psi_{m-1}}{\Delta t_m} = \mathbf{\frac{\Delta t_{m-1}}{\Delta t_m}}\,E_\phi^{\text{exact}}!$$
- **Runaway-Electron Impact:** In disruption simulations where `tstep_n` drops by $10\times$ entering the thermal quench ($\Delta t_m = 0.1\,\Delta t_{m-1}$), $E_\phi$ spikes unphysically by **$10\times$** for an entire fluid step (exponentially distorting Dreicer/avalanche runaway electron acceleration $\propto \exp(-E_c/|E_\parallel|)$); when `tstep_n` increases by $10\times$ entering the current quench, $E_\phi$ collapses to **$0.1\times$**!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_015`).

---

## 3. Fix Proposals

1. In `core/mod_jorek_timestepping.f90:334` (or `particles/kinetic_main.f90:283`): initialize `t_now = (sim%time - sim%dt) / sim%t_norm` before step 1 (or advance `sim%time` at the end of the loop alongside `t_now`) so `t_now == sim%time / sim%t_norm` holds identically after every step and restart.
2. Store the fluid timestep `tstep_deltas` that produced `node%deltas` (e.g. `tstep_prev` in `phys_module`, saved into HDF5 restarts per [SOLV-001](../solvers_and_timestepping/SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md)) and divide `P_delta` by `tstep_deltas * t_norm` in `mod_fields_linear.f90` and `mod_fields.f90` rather than the upcoming fluid step's `tstep`.
