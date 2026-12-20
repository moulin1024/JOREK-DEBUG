# PART-047: Gears transfers the wrong number of ionised kinetic neutrals to the fluid

| Field | Value |
|---|---|
| **Bug ID** | `PART-047` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. A change in the fluid step after a pulse can leave a permanent deficit or excess of deuterium nuclei in the coupled solution. |
| **Category** | Particle conservation in the kinetic and fluid time integration |
| **Affected File(s)** | [Neutral weight](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L433-L455), [feedback rate](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L92-L106), [fluid density equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1671-L1683), [density mass matrix](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2770) |
| **Affected Models** | `kinetic_main` with `model600`, density and parallel flow enabled, 1T or 2T |
| **Trigger Conditions** | `time_evol_scheme='Gears'` with an `ncs` group, `use_kin_ionisation=.true.` and a changing ionisation rate. A fixed fluid step gives a transient imbalance. Changing the step can retain it. |
| **Git Provenance** | [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) contains the variable-step coefficient, [`3e1355ce8`](https://github.com/iterorganization/JOREK/commit/3e1355ce8b4ff342901068ed92163086a7e56c07) the fluid-interval normalisation and [`434a71d90`](https://github.com/iterorganization/JOREK/commit/434a71d90e44783907e10ae6794c174152d1f70a) the density source in the current assembly. |

---

## 1. One neutral should produce one ion

In a closed circular run, the particle step ionises $10^{15}$ deuterium atoms. The projected source integrates to the same number. The Gears fluid step gains only $6.667\times10^{14}$ ions. When the following step is twice as long, the fluid continues gaining ions after the pulse and reaches $1.467\times10^{15}$ by step 14. Both temperature builds show the same discrepancy.

The [atomic model](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_atomic_processes.md#L12-L16) transfers each ionised neutral to the background fluid. The [coupling equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_coupling_scheme.md#L13-L25) assigns the resulting mass source to density. The [X-point case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L9-L24) and its [fixed-seed variant](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/input#L9-L27) select Gears. The former explicitly enables [kinetic D ionisation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L156). The shipped case uses [constant puffing](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L195-L200). The pulse and step changes below isolate this coupling in a separate experiment. The [global preset](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L14) is Crank-Nicholson.

## 2. Where the exchange changes

Let $Q_n$ be the number of atoms ionised over fluid interval $h_n$ and $D_n$ the corresponding increment of the volume-integrated fluid ion count. With no other sources or net flux, conservation requires $D_n=Q_n$ at each step.

1. The [marker update](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L433-L455) removes a realised number of atoms. The [density feedback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L538) accumulates the same mass and [divides by the fluid interval](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L92-L106). The [projection precedes the fluid solve](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L410-L419). This gives an interval average $Q_n/h_n$.
2. The [Gears setting](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/update_time_evol_params.f90#L14-L16) gives $\zeta_n=r_n/(1+r_n)$ for $r_n=h_n/h_{n-1}$ after the [step adjustment](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L282-L285). The code rescales the [previous increments](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L441-L444) by $r_n$.
3. For a constant test function the [fluid history and kinetic source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1671-L1683) and [mass matrix](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2770) give

$$
(1+\zeta_n)D_n-\zeta_n r_n D_{n-1}=Q_n.
$$

The fluid applies BDF2 to its inventory while the marker exchange enters as a single first difference. For a pulse $Q$ after two empty steps of the same length, $D_3=2Q/3$. Change the interval once by a factor $r$ at step 4, then hold it fixed. With negligible further ionisation, $D_4=r^2 D_3/(1+2r)$ and every subsequent increment is one third of the previous one. The total fluid gain approaches

$$
\frac{1}{Q}\sum_{n=3}^{\infty}D_n=\frac{2}{3}+\frac{r^2}{1+2r}.
$$

At constant step the missing amount decays. For $r=0.1$ the limit is 0.675, and for $r=2$ it is 1.466667. Waiting for the transient to decay cannot restore the missing or excess nuclei in these two cases.

## 3. Coupled measurement

The [runtime procedure](../verification/kinetic_gears/README.md) runs 14 fluid steps per case. The first three last 20 μs each. The table gives the integrated gain divided by the number injected. All six schedules were run in [1T](../verification/kinetic_gears/pulse_1T.csv) and [2T](../verification/kinetic_gears/pulse_2T.csv).

| Scheme | Interval from step 4 | Step 3 | Step 4 | Step 14 | Predicted limit |
|---|---:|---:|---:|---:|---:|
| Gears | 2 μs | 0.666667 | 0.672222 | 0.675000 | 0.675000 |
| Gears | 20 μs | 0.666667 | 0.888889 | 0.999998 | 1.000000 |
| Gears | 40 μs | 0.666667 | 1.200000 | 1.466662 | 1.466667 |
| Implicit Euler | 2, 20 or 40 μs | 1.000000 | 1.000000 | 1.000000 | 1.000000 |

The runner checks surviving neutral weights, the recorded losses, the projected density source and the actual fluid density independently. The source arrives after two empty steps, with no restart or change of step during the pulse. This isolates the exchange from the [Gears startup issue](../solvers_and_timestepping/SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md). Measuring the actual weight removed also separates this result from the [kinetic clock issue](PART-015_kinetic_main_step1_double_tnow_and_variable_dt_inductive_ephi.md). Recombination is off throughout.

The percentages refer to the **transferred particles**. The initial plasma contains about $9.87\times10^{21}$ ions. The experiment measures a change in the evolved density field and does not establish a percentage error for a production discharge.

## 4. Correction and regression

Apply the same discrete derivative to the cumulative exchanged mass as to the fluid inventory. In the closed balance the required right-hand side is $(1+\zeta_n)Q_n-\zeta_n r_n Q_{n-1}$. This preserves $D_n=Q_n$ given consistent history. Keep the previous projected exchange separately from the fluid increment, which can include transport. Restore it across restarts or initialise both histories with a consistent one-step method.

A [1T control with the previous source](../verification/kinetic_gears/control.md) recovered the ionised count at every step to within $2.3\times10^{-7}$ of the pulse for all three schedules. It changes only the density source in a disposable build.

A regression should compare the volume-integrated ion gain with cumulative realised marker loss **after each step**, including the first step following a change of interval. Keep the constant-step case and both directions of step change. Checking only the final inventory at constant step can miss this error.
