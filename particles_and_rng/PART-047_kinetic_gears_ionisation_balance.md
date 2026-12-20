# PART-047: Gears transfers the wrong number of ionised kinetic neutrals to the fluid

| Field | Value |
|---|---|
| **Bug ID** | `PART-047` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. Gears violates particle balance in the kinetic coupling used by the X-point regressions. The imbalance can persist after a prescribed change of interval. |
| **Category** | Particle conservation in the kinetic and fluid time integration |
| **Affected File(s)** | [Neutral weight](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L433-L455), [feedback rate](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L92-L106), [fluid density equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1671-L1683), [density mass matrix](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2770) |
| **Affected Models** | `kinetic_main` with `model600`, density and parallel flow enabled, 1T or 2T |
| **Trigger Conditions** | `time_evol_scheme='Gears'` with an `ncs` group and `use_kin_ionisation=.true.`. The inventory lags when ionisation starts or varies. Changing the interval can leave a residual even at a steady injection rate. |
| **Git Provenance** | [`16900bb20`](https://github.com/iterorganization/JOREK/commit/16900bb20821b11e6a8bb45673982d9bd812cf0a) introduced the auxiliary density source into the existing model600 Gears update on 19 March 2025. [`b53e24e64`](https://github.com/iterorganization/JOREK/commit/b53e24e64084f66bcab9467e9628c1c929b18f85) separated it from the other sources on 11 April, retaining the same time weighting. [`3e1355ce8`](https://github.com/iterorganization/JOREK/commit/3e1355ce8b4ff342901068ed92163086a7e56c07) later corrected the feedback denominator. [`434a71d90`](https://github.com/iterorganization/JOREK/commit/434a71d90e44783907e10ae6794c174152d1f70a) was a merge. |

---

## 1. One neutral should produce one ion

Controlled 1T and 2T calculations each ionise $8\times10^{15}$ deuterium atoms during a sustained puff. With a fixed fluid interval, the plasma ion inventory initially lags and then catches up after the puff. Halving the interval halfway through the puff leaves **3.08% fewer ions** than the number transferred. Doubling it leaves **6.14% more**. These differences remain after eleven intervals without injection. The percentages describe the transferred particles in this experiment. The initial plasma contains about $9.87\times10^{21}$ ions.

The [atomic model](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_atomic_processes.md#L12-L16) transfers each ionised neutral to the background fluid. The [coupling equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_coupling_scheme.md#L13-L25) assigns the resulting mass source to density. Both shipped X-point regressions use Gears and kinetic D ionisation. See the [standard input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L9-L24) and its [D group](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L156), and the [fixed-seed input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/input#L9-L27) and its [D group](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/input#L149-L165).

The [standard](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/settings.sh#L30-L45) and [fixed-seed](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/settings.sh#L30-L45) scripts run the kinetic stage at a constant fluid interval. The three interval sizes in the preparation stage apply to the fluid executable alone. The deuterium puff is constant in the [standard input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L195-L200) and the [fixed-seed input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/input#L204-L209). Ionisation can still vary with plasma conditions and the surviving neutral inventory. The [kinetic driver](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L281-L283) reads a [prescribed schedule](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L572-L595). The step changes below are imposed in the input.

## 2. Where the exchange changes

Let $Q_n$ be the number of atoms ionised over fluid interval $h_n$ and $D_n$ the corresponding increment of the volume-integrated fluid ion count. With no other sources or net flux, conservation requires $D_n=Q_n$ at each step.

1. The [marker update](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L433-L455) removes a realised number of atoms. The [density feedback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L538) accumulates the same mass and [divides by the fluid interval](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L92-L106). The [projection precedes the fluid solve](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L410-L419). This gives an interval average $Q_n/h_n$.
2. The [Gears setting](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/update_time_evol_params.f90#L14-L16) gives $\zeta_n=r_n/(1+r_n)$ for $r_n=h_n/h_{n-1}$ after the [step adjustment](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L282-L285). The code rescales the [previous increments](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L441-L444) by $r_n$.
3. For a constant test function the [fluid history and kinetic source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1671-L1683) and [mass matrix](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2770) give

$$
(1+\zeta_n)D_n-\zeta_n r_n D_{n-1}=Q_n.
$$

Gears applies a second-order backward difference to the fluid inventory while using the interval-average transfer as an endpoint rate. For the [default Crank–Nicolson scheme](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L14) (input spelling `Crank-Nicholson`) and implicit Euler, [the history coefficient is zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/update_time_evol_params.f90#L8-L16). Both give $D_n=Q_n$ for this isolated exchange at any prescribed interval.

### Fixed interval

For $h_n=h$, the recurrence and its cumulative form are

$$
3D_n-D_{n-1}=2Q_n,\qquad
\sum_{n=1}^N(D_n-Q_n)=\frac{D_0-D_N}{2}.
$$

With empty initial history, the first active step transfers two thirds of the realised ionisations. While a constant source $S$ continues, the cumulative deficit approaches $hS/2$. When the source stops, the remaining increment decays by a factor of three each interval. The [fixed-step measurement](../verification/kinetic_gears/fixed_step.md) resolves the decay. This explains why widely spaced samples can miss a transient loss of balance.

### Changing the interval

Define $F_n=D_n/h_n$ and $\kappa_n=h_n^2/(h_n+h_{n-1})$. The exact step error is $D_n-Q_n=\kappa_n(F_{n-1}-F_n)$. Let the interval change once from $h$ to $rh$ just after step $k$. With empty starting history and a decayed final increment, summing gives

$$
\sum_{n=1}^{\infty}(D_n-Q_n)
=\frac{h(r-1)}{2(1+r)}\left[(2r+1)F_k-rF_{k+1}\right].
$$

When the rate varies slowly across the change, $F_k\simeq F_{k+1}\simeq S$ and the residual is approximately $(rh-h)S/2$. For a fixed number of changes and bounded rates, the bound on the absolute error scales with the largest interval. The relative error depends on how much of the transfer occurs near each change.

For a pulse $Q$ after two empty steps of the same length, $D_3=2Q/3$. Change the interval once by a factor $r$ at step 4, then hold it fixed. With negligible further ionisation, $D_4=r^2 D_3/(1+2r)$ and every subsequent increment is one third of the previous one. The total fluid gain approaches

$$
\frac{1}{Q}\sum_{n=3}^{\infty}D_n=\frac{2}{3}+\frac{r^2}{1+2r}.
$$

At constant step the missing amount decays. For $r=0.1$ the limit is 0.675, and for $r=2$ it is 1.466667. Waiting for the transient to decay cannot restore the missing or excess nuclei in these two cases.

## 3. Coupled measurements

### Sustained puff

The [six sustained runs per temperature model](../verification/kinetic_gears/sustained.md) start with two empty steps, then inject at $5\times10^{19}$ atoms/s for approximately 160 μs. The interval stays at 20 μs for the first half of the puff. The measured dose is the same in all cases. The table gives the cumulative gain divided by the number transferred, eleven intervals after injection stops. The 1T and 2T measurements agree to the precision shown.

| Interval in the second half and after the puff | Gears | Crank–Nicolson |
|---|---:|---:|
| 10 μs | 0.969232 | 1.000000 |
| 20 μs | 1.000000 | 1.000000 |
| 40 μs | 1.061420 | 1.000001 |

At fixed interval, the 1T Gears run gained $7.50007\times10^{15}$ of the $8\times10^{15}$ transferred particles by the end of injection. The shortfall was close to half an interval's dose. The final fixed-step error was below two parts in ten million of the dose. A separate [higher-rate trial](../verification/kinetic_gears/sustained.md) failed the isolated-balance check. These data cannot quantify the effect at the X-point regression's injection rate or in a published discharge.

### Single-interval pulse

The [runtime procedure](../verification/kinetic_gears/README.md) runs 14 fluid steps per case. Each of the first three steps lasts 20 μs. The table gives the integrated gain divided by the number injected. The Gears and implicit Euler schedules were run in [1T](../verification/kinetic_gears/pulse_1T.csv) and [2T](../verification/kinetic_gears/pulse_2T.csv).

| Scheme | Interval from step 4 | Step 3 | Step 4 | Step 14 | Predicted limit |
|---|---:|---:|---:|---:|---:|
| Gears | 2 μs | 0.666667 | 0.672222 | 0.675000 | 0.675000 |
| Gears | 20 μs | 0.666667 | 0.888889 | 0.999998 | 1.000000 |
| Gears | 40 μs | 0.666667 | 1.200000 | 1.466662 | 1.466667 |
| Crank–Nicolson | 2, 20 or 40 μs | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| Implicit Euler | 2, 20 or 40 μs | 1.000000 | 1.000000 | 1.000000 | 1.000000 |

The runner checks surviving neutral weights, the recorded losses, the projected density source and the actual fluid density independently. The source arrives after two empty steps, with no restart or change of step during the pulse. This isolates the exchange from the [Gears startup issue](../solvers_and_timestepping/SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md). Measuring the actual weight removed also separates this result from the [kinetic clock issue](PART-015_kinetic_main_step1_double_tnow_and_variable_dt_inductive_ephi.md). Recombination is off throughout.

The [1T](../verification/kinetic_gears/pulse_cn_1T.csv) and [2T](../verification/kinetic_gears/pulse_cn_2T.csv) Crank–Nicolson controls repeat the three pulse schedules. These large Gears differences occur when ionisation concentrates nearly the entire $10^{15}$-atom dose into the interval immediately before the change. The sustained puff demonstrates a smaller residual when the exchange extends across several intervals.

## 4. Correction and regression

Apply the same discrete derivative to the cumulative exchanged mass as to the fluid inventory. In the closed balance the required right-hand side is $(1+\zeta_n)Q_n-\zeta_n r_n Q_{n-1}$. This preserves $D_n=Q_n$ given consistent history. Keep the previous projected exchange separately from the fluid increment, which can include transport. Restore it across restarts or initialise both histories with a consistent one-step method.

A [1T control with the previous source](../verification/kinetic_gears/control.md) recovered the ionised count at every step to within $2.3\times10^{-7}$ of the pulse for all three schedules. It changes only the density source in a disposable build.

A regression should compare the volume-integrated ion gain with cumulative realised marker loss **after each step**, including the first step following a change of interval. Keep the constant-step case and both directions of step change. Checking only the final inventory at constant step can miss this error.
