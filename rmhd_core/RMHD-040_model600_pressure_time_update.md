# RMHD-040: The default model600 time update loses thermal energy during cold fueling

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-040` |
| **Status** | Open (verified against `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical (T0)**. In both temperature builds the default time update loses 2.564% of the thermal energy during a controlled density doubling over 20 steps. The loss persists after fueling and converges away at first order in the time step. |
| **Category** | Reduced MHD, pressure balance and temporal accuracy |
| **Affected File(s)** | [1T energy row](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4109-L4202), [2T ion row](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3333-L3389), [2T electron row](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L3666-L3758), [field update](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_values.f90#L90-L96) |
| **Affected Models** | `model600` with evolving density and either one or two temperatures |
| **Trigger Conditions** | The default single linear solve advances both density and temperature in the same step. A sustained increase in density accompanied by cooling gives a systematic loss. |
| **Git Provenance** | [`2306d33fa`](https://github.com/iterorganization/JOREK/commit/2306d33fab3a5701b14cf05e60881922daf00fbd) used the same pressure linearization in model302 in 2009. [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) created model600 with the two species rows on 23 March 2021. [`afe013681`](https://github.com/iterorganization/JOREK/commit/afe013681200b8d70cfc291c0e2d43eedab25209) added the corresponding 1T row on 31 March 2021. |

---

## 1. Pressure balance

Adding stationary cold particles to a uniform plasma with no heat input should increase density and dilute temperature while conserving thermal energy. JOREK gets the density right in this test. Its own thermal energy diagnostic falls from **235.570 kJ to 229.530 kJ** when density doubles over 20 steps. It stays there for ten further steps with the source off.

JOREK [defines pressure](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/normalization.md#L33) as $p=ρT$ in normalized units. For pure deuterium its [volume integral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1292-L1309) uses $T=T_i+T_e$ in two temperatures. The [energy conversion](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L2429) and [thermal diagnostic](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L3075) apply a constant factor. The [continuity source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1654) adds particles. The corresponding kinetic energy terms in [1T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2032-L2033) and [2T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1835-L1836) vanish at rest. With no transport or heating the energy rows reduce to $T ∂_tρ+ρ ∂_tT=0$, separately for each temperature.

The defaults are [Crank–Nicolson](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L14) with [one linear solve](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L728). The [scheme parameters](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/update_time_evol_params.f90#L11-L13) are θ = ½ and ζ = 0. For $A=ρT$ and zero right-hand side, [equation (2)](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/numerics/time-integration.md#L11-L28) gives exact pressure balance. The [generalized equation (11)](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/numerics/time-integration.md#L90-L113) gives the same result if the derivative is split into two terms. Averaging the two coefficients over the step includes half of the product of increments in each term.

The [documented linearization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/numerics/time-integration.md#L30-L87) in equations (7) and (8) evaluates both coefficients at the old state. Above the floors, with no impurities, the three energy rows implement this approximation. The [time loop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L738-L775) then [adds both increments](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_values.f90#L90-L96). The distinction matters even with an accurately solved linear system.

$$
T_n Δρ + ρ_n ΔT = 0, \qquad
p_{n+1}-p_n = Δρ ΔT = -p_n (Δρ/ρ_n)^2.
$$

This is a loss of accuracy in the documented numerical method. The [Newton guide](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/inexact_newton_solver.md#L14) warns about the limits of one linearization. The missing product is zero when either variable stays fixed and can have either sign for more general sources.

## 2. Full executable comparison

Let $f$ be the total added density divided by initial density, spread uniformly over $N$ equal steps. Each step multiplies pressure by $1-[f/(N+n f)]^2$ for $n=0,…,N-1$. The product telescopes to

$$
\frac{p_N}{p_0} = 1 - \frac{f^2}{N(1+f)-f}.
$$

At fixed dose and duration, the accumulated error is first order in the time step. For example, the formula predicts a loss of 2.564% when doubling density over 20 steps and 0.503% if the same doubling takes 100 steps. With a 1% density increase in an individual step, the loss for that step is 0.01% of its starting pressure. The [1T](../verification/pressure_balance/stock_1T.csv) and [2T](../verification/pressure_balance/stock_2T.csv) runs agree to the precision shown. The last column uses a diagnostic modification that includes the known density increment in the temperature coefficient.

| Added density | Steps | Thermal energy remaining | After ten more steps without fuel | Diagnostic control |
|---|---:|---:|---:|---:|
| 0% | 10 | 100.0000% | — | 100.0000% |
| 10% | 10 | 99.9083% | — | 100.0000% |
| 50% | 10 | 98.2759% | — | 100.0000% |
| 50% | 20 | 99.1525% | 99.1525% | 100.0000% |
| 50% | 40 | 99.5798% | — | 100.0000% |
| 100% | 20 | 97.4359% | 97.4359% | 100.0000% |
| 500% (stress test) | 50 | 91.5254% | 91.5254% | 100.0000% |

The [shipped 2T input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inxflow_600_vpar_TiTe_all/input#L116-L130) exercises prescribed fueling alongside heating. These percentages apply only to the uniform cold-source experiments. The effect in a discharge depends on the local changes in density and temperature, their correlation, and the step size. No change in a published result has been measured.

## 3. Correction and regression coverage

A general remedy should preserve the full pressure increment in the time residual, for example by evolving pressure or solving the coupled nonlinear pressure balance. The [diagnostic modification](../verification/pressure_balance/mass_control.py) relies on the density increment being known from a single prescribed source. Advection and additional reactions would invalidate that substitution.

Use the [reproduction instructions](../verification/pressure_balance/README.md) to compare the temperature builds with identical initial conditions. Check the source-free control, density gain, integrated pressure, both species temperatures, and the thermal history after the source ends. For a corrected scheme, require conservation in this test and check temporal order separately with nonzero heating.
