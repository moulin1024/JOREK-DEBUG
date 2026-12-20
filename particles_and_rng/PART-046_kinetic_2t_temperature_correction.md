# PART-046: Kinetic neutrals use too high a temperature in cold two-temperature plasmas

| Field | Value |
|---|---|
| **Bug ID** | `PART-046` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. An equal-temperature plasma acquires different ionisation and line radiation sources when the simulation switches from 1T to 2T. The difference enters the evolved ion density. |
| **Category** | Temperature normalisation in the kinetic coupling |
| **Affected File(s)** | [Field interpolation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L291-L329), [neutral reactions](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L392-L455), [energy and mass transfer](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L546), [fluid temperature convention](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L640-L679) |
| **Affected Models** | `kinetic_main` with `model600` and `with_TiTe=.true.`. Measured for a kinetic deuterium neutral group (`ncs`). |
| **Trigger Conditions** | The raw electron temperature is below the total temperature smoothing threshold. To see the ionisation and radiation changes, both raw species temperatures must exceed 1 eV and the density must pass the atomic rate checks. |
| **Git Provenance** | [`8b1f883b1`](https://github.com/iterorganization/JOREK/commit/8b1f883b18ed93d0eaef7bcabbe66f542d213f87) introduced the per-species correction on 15 June 2026. [`f3098ade9`](https://github.com/iterorganization/JOREK/commit/f3098ade9b0312131d5919c8f3d7c4fbebb26f79) attempted a broader fix on 16 July. [`9c44d29d8`](https://github.com/iterorganization/JOREK/commit/9c44d29d8457c52e8f344930be415ec82a4eba90) reverted it on 23 July. The original correction reached `develop` through [PR #32](https://github.com/iterorganization/JOREK/commit/cd9759206fa312357d2f67468caf2dbeb27f9ec6) on 10 November 2026. |

---

## 1. The same plasma gives different rates

At $T_i=T_e=10$ eV with `T_min_neg=4.d-4` and `central_density=1`, kinetic deuterium sees 13.613 eV in the two-temperature calculation. The one-temperature calculation and the fluid model both give 10 eV. In a 0.5 μs step the 2T calculation ionises **30.95%** of the initial neutral inventory, compared with **21.54%** in 1T. Both calculations transfer the realised neutral loss to the fluid. The difference comes from the reaction rate.

The [kinetic neutral and impurity tutorial](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/tutorial.md#L9-L13) explicitly supports both 1T and 2T. The [neutral checks](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L83-L103) allow this 2T configuration. The [2T exclusion](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L158-L185) belongs to energetic particles. This documented `model600` workflow changes the evolved plasma state silently, which meets the T0 criterion.

The shipped [X-point case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L24-L29) and its [fixed-seed variant](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/input#L27-L32) use this threshold. The [ordinary build](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/settings.sh#L1-L7) and [fixed-seed build](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/settings.sh#L1-L7) use 1T, so neither regression exercises the discrepancy. The experiment applies their threshold to a controlled circular plasma with 1T and 2T builds, implicit Euler and `96_h` tables.

## 2. Where the factor of two enters

Let $H$ be the total temperature threshold, expressed here in eV. The [temperature correction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L26-L48) with the [default coefficients](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L294-L303) is

$$
C_H(t)=\begin{cases}
\frac{H}{2}\left[1+\exp(2t/H-2)\right] & t<H,\\
t & t\ge H.
\end{cases}
$$

With `central_density=1`, the [negative preset for `T_min_neg`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L290-L303) selects [`T_1=1.d-8`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L530-L538) unless the input or profile changes it. This gives $H=0.000497$ eV, well below the [raw temperature cutoff](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L393-L401) of 1 eV. The discrepancy therefore vanishes for these reactions at the presets. The [correction guide](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/corr_neg.md#L75-L88) recommends setting a positive scale explicitly and gives 20 eV as an example. The X-point setting gives $H=19.86734$ eV. Its [`T_1=3.d-4`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L110-L114) would give 14.90 eV if the explicit threshold were omitted.

- **Fluid and 1T kinetic calculation.** The 1T field stores $T_i+T_e$. For equal species temperatures $t$, the particle conversion gives $C_H(2t)/2$. The [2T fluid equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L640-L666) explicitly use this same convention for each species.
- **2T kinetic calculation.** [`calc_NeTeTi`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L291-L329) reads each species separately and returns $C_H(t)$. In the band $H/2\le t < H$ this raises the temperature even though the fluid correction is inactive.

Below $H/2$ both corrections are active. Their [asymptotic lower limits](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/corr_neg.md#L47-L54) for increasingly negative inputs are $H/2$ in kinetic 2T and $H/4$ in the fluid. Positive temperatures lie on the smooth curves. For example, at 1.01 eV the two lookups use 11.422 and 5.791 eV, respectively. If either raw species temperature is at or below 1 eV, the 2T driver suppresses both reactions before lookup.

The [ionisation and line radiation lookups](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L424-L455) take the corrected electron temperature. The [projected source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L546) enters [continuity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1681-L1683) and [electron energy](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1937-L1940). The density measured below comes from the completed fluid step.

## 3. Coupled measurements

The [reproduction procedure](../verification/kinetic_recombination/temperature.md) includes the driver, control calculation and CSV files. Each row starts with $1.97351\times10^{19}$ cold neutral atoms at rest and an ion density of $5\times10^{19}$ m⁻³. The table shows the 0.5 μs results.

| Raw $T_i=T_e$ | Ionisation coefficient ratio 2T/1T | Fluid gain in 1T | Fluid gain in 2T | Fluid gain in corrected 2T | Line power in 1T and 2T |
|---:|---:|---:|---:|---:|---:|
| 1.01 eV | 3.609 | 1.55091 × 10¹⁸ | 5.04709 × 10¹⁸ | 1.55091 × 10¹⁸ | 6.844 and 17.274 MW |
| 2 eV | 3.414 | 1.66544 × 10¹⁸ | 5.12906 × 10¹⁸ | 1.66544 × 10¹⁸ | 7.257 and 17.514 MW |
| 5 eV | 2.714 | 2.20419 × 10¹⁸ | 5.42464 × 10¹⁸ | 2.20419 × 10¹⁸ | 9.127 and 18.390 MW |
| 10 eV | 1.527 | 4.25009 × 10¹⁸ | 6.10722 × 10¹⁸ | 4.25009 × 10¹⁸ | 15.023 and 20.498 MW |
| 25 eV | 1.000 | 9.47347 × 10¹⁸ | 9.47347 × 10¹⁸ | 9.47347 × 10¹⁸ | 32.818 and 32.818 MW |

At 1.01 eV the 2T rate coefficient is **3.609 times** the 1T value. The finite-step ion gain is **3.254 times** as large because the neutral inventory decays exponentially. At 0.99 eV both runs produce zero ionisation and line radiation. Setting `T_min_neg=1.d-8` at 1.01 eV makes the two rates agree.

At 10 eV, the rate coefficient inferred from surviving weights rises by **52.68%**, the ion gain by **43.70%** and the logged line power by **36.44%**. Halving the step reproduces both rate coefficients. A run with 13.61255 eV and negligible smoothing reproduces the original 2T result. At 25 eV both corrections are inactive. These percentages describe sources in the controlled plasma. Their effect on an experimental discharge depends on the temperature distribution and neutral population.

## 4. Correction and regression

In the 2T branch of `calc_NeTeTi`, evaluate `0.5d0*corr_neg_temp(2.d0*P(ii_Te))*T_norm` and apply the same convention to `ii_Ti`. Retain the 1T normalisation and raw values. The control changed only these two corrected outputs. The July attempt removed the factor of two from the 1T normalisation while still using the total field. That doubled the raw 1T temperatures and doubled the corrected values where smoothing was inactive. The revert gave no reason.

Compare equal-temperature 1T and 2T states below, within and above the interval $[H/2,H]$. Check the neutral weights, integrated ion gain and line power with the same input threshold. Reducing the global threshold also changes fluid physics and is suitable only as a diagnostic here. The test isolates the electron rate lookup.

The same interpolation also supplies [charge-exchange rates and sampled ion velocities](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L464-L486), [impurity charge transitions and radiation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L555-L578) and [incident energy for wall recombination](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1157-L1176). These routes require separate measurements. The table quantifies only deuterium ionisation, ion gain and line radiation.
