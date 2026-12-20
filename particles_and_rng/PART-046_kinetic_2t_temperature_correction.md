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
| **Git Provenance** | [`f3098ade9`](https://github.com/iterorganization/JOREK/commit/f3098ade9b0312131d5919c8f3d7c4fbebb26f79) attempted a broader change to temperature handling. [`9c44d29d8`](https://github.com/iterorganization/JOREK/commit/9c44d29d8457c52e8f344930be415ec82a4eba90) reverted it. The experiment below changes only two expressions in a 2T build. |

---

## 1. The same plasma gives different rates

At $T_i=T_e=10$ eV, kinetic deuterium sees 13.613 eV in the two-temperature calculation. The one-temperature calculation and the fluid model both give 10 eV. In a 0.5 μs step the 2T calculation ionises **30.95%** of the initial neutral inventory, compared with **21.54%** in 1T. Both calculations transfer the realised neutral loss to the fluid. The difference comes from the reaction rate.

The shipped [X-point input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L24-L29) sets `T_min_neg=4.d-4` and [enables both reactions](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L156). Its [build settings](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/settings.sh#L1-L7) use **1T**, so this example itself avoids the discrepancy. The experiment uses the same threshold in a controlled circular plasma with 1T and 2T builds, implicit Euler and `96_h` tables. The [neutral checks](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L83-L103) allow this 2T configuration. The [2T exclusion](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L158-L185) belongs to energetic particles.

## 2. Where the factor of two enters

Let $H$ be the total temperature threshold, expressed here in eV. The [temperature correction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L26-L48) with the [default coefficients](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L294-L303) is

$$
C_H(t)=\begin{cases}
\frac{H}{2}\left[1+\exp(2t/H-2)\right] & t<H,\\
t & t\ge H.
\end{cases}
$$

The code takes the threshold from `T_min_neg`, falling back to `T_1` when negative. With `central_density=1` the explicit setting above gives $H=19.86734$ eV.

- **Fluid and 1T kinetic calculation.** The 1T field stores $T_i+T_e$. For equal species temperatures $t$, the particle conversion gives $C_H(2t)/2$. The [2T fluid equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L640-L666) explicitly use this same convention for each species.
- **2T kinetic calculation.** [`calc_NeTeTi`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L291-L329) reads each species separately and returns $C_H(t)$. In the band $H/2\le t < H$ this raises the temperature even though the fluid correction is inactive.

The [ionisation and line radiation lookups](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L424-L455) take the corrected electron temperature. The [projected source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L546) enters [continuity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1681-L1683) and [electron energy](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1937-L1940). The density measured below comes from the completed fluid step.

## 3. Coupled measurements

The [reproduction procedure](../verification/kinetic_recombination/temperature.md) includes the driver, control calculation and CSV files. Each row starts with $1.97351\times10^{19}$ cold neutral atoms at rest and an ion density of $5\times10^{19}$ m⁻³. The table shows the 0.5 μs results.

| Raw $T_i=T_e$ | Fluid gain in 1T | Fluid gain in 2T | Fluid gain in corrected 2T | Line power in 1T and 2T |
|---:|---:|---:|---:|---:|
| 5 eV | 2.20419 × 10¹⁸ | 5.42464 × 10¹⁸ | 2.20419 × 10¹⁸ | 9.127 and 18.390 MW |
| 10 eV | 4.25009 × 10¹⁸ | 6.10722 × 10¹⁸ | 4.25009 × 10¹⁸ | 15.023 and 20.498 MW |
| 25 eV | 9.47347 × 10¹⁸ | 9.47347 × 10¹⁸ | 9.47347 × 10¹⁸ | 32.818 and 32.818 MW |

At 10 eV, the rate coefficient inferred from surviving weights rises by **52.68%**, the ion gain by **43.70%** and the logged line power by **36.44%**. Halving the step reproduces both rate coefficients. A run with 13.61255 eV and negligible smoothing reproduces the original 2T result. At 25 eV both corrections are inactive. These percentages describe sources in the controlled plasma. Their effect on an experimental discharge depends on the temperature distribution and neutral population.

## 4. Correction and regression

In the 2T branch of `calc_NeTeTi`, evaluate `0.5d0*corr_neg_temp(2.d0*P(ii_Te))*T_norm` and apply the same convention to `ii_Ti`. Retain the 1T normalisation and raw values. The control changed only these two corrected outputs. Replaying the earlier change wholesale would also alter the 1T conversion.

Compare equal-temperature 1T and 2T states below, within and above the interval $[H/2,H]$. Check the neutral weights, integrated ion gain and line power with the same input threshold. Reducing the global threshold also changes fluid physics and is suitable only as a diagnostic here. The test isolates the electron rate lookup. A separate charge-exchange test would be needed to quantify the ion-temperature effect.
