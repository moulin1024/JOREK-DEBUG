# PART-050: Neutral line radiation continues for the full particle step as atoms ionise

| Field | Value |
|---|---|
| **Bug ID** | `PART-050` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. A systematic overestimate of line cooling changes the fluid energy. In a deuterium-only X-point test, the original code removed 14.1% more energy by line emission in the first coupled interval than a control using the same ionisation history. |
| **Category** | Time integration of neutral excitation and ionisation |
| **Affected File(s)** | [Neutral evolution](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L425-L455), [energy feedback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L545), [particle substeps](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L319-L329), [electron energy](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1937-L1940), [single-temperature energy](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2073-L2077) |
| **Affected Models** | `kinetic_main` with `model600`, both 1T and 2T. Measured for deuterium in an `ncs` group. |
| **Trigger Conditions** | Both `use_kin_ionisation` and `use_kin_radiation` are active at a neutral marker. The effect grows with the fraction ionised during one particle step. |
| **Git Provenance** | [`8bfe7ee3c`](https://github.com/iterorganization/JOREK/commit/8bfe7ee3c60538dde4ecbf694ff443a0fff0c631) added this full-step line loss to the coupled restart example on 5 May 2021. Its commit message describes work in progress. This dates the formula, without establishing when production runs first used it. [`353c87308`](https://github.com/iterorganization/JOREK/commit/353c87308b5cdc30dbf3326c6b17519205756725) carried the two updates into `mod_particle_evolution` on 13 December 2024. |

## 1. The energy removed per ion depends on the particle step

In a uniform 25 eV plasma at $10^{20}$ electrons per cubic metre, **75.49% of the neutral weight ionises in 0.5 μs**. JOREK nevertheless charges the plasma exactly the same line energy as when ionisation is disabled. The original calculation removes 29.448 J. Integrating over the time each atom remains neutral gives 15.809 J for the same ion count. The excess is 86.27% of the line loss. It is a much smaller fraction of the full plasma energy.

The [tutorial](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/tutorial.md#L19-L54) and [X-point case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L155) enable both processes. Both request a [0.5 μs particle step](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L17-L20). The driver can shorten it to fit the fluid interval. The [global preset](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L889) is 1 ns, at which the error is small for the same state.

## 2. Integrate the neutral population used for excitation

Let $h$ be the actual particle step, $w_0$ the entering neutral weight, $\lambda=n_e S_{\rm CD}$ the ionisation frequency, $P=n_e P_{\rm LT}$ the line power per neutral and $x=\lambda h$. The [reaction loop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L428-L455) holds these rates fixed during a push. The deterministic branch removes $w_0(1-e^{-x})$ atoms. It computes the emitted energy before changing the weight.

$$
E_{\rm code}=Pw_0h,\qquad
E_{\rm ref}=P\int_0^h w_0 e^{-\lambda t}\,dt
=Pw_0h\frac{1-e^{-x}}{x}.
$$

With constant coefficients the energy per ion should be $P_{\rm LT}/S_{\rm CD}$. The code multiplies this by $x/(1-e^{-x})$. This factor exceeds one for every positive $x$ and approaches $1+x/2$ at small $x$. Dividing the fluid interval into more particle steps reduces the error. A continuous supply of neutrals repeats the excess loss even at constant plasma conditions. For markers removed stochastically, the integral gives the expected emission under the same exponential survival law.

The [source projected onto the mesh](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L545) subtracts this energy from the 1T plasma or from electrons in 2T. It enters the [averaged feedback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L92-L101) before the fluid solve. The binding energy of ionised atoms is accounted for separately. The discrepancy occurs with constant time steps, no impurity group and no Gears history.

## 3. Coupled checks

The [reproduction procedure](../verification/kinetic_recombination/residence.md) uses 960 stationary deuterium markers and a 0.5 μs implicit Euler fluid step. Two independent controls measure the surviving population with line radiation disabled and the full-step emission with ionisation disabled. The reference column combines these measurements. The last column comes from a second build that changes only the line integral. Both temperature builds give the same energies to the displayed precision.

| Electron density (m⁻³) | Temperature (eV) | Particle steps | Original (J) | Reference (J) | Excess | Control (J) |
|---|---:|---:|---:|---:|---:|---:|
| 5 × 10¹⁹ | 5 | 1 | 2.543 | 2.473 | 2.82% | 2.473 |
| 5 × 10¹⁹ | 10 | 1 | 7.512 | 6.670 | 12.62% | 6.670 |
| 5 × 10¹⁹ | 25 | 1 | 16.409 | 12.044 | 36.24% | 12.045 |
| 10²⁰ | 25 | 1 | 29.448 | 15.809 | 86.27% | 15.809 |
| 10²⁰ | 25 | 4 | 18.750 | 15.809 | 18.61% | 15.809 |
| 10²⁰ | 25 | 500 | 15.831 | 15.809 | 0.14% | — |
| 10²⁰ | 50 | 1 | 40.130 | 17.496 | 129.37% | 17.496 |

At 25 eV and $10^{20}$ m⁻³ the one-step change in volume-integrated fluid thermal energy relative to an ionisation-only run was 29.470 J in the original build and 15.821 J in the control. These values include the finite fluid update. Both runs added $1.48988\times10^{19}$ ions. The line-energy difference also persisted with the preset marker removal threshold.

**After the neutrals are depleted.** A separate 25 eV pulse started with $10^{19}$ neutrals per cubic metre. After six fluid intervals more than 99.97% of the initial inventory had entered the fluid in both builds. The [1T mean temperature](../verification/kinetic_recombination/residence_pulse_1T.csv) was 21.759 eV versus 21.942 eV with the control. The [2T mean electron temperature](../verification/kinetic_recombination/residence_pulse_2T.csv) was 20.930 versus 21.293 eV. These differences include feedback over 3 μs. They do not establish a permanent offset.

**X-point geometry.** After the [30-step fluid preparation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/settings.sh#L30-L35), the first kinetic interval used 13 particle steps of 0.49869 μs. The [paired runs](../verification/kinetic_recombination/residence_xpoint.csv) gave 253.673 and 222.336 kW of deuterium line power with the same $8.87219\times10^{17}$ ionisations at log precision. We used one rank, one thread, the 96_h hydrogen tables, synthetic reflection data and no nitrogen group. Both runs used the original wall treatment.

Repeating the pair with each [PART-051 wall control](PART-051_kinetic_wall_boundary_faces.md) isolates the two effects. The ion count changes between wall treatments. It stays fixed within each row when only the radiation integral changes.

| Wall treatment after fluid preparation | D ionisations | Original line power (kW) | Survival integral (kW) | Excess |
|---|---:|---:|---:|---:|
| Original | 8.87219 × 10¹⁷ | 253.673 | 222.336 | 14.09% |
| Two endpoints, signed | 8.66246 × 10¹⁷ | 247.778 | 217.114 | 14.12% |
| Two endpoints, nonnegative | 9.07527 × 10¹⁷ | 258.902 | 225.792 | 14.66% |

These comparisons test the mechanism in an adapted geometry with one fixed random seed. They give no estimate of the change in a published discharge.

## 4. Correction and regression test

When both reactions are enabled, integrate the line power with the same exponential survival used for ionisation. Evaluate $(1-e^{-x})/x$ with a cancellation-safe expression or series and use one at zero. Retain the full-step energy when ionisation is disabled. For sampled removals, distinguish an expected energy estimator from sampling the time of the event.

At fixed rates, require the same total emission and ion gain for one and many particle steps over the same interval. Check the fluid energy as well as the marker log. Repeat with moving neutrals, a spatially varying plasma and a converged particle step before estimating a discharge-scale effect.
