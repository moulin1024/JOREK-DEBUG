# PART-044: Kinetic recombination creates more deuterium neutrals than the fluid loses

| Field | Value |
|---|---|
| **Bug ID** | `PART-044` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)** for the single-receiver mismatch. A closed calculation gains deuterium nuclei on every active interval below the density scale. The size depends strongly on that scale and the plasma state. |
| **Category** | Particle conservation in the fluid and kinetic continuity equations |
| **Affected File(s)** | [Fluid density equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1668-L1669), [birth integral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L223), [marker weight](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L143-L160) |
| **Affected Models** | `kinetic_main` with `model600`, density and parallel flow enabled, 1T or 2T |
| **Trigger Conditions** | `deuterium_adas=.true.`, one `ncs` group with `use_kin_recombination=.true.`, and positive ion density below the smoothing threshold. The rate must be positive, with free markers and integrated weight above the creation threshold. |
| **Git Provenance** | [`8aeb44b37`](https://github.com/iterorganization/JOREK/commit/8aeb44b37be1b34aa4902d9f6cb8d96fb445b9d0) added smoothed births in 2021, when the model307 sink also used smoothed density. [`4e732b6e3`](https://github.com/iterorganization/JOREK/commit/4e732b6e3ddf5532d95d49145cfaa2c801ed62b0) connected kinetic recombination to the raw-density sink in model600 on 3 April 2025, followed by [`5332d3863`](https://github.com/iterorganization/JOREK/commit/5332d38639ed6703d0c85805ab1e675b8cecb6bc) that day. [`afd1e2514`](https://github.com/iterorganization/JOREK/commit/afd1e2514838636d97434a0c4b82b199a583d705) later adapted the integral to 2D and 3D. |

---

## 1. How much deuterium is created?

In a controlled 1T plasma at 2 eV with $10^{19}$ ions per m³, the total number of deuterium nuclei rose by **0.114% of the initial ion count in 10 μs**. The calculation used one receiving group and the preset density scale. Setting `rho_min_neg=0.001` at the same initial density reduced the measured imbalance below $2\times10^{-10}$ of the initial count. The 2T run gave the same contrast. These uniform states isolate a source error. They do not measure its size in an X-point discharge.

The [density correction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L256-L278) uses `rho_min_neg` when it is nonnegative. The [preset](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L292-L303) is $-10^{12}$, so omitting it selects the equilibrium value [`rho_1`, preset to 1](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L534-L540). With [`central_density=1`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L56), that gives a threshold of $10^{20}$ m⁻³. [Startup warns](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L392-L399) when it falls back to equilibrium scales. The warning gives no estimate of the particle imbalance. [ADAS is off by default](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L91-L92). These tests enable kinetic recombination explicitly.

The [X-point input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L16-L31) explicitly selects a much smaller threshold of $10^{17}$ m⁻³, with [one deuterium receiver](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L156). In a controlled cell at one tenth of **that** threshold and 2 eV, the source adds $7.95\times10^{14}$ excess atoms m⁻³ s⁻¹. A second [compiled case](../verification/kinetic_recombination/README.md) at $1.5\times10^{16}$ m⁻³ and 1.00001 eV gives $1.45\times10^{15}$ m⁻³ s⁻¹. Neither is a general upper bound. The [reaction routine](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L375-L402) sets recombination to zero below $10^{14}$ m⁻³ or 1 eV and above 10 keV.

## 2. Deuterium balance

[Volume recombination](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_atomic_processes.md#L12-L16) converts one fluid ion into one kinetic neutral. At a fixed plasma state the integrated ion loss should equal the total weight of the new neutrals.

For pure deuterium, let $r=n_D/N_0$, $\tilde r$ be the smoothed density and $A$ the SI recombination coefficient. The [fluid](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1399-L1412) and [kinetic](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L219) routines both look up $A$ at the raw density. The products outside the coefficient differ. The fluid removes ions with `(r0+alpha_e*rimp0)*(r0-rimp0)*Srec_T`. [Fluid impurities are excluded](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L83-L103), so [`rimp0=0`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L880-L893). The neutral source uses `Srec_T*r0_corr*r0_corr`.

For unit equation factors, uniform volume $V$ and one receiving group, the counts are

$$
L=N_0^2 r^2 A V\Delta t,\qquad
B=N_0^2 \tilde r^2 A V\Delta t,\qquad
\frac{B-L}{L}=\left(\frac{\tilde r}{r}\right)^2-1 .
$$

With default smoothing coefficients and positive threshold $h$, $\tilde r=h[1+\exp(2r/h-2)]/2$ below $h$ and $\tilde r=r$ at or above $h$. For $r=h/10$ one receiver produces **33.9480 times** the ion loss. The error in the source per second persists as the timestep decreases while the marker threshold remains inactive.

The [1T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2048-L2051) and [2T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1910-L1912) continuum energy terms use the smoothed product. The raw product also appears in [vorticity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1599-L1603) and [parallel flow](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1740-L1743) under a factor of $1-\mathtt{delta\_n\_convection}$, which equals one at the [preset](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L795). The inventory experiment measures the continuity mismatch. It does not quantify flow errors.

## 3. Controlled comparison

The [compiled test](../verification/kinetic_recombination/README.md) uses $N_0=10^{20}$ m⁻³, $h=10^{-3}$, $T_e=2$ eV, $V=1$ m³ and $\Delta t=0.5$ μs. With one receiver, both temperature builds give the same numbers.

| $n_D$ (m⁻³) | Fluid loss (ions) | Neutral gain (atoms) | Gain / loss |
|---|---:|---:|---:|
| $5\times10^{19}$ | 5.39486 × 10¹⁴ | 5.39486 × 10¹⁴ | 1 |
| $10^{17}$ | 1.27629 × 10⁹ | 1.27629 × 10⁹ | 1 |
| $10^{16}$ | 1.20659 × 10⁷ | 4.09614 × 10⁸ | 33.9480 |

The dilute cell gains about $3.98\times10^8$ excess atoms, roughly $4\times10^{-8}$ of the initial ion inventory in one step. The [coupled torus](../verification/kinetic_recombination/coupled.md) reproduced the ratio of 33.9480 in both temperature models at 0.5 and 0.25 μs. Lowering only the density threshold to $10^{-5}$ brought the ratio to 1.000000018 at 0.5 μs.

The [density study](../verification/kinetic_recombination/coupled.md#twenty-interval-density-study) compares the surviving marker weights with the integrated ion loss after twenty 0.5 μs intervals. Each row uses one receiver. The last column gives the net gain as a **fraction of the initial ion count** in 1T.

| Initial density (m⁻³) | `rho_1` | `rho_min_neg` | Threshold (m⁻³) | Excess fraction |
|---|---:|---:|---:|---:|
| $10^{16}$ | 0.01 | 0.001 | $10^{17}$ | $7.95\times10^{-7}$ |
| $10^{17}$ | 0.01 | omitted | $10^{18}$ | $8.41\times10^{-6}$ |
| $10^{19}$ | 1 | omitted | $10^{20}$ | $1.1394\times10^{-3}$ |
| $10^{19}$ | 1 | 0.001 | $10^{17}$ | $1.55\times10^{-10}$ |
| $8\times10^{19}$ | 1 | omitted | $10^{20}$ | $3.35\times10^{-5}$ |
| $8\times10^{19}$ | 1 | 0.001 | $10^{17}$ | $2.04\times10^{-8}$ |

The two high-density pairs vary only the correction scale. In the first pair the imposed density lies a factor of ten below the fallback threshold. In the second it is 20% below. Assessing a production run requires its density and temperature fields and the time spent below the threshold.

## 4. Separate limitation when two groups receive the same source

The [input declaration](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/phys_module.f90#L1115-L1116) describes partitioning between multiple receivers as unfinished. This limitation is independent of the T0 classification above. [`0d2faab60`](https://github.com/iterorganization/JOREK/commit/0d2faab60e4ce4f99339758b61b301d51fb4c764) introduced the per-group calls in an example. [`c267da28c`](https://github.com/iterorganization/JOREK/commit/c267da28cf2ad4f0c0ece04e8b1a3410ef0d7528) carried the loop into `kinetic_main`. [`c7f75eecb`](https://github.com/iterorganization/JOREK/commit/c7f75eecb4ba32f3bd793ac2d8065c83286e8929) later reorganised the checks.

[The group settings](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L36-L79) activate one fluid switch. [Every enabled group](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L223-L229) gets a separate call to [the same plasma integral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L46-L54) before [one fluid step](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L300-L305). Each call assigns the full weight. The [printed totals](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L187-L191) are per call.

The compiled test enables each receiver alone, then both. At $5\times10^{19}$ m⁻³ two groups receive $1.07897\times10^{15}$ atoms together while the fluid loses $5.39486\times10^{14}$ ions. The coupled test also finds the same ion loss for one and two groups. Neither shipped X-point test requires two deuterium receivers.

## 5. Correction and regression

Use one number source for both sides. Retaining the fluid law requires the raw product on the kinetic side wherever the same ADAS rate is active. Scale all three [momentum integrals](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L219-L227) consistently so the change in weight preserves birth velocity. If a smoothed law is intended instead, apply it consistently to the fluid residual and its derivatives as well.

Allow one active receiver until explicit fractions are available. For multiple receivers, require nonnegative fractions summing to one and apply them to both number and momentum. Keep total radiation counted once. Check total birth weight against the fluid loss before particle evolution and repeat at half timestep. The test covers neither marker exhaustion nor the separate ion thermal energy issue in [RMHD-009](../rmhd_core/RMHD-009_recombination_ion_energy_gamma_factor_and_density.md).
