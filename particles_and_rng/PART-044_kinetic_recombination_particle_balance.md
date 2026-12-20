# PART-044: Kinetic recombination creates more deuterium neutrals than the fluid loses

| Field | Value |
|---|---|
| **Bug ID** | `PART-044` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. An imbalance in the volume source changes the number of deuterium nuclei even with a single neutral group. |
| **Category** | Particle conservation in the fluid and kinetic continuity equations |
| **Affected File(s)** | [Fluid density equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1668-L1669), [birth integral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L223), [marker weight](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L143-L160), [group loop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L300-L305) |
| **Affected Models** | `kinetic_main` with `model600`, density and parallel flow enabled, 1T or 2T |
| **Trigger Conditions** | `deuterium_adas=.true.` and an `ncs` group with `use_kin_recombination=.true.` at positive density below the smoothing threshold or with multiple receiving groups. The rate must be finite and positive, with free markers and integrated weight above the creation threshold. |
| **Git Provenance** | [`98367df1c`](https://github.com/iterorganization/JOREK/commit/98367df1cdcc13e7f0ef86e20104e094f73272b5) contains the fluid sink, [`afd1e2514`](https://github.com/iterorganization/JOREK/commit/afd1e2514838636d97434a0c4b82b199a583d705) the current birth product and [`c7f75eecb`](https://github.com/iterorganization/JOREK/commit/c7f75eecb4ba32f3bd793ac2d8065c83286e8929) the list of receiving groups. |

---

## 1. Deuterium balance

[Volume recombination](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_atomic_processes.md#L12-L16) converts one fluid ion into one kinetic neutral. At a fixed plasma state, the integral of the ion loss must equal the sum of new neutral weights. The single-cell test isolates that equality before ionisation, wall interaction, transport or an implicit solve.

For a pure deuterium cell, let $r=n_D/N_0$, $\tilde r$ be the [smoothed density](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L256-L278), $m$ the number of receiving groups and $A$ the SI recombination coefficient. The [fluid](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1399-L1412) and [kinetic](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L219) routines both look up $A$ at the raw density. The products outside the coefficient differ. The fluid removes ions with `(r0+alpha_e*rimp0)*(r0-rimp0)*Srec_T`. [Fluid impurities are excluded](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L83-L103), so [`rimp0=0`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L880-L893). The neutral source uses `Srec_T*r0_corr*r0_corr`.

For unit equation factors, uniform volume $V$ and $m\ge 1$, the positive counts are

$$
L=N_0^2 r^2 A V\Delta t,\qquad
B=m N_0^2 \tilde r^2 A V\Delta t,\qquad
\frac{B-L}{L}=m\left(\frac{\tilde r}{r}\right)^2-1 .
$$

With [default smoothing coefficients](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L298-L303) and positive threshold $h$, $\tilde r=h[1+\exp(2r/h-2)]/2$ below $h$ and $\tilde r=r$ at or above $h$. For $r=h/10$ one receiver produces **33.9480 times** the ion loss. The error persists in the source per second as the timestep decreases while the marker threshold remains inactive.

## 2. Multiple receiving groups

[The group settings](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L36-L79) activate one fluid switch. [Every enabled group](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L223-L229) gets a separate call to [the same plasma integral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L46-L54) before [one fluid step](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L410-L419). Each call assigns the full weight. The [input declaration](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/phys_module.f90#L1115-L1116) already notes that partitioning is unfinished. The measured consequence is a second copy of the source for two enabled groups, even above the smoothing threshold. The [printed totals](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L187-L191) are per call.

## 3. Controlled comparison

The [compiled test](../verification/kinetic_recombination/README.md) uses $N_0=10^{20}$ m⁻³, $h=10^{-3}$, $T_e=2$ eV, $V=1$ m³ and $\Delta t=0.5$ μs. Both temperature builds give the same numbers.

| $n_D$ (m⁻³) | Receiving groups | Fluid loss (ions) | Neutral gain (atoms) | Gain / loss |
|---|---:|---:|---:|---:|
| $5\times10^{19}$ | 1 | 5.39486 × 10¹⁴ | 5.39486 × 10¹⁴ | 1 |
| $5\times10^{19}$ | 2 | 5.39486 × 10¹⁴ | 1.07897 × 10¹⁵ | 2 |
| $10^{17}$ | 1 | 1.27629 × 10⁹ | 1.27629 × 10⁹ | 1 |
| $10^{16}$ | 1 | 1.20659 × 10⁷ | 4.09614 × 10⁸ | 33.9480 |
| $10^{16}$ | 2 | 1.20659 × 10⁷ | 8.19228 × 10⁸ | 67.8961 |

The low-density cell gains about **3.98 × 10⁸ excess atoms** with one receiver. This is roughly $4\times10^{-8}$ of the initial ion inventory in that cell per test step. The large ratio measures the local reaction imbalance. A domain-integrated inventory change depends on the density distribution, temperatures and duration.

The [X-point case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L16-L31) sets this density threshold and [one receiving group](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L156). The test prescribes the local state. Whether that run samples this regime remains unmeasured. To isolate the group effect, use two consecutive, distinct deuterium IDs with identical masses, enough free markers and no puffing, wall sources or ionisation. Enable each receiver alone, then both. No group remapping is involved.

**Coupled runtime check.** In the [60-element torus](../verification/kinetic_recombination/coupled.md), the saved neutral weights summed to 8.08376 × 10¹⁰ atoms while the integrated fluid density fell by 2.38122 × 10⁹ ions relative to the run with recombination off. The ratio was **33.9480** in both temperature models at 0.5 and 0.25 μs. Lowering only the density threshold to $10^{-5}$ brought the ratio to 1.000000018 at 0.5 μs. Above the threshold, enabling two groups doubled the neutral gain at unchanged ion loss.

## 4. Correction and regression

Use one number source for both sides. Retaining the fluid law requires the raw product on the kinetic side wherever the same ADAS rate is active. Scale all three [momentum integrals](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L219-L227) consistently so the change in weight preserves birth velocity. If a smoothed law is intended instead, apply it consistently to the fluid residual and its derivatives as well.

Allow one active receiver until explicit fractions are available. For multiple receivers, require nonnegative fractions summing to one and apply them to both number and momentum. Keep total radiation counted once. Check total birth weight against the fluid loss before particle evolution and repeat at half timestep. The test covers neither marker exhaustion nor the separate ion thermal energy issue in [RMHD-009](../rmhd_core/RMHD-009_recombination_ion_energy_gamma_factor_and_density.md).
