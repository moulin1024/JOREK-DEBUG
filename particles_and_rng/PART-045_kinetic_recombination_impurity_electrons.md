# PART-045: Deuterium recombination and continuum cooling omit electrons from kinetic impurities

| Field | Value |
|---|---|
| **Bug ID** | `PART-045` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. Omitting impurity electrons changes the ion loss, neutral births and pressure source in the mixed-species calculation enabled by the X-point regression. At 2 eV the rate shortfall is 5.51–26.28% for prescribed impurity charge ratios of 0.05–0.30 relative to deuterium. |
| **Category** | Electron density in the kinetic neutral and impurity coupling |
| **Affected File(s)** | [Particle electron density](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L392-L436), [recombination integral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L227), [fluid lookup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1399-L1412), [continuity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1668-L1669), [2T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1909-L1912) and [1T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2046-L2049) pressure rows |
| **Affected Models** | `kinetic_main` with `model600` in 1T and 2T |
| **Trigger Conditions** | One `ncs` deuterium group with `use_kin_recombination=.true.` and `deuterium_adas=.true.`, plus a charged `ics` impurity group in the same cell. The test stays above density and temperature smoothing thresholds. |
| **Git Provenance** | [`8aeb44b37`](https://github.com/iterorganization/JOREK/commit/8aeb44b37be1b34aa4902d9f6cb8d96fb445b9d0) introduced the birth integral for the original deuterium model. [`b042e72ba`](https://github.com/iterorganization/JOREK/commit/b042e72ba980067991680d9ace399fd0acd06bfe) added impurity charge to the particle electron density and [`2482a5222`](https://github.com/iterorganization/JOREK/commit/2482a5222bb12fc8e734a1f7a32a747c4d6048fe) extended the sum to all impurity groups. The birth integral retained the background density. [`4e732b6e3`](https://github.com/iterorganization/JOREK/commit/4e732b6e3ddf5532d95d49145cfaa2c801ed62b0) connected that same background-only lookup to model600. [`cdf8de771`](https://github.com/iterorganization/JOREK/commit/cdf8de77185f2d58157e9b79339b8bbc57228f80) passed the corrected continuum coefficient through this branch. |

---

## 1. Which electrons enter the reaction?

The [field interpolation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L304-L324) supplies the background ion density $n_D$. For deuterium ionisation and line radiation, the [particle evolution](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L404-L436) adds positive projected impurity charge density $q$ in units of elementary charges per m³, giving $n_e=n_D+q$. The [coupling equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_coupling_scheme.md#L35-L47) write the corrected continuum term with $n_e n_i$ but leave the composition of $n_e$ unspecified. The comparison below uses the electron density already applied to deuterium ionisation. Recombination removes one deuterium ion and one electron, which can have come from either species.

The [impurity charge projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L421-L434) is available on the particle side. The volume integral and fluid assembly both pass `r0` to `rec_rate_to_kinetic` without this charge. They also multiply by the background density twice. [Kinetic neutrals exclude fluid impurities](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L95-L103), so `rimp0` cannot supply the missing electrons.

The coupling settings explicitly reserve the per-group `imp_q` fields for the kinetic side. This limits the electron density information available to the fluid assembly. The measurements here cover deuterium volume recombination and its corrected continuum term. Extending this finding to other fluid coefficients would require checking how each depends on electron density and species composition.

Let $A(n,T)$ be ACD, $P(n,T)$ be PRB, and $C=P-\chi A$ with $\chi=\mathtt{ksi\_ion}/[\mu_0(\gamma-1)]$. This retains the [existing conversion and energy subtraction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L404-L417). For each $F$ equal to $A$ or $C$, the local comparison is

$$
Q_{\rm code}=n_D^2 F(n_D,T_e),\qquad
Q_{\rm mix}=n_D n_e F(n_e,T_e).
$$

$Q$ is the recombination rate in m⁻³ s⁻¹ or corrected continuum loss in W m⁻³. A positive loss enters the pressure equation with a minus sign. The [ADAS calls](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L362-L372) depend on the supplied electron density. Changing only the multiplier leaves the lookup error. Using $n_e^2$ would also count impurity ions as deuterium.

## 2. Numerical comparison

Use one receiving group and a uniform $n_D=5\times10^{19}$ m⁻³, with prescribed stationary $q$. The [driver loads `96_h`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L155-L156) for this process. The [compiled comparison](../verification/kinetic_recombination/README.md) uses the same tables, $\gamma=5/3$ and [`ksi_ion=1.84d-24`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L791). The two builds agree.

### Reaction rate at fixed deuterium density

The [measured sensitivities](../verification/kinetic_recombination/charge_sensitivity.csv) use the ratio $q/n_D$. The fraction of **all** electrons supplied by impurities is $q/(n_D+q)$. For example, $q/n_D=0.30$ corresponds to 23.1% of all electrons. Holding $n_D$ fixed, the simulated rate stays at $1.07897\times10^{21}$ m⁻³ s⁻¹ at 2 eV and $1.37330\times10^{21}$ m⁻³ s⁻¹ at 1.7 eV. The table gives the reference rate in $10^{21}$ m⁻³ s⁻¹ and the shortfall $100(1-Q_{\rm code}/Q_{\rm mix})$ in percent.

| $q/n_D$ | Reference at 2 eV | Shortfall at 2 eV | Reference at 1.7 eV | Shortfall at 1.7 eV |
|---:|---:|---:|---:|---:|
| 0 | 1.07897 | 0% | 1.37330 | 0% |
| 0.05 | 1.14191 | 5.51% | 1.45539 | 5.64% |
| 0.10 | 1.20534 | 10.48% | 1.53823 | 10.72% |
| 0.20 | 1.33358 | 19.09% | 1.70604 | 19.50% |
| 0.30 | 1.46357 | 26.28% | 1.87654 | 26.82% |
| 1.00 | 2.41440 | 55.31% | 3.13322 | 56.17% |

The equal-charge case is a sensitivity test. All cases still pass an ion-to-neutral balance check because both sides use the same incomplete electron density.

### Where the corrected continuum term crosses zero

At 1.7 eV the simulated corrected loss stays at **+27.030 W m⁻³**. The mixed reference falls from **+0.05863 W m⁻³** at $q/n_D=0.299$ to **−0.04931 W m⁻³** at $0.300$. The zero lies between those ratios for the stated tables, temperature, density and energy subtraction. The two components nearly cancel there, so a percentage error in the corrected term would be misleading.

The pure-D controls confirm the density dependence. At $n_D=10^{20}$ m⁻³ and 1.7 eV the corrected loss is already −200.573 W m⁻³ without impurities. At the same electron density with half as many D ions the reference is −100.286 W m⁻³. The missing electrons change where the calculation samples this existing crossover. Raw emitted power remains positive. The sign of this single term cannot establish the sign of the total plasma heating.

The [X-point configuration](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/settings.sh#L1-L11) uses [both D and N groups](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L178). The prescribed charge ratios and temperatures above are local sensitivity tests. Their prevalence in that X-point run remains unmeasured.

**Coupled runtime check.** In [paired runs with 960 nitrogen markers](../verification/kinetic_recombination/coupled.md), changing their charge from zero to one produced the expected charge on the mesh. With ionisation off, the saved fluid fields, neutral births and corrected continuum term remained identical over two steps in both temperature models. With ionisation on, the second step ionised 2.36 times as many deuterium atoms in the charged case, confirming that the particles saw the projected charge. At 1.7 eV the solved 2T electron energy loss was **+27.042 W m⁻³** versus **−100.196 W m⁻³** from half the equal-electron-density control.

## 3. Correction and regression

Choose a common time level for the projected charge in the [pre-push births](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L300-L305) and [fluid step after projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L410-L419). Convert charge to the same units as `r0`. Use the resulting $n_e$ for ACD and PRB and retain one $n_D$ factor in the source. Apply the same rate to number, momentum and energy exchange and update the corresponding fluid linearisation.

Test zero charge, finite charge and the equal-electron-density control against the tabulated coefficients. Measure both the absolute reaction rate and the particle balance. [PART-044](PART-044_kinetic_recombination_particle_balance.md) isolates the latter. [PART-043](PART-043_kinetic_cx_impurity_electron_density.md) concerns charge exchange with hydrogen ions. [RMHD-039](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) concerns fluid impurities in a different branch.
