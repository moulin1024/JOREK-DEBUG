# PART-045: Deuterium recombination and continuum cooling omit electrons from kinetic impurities

| Field | Value |
|---|---|
| **Bug ID** | `PART-045` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. Both sides exchange the same incorrect number of atoms. The corrected continuum term in the pressure equation can change sign. |
| **Category** | Electron density in the kinetic neutral and impurity coupling |
| **Affected File(s)** | [Particle electron density](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L392-L436), [recombination integral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L227), [fluid lookup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1399-L1412), [continuity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1668-L1669), [2T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1909-L1912) and [1T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2046-L2049) pressure rows |
| **Affected Models** | `kinetic_main` with `model600` in 1T and 2T |
| **Trigger Conditions** | One `ncs` deuterium group with `use_kin_recombination=.true.` and `deuterium_adas=.true.`, plus a charged `ics` impurity group in the same cell. The test stays above density and temperature smoothing thresholds. |
| **Git Provenance** | [`28b01c20f`](https://github.com/iterorganization/JOREK/commit/28b01c20f3d07a6c87f3b4919abb3fd67aa2dcad) contains the electron-density sum, [`afd1e2514`](https://github.com/iterorganization/JOREK/commit/afd1e2514838636d97434a0c4b82b199a583d705) the neutral integral and [`d36364b60`](https://github.com/iterorganization/JOREK/commit/d36364b608772313c59c1b953469403d0cffc803) the common fluid lookup. |

---

## 1. Which electrons enter the reaction?

The [field interpolation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L304-L324) supplies the background ion density $n_D$. For deuterium ionisation and line radiation, the [particle evolution](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L404-L436) adds positive projected impurity charge density $q$ in units of elementary charges per m³, giving $n_e=n_D+q$. The [coupling equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/ncs_ics_coupling_scheme.md#L35-L47) specify an electron–ion product for the corrected continuum term.

The [impurity charge projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L421-L434) is available on the particle side. The volume integral and fluid assembly both pass `r0` to `rec_rate_to_kinetic` without this charge. They also multiply by the background density twice. [Kinetic neutrals exclude fluid impurities](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L95-L103), so `rimp0` cannot supply the missing electrons.

Let $A(n,T)$ be ACD, $P(n,T)$ be PRB, and $C=P-\chi A$ with $\chi=\mathtt{ksi\_ion}/[\mu_0(\gamma-1)]$. This retains the [existing conversion and energy subtraction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L404-L417). For each $F$ equal to $A$ or $C$, the local comparison is

$$
Q_{\rm code}=n_D^2 F(n_D,T_e),\qquad
Q_{\rm mix}=n_D n_e F(n_e,T_e).
$$

$Q$ is the recombination rate in m⁻³ s⁻¹ or corrected continuum loss in W m⁻³. A positive loss enters the pressure equation with a minus sign. The [ADAS calls](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L362-L372) depend on the supplied electron density. Changing only the multiplier leaves the lookup error. Using $n_e^2$ would also count impurity ions as deuterium.

## 2. Numerical comparison

Use one receiving group and a uniform $n_D=5\times10^{19}$ m⁻³, with prescribed stationary $q$. The [driver loads `96_h`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L155-L156) for this process. The [compiled comparison](../verification/kinetic_recombination/README.md) uses the same tables, $\gamma=5/3$ and [`ksi_ion=1.84d-24`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L791). The two builds agree.

| $T_e$ (eV) | $q/n_D$ | Code rate (m⁻³ s⁻¹) | Mixed rate (m⁻³ s⁻¹) | Code loss (W m⁻³) | Mixed loss (W m⁻³) |
|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 1.07897 × 10²¹ | 1.07897 × 10²¹ | 85.827 | 85.827 |
| 2 | 0.1 | 1.07897 × 10²¹ | 1.20534 × 10²¹ | 85.827 | 87.250 |
| 2 | 1 | 1.07897 × 10²¹ | 2.41440 × 10²¹ | 85.827 | 67.593 |
| 1.7 | 1 | 1.37330 × 10²¹ | 3.13322 × 10²¹ | 27.030 | −100.286 |
| 10 | 1 | 1.65272 × 10²⁰ | 3.34873 × 10²⁰ | 320.619 | 639.529 |

At 2 eV with $q=n_D$ the code underestimates the rate by **55.31%**. The common error passes an ion-to-neutral balance check. At 1.7 eV the corrected term switches sign. The raw emitted power remains positive. This comparison concerns one contribution to the pressure equation and leaves total plasma heating undetermined.

An independent control doubles the density of pure D at 1.7 eV. It now has the mixed cell's electron density and twice its deuterium ion density. Halving that control gives the reference rate and corrected loss. The pinned mixed cell instead reproduces the lower-density pure-D control.

The [X-point configuration](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/settings.sh#L1-L11) uses [both D and N groups](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L178). These charge fractions and temperatures are controlled inputs. Their prevalence in that X-point run remains unmeasured.

**Coupled runtime check.** In [paired runs with 960 nitrogen markers](../verification/kinetic_recombination/coupled.md), changing their charge from zero to one produced the expected charge on the mesh. With ionisation off, the saved fluid fields, neutral births and corrected continuum term remained identical over two steps in both temperature models. With ionisation on, the second step ionised 2.36 times as many deuterium atoms in the charged case, confirming that the particles saw the projected charge. At 1.7 eV the solved 2T electron energy loss was **+27.042 W m⁻³** versus **−100.196 W m⁻³** from half the equal-electron-density control.

## 3. Correction and regression

Choose a common time level for the projected charge in the [pre-push births](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L300-L305) and [fluid step after projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L410-L419). Convert charge to the same units as `r0`. Use the resulting $n_e$ for ACD and PRB and retain one $n_D$ factor in the source. Apply the same rate to number, momentum and energy exchange and update the corresponding fluid linearisation.

Test zero charge, finite charge and the equal-electron-density control against the tabulated coefficients. Measure both the absolute reaction rate and the particle balance. [PART-044](PART-044_kinetic_recombination_particle_balance.md) isolates the latter. [PART-043](PART-043_kinetic_cx_impurity_electron_density.md) concerns charge exchange with hydrogen ions. [RMHD-039](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) concerns fluid impurities in a different branch.
