# Supplementary evidence for the assessment of JOREK simulations

## Study selection

The [bibliography](./publication_bibliography.csv) covers work available in 2020–2026, including articles first published online before their issue year. The [preprint](https://arxiv.org/abs/2607.24602v3) and [journal article](https://doi.org/10.1063/5.0353836) by Wouters et al. were counted once. Nine works lacked accessible full text and seven reported no new JOREK simulation.

**Table S1.** Distinct works after matching titles, authors and publication identifiers. The last column includes articles combining simulations with experimental results.

| Source | Works | Full texts | Simulation studies |
|---|---:|---:|---:|
| Nuclear Fusion | 57 | 53 | 47 |
| Physics of Plasmas | 27 | 25 | 24 |
| Plasma Physics and Controlled Fusion | 21 | 18 | 18 |
| Physical Review Letters | 2 | 2 | 2 |
| Other journals and preprints | 13 | 13 | 13 |
| **Total** | **120** | **111** | **104** |

The 17 papers were selected for their relevance to the mechanisms under study. Two additional mechanisms, omitted [resistive heating](../rmhd_core/RMHD-016_fft_toroidal_deriv_model500_307_333_and_btheta2_metric.md) and missing [boundary constraints on extended grids](../rmhd_core/RMHD-032_model307_333_500_199_initial_conditions_tauic_renorm_mixed_deriv_deltas_and_namelists.md), had no identifiable study with the required model and settings.

## Evidence by study

**Table S2.** Each row pairs a reported calculation with one mechanism. Study links identify the publication. Mechanism links give the equations, source locations and numerical tests. The same paper can support a test of one mechanism and exclude another. Page numbers refer to the reviewed documents, including cover pages, except where marked as printed pages.

### Controlled simulation proposed

| Study | Mechanism | Evidence |
|---|---|---|
| [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620) | [Minimum sheath heat flux](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) | [Manuscript](https://arxiv.org/abs/2101.01755v1), pp. 3–4 and 13, Eq. 10 and Fig. 8. The heat transmission coefficient is 11. The angle scan changes the minima for both heat and particles. |
| [Bandaru et al. (2024)](https://doi.org/10.1063/5.0213962) | [Ionization energy](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) | Pages 3, 6–8, Table I and Figs. 1–2. Both cases contain deuterium fuel. The mixed injection produces a late temperature discrepancy after about 6 ms of imposed cooling. The original energy terms and external data require confirmation. |
| [Z. Liang et al. (2026)](https://doi.org/10.1016/j.nme.2026.102206) | [Deuterium impact energy](../particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) | Pages 2–3, section 2.2. The carbon sputtering model uses sheath acceleration and a fitted yield. Testing the incident energy requires the same fit and incidence angle. |
| [Y. C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) | [Hydrogen charge exchange](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) | [Manuscript](https://arxiv.org/abs/2602.08614), pp. 3, 5, 7–10. Deuterium fueling precedes nitrogen seeding. Both species exchange energy and momentum with the plasma. Charge exchange is disabled below 1 eV. |

### Unresolved model choices

| Study | Mechanism | Evidence |
|---|---|---|
| [Bandaru et al. (2024)](https://doi.org/10.1063/5.0213962) | [Deuterium rate coefficients](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | [Manuscript](https://research.chalmers.se/publication/542398/file/542398_Fulltext.pdf#page=7), pp. 4–5, 7–8, 10. The comparison with the GO code includes deuterium neutrals and impurity mass. The density dependence of the deuterium rates is unspecified. The comparison with the DINA code fixes neutral density at zero. |
| [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) | [Minimum sheath heat flux](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) | Pages 6 and 10. The single-temperature benchmark specifies a transmission factor. The angle threshold and conversion to a heat flux remain uncertain. |
| [Y. C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) | [Minimum sheath heat flux](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) | Pages 3–4. A sheath boundary is present. The paper does not establish whether the minimum heat flux was active. |
| [Korving et al. (2026)](https://doi.org/10.1088/1741-4326/ae4042) | [Diamagnetic viscosity](../rmhd_core/RMHD-011_diamagnetic_viscosity_Wdia_gradTi_and_R2_mismatch.md) | Pages 4–5. Diamagnetic effects enter the plasma calculation. The viscosity terms used to generate the fields for particle transport remain uncertain. |
| [Sparago et al. (2025)](https://doi.org/10.1088/1361-6587/adbfb9) | [Initial force balance](../core_physics/CORE-008_f_profile_fb_force_balance_xpoint_overwrite_and_neutral_dz.md) | Pages 5 and 11. Reconstructing the initial equilibrium requires the toroidal field profile and the final current feedback factor. |
| [Tang et al. (2025)](https://doi.org/10.1088/1741-4326/adfce6) | [Direction of pellet fragments](../sources_and_injection/SRC-002_spi_rotation_sign_and_pellet_phi_mutation.md) | Pages 4–5. The reported shattering angle describes fragmentation. It does not determine the toroidal direction of the plume. |
| [Tang et al. (2026)](https://doi.org/10.1088/1741-4326/ae9966) | [Direction of pellet fragments](../sources_and_injection/SRC-002_spi_rotation_sign_and_pellet_phi_mutation.md) | Page 4. Some distributions were generated manually. Reading prescribed fragment velocities bypasses the rotation used for a generated plume. |
| [H. Zhang et al. (2026)](https://doi.org/10.1088/1741-4326/ae7613) | [Heat exchange in a mixture](../full_mhd/FMHD-022_model750_impurity_thermalization.md) | Printed pp. 4 and 13. The model includes energy exchange. Weak impurity accumulation in the experiment does not establish that the simulation evolved impurity mass. |

### Mechanism excluded for the reported calculation

| Study | Mechanism | Evidence |
|---|---|---|
| [Bandaru et al. (2025)](https://doi.org/10.1017/S0022377824001661) | [Deuterium rate coefficients](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | Page 7. The main calculations omit deuterium neutrals. This exclusion does not extend to the separate neutral sensitivity test. |
| [Bandaru et al. (2025)](https://doi.org/10.1017/S0022377824001661) | [Ionization energy](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) | Page 7. The main calculations omit the neutral deuterium needed for the second contribution. |
| [Bonfiglio et al. (2026)](https://doi.org/10.1088/1741-4326/ae2c09) | [Deuterium rate coefficients](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | Page 14. Ablated deuterium ionizes immediately and its radiation is neglected. |
| [Bonfiglio et al. (2026)](https://doi.org/10.1088/1741-4326/ae2c09) | [Ionization energy](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) | Page 14. Instantaneous ionization bypasses the time-dependent neutral reaction term. |
| [Kong et al. (2024)](https://doi.org/10.1088/1741-4326/ad3b1c) | [Deuterium rate coefficients](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | Pages 6–7, Eq. 2 and Fig. 5. Background impurities have fixed, uniform densities. Their radiation does not require an evolving impurity mass field. |
| [Kong et al. (2026)](https://doi.org/10.1088/1361-6587/ae72c7) | [Deuterium rate coefficients](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | Page 6. The model evolves neutral density for deuterium injection and impurity mass for trace-neon injection in separate simulations. |
| [Kong et al. (2026)](https://doi.org/10.1088/1361-6587/ae72c7) | [Ionization energy](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) | Page 6. The separate deuterium and trace-neon calculations lack simultaneous evolution of neutral and impurity densities. |
| [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) | [Hydrogen charge exchange](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) | Printed pp. 4, 6–7, Eq. 28. The impurity-free benchmark has equal ion and electron densities. |
| [Korving et al. (2026)](https://doi.org/10.1088/1741-4326/ae4042) | [Hydrogen charge exchange](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) | Pages 4–5 and 14. Tungsten test particles provide no charge feedback to the plasma. |
| [Korving et al. (2026)](https://doi.org/10.1088/1741-4326/ae4042) | [Electron pressure gradient](../rmhd_core/RMHD-025_model600_diamagnetic_init_gyroviscous_metric_hall_imp_and_jacobians.md) | Pages 4–5 and 14. Tungsten test particles do not contribute mass to the fluid pressure calculation. |
| [Nardon et al. (2021)](https://doi.org/10.1088/1361-6587/ac234b) | [Gas valve flow](../sources_and_injection/SRC-001_asdex_mgi_valve_exponential_formula.md) | Pages 4 and 7. The JET calculation prescribes a Gaussian argon source independently of the ASDEX Upgrade valve model. |
| [Sparago et al. (2025)](https://doi.org/10.1088/1361-6587/adbfb9) | [Heat exchange in a mixture](../full_mhd/FMHD-022_model750_impurity_thermalization.md) | Printed p. 3, Eqs. 2–6. The model evolves one pressure, precluding a separate ion–electron exchange term. |
| [Tang et al. (2025)](https://doi.org/10.1088/1741-4326/adfce6) | [Deuterium rate coefficients](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | Pages 4 and 18. Atomic data determine impurity charge states. The simulation omits neutral deuterium transport and line radiation. |
| [Xia et al. (2025)](https://doi.org/10.1088/1741-4326/adcacf) | [Gas valve flow](../sources_and_injection/SRC-001_asdex_mgi_valve_exponential_formula.md) | Page 6. A prescribed 5 ms Gaussian neon source bypasses the valve model. |
| [H. Zhang et al. (2025)](https://doi.org/10.1088/1741-4326/adcfb4) | [Heat exchange in a mixture](../full_mhd/FMHD-022_model750_impurity_thermalization.md) | Printed p. 4, Eq. 4. The authors omitted electron–ion energy exchange from the reported simulations. |

## Interpretation of the local calculations

For the single-temperature sheath model the calculated fraction of the specified minimum heat loss is $(11-20/3)/11=13/33$. This comparison holds the angle fixed. The published angle scan changes two flux conditions simultaneously.

The deuterium energy comparison uses 13.6 eV of atomic potential energy and a separate loss of 13.71 eV per ionization. The latter is the default value in the source examined. Both terms must be present for double counting. The [model used for the numerical test](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L11) lacks the runaway electron option required by Bandaru et al. The study implementation therefore requires independent confirmation.

The incident ion energy in the sputtering calculation is $(2+3q)T_e$, where $q$ is charge in elementary units and $T_e$ is the electron temperature in eV. Substituting two for one raises the calculated energy by 60%. A threshold in the yield curve prevents a proportional inference about erosion.

The impurity fraction reported by Y. C. Liang et al. counts impurity ions, whereas the contribution to electron density depends on their charge states. The [earlier thesis, Fig. 4.10](https://pure.mpg.de/pubman/item/item_3628051_2/component/file_3628052/IPP%202025-01.pdf#page=34) describes the same radiator height before the [reviewed particle routine](https://github.com/iterorganization/JOREK/commit/b042e72ba980067991680d9ace399fd0acd06bfe) entered the available source history. The calculation in Table 1 uses the [1996 hydrogen charge-exchange data](https://open.adas.ac.uk/element/detail/adf11/ccd96/ccd96_h.dat). The original probability expression and atomic data remain unverified.

Two additional calculations illustrate the limitations of conservation tests.

- At a total mass density normalized to unity, neon mass fraction 0.8, normalized neutral deuterium density 0.028 and electron temperature 1.5 eV, the net deuterium ion source was +2.45 × 10¹⁹ m⁻³ s⁻¹ using normalized mass density in the atomic tables. Using the local electron density gave −1.23 × 10¹⁹ m⁻³ s⁻¹. The reference number density was 10²⁰ m⁻³. Fitted rates and tables evaluated at a fixed density showed no difference.
- At an electron temperature of 1 keV and ion temperature of 1.5 keV, treating all mass as deuterium inflated the calculated electron heating by 35.7% for equal deuterium and argon mass fractions. The two formulations agree for pure deuterium and give zero transfer at equal temperatures.

[Main article](./publication_impact_report.md) · [Supplementary figures](./publication_figures.md)
