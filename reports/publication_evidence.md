# Evidence for the assessment of published JOREK simulations

## Which works were assessed?

The [bibliography](./publication_bibliography.csv) identifies every research work in the local collection. The [study assessments](./publication_assessments.csv) record the relevant equations, simulation conditions, page numbers and implications for each result. The [file inventory](./publication_sources.csv) identifies the edition behind each citation by path, page count and file digest. Page numbers start at the first page of the indicated PDF, including any cover. When manuscript and journal titles differ, the inventory gives the local title for [Kim et al.](https://doi.org/10.21203/rs.3.rs-713840/v1), [Nardon et al.](https://arxiv.org/abs/2007.01567v1) and [Pamela et al.](https://arxiv.org/abs/2405.01355v1).

The publications directory contained 137 PDFs. Four were exact copies and ten were additional editions of the same work. Grouping by file content, title, authors and publication identifiers gave 123 distinct works, including an erratum considered separately from the article it corrects. Eight additional papers, reports and technical notes were found elsewhere in the JOREK checkout. These included [Pamela et al. (2020)](https://doi.org/10.1063/5.0018208) on full magnetohydrodynamics. The remaining eight files were presentations, diagrams, machine reference material, a logo and a third-party manual. The separate catalogue contains 312 metadata entries. Works without a local full text fall outside this assessment.

**Table S1.** Each work appears once, according to the strongest specific evidence available for any calculation in that work. Several papers share simulations or initial conditions. The counts describe this collection and cannot estimate the prevalence of error in the wider literature.

| Evidence for the work | Publications directory | Additional works | Total |
|---|---:|---:|---:|
| Testable prediction | 46 | 0 | 46 |
| Conditional on missing information | 53 | 3 | 56 |
| Only specific exclusions | 15 | 1 | 16 |
| No specific link identified | 9 | 4 | 13 |
| **Total** | **123** | **8** | **131** |

## How to interpret an assessment

The [screening matrix](./publication_screen.csv) has one row for each of the 240 code records and a numbered column for each work in the bibliography. The study assessments give 318 comparisons covering 313 distinct combinations of work and error. Five combinations require separate entries for different calculations or mechanisms. Of these 318 comparisons, 59 identify a testable prediction, 132 are conditional and 127 exclude a particular mechanism. Thirteen further entries explain why no specific link was established. The comparisons involve 60 records, including all 20 classified as critical in the software review. In 15 works, 18 testable comparisons concern seven of these critical errors. A severity rating describes the consequences under the conditions that activate an error. It does not measure the effect in a paper.

- **Testable** means that the paper describes a relevant process and a specific prediction that could be compared after an isolated correction. The original software and inputs may still be necessary to establish that the error occurred.
- **Conditional** means that a material assumption, numerical method, program version or input is unknown. The evidence identifies what would resolve the uncertainty.
- **Excluded** means that an explicit condition rules out the stated mechanism for that calculation. It has no bearing on other potential errors in the work.
- **No specific link** includes theoretical derivations, results from other codes and articles with insufficient evidence to identify a relevant JOREK calculation.

The [full-text search](../scripts/screen_publications.py) used source identifiers, distinctive word pairs and groups of physical terms. The search covered all 3,480 PDF pages, of which 3,263 belong to research material including duplicate editions. Page ranking guided the reading of methods, equations and results. We checked the signs of the recombination terms against the typeset equations because text extraction can lose mathematical symbols. Of 31,440 combinations, 313 have specific assessments, 504 have a search match alone (**Text only**) and 30,623 lack either kind of evidence (blank). A search match alone does not establish exposure, and a blank cannot rule it out. An equation printed in a manuscript need not be identical to the one solved by its authors.

The two new deuterium recombination reports, PART-044 and PART-045, have undergone text matching only. The 318 reviewed comparisons still refer to the earlier 238 reports. Term weights depend on the full set of reports, so adding reports can change earlier text matches.

## Recombination and the momentum balance

Let $\rho$ denote ion mass density, $u$ the component of velocity along the magnetic field, and $I$ and $C$ the mass added per unit volume and time by ionization and removed by recombination. Consider a uniform plasma with no other forces. Assume that newly ionized atoms have negligible mean velocity and that recombining ions leave with velocity $u$. Mass and momentum conservation then give

$$
\frac{d\rho}{dt}=I-C,\qquad
\frac{d(\rho u)}{dt}=-Cu,\qquad
\rho\frac{du}{dt}=-Iu.
$$

The five equations in Table S2 give $(C-I)u$ on the right of the velocity balance after common geometric factors are removed. During pure recombination, this form holds $\rho u$ constant as $\rho$ decreases. A fall to half the initial density therefore doubles the remaining ion speed. The conserving balance leaves the speed unchanged. The example isolates the effect of the printed term. It neither predicts a twofold change in a discharge nor implies that ionization drag was counted twice.

**Table S2.** Published evidence for a positive recombination contribution to the velocity equation. The observables listed are possible tests of the term. The reported studies did not perform this correction.

| Study and device | Local PDF, page and equation | Observable |
|---|---|---|
| [Smith et al. (2020)](https://doi.org/10.1088/1741-4326/ab826a), MAST Upgrade | 32, p. 4, Eq. 4 | Particle flux to the divertor and recovery of contact with the target |
| [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620), COMPASS | 1, p. 2, Eq. 2 | Current profile at the plasma–wall interface |
| [Wieschollek et al. (2022)](https://doi.org/10.1063/5.0075473), deuterium injection | 103, p. 3, Eq. 7 | Time to rapid cooling at different magnetic island phases |
| [Hu et al. (2023)](https://doi.org/10.1063/5.0163120), HL-2A | 115, p. 3, Eq. 7 | Parallel contribution to particle transport in the core |
| [Liu et al. (2025)](https://doi.org/10.1088/1741-4326/adde70), EAST | 74, p. 4, Eq. 8 | Incident deuterium flux and erosion of tungsten |

The [corresponding source terms](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1740-L1744) contain a positive recombination contribution. The [separate issue in conservative momentum updates](../rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) depends on the formulation and software revision. The printed equations alone establish no such duplication. In particular, the assessment of Smith et al. concerns their parallel equation. The perpendicular equation has a different sign.

## Conditions that alter the interpretation

The most frequent testable comparisons concern [fragment ablation](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) in 13 works and [pressure-driven current](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) in 12. These categories overlap. Studies using the same injected material or plasma equilibrium do not provide independent estimates. The reported effect of changing fragment count cannot be identified with the effect of correcting the loss of material from an individual fragment.

The upper-divertor calculations of [Liu et al. (2025)](https://doi.org/10.1088/1741-4326/adde70) prescribe 1.2 MW of heating and a particle source of $9\times10^{21}$ s⁻¹. A [geometric error](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) can assign some of a nominal core source to field lines that connect two material surfaces above the upper X-point. The relevant comparison is the integral over each region separately. An edge source symmetric about the last closed magnetic surface is unchanged by reflection of its flux coordinate.

In [Kong et al. (2026)](https://doi.org/10.1088/1361-6587/ae72c7), the trace-neon calculation includes parallel motion, a common temperature and impurity mass. In [one implementation](../rmhd_core/RMHD-005_singleT_impurity_parallel_convection_rn0_typo.md), the heat transported along the magnetic field depends on the wrong density. Another compatible implementation uses the correct density. Any effect on the measured arrival of the injected material would be indirect, through changes in temperature, pressure and flow.

## Local calculations

**Table S3.** Comparison of the [JOREK implementation](https://github.com/iterorganization/JOREK/tree/963d5790afd65acc1ee8d770ae205dab9f04b2be) with the physical prescription at fixed plasma conditions. The values describe isolated terms. They do not measure changes in the original simulations.

| Physical quantity | JOREK | Physical prescription |
|---|---:|---:|
| Minimum heat flux as a fraction of its prescribed value, single temperature and zero normal flow | 0.394 | 1 |
| Deuterium ionization energy with both contributions active | 27.31 eV | 13.60 eV |
| Incident deuterium ion energy at electron temperature $T_e$ in eV | $8T_e$ | $5T_e$ |
| Probability of charge exchange in 0.5 μs at 10 eV in the mixture specified below | 58.57% | 35.64% |

For the single-temperature sheath model the calculated fraction of the specified minimum heat loss is $(11-20/3)/11=13/33$. This comparison holds the angle fixed. In [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620), changing the minimum angle for both heat and particle fluxes altered the local temperature by up to 25% ([Fig. S1](./publication_figures.md)). This comparison cannot isolate the effect of the heat flux condition.

The deuterium energy comparison uses 13.6 eV of atomic potential energy and a separate loss of 13.71 eV per ionization. The latter is the default value in the source examined. Both terms must be present for double counting. The [model used for the numerical test](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L11) lacks the runaway electron option required by [Bandaru et al. (2024)](https://doi.org/10.1063/5.0213962). Attributing the timing difference in the deuterium–neon benchmark to excess cooling would first require verifying both terms in the software used by the authors.

The incident ion energy in the sputtering calculation is $(2+3q)T_e$, where $q$ is charge in elementary units and $T_e$ is the electron temperature in eV. Substituting two for one raises the calculated energy by 60%. For the HL-3 simulations of [Z. Liang et al. (2026)](https://doi.org/10.1016/j.nme.2026.102206), a threshold in the carbon yield curve prevents a proportional inference about erosion.

The impurity fraction reported by [Y. C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) counts impurity ions, whereas the contribution to electron density depends on their charge states. The [earlier thesis, Fig. 4.10](https://pure.mpg.de/pubman/item/item_3628051_2/component/file_3628052/IPP%202025-01.pdf#page=34) places the peak radiation 6.8 cm above the magnetic X-point, as in the journal article. The thesis predates the point at which the [reviewed particle routine](https://github.com/iterorganization/JOREK/commit/b042e72ba980067991680d9ace399fd0acd06bfe) entered the available source history. The probability expression and atomic data used in the published simulation remain unverified.

The charge-exchange probability in Table S3 is $1-\exp(-K n\Delta t)$, where $K$ is the rate coefficient, $n$ is the density of collision partners and $\Delta t$ is the time interval. At 10 eV and an electron density of $10^{20}$ m⁻³, the [hydrogen atomic data](https://open.adas.ac.uk/element/detail/adf11/ccd96/ccd96_h.dat) give $K=1.76250\times10^{-14}$ m³ s⁻¹. Holding this coefficient fixed and using the deuterium ion density of $5\times10^{19}$ m⁻³ in place of the electron density for $n$ reduces the event probability by 23 percentage points. The expressions agree in pure deuterium.

## Energy and particle conservation in mixtures

Conserving the total energy or the number of nuclei can conceal errors in rates of transfer between populations. The following [calculations in mixed plasmas](../verification/mixed_species/README.md) illustrate why agreement in those totals gives limited information about local cooling.

- At a total mass density normalized to unity, neon mass fraction 0.8, normalized neutral deuterium density 0.028 and electron temperature 1.5 eV, the net deuterium ion source was +2.45 × 10¹⁹ m⁻³ s⁻¹ using normalized mass density in the atomic tables. Using the local electron density gave −1.23 × 10¹⁹ m⁻³ s⁻¹. The reference number density was 10²⁰ m⁻³. Both calculations conserve deuterium nuclei even though the balance changes from net ionization to net recombination. Fitted rates and tables evaluated at a fixed density showed no difference. Bandaru et al. (2024) do not specify whether they used density-dependent deuterium rates.
- At an electron temperature of 1 keV and ion temperature of 1.5 keV, treating all mass as deuterium inflated the calculated electron heating by 35.7% for equal deuterium and argon mass fractions. The comparison held the Coulomb logarithm fixed. The electrons still gained exactly the energy that the ions lost. The two formulations agree for pure deuterium and give zero transfer at equal temperatures. H. Zhang et al. (2025) omitted this exchange. Their 2026 study included it, but whether the simulation evolved the impurity mass is unclear.

## Evidence for errors classified as critical

**Table S4.** Number of comparisons by physical process and strength of evidence. A critical error can change the computed solution without interrupting the simulation. Each row concerns a specific part of the calculation, with a link to the corresponding analysis of the code. A single work can enter several rows, or more than one column if its simulations use different assumptions. A zero indicates that no such comparison was identified.

| Physical process or calculation | Testable | Conditional | Excluded |
|---|---:|---:|---:|
| [RMHD-002 · Ion momentum during recombination](../rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) | 5 | 4 | 6 |
| [CORE-001 · Density dependence of impurity radiation](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) | 5 | 11 | 9 |
| [SRC-005 · Location of heat and particle sources above the magnetic X-point](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) | 3 | 3 | 4 |
| [STEL-001 · Parallel kinetic energy in stellarators](../stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) | 2 | 0 | 5 |
| [RMHD-003 · Minimum heat flux at the wall](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) | 1 | 3 | 3 |
| [RMHD-007 · Energy lost to deuterium ionization](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) | 1 | 0 | 13 |
| [PART-043 · Collision partners for charge exchange](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) | 1 | 0 | 7 |
| [PART-026 · Relativistic particle trajectories and collisions](../particles_and_rng/PART-026_coupled_slot_overwrite_rel_pusher_uninit_bcast_oob_and_clogee.md) | 0 | 12 | 10 |
| [PART-028 · Particle collisions in moving plasmas](../particles_and_rng/PART-028_coupled_ics_ncs_exb_galilean_invariance_cx_cooling_and_enorm.md) | 0 | 6 | 1 |
| [RMHD-006 · Contribution of impurity charge to the pressure gradient](../rmhd_core/RMHD-006_singleT_impurity_pressure_gradient_factor2.md) | 0 | 6 | 2 |
| [RMHD-001 · Density dependence of heat exchange in a hydrogen plasma](../rmhd_core/RMHD-001_thermalization_missing_density.md) | 0 | 2 | 5 |
| [SOLV-009 · Distribution of equilibrium data among processors](../solvers_and_timestepping/SOLV-009_broadcast_phys_num_fprofile_fullmhd_split_altcs_rmp_and_live_data.md) | 0 | 2 | 0 |
| [RMHD-005 · Heat transported along the field by a mixture](../rmhd_core/RMHD-005_singleT_impurity_parallel_convection_rn0_typo.md) | 0 | 1 | 9 |
| [RMHD-039 · Density used for deuterium reaction rates](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | 0 | 1 | 13 |
| [FMHD-003 · Temperature response to changing plasma composition](../full_mhd/FMHD-003_model750_dTe0_corr_dT_zero_ne_jorek_and_frad_bg.md) | 0 | 1 | 1 |
| [FMHD-015 · Time integration of heat exchange](../full_mhd/FMHD-015_model750_pjac_ti_eion_default_uz0_explicit_thermalization_and_openbc.md) | 0 | 1 | 0 |
| [FMHD-022 · Transfer of heat between electrons and ions in mixtures](../full_mhd/FMHD-022_model750_impurity_thermalization.md) | 0 | 1 | 3 |
| [CORE-006 · Spatial variation in electrical resistivity](../core_physics/CORE-006_resistivity_overwrite_product_rule_and_fmhd_emf.md) | 0 | 0 | 4 |
| [FMHD-019 · Particle sources with neutral gas and impurities](../full_mhd/FMHD-019_model750_dual_neutral_impurity_source_duplication_pellet_loss_and_2t_friction.md) | 0 | 0 | 2 |
| [SRC-001 · Time dependence of gas injection in ASDEX Upgrade](../sources_and_injection/SRC-001_asdex_mgi_valve_exponential_formula.md) | 0 | 0 | 4 |
| [PART-044 · Deuterium balance during volume recombination](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md) | 0 | 0 | 0 |
| [PART-045 · Electrons from kinetic impurities in deuterium recombination](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md) | 0 | 0 | 0 |

## Which results could change?

**Table S5.** The 59 comparisons below cover 46 distinct works. The first column links to the numerical error. Each citation identifies a work with an observable that could be compared after an isolated correction. A study can appear in more than one row. The [study assessments](./publication_assessments.csv) describe the mechanism, cited pages and proposed comparison for each calculation. The examples in the main article illustrate the physical effects of these errors.

| Error in the calculation | Studies with a testable prediction |
|---|---|
| [RMHD-002](../rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) · Recombination falsely accelerates the remaining ions | [Artola 2021 (COMPASS)](https://doi.org/10.1088/1361-6587/abf620), [Liu 2025](https://doi.org/10.1088/1741-4326/adde70), [S.L. Hu 2023](https://doi.org/10.1063/5.0163120), [Smith 2020](https://doi.org/10.1088/1741-4326/ab826a), [Wieschollek 2022](https://doi.org/10.1063/5.0075473) |
| [RMHD-003](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) · The wall removes too little heat at grazing incidence | [Artola 2021 (COMPASS)](https://doi.org/10.1088/1361-6587/abf620) |
| [SRC-005](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) · Core heating can be applied outside the confined plasma | [Liu 2025](https://doi.org/10.1088/1741-4326/adde70), [Smith 2020](https://doi.org/10.1088/1741-4326/ab826a), [Xia 2025](https://doi.org/10.1088/1741-4326/adcacf) |
| [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) · A pellet fragment can release more atoms than it contains | [Bonfiglio 2026](https://doi.org/10.1088/1741-4326/ae2c09), [D. Hu 2023](https://doi.org/10.1088/1741-4326/acc8e9), [Hoelzl 2020](https://doi.org/10.1063/1.5133099), [Hu 2021](https://doi.org/10.1088/1741-4326/abcbcb), [Hu 2022](https://doi.org/10.1088/1741-4326/ac7b99), [Hu 2024](https://doi.org/10.1088/1741-4326/ad53e1), [Kong 2024](https://doi.org/10.1088/1741-4326/ad3b1c), [Kong 2026](https://doi.org/10.1088/1361-6587/ae72c7), [Lee 2024](https://doi.org/10.1088/1741-4326/ad6ea1), [Nardon 2020](https://doi.org/10.1088/1741-4326/abb749), [Tang 2025](https://doi.org/10.1088/1741-4326/adfce6), [Tang 2026](https://doi.org/10.1088/1741-4326/ae9966), [Wieschollek 2022](https://doi.org/10.1063/5.0075473) |
| [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) · The radiation table caps power at high electron density | [Bonfiglio 2026](https://doi.org/10.1088/1741-4326/ae2c09), [Hu 2021](https://doi.org/10.1088/1741-4326/abcbcb), [Kong 2024](https://doi.org/10.1088/1741-4326/ad3b1c), [Nardon 2021](https://doi.org/10.1088/1361-6587/ac234b), [Schwarz 2023](https://doi.org/10.1088/1361-6587/acc358) |
| [RMHD-007](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) · Deuterium ionization can consume energy twice | [Bandaru 2024](https://doi.org/10.1063/5.0213962) |
| [RMHD-021](../rmhd_core/RMHD-021_model600_viscous_heating_second_law_violation.md) · Transport of energy is counted as local viscous heating | [Bonfiglio 2026](https://doi.org/10.1088/1741-4326/ae2c09) |
| [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) · The pressure-driven current can have the wrong sign and distribution | [Cathey 2020](https://doi.org/10.1088/1741-4326/abbc87), [Cathey 2021](https://doi.org/10.1088/1361-6587/abf80b), [Cathey 2022](https://doi.org/10.1088/1361-6587/ac5b4b), [Cathey 2023](https://doi.org/10.1088/1741-4326/acc818), [Cathey 2024](https://doi.org/10.1088/1741-4326/ad5e97), Meier 2022 (PDF 136), [Meier 2023](https://doi.org/10.1088/1741-4326/acd5e2), [Mitterauer 2022](https://doi.org/10.1088/1742-6596/2397/1/012008), [Nyström 2026](https://doi.org/10.1063/5.0318152), [Rosenthal 2024](https://arxiv.org/abs/2408.04518), [Wieschollek 2022](https://doi.org/10.1063/5.0075473), [Z. Liang 2025](https://doi.org/10.1063/5.0238464) |
| [RMHD-004](../rmhd_core/RMHD-004_vpar_inertia_missing_Bpol2.md) · The flow equation omits part of the inertia | [Artola 2022](https://doi.org/10.1088/1741-4326/ac55ba), [Bonfiglio 2026](https://doi.org/10.1088/1741-4326/ae2c09), [Kong 2025](https://doi.org/10.1088/1741-4326/ad96ca), [S.L. Hu 2023](https://doi.org/10.1063/5.0163120) |
| [STEL-001](../stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) · The stellarator model loses a magnetic force along the flow | [Ramasamy 2024](https://doi.org/10.1088/1741-4326/ad56a1), [Ramasamy 2025](https://doi.org/10.1017/S0022377825100512) |
| [STEL-003](../stellarator/STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md) · The rotation drive can persist after the target is reached | [Ramasamy 2025](https://doi.org/10.1017/S0022377825100512) |
| [FMHD-005](../full_mhd/FMHD-005_parallel_viscosity_broken_ibp_rigid_rotation_braking.md) · Viscosity can brake a rigidly rotating plasma | [Bhole 2022](https://doi.org/10.1016/j.jcp.2022.111611), [Zhang 2025](https://doi.org/10.1088/1741-4326/adcfb4), [Zhang 2026](https://doi.org/10.1088/1741-4326/ae7613) |
| [PART-003](../particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) · The wall model treats deuterium as doubly charged | [Z. Liang 2026](https://doi.org/10.1016/j.nme.2026.102206) |
| [PART-043](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) · Charge exchange counts too many collision partners | [Y.C. Liang 2026](https://doi.org/10.1063/5.0326876) |
| [PART-027](../particles_and_rng/PART-027_wall_collision_double_alloc_octree_ub_diag_bin_and_initialiser_bugs.md) · The wall search can follow an undefined pointer | [Bergström 2024](https://doi.org/10.1088/1361-6587/ad5fb5) |
| [VAC-003](../fem_vacuum_and_diagnostics/VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) · Wall currents can use the wrong time step or coil current | [Artola 2021 (wall forces)](https://doi.org/10.1063/5.0037115), [Cipolletta 2024](https://doi.org/10.1088/1361-6587/ad728a), [Dvornova 2020](https://doi.org/10.1063/1.5126171), [Schwarz 2023](https://doi.org/10.1088/1361-6587/acc358), [Slotema 2024](https://arxiv.org/abs/2403.03226v1) |

[Numerical derivations](../verification/verify_all_derivations.py) · [Main article](./publication_impact_report.md) · [Supplementary figures](./publication_figures.md)
