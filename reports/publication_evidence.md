# Evidence for the assessment of published JOREK simulations

## Which works were assessed?

The [bibliography](./publication_bibliography.csv) identifies every research work in the local collection. The [study assessments](./publication_assessments.csv) record the relevant equations, simulation conditions, page numbers and implications for each result. The [file inventory](./publication_sources.csv) identifies the edition behind each citation by path, page count and file digest. Page numbers start at the first page of the indicated PDF, including any cover. When manuscript and journal titles differ, the inventory gives the local title for [Kim et al.](https://doi.org/10.21203/rs.3.rs-713840/v1), [Nardon et al.](https://arxiv.org/abs/2007.01567v1) and [Pamela et al.](https://arxiv.org/abs/2405.01355v1).

The publications directory contained 137 PDFs. Four were exact copies and ten were additional editions of the same work. Grouping by file content, title, authors and publication identifiers gave 123 distinct works, including an erratum considered separately from the article it corrects. Eight additional papers, reports and technical notes were found elsewhere in the JOREK checkout. These included [Pamela et al. (2020)](https://doi.org/10.1063/5.0018208) on full magnetohydrodynamics. The remaining eight files were presentations, diagrams, machine reference material, a logo and a third-party manual. The separate catalogue contains 312 metadata entries. Works without a local full text fall outside this assessment.

**Table S1.** Each work appears once, according to the strongest specific evidence available for any calculation in that work. Several papers share simulations or initial conditions. The counts describe this collection and cannot estimate the prevalence of error in the wider literature.

| Evidence for the work | Publications directory | Additional works | Total |
|---|---:|---:|---:|
| Testable prediction | 48 | 0 | 48 |
| Conditional on missing information | 52 | 3 | 55 |
| Only specific exclusions | 18 | 1 | 19 |
| No specific link identified | 5 | 4 | 9 |
| **Total** | **123** | **8** | **131** |

## How to interpret an assessment

The [screening matrix](./publication_screen.csv) has one row for each of the 249 code records and a numbered column for each work in the bibliography. The study assessments give 535 comparisons covering 528 distinct combinations of work and error. Seven combinations have two entries for different calculations or mechanisms. Of these comparisons, 62 identify a testable prediction, 141 are conditional and 332 exclude a particular mechanism. Nine further entries explain why no specific link was established. The comparisons involve 67 records, including the 27 critical records in the 245-record review. RMHD-040, PART-050, PART-051 and SRC-008 have only been screened for text matches. Study-level comparisons are pending. In 17 works, 21 testable comparisons concern nine of these critical errors. A severity rating describes the consequences under the conditions that activate an error. It does not measure the effect in a paper.

- **Testable** means that the paper describes a relevant process and a specific prediction that could be compared after an isolated correction. The original software and inputs may still be necessary to establish that the error occurred.
- **Conditional** means that a material assumption, numerical method, program version or input is unknown. The evidence identifies what would resolve the uncertainty.
- **Excluded** means that an explicit condition rules out the stated mechanism for that calculation. It has no bearing on other potential errors in the work.
- **No specific link** includes theoretical derivations, results from other codes and articles with insufficient evidence to identify a relevant JOREK calculation.

The [full-text search](../scripts/screen_publications.py) used source identifiers, distinctive word pairs and groups of physical terms. The search covered all 3,480 PDF pages, of which 3,263 belong to research material including duplicate editions. Page ranking guided the reading of methods, equations and results. We checked the signs of the recombination terms against the typeset equations because text extraction can lose mathematical symbols. Of 32,619 combinations, 528 have specific assessments, 566 have a search match alone (**Text only**) and 31,525 lack either kind of evidence (blank). A search match alone does not establish exposure, and a blank cannot rule it out. An equation printed in a manuscript need not be identical to the one solved by its authors.

For [PART-044](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md) and [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md) we reviewed all 30 text matches across 19 works. We checked both mechanisms for each work and also examined six works with explicit descriptions of neutral modeling (32, 33, 49, 56, 101 and 103). These 50 pairs give 51 comparisons because the stationary and transient calculations of [Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) require different checks. One comparison is testable, four depend on missing information and 46 exclude the stated mechanism. The same paper already had a testable charge-exchange comparison, so that review did not increase the number of works with a testable prediction.

For [PART-046](../particles_and_rng/PART-046_kinetic_2t_temperature_correction.md) and [PART-047](../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) we read all 21 search matches across 17 works. We added the 12 remaining works from the recombination review and checked both mechanisms for each of the resulting 29 works. Of 58 comparisons, 55 exclude the specific process, one depends on the fluid integrator and two identify the same test in an article and a thesis. The latter count as two works in Table S1 and one physical benchmark. The scope is the measured kinetic hydrogen reaction path. The review does not extrapolate its rates to impurity particles.

We checked all 44 search matches across 36 works for PART-048, PART-049 and SRC-007. The two particle reviews cover the same 34 works, combining the 29 above with works 35, 39, 58, 67 and 71. The shard review covers 39 works, including the 28 matches, five additional works from the SRC-003 review and six related studies (10, 33, 46, 70, 90 and 112). We separated Figures 60 and 61 of work 26. Altogether 107 pairs across 58 works yielded 108 comparisons. Four remain conditional and 104 exclude the specified mechanism. None establishes a new testable prediction. Four works previously without a specific link now have a comparison (23, 35, 67 and 75). Repeating the full search also identified one additional text match for PART-044 in work 42. Its classification remains text only.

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

## Deuterium recombination in the X-point radiator

**Stationary plasma at 50 ms.** [Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) model deuterium neutrals and nitrogen kinetically. In [Figures S51–S52](./publication_figures.md) the cold, recombining region above the X-point contains nitrogen ions. The authors report $n_e\approx 3\times10^{20}$ m⁻³, $T_e$ around 1–2 eV and $n_{\rm imp}/n_e$ around 10–15% in the core. The last ratio counts ions. Each ion with charge state $Z$ contributes $Z$ electrons. Let $q=\sum_Z Z n_{\rm N,Z}$ be the density of these electrons and $n_D=n_e-q$ the deuterium ion density. A neutral atom contributes zero to $q$.

For [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md), compare the initial sources at the same physical state. The coefficient $A$ is the hydrogen recombination coefficient from OPEN-ADAS. The ratio separates the change in the number of partners from the change in the coefficient.

$$
\frac{R_{\rm code}}{R_{\rm mix}}
=\frac{n_D^2 A(n_D,T_e)}{n_D n_e A(n_e,T_e)}
=\left(1-\frac{q}{n_e}\right)\frac{A(n_D,T_e)}{A(n_e,T_e)} .
$$

**Table S3a.** Local sensitivity at $n_e=3\times10^{20}$ m⁻³ and $T_e=1.7$ eV, with one receiving group and density above the smoothing threshold. The [compiled 1T and 2T checks](../verification/kinetic_recombination/README.md) give the same numbers. The rows use prescribed charge fractions. The nitrogen examples assume mean charges of one or two. No row reconstructs a published cell or bounds the effect on a discharge.

| Nitrogen ions / electrons | Mean charge | $q/n_e$ | Code rate (10²² m⁻³ s⁻¹) | Mixed rate (10²² m⁻³ s⁻¹) | Shortfall | Code loss (kW m⁻³) | Mixed loss (kW m⁻³) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | – | 0 | 7.319 | 7.319 | 0% | −10.304 | −10.304 |
| 10% | 1 | 10% | 5.759 | 6.587 | 12.56% | −7.421 | −9.273 |
| 15% | 1 | 15% | 5.057 | 6.221 | 18.70% | −6.187 | −8.758 |
| 10% | 2 | 20% | 4.406 | 5.855 | 24.75% | −5.085 | −8.243 |
| 15% | 2 | 30% | 3.252 | 5.123 | 36.52% | −3.255 | −7.213 |

The loss columns give only the deuterium continuum contribution after the implemented ionization-energy subtraction. Negative values mean that this term adds energy to the pressure equation. The sign stays the same across this table. The [separate coupled example](../verification/kinetic_recombination/coupled.md) at $n_e=10^{20}$ m⁻³ and $q/n_e=0.5$ gave opposite signs at 1.7 eV and a 55.31% rate shortfall at 2 eV. Transferring either result to the published profiles would require the original local states and source routines.

**What to recompute.** Recover the code revision, input, atomic data and restart including the ionized nitrogen populations. The authors give data access conditions on PDF page 14. At 50 ms reconstruct the charge field at the reaction quadrature points and check the time level used before and after the particle push. Compare the rate in Figure 8(b) and the volume integral of the deuterium continuum term using the same projected charge on both sides. Hold charge exchange ([PART-043](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md)), nitrogen radiation, gas sources and all other terms fixed for this comparison. Only then repeat the evolution to test changes in temperature, neutral supply and radiator height.

**Colder branch.** After a fivefold increase in seeding, Figure 10 shows a cold region near the inner midplane at 61 ms and another above the X-point at 64 ms. [Figure S53](./publication_figures.md) follows the vertical cut above the X-point. The paper disables recombination below 0.2 eV (PDF p. 6). In the [reviewed routine](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L358-L385), 0.2 eV limits table interpolation but the reaction rate is zero below 1 eV. Recover the original implementation and keep its cutoff fixed when changing the electron density. Otherwise the change in active volume can obscure the effect of [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md). The stationary and transient calculations therefore have separate assessments.

## When can kinetic births change the particle inventory?

For [PART-044](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md), compare the weight of all deuterium neutrals created by volume recombination with the ion loss integrated at the same time level. Exclude puffing and wall recycling. Record how much of the ion loss occurs below the density threshold and how many groups receive that source. Deuterium and nitrogen are distinct species. A low neutral density in Figure 9(c) gives no measure of how often the *ion* density lies below the threshold.

In the [coupled 1T and 2T tests](../verification/kinetic_recombination/coupled.md) at 2 eV, a uniform ion density of $10^{16}$ m⁻³ and threshold of $10^{17}$ m⁻³ gave 33.948 neutral births per ion lost, at both 0.5 and 0.25 μs. Lowering the threshold alone returned the ratio to unity within $2\times10^{-8}$. Two receiving groups doubled the neutral gain at high density. Neither the ASDEX Upgrade paper nor the ITER benchmark establishes these conditions. Check the original group settings and compare the two integrated sources before interpreting a change in the neutral inventory or divertor heat loads.

**Source history.** The ITER PFPO-1 benchmark in [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) (Figure 7) and Korving's thesis (PDF 137, Figure 3.7) is one impurity-free calculation reported twice. It excludes [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md). For [PART-044](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md), first identify the original implementation. In a June 2024 snapshot, both the [model307 ion sink](https://github.com/iterorganization/JOREK/blob/e95d3b1c440180a8b594f9eaae251a0061209528/models/model307/mod_elt_matrix_fft.f90#L953-L956) and the [birth integral](https://github.com/iterorganization/JOREK/blob/e95d3b1c440180a8b594f9eaae251a0061209528/particles/diagnostics/mod_integrate_recomb.f90#L199-L213) used the smoothed density squared. The [model600 coupling change](https://github.com/iterorganization/JOREK/commit/4e732b6e3ddf5532d95d49145cfaa2c801ed62b0) dates from April 2025. Neither snapshot establishes the source used by the authors. If a number imbalance is found, repeat [Figure S54](./publication_figures.md) at the same puffing rates with and without drifts. Agreement of total power alone cannot verify conservation of deuterium nuclei.

The [2024 review](https://doi.org/10.1088/1741-4326/ad5a21) and [2026 review](https://doi.org/10.1088/1741-4326/ae6790) summarize the ITER and ASDEX Upgrade calculations. We count the original studies. Chapter 6 of Korving's thesis (PDF pp. 192, 197, 215) also discusses impurity electrons in an [earlier ASDEX Upgrade study by van Tongeren](https://research.tue.nl/p/en/studenttheses/simulating-the-dynamics-of-deuterium-and-impurity-puffing-in-a-to). That separate study falls outside the local collection. Its discussion gives no charge-state distribution for the 2026 run.

## How much of the ionization pulse reaches the plasma?

**One ITER benchmark reported twice.** [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) use a single plasma temperature, kinetic neutrals and Gears time integration (PDF 105, pp. 6–7 and 10–11). The same study appears in Korving’s thesis (PDF 137, pp. 77, 80–81 and 89–91). [Figure S55](./publication_figures.md) shows the transient in article Figure 12 and thesis Figure 3.12. During the first 5 ms of fueling, upstream density rises from about 1 to 1.5 × 10¹⁹ m⁻³ as divertor power falls by about 8.3 MW. Both axes can change. Compare power and density separately at equal times before comparing power at equal density.

**Use actual marker weights.** The article’s equations 26–27 (PDF p. 7) and the thesis equations 3.26–3.27 (PDF p. 81) interchange the retained and ionized fractions of a marker. The paper assigns the retained fraction $P_{\rm ion}$ and the thesis assigns $1-P_{\rm ion}$. Record the realized weight lost to ionization directly and independently integrate the projected source. These printed equations alone cannot establish what ran.

**A fixed-step test for PART-047.** Let $Q_n$ be the number of atoms ionized during interval $n$ and $D_n$ the increment in the plasma ion inventory from that exchange alone. In a closed calculation at constant fluid interval $h$, the [Gears update](../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) gives

$$
3D_n-D_{n-1}=2Q_n,\qquad
\sum_{n=1}^{N}(D_n-Q_n)=\frac{D_0-D_N}{2}.
$$

With zero initial history a sudden source gives $D_1=2Q_1/3$. When the increment returns to its starting value, the cumulative discrepancy vanishes. For a linearly varying transfer, after the initial transient the increment trails by half an interval. This is a property of the isolated mass transfer. It is not a predicted delay in divertor power. In an open plasma, separate other density sources, recombination and surface fluxes with the same discrete time operator before comparing $D_n$ and $Q_n$.

**Time resolution matters.** Article Figure 12 gives 0.2246 ms for 100 steps, consistent with the 2.246 μs step reported for Figure 6. Figure 13 reports 0.8984 ms for 4,000 steps, implying 0.2246 μs (PDF 105, pp. 11, 15–16). The thesis repeats both spacings on pp. 99 and 101. This discrepancy calls for the accepted step log. It does not establish a change of step during the transient. At 2.246 μs a half interval is 1.123 μs and the plotted samples are 224.6 μs apart.

In the [fixed-step experiment](../verification/kinetic_gears/fixed_step.md) the first active step ionizes 99.08% of a deuterium pulse, but the original fluid update gains 66.05% of the pulse. The difference falls below one part per million by the 100th interval. The Euler and source-history controls recover the realized loss at the first step. The separate variable-step examples giving 67.5% and 146.67% describe an isolated pulse followed by a tenfold reduction or a doubling of the fluid interval. Neither schedule is established for these papers.

**What existed at the time?** In an April 2022 snapshot, the particle example [converts marker loss into mass](https://github.com/iterorganization/JOREK/blob/46fe469c3958db8504179ba2b01af6db17b6e4cc/particles/examples/sep_puff.f90#L764-L790) and [divides the accumulated transfer by the interval](https://github.com/iterorganization/JOREK/blob/46fe469c3958db8504179ba2b01af6db17b6e4cc/particles/examples/sep_puff.f90#L818-L823). The [model307 density equation](https://github.com/iterorganization/JOREK/blob/46fe469c3958db8504179ba2b01af6db17b6e4cc/models/model307/mod_elt_matrix_fft.f90#L868-L883) combines the current source with a previous increment and [a modified mass matrix](https://github.com/iterorganization/JOREK/blob/46fe469c3958db8504179ba2b01af6db17b6e4cc/models/model307/mod_elt_matrix_fft.f90#L1343-L1345). The [Gears coefficient](https://github.com/iterorganization/JOREK/blob/46fe469c3958db8504179ba2b01af6db17b6e4cc/models/update_time_evol_params.f90#L14-L16) is one half. This example [switches off puffing and ionization](https://github.com/iterorganization/JOREK/blob/46fe469c3958db8504179ba2b01af6db17b6e4cc/particles/examples/sep_puff.f90#L167-L173). The numerical mechanism existed before publication, but this example cannot identify the run configuration. Recover the actual revision, input and step history before estimating an effect.

**A conditional test for ASDEX Upgrade.** [Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) introduce kinetic deuterium at 4.4 ms and ramp fueling over 2 ms (PDF 108, pp. 3–4, Figure 2). Section VII gives 2 μs MHD, 20 ns kinetic and 0.4 ns collision intervals. These describe different processes. The fluid integrator is unspecified. A [December 2025 particle source](https://github.com/iterorganization/JOREK/blob/3e1355ce8b4ff342901068ed92163086a7e56c07/particles/mod_particle_evolution.f90#L94-L99) and [fluid equation](https://github.com/iterorganization/JOREK/blob/3e1355ce8b4ff342901068ed92163086a7e56c07/models/model600/mod_elt_matrix_fft.f90#L1511-L1522) already contain the relevant terms. If the run used Gears, test the ramp first, then compare the vertical ionization profiles in Figures 9(e) and 11(e) following increased and reduced nitrogen seeding. A local change of the peak alone cannot diagnose a global particle imbalance.

## Why the temperature result does not transfer to these runs

For [PART-046](../particles_and_rng/PART-046_kinetic_2t_temperature_correction.md) three conditions must coincide. The calculation must evolve two plasma temperatures, use the affected kinetic lookup and sample the temperature correction while reactions remain active. The ITER study used two temperatures in SOLPS-ITER and one in JOREK (PDF 105, p. 10). The ASDEX Upgrade study used one temperature in JOREK (PDF 108, p. 3), including in the cold region. The [EAST study](https://doi.org/10.1088/1741-4326/adde70) used two temperatures, but its deuterium population was fluid and its kinetic population was tungsten (PDF 74, pp. 4–5). Assessing tungsten rates would require a separate calculation.

The [15 June 2026 change](https://github.com/iterorganization/JOREK/commit/8b1f883b18ed93d0eaef7bcabbe66f542d213f87) replaced an explicit particle temperature floor with the correction studied here. It postdates all three papers. The [43.70% increase in ion production](../verification/kinetic_recombination/temperature.md) is a controlled comparison at 10 eV. It gives no correction factor for these studies.

## Can a restart change the nitrogen seeding scan?

**The branch at 50 ms.** [Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) introduce kinetic deuterium before nitrogen (PDF 108, pp. 3–4). Starting that phase cannot discard a prior nitrogen projection. The situation differs at 50 ms. Sections V and VI use the stationary plasma as a reference and increase the nitrogen source fivefold or set it to zero (pp. 6–11). The plasma already contains nitrogen ions even when the new source is zero. [Hoelzl et al. (2026)](https://doi.org/10.1088/1741-4326/ae6790) summarize this experiment (PDF 67, pp. 5, 13). The two conditional entries concern the same calculation.

**What is missing.** [PART-048](../particles_and_rng/PART-048_kinetic_restart_impurity_charge.md) requires a paired restart, a particle routine using projected impurity charge and overlap with reacting neutrals. The [charge correction](https://github.com/iterorganization/JOREK/commit/b042e72ba980067991680d9ace399fd0acd06bfe) appears in February 2025. By [March 2025](https://github.com/iterorganization/JOREK/tree/28b01c20f3d07a6c87f3b4919abb3fd67aa2dcad/particles) the driver could start particle evolution with a new, empty projection. The paper gives neither the revision nor the checkpoint procedure. A continuous change of seeding avoids this restart error. The core impurity ion fraction of 10–15% in Figure 7 cannot determine the ratio of impurity charge to deuterium ions where ionization peaks in the mantle, 7.5 cm above the X-point (p. 7).

**Test at the split.** Recover the two files and compare the prior charge projection with the field interpolated at the first push. For each seeding history, run a continuous control, an ordinary restart and a restart restoring just the saved charge. Match the clock, particle realization and source history. Compare integrated deuterium ionization, line emission and surviving neutral weight during the first interval. Then compare the height and amplitude of the ionization peak at 58, 61 and 64 ms in Figure 9(e) and at 75, 84 and 91 ms in Figure 11(e). The 50 ms reference predates this split. The later samples are too widely spaced to identify or rule out an initial transient.

In [controlled runs](../verification/kinetic_recombination/restart_charge.md) at 10 eV, impurity charge densities of 0.1 and 1 times the initial deuterium ion density reduced first-interval ionization on restart by 8.94% and 47.44% relative to continuous evolution. Restoring the charge removed the difference. In a separate later split at ratio one, the cumulative deficit over five intervals was 2.56% in 1T and 2.57% in 2T. The missing field acts for one interval. Changed marker weights can persist longer. The test gives no correction factor for the published profiles or for impurity charge-state kinetics.

## Where can a wall crossing change the particle loss?

[PART-049](../particles_and_rng/PART-049_kinetic_pump_crossing.md) needs different wall actions on opposite sides of a polygon boundary. The calculated contact and the endpoint beyond the wall must select different actions. In a [controlled packet](../verification/kinetic_pump/README.md) with 70% retention at the pump and full reflection elsewhere, the error in the fraction removed was either −30 or +30 percentage points. Using the contact recovered the correct loss in both directions. The net exhaust error depends on the weights of crossings in each direction and can cancel.

- [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) describe removal of diffusing neutrals at the private-region boundary (PDF 105, pp. 6–8). The article and the corresponding thesis chapter (PDF 137, pp. 79, 83–84) predate the [local particle pump](https://github.com/iterorganization/JOREK/commit/d7f1698c3f6fa5d81804c54d1cde0fb08042faeb) of October 2025.
- The ASDEX Upgrade study explicitly omits pumping (PDF 108, pp. 3–4, 14). Its blue quadrilaterals mark gas inlets. Changing deuterium albedo from 100% to 98% between phases creates no spatial boundary.
- The [wall routine](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1309-L1320) also selects actions for returning ions. [Z. Liang et al. (2026)](https://doi.org/10.1016/j.nme.2026.102206) model carbon self-sputtering in HL-3 (PDF 81, pp. 2–3, 5–6). The authors find that self-sputtering contributes little to the total carbon density in this case. This makes the shared wall routine a lower priority for a repeat calculation. A yield varying with impact energy alone does not activate the polygon test. Check the original code and the `only_in_polygon` setting. If active, recompute the action at each saved contact and compare the self-sputtered contribution to Figure 7 at 2 ms. The deuterium packet gives no estimate of a carbon yield.

## Did the shattered pellet initializer change the species inventory?

[SRC-007](../sources_and_injection/SRC-007_spi_impurity_shard_count.md) requires one injector to allocate separate pure shards by volume. The [integer conversion](https://github.com/iterorganization/JOREK/commit/2feb4395b6ee84bf87b543a3cdb4a6ead3138c27) appears in October 2018. The [April 2019 change](https://github.com/iterorganization/JOREK/commit/3aa2f45eb8ceee5f601f4b27caeffc0f7f2f302d) distinguishes mixed neon from separate fragments. At the audited revision, separate argon and deuterium shards and separate neon and deuterium shards outside the Parks branch use the count. A file listing only radii still permits this assignment. A plume with fixed species bypasses it. A genuinely fractional target truncated to an integer does not demonstrate roundoff.

**A conditional test for JET.** [Stein-Lubrano et al. (2024)](https://doi.org/10.1088/1741-4326/ad1d10) give 2.46 × 10²² Ne atoms and 5.74 × 10²¹ D atoms in a neon core and deuterium shell for pulses 95709 and 95711 (PDF 45, Table 1, p. 5). Section 7 changes the simulated shard count from 111 to 32 along with the velocity distribution. It does not specify how each shard received its species. Treating the printed inventories as exact gives a 30 to 7 atom ratio. At equal solid number densities, 111 × 30/37 is exactly 90.

**Table S3b.** [Compiled initialization results](../verification/spi_shard_count/jet_probe.csv) for the printed inventories. The [probe](../verification/spi_shard_count/jet_probe.py) sets equal radii. Densities are in 10²⁸ atoms per cubic metre. The last two columns count shards containing any neon. The control rounds only within floating-point tolerance of an integer.

| Assignment | Shards | Ne and D densities | Computed volume target | Original | Control |
|---|---:|---|---:|---:|---:|
| Separate, default densities | 111 | 5.985 and 5.958 | 89.9229 | 89 | 89 |
| Separate, equal densities | 111 | 5.958 and 5.958 | 89.999999999999986 | 89 | 90 |
| Separate, equal densities | 111 | 6 and 6 | 90 | 90 | 90 |
| Separate, equal densities | 32 | 5.958 and 5.958 | 25.9459 | 25 | 25 |
| Mixed within each fragment | 111 | 5.958 and 5.958 | Unused | 111 | 111 |

Only the second row loses a shard through roundoff. Neon falls by 1.11% and deuterium rises by 4.76% for those equal radii. The paper used a size distribution, and the printed experimental inventories may differ from the actual inputs. Recover the four initial plumes or the full-precision injector quantities, solid densities, ablation option, radii and species labels. Compare both realized atom totals before ablation. If the count changes, hold each plume's velocities and size distribution fixed while comparing the synthetic brightness fits and radiated power in Figures 27 and 28 (p. 19). Experimental signals remain independent of this calculation.

**Why similar plots were excluded.** [Bonfiglio et al. (2026)](https://doi.org/10.1088/1741-4326/ae2c09) include pulse 95711 and use 32 fragments with the same composition in each (PDF 69, pp. 5, 12, 16, 29). This rules out the count for the later simulations. Sharing a discharge does not establish how the earlier plumes were initialized. In the ITER review by [Hoelzl et al. (2021)](https://doi.org/10.1088/1741-4326/abf99f), Figure 61 reproduces all eight traces and sampling times in [Hu et al., Figure 18(c,d)](https://arxiv.org/pdf/2009.02856#page=27). The review differs in its fuel label and cites a different benchmark (PDF 26, pp. 53, 55, 65). The original study specifies mixed Parks fragments for those ITER calculations (PDF 28, pp. 11–12, 25–27). Its discussion of separate argon shards concerns a different option.

## Energy and particle conservation in mixtures

Conserving the total energy or the number of nuclei can conceal errors in rates of transfer between populations. The following [calculations in mixed plasmas](../verification/mixed_species/README.md) illustrate why agreement in those totals gives limited information about local cooling.

- At a total mass density normalized to unity, neon mass fraction 0.8, normalized neutral deuterium density 0.028 and electron temperature 1.5 eV, the net deuterium ion source was +2.45 × 10¹⁹ m⁻³ s⁻¹ using normalized mass density in the atomic tables. Using the local electron density gave −1.23 × 10¹⁹ m⁻³ s⁻¹. The reference number density was 10²⁰ m⁻³. Both calculations conserve deuterium nuclei even though the balance changes from net ionization to net recombination. Fitted rates and tables evaluated at a fixed density showed no difference. Bandaru et al. (2024) do not specify whether they used density-dependent deuterium rates.
- At an electron temperature of 1 keV and ion temperature of 1.5 keV, treating all mass as deuterium inflated the calculated electron heating by 35.7% for equal deuterium and argon mass fractions. The comparison held the Coulomb logarithm fixed. The electrons still gained exactly the energy that the ions lost. The two formulations agree for pure deuterium and give zero transfer at equal temperatures. H. Zhang et al. (2025) omitted this exchange. Their 2026 study included it, but whether the simulation evolved the impurity mass is unclear.

## Evidence for errors classified as critical

**Table S4.** Number of comparisons by physical process and strength of evidence. A critical error can change the computed solution without interrupting the simulation. Each row concerns a specific part of the calculation, with a link to the corresponding analysis of the code. A single work can enter several rows, or more than one column if its simulations use different assumptions. Zeros for the last four rows mark pending review. Elsewhere a zero means that no such comparison was identified.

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
| [PART-044 · Deuterium balance during volume recombination](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md) | 0 | 3 | 22 |
| [PART-045 · Electrons from kinetic impurities in deuterium recombination](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md) | 1 | 1 | 24 |
| [PART-046 · Temperature used for kinetic neutral reactions in 2T](../particles_and_rng/PART-046_kinetic_2t_temperature_correction.md) | 0 | 0 | 29 |
| [PART-047 · Gears time integration of kinetic ionisation](../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) | 2 | 1 | 26 |
| [PART-048 · Impurity electrons in kinetic reactions after restart](../particles_and_rng/PART-048_kinetic_restart_impurity_charge.md) | 0 | 2 | 32 |
| [PART-049 · Pump selection at the kinetic wall contact](../particles_and_rng/PART-049_kinetic_pump_crossing.md) | 0 | 1 | 33 |
| [SRC-007 · Species counts for shattered pellet injection](../sources_and_injection/SRC-007_spi_impurity_shard_count.md) | 0 | 1 | 39 |
| [RMHD-040 · Pressure balance during cold fueling](../rmhd_core/RMHD-040_model600_pressure_time_update.md) | 0 | 0 | 0 |
| [PART-050 · Line emission during kinetic ionisation](../particles_and_rng/PART-050_neutral_line_radiation.md) | 0 | 0 | 0 |
| [PART-051 · Boundary conditions for wall recycling](../particles_and_rng/PART-051_kinetic_wall_boundary_faces.md) | 0 | 0 | 0 |
| [SRC-008 · Species inventories with unequal shard radii](../sources_and_injection/SRC-008_spi_shard_size_inventory.md) | 0 | 0 | 0 |

## Which results could change?

**Table S5.** The 62 comparisons below cover 48 distinct works. The first column links to the numerical error. Each citation identifies a work with an observable that could be compared after an isolated correction. A study can appear in more than one row. The [study assessments](./publication_assessments.csv) describe the mechanism, cited pages and proposed comparison for each calculation. The examples in the main article illustrate the physical effects of these errors.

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
| [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md) · Recombination omits electrons supplied by nitrogen | [Y.C. Liang 2026](https://doi.org/10.1063/5.0326876) |
| [PART-047](../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) · The fluid ion gain can lag the loss of neutral atoms | [Korving 2023](https://doi.org/10.1063/5.0135318), Korving 2024 (PDF 137) |
| [PART-043](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) · Charge exchange counts too many collision partners | [Y.C. Liang 2026](https://doi.org/10.1063/5.0326876) |
| [PART-027](../particles_and_rng/PART-027_wall_collision_double_alloc_octree_ub_diag_bin_and_initialiser_bugs.md) · The wall search can follow an undefined pointer | [Bergström 2024](https://doi.org/10.1088/1361-6587/ad5fb5) |
| [VAC-003](../fem_vacuum_and_diagnostics/VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) · Wall currents can use the wrong time step or coil current | [Artola 2021 (wall forces)](https://doi.org/10.1063/5.0037115), [Cipolletta 2024](https://doi.org/10.1088/1361-6587/ad728a), [Dvornova 2020](https://doi.org/10.1063/1.5126171), [Schwarz 2023](https://doi.org/10.1088/1361-6587/acc358), [Slotema 2024](https://arxiv.org/abs/2403.03226v1) |

[Numerical derivations](../verification/verify_all_derivations.py) · [Main article](./publication_impact_report.md) · [Supplementary figures](./publication_figures.md)
