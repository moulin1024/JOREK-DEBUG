# How numerical errors could affect published JOREK simulations of fusion plasmas

## Abstract

Magnetic fusion experiments confine a hot gas of ions and electrons called a plasma. JOREK simulates how this conducting fluid interacts with magnetic fields, neutral atoms and the surrounding vessel. Researchers use these simulations to predict when the plasma becomes unstable and how much heat and material reach the wall. We examined 131 distinct works for evidence that errors in JOREK could affect such predictions. Five papers contain a term that accelerates the remaining ions as other ions recombine with electrons. This acceleration conflicts with momentum conservation if the departing atoms carry the mean ion velocity. Its magnitude in the original simulations remains unknown.

## Scope and methods

We examined every PDF in the local JOREK publication collection and searched the software documentation for additional research. After grouping duplicate files and alternative editions, the collection contained 123 works and the documentation supplied eight more. The material includes research articles, theses, an erratum and technical reports. Some studies use the same simulations.

We searched the full texts for physical processes and implementation details associated with 238 errors documented in [one version of JOREK](https://github.com/iterorganization/JOREK/tree/963d5790afd65acc1ee8d770ae205dab9f04b2be). For each work, we compared the reported equations and assumptions with the conditions required for the error. In 46 works, a specific correction could be tested against a reported prediction. In 56 others, a model choice or setting remains uncertain. In 16 works we could only exclude specific mechanisms, and in 13 we found no specific link. We did not repeat the simulations.

## Momentum lost when ions recombine

When an ion captures an electron, the newly formed neutral atom carries away the ion’s momentum. If recombining ions have the mean velocity of the plasma, removing them reduces its mass and momentum in the same proportion. Recombination alone should then leave the speed of the remaining ions unchanged.

In five papers the velocity equation includes a positive contribution from recombination along the magnetic field. In a uniform plasma with no other forces or reactions, the [printed term](../rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) would double the speed if half the ions recombined. This limiting example illustrates the sign of the error. It gives no estimate of the velocity change in a particular experiment.

The distinction matters for the particle flux reaching a material surface in [Smith et al. (2020)](https://doi.org/10.1088/1741-4326/ab826a), the current entering the wall in [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620) and tungsten erosion in [Liu et al. (2025)](https://doi.org/10.1088/1741-4326/adde70). In simulations of rapid cooling, [Wieschollek et al. (2022)](https://doi.org/10.1063/5.0075473) and [Hu et al. (2023)](https://doi.org/10.1063/5.0163120) report the same term. Its influence on the cooling time and particle transport depends on how much of the plasma recombines while it is moving.

## Material deposition and cooling

One way to cool a plasma rapidly is to inject a frozen pellet that breaks into many fragments. As each fragment heats and loses material, the number of atoms added to the plasma should equal the number lost from the solid. In the [fragment calculation](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) we examined, a time step can release more atoms than remain in a fragment. A smaller fragment is particularly vulnerable when it disappears within a single step.

[Tang et al. (2026)](https://doi.org/10.1088/1741-4326/ae9966) compared injections of 53 and 1,105 fragments at the same neon fraction of 0.12%. An excess source in the final stages of ablation could differ between these populations. A comparison that conserves the solid inventory of each fragment would separate this effect from the physical effect of fragmentation. Only part of the released gas stays in the plasma, so an error in the number released need not produce the same change in the amount retained.

The cooling rate also depends on how impurities radiate. In [Kong et al. (2024)](https://doi.org/10.1088/1741-4326/ad3b1c), the model uses prescribed impurity densities and assumes that charge states adjust immediately to local conditions. The [radiation calculation](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) in the version examined stops increasing with electron density above 10²¹ electrons per cubic metre at fixed temperature and impurity density. Its effect depends on whether the emitting plasma reached this density. The Tang comparison follows the changing charge states of injected neon and omits background impurities, so this particular limit does not explain its radiation results.

## Stability and the onset of plasma motion

Pressure gradients can drive an electric current within a confined plasma. The distribution of this current influences the pressure at which an instability develops. [Nyström et al. (2026)](https://doi.org/10.1063/5.0318152) compared stability as the edge density and temperature increased. The [current calculation](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) can redistribute current around a magnetic surface even if its average agrees with the prescribed value. Whether this redistribution shifts the critical pressure cannot be inferred from the average current alone.

The role of flow also varies within a single study. In simulations of the W7-AS stellarator, a fusion device with a three-dimensional magnetic field, [Ramasamy et al. (2024)](https://doi.org/10.1088/1741-4326/ad56a1) omitted flow along the field in one benchmark and retained it in others. An error in the [squared parallel speed](../stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) vanishes in the first case. It could alter the pressure reached as an instability grows in the others.

## Implications for published conclusions

The strongest finding concerns a term present in the published equations themselves. Whether the software used in those studies evaluated the same term remains uncertain. Establishing a change in a published prediction requires reproducing the original calculation, correcting one term and comparing the shift with uncertainty from numerical resolution and particle sampling. No change to a published conclusion has been demonstrated.

## Supplementary material

[Methods and numerical evidence](./publication_evidence.md) · [Assessments by study](./publication_assessments.csv) · [Bibliography](./publication_bibliography.csv) · [Source figures](./publication_figures.md)
