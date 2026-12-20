# How errors in JOREK could change predictions of fusion plasma behaviour

JOREK simulates how a hot, electrically conducting gas called a plasma moves in a magnetic field. Its predictions help researchers judge when a plasma will become unstable, how quickly an injection of cold material will cool it and how much energy will reach the vessel wall.

We examined 131 articles, theses and reports for evidence that their results could be sensitive to any of 238 errors documented in [JOREK](https://github.com/iterorganization/JOREK/tree/963d5790afd65acc1ee8d770ae205dab9f04b2be). In 46 works, the authors reported quantities that could be recalculated after correcting one of 16 errors. These give 59 separate tests because some studies involve more than one error. The strongest evidence comes from five papers whose equations accelerate the remaining ions when other ions become neutral. Whether the original simulations used the affected code depends on their software versions and settings. We did not rerun them.

## Plasma flow and heat at the wall

### [RMHD-002](../rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) · Recombination falsely accelerates the remaining ions

When ions capture electrons, they leave the plasma as neutral atoms. If they carry away the mean ion momentum, the plasma loses mass and momentum in the same proportion. Its speed should stay constant. Five published equations add the recombination rate multiplied by the ion velocity to the force along the magnetic field. In a uniform plasma with no other forces or reactions, that term doubles the speed when half the ions recombine.

At a given density, faster flow toward a surface delivers more ions to it. This could change the particle flux in [Smith et al. (2020)](https://doi.org/10.1088/1741-4326/ab826a), the current entering the wall in [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620) and the rate at which ions dislodge tungsten in [Liu et al. (2025)](https://doi.org/10.1088/1741-4326/adde70). The same term could change how rapidly injected material spreads, affecting the cooling time in [Wieschollek et al. (2022)](https://doi.org/10.1063/5.0075473) and the particle flux into the core in [S.L. Hu et al. (2023)](https://doi.org/10.1063/5.0163120).

### [RMHD-003](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) · The wall removes too little heat at grazing incidence

When the magnetic field nearly grazes the wall, the model prescribes a minimum heat loss. JOREK subtracts heat normally carried by flowing particles even when no particles flow toward the wall. For the single-temperature model and the coefficient of 11 used by [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620), only 39% of the prescribed minimum remains at zero normal flow. This can leave the plasma near the wall too hot. The paper’s 25% temperature difference between two angles also includes a change in particle loss, so it cannot measure this error alone.

### [SRC-005](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) · Core heating can be applied outside the confined plasma

At a magnetic X-point, the boundary of the confined plasma splits into two branches that lead to the wall. The magnetic coordinate between those branches can also occur in the core. JOREK corrects for this ambiguity at the lower X-point but omits the correction at the upper one. A region whose field lines end on the wall can therefore receive heat or particles intended for the core. Extra local heating could alter the upper target temperature and tungsten erosion in [Liu et al. (2025)](https://doi.org/10.1088/1741-4326/adde70), or the temperature just before injection and the first radiation peak in [Xia et al. (2025)](https://doi.org/10.1088/1741-4326/adcacf). Integrating the heat source separately inside and outside the confined plasma would reveal the error.

## Cooling after material injection

### [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) · A pellet fragment can release more atoms than it contains

Experiments inject frozen pellets to cool a plasma rapidly. The pellets break into fragments that evaporate in the hot gas. JOREK adds atoms to the gas using the evaporation rate at the start of a time step, then reduces the fragment radius by a linear approximation. The number of atoms in a sphere depends on the cube of its radius. As a result, the gas can gain more atoms than the solid loses. For example, if one time step requests 150% of the remaining atoms, the code adds that entire amount to the source while removing only 87.5% from the solid.

Small fragments can lose most of their mass in a single step. The excess can therefore differ between the 53- and 1,105-fragment injections in [Tang et al. (2026)](https://doi.org/10.1088/1741-4326/ae9966), whose Figure 12 compares retained deuterium and radiated power. The authors could isolate the error by limiting each release to the available atoms and reducing the solid volume by exactly that amount. Some gas escapes, so the change in retained material can differ from the change in the source.

### [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) · The radiation table caps power at high electron density

Impurity ions radiate energy after collisions with electrons. The model multiplies a cooling coefficient by the electron and impurity densities. JOREK stores the electron density inside the tabulated product and caps the entire product at the table boundary. Above 10²¹ electrons per cubic metre, doubling the electron density then leaves the predicted power unchanged. Holding only the coefficient at its boundary value would double the power at fixed temperature and impurity density.

Underestimating the radiation can delay cooling if dense regions emit appreciable power. [Kong et al. (2024)](https://doi.org/10.1088/1741-4326/ad3b1c) report a sharp rise in deuterium emission around 7.1 ms into the simulation, following cooling by neon and tungsten. The first test is to check the density in the emitting regions. Even within the table, interpolation of the product can overestimate radiation between density points. This could distort the argon emission map in Figure 14 of [Nardon et al. (2021)](https://doi.org/10.1088/1361-6587/ac234b).

### [RMHD-007](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) · Deuterium ionization can consume energy twice

The energy balance includes 13.60 electron volts per deuterium ion when the model loads ionization energies for a mixture. The neutral gas calculation can remove another 13.71 electron volts for the same event. Together they remove 27.31 electron volts per ionization. If both ran in the deuterium–neon injection of [Bandaru et al. (2024)](https://doi.org/10.1063/5.0213962), the excess loss could advance the cooling front and change the current carried by fast electrons. The model with both losses lacks the fast-electron option used by the authors. Their reported timing discrepancy cannot be attributed to this error without checking their version.

### [RMHD-021](../rmhd_core/RMHD-021_model600_viscous_heating_second_law_violation.md) · Transport of energy is counted as local viscous heating

Viscosity both converts motion to heat and transfers energy between regions. JOREK assigns the full local loss of mechanical energy to heat. This can cool one region where the dissipative term alone would heat it, even when total energy balances. [Bonfiglio et al. (2026)](https://doi.org/10.1088/1741-4326/ae2c09) specify a nonnegative heating term. If their code used the full work instead, altered ion temperatures could change electron heating and the evaporation of neon and deuterium fragments in their JET simulations.

## Plasma stability and rotation

### [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) · The pressure-driven current can have the wrong sign and distribution

A pressure gradient drives an electric current called the bootstrap current. JOREK takes an absolute value that can hide a reversal of this current. It also uses an average magnetic field where the local field should determine how current varies around a magnetic surface. The average can be correct while the current near the outer edge is too large.

The current distribution changes the twist of magnetic field lines near the plasma edge and hence the stability of the plasma. [Nyström et al. (2026)](https://doi.org/10.1063/5.0318152) found that a density increase of about 25% destabilized an edge disturbance with 15 periods around the torus. Repeating the density scan with the signed local current would test whether the same disturbance grows at the same threshold.

### [RMHD-004](../rmhd_core/RMHD-004_vpar_inertia_missing_Bpol2.md) · The flow equation omits part of the inertia

The field in a tokamak winds both around the torus and around its cross-section. JOREK omits the second component when calculating inertia along a field line but retains it in the transport terms. When density changes rapidly, terms that should cancel can then leave a spurious acceleration. [S.L. Hu et al. (2023)](https://doi.org/10.1063/5.0163120) use the full field in their printed equation. If the code omitted the smaller field component, it could change the share of inward particle transport attributed to parallel flow in their Table I. In [Bonfiglio et al. (2026)](https://doi.org/10.1088/1741-4326/ae2c09), too little inertia could exaggerate the expansion speeds on both sides of the pellet plume in Figure 24.

### [STEL-001](../stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) · The stellarator model loses a magnetic force along the flow

In a stellarator, external coils produce a twisting magnetic field whose strength varies along a field line. A missing pair of parentheses in the generated equations drops a factor of magnetic field strength squared from the flow energy. This removes a force associated with the variation of field strength and can change where the plasma compresses. In the W7-AS simulations of [Ramasamy et al. (2024)](https://doi.org/10.1088/1741-4326/ad56a1), the error vanishes in the benchmark with no parallel flow. It could shift the pressure at which an instability saturates in the runs that retain flow.

### [STEL-003](../stellarator/STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md) · The rotation drive can persist after the target is reached

[Ramasamy et al. (2025)](https://doi.org/10.1017/S0022377825100512) drove rotation in W7-AS by restoring the electric potential toward a prescribed profile. JOREK omits parts of that profile when calculating the force, so the drive can persist at the target. Incorrect signs in the implicit update can also amplify a deviation. Changing how fast neighbouring layers rotate relative to one another could change which small-scale disturbances grow. The decisive comparison is the magnetic energy in these disturbances at the same achieved rotation.

### [FMHD-005](../full_mhd/FMHD-005_parallel_viscosity_broken_ibp_rigid_rotation_braking.md) · Viscosity can brake a rigidly rotating plasma

Rigid rotation produces no shear and should experience no viscous braking. When projecting viscous forces along the magnetic field, JOREK omits derivatives of the magnetic field. The resulting artificial torque can damp rotation even in that limiting case. [Zhang et al. (2026)](https://doi.org/10.1088/1741-4326/ae7613) varied viscosity to find when steady core motion gives way to repeated crashes. Extra braking could shift that transition by changing how the flow redistributes electric current.

## Particle collisions, erosion and vessel forces

### [PART-003](../particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) · The wall model treats deuterium as doubly charged

The wall calculation mistakes the isotope label for a charge of two. A deuterium ion carries one elementary charge. At an electron temperature of 10 electron volts, the resulting impact energy is 80 rather than 50 electron volts. This can push impacts above the threshold for ejecting carbon atoms from a surface. In the HL-3 simulations of [Z. Liang et al. (2026)](https://doi.org/10.1016/j.nme.2026.102206), the relevant test is the carbon yield on each side of the vessel. A 60% error in energy does not imply a 60% error in erosion.

### [PART-043](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) · Charge exchange counts too many collision partners

A neutral deuterium atom can exchange an electron with a deuterium ion. To count potential partners, JOREK uses the total electron density, which includes electrons supplied by nitrogen. Only deuterium ions should count in this reaction. This overestimates the collision probability in a mixture and changes how neutrals transfer energy and momentum to the plasma.

In an illustrative mixture at 10 electron volts with 10²⁰ electrons per cubic metre, half supplied by nitrogen, this raises the collision probability over half a microsecond from 36% to 59%. [Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) found that radiation peaked 6.8 cm above the magnetic X-point, where the magnetic boundary branches. Excess collisions could shift that peak by moving the region where the plasma cools. An [earlier thesis](https://pure.mpg.de/pubman/item/item_3628051_2/component/file_3628052/IPP%202025-01.pdf#page=34) reports the same height and predates this routine in the available code history. The calculation used in the paper must therefore be identified before attributing any shift to this bug.

### [PART-027](../particles_and_rng/PART-027_wall_collision_double_alloc_octree_ub_diag_bin_and_initialiser_bugs.md) · The wall search can follow an undefined pointer

[Bergström et al. (2024)](https://doi.org/10.1088/1361-6587/ad5fb5) tracked fast electrons to a vessel surface represented by triangles. Each impact contributes energy to the triangle it hits. The search divides space into smaller volumes but leaves some links undefined where subdivision stops. Following such a link can interrupt the search. If an impact is missed or assigned to another triangle, the local heat load and incidence angle change. Comparing each hit with a direct search of every triangle would reveal any differences. No misplaced hit has been demonstrated.

### [VAC-003](../fem_vacuum_and_diagnostics/VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) · Wall currents can use the wrong time step or coil current

Electric currents induced in the vessel generate a magnetic field that acts back on the plasma. JOREK can finish updating the previous wall current using the next time step or a later coil current. This can change the strength and timing of the induced field. [Cipolletta et al. (2024)](https://doi.org/10.1088/1361-6587/ad728a) changed the time step during rapid cooling and compared the vertical position of the plasma. In a separate comparison of three simulation codes, [Artola et al. (2021)](https://doi.org/10.1063/5.0037115) changed the time step before calculating three-dimensional vessel forces. Both results depend on the history of the wall current.

## Conclusions

The first priority is to check the parallel velocity equations printed by Smith (Eq. 4), Artola (COMPASS, Eq. 2), Liu (Eq. 8), Wieschollek (Eq. 7) and S.L. Hu (Eq. 7) against the code used for those simulations. No change to a published conclusion has been demonstrated. Establishing a change in a published conclusion requires the original simulation, a repeat with only the identified error corrected and a comparison with the uncertainty from spatial resolution, time stepping and particle sampling.

## Supplementary material

[Study index and numerical evidence](./publication_evidence.md) · [Study assessments with error mechanisms](./publication_assessments.csv) · [Bibliography](./publication_bibliography.csv) · [Source figures](./publication_figures.md)
