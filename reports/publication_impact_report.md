# Publication impact of numerical errors in JOREK

Five papers include a spurious recombination term in the parallel velocity equation (RMHD-002). First check whether the JOREK versions used for those simulations evaluated the term as printed. If they did, removing it could change predictions of divertor particle flux, halo current, tungsten erosion and thermal quench timing.

We compared the equations and simulation settings reported in 131 works with 245 findings at JOREK revision [963d5790a](https://github.com/iterorganization/JOREK/tree/963d5790afd65acc1ee8d770ae205dab9f04b2be). For 18 numerical errors, we identified 62 comparisons across 48 works that could isolate the effect of a correction. We have not rerun the original cases or established a change in any published conclusion.

## Plasma flow and heat at the wall

### [RMHD-002](../rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) · Recombination falsely accelerates the remaining ions

If recombining ions carry away the mean ion momentum, the momentum sink cancels the mass loss term when the parallel momentum balance is written in velocity form. The five papers retain a positive term proportional to the recombination rate times the parallel velocity. In a spatially uniform recombination test with no other forces or reactions, halving the density then doubles the speed. The conserving solution leaves the speed unchanged.

The excess acceleration changes the parallel particle flux at fixed density. Check target flux and reattachment in [Smith et al. (2020)](https://doi.org/10.1088/1741-4326/ab826a), the halo current profile in [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620) and the incident deuterium flux driving tungsten sputtering in [Liu et al. (2025)](https://doi.org/10.1088/1741-4326/adde70). In [Wieschollek et al. (2022)](https://doi.org/10.1063/5.0075473), compare the SPI thermal quench time at fixed island phase. In [S.L. Hu et al. (2023)](https://doi.org/10.1063/5.0163120), compare the parallel and drift contributions to core particle transport for each deposition depth.

### [RMHD-003](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) · The wall removes too little heat at grazing incidence

The minimum diffusive sheath heat flux uses a coefficient that subtracts convective energy transport even at zero normal flow. With the single-temperature sheath transmission coefficient of 11 used by [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620), the implemented minimum is 39% of the prescribed value. This can raise the contact temperature. The published angle scan varied both particle and heat fluxes. To isolate the thermal contribution to the reported 25% temperature difference, hold the particle boundary condition fixed.

### [SRC-005](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) · Core heating can be applied outside the confined plasma

The source routine reflects the normalized flux coordinate in the lower private flux region but omits the upper reflection. Upper private flux cells can therefore sample core heat and particle sources. Extra local heating could alter the upper target temperature and tungsten erosion in [Liu et al. (2025)](https://doi.org/10.1088/1741-4326/adde70) or the pre-injection temperature and first radiation peak in [Xia et al. (2025)](https://doi.org/10.1088/1741-4326/adcacf). Compare the source integrals in the core and both private flux regions before and after restoring the upper reflection.

## Cooling after material injection

### [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) · A pellet fragment can release more atoms than it contains

The SPI particle source uses the ablation rate at the start of the step. The radius update is linear in the requested loss, while the remaining inventory scales with radius cubed. The source can therefore exceed the loss of solid material. For a requested release of 150% of the remaining inventory, the code adds the full amount to the source but removes only 87.5% from the fragment.

The discrepancy grows with the fraction ablated per step. It can therefore differ between the 53- and 1,105-fragment cases in [Tang et al. (2026)](https://doi.org/10.1088/1741-4326/ae9966). Cap the release at the remaining inventory and update the solid volume consistently. Compare cumulative ablation with retained deuterium and radiated power in Figure 12. Transport losses can reduce the fraction of the excess source that remains in the plasma.

### [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) · The radiation table caps power at high electron density

The coronal radiation routine interpolates the product of electron density and the cooling coefficient on a logarithmic density grid. Above 10²¹ m⁻³, clamping the product removes the explicit density dependence of the radiated power. At fixed temperature and impurity density, doubling the electron density above that limit then leaves the power unchanged. Clamping only the coefficient would preserve the factor of two.

In [Kong et al. (2024)](https://doi.org/10.1088/1741-4326/ad3b1c), neon and tungsten cooling precede the sharp rise in deuterium emission near 7.1 ms. Check how much of the radiated power comes from cells above the density limit and whether correcting the density scaling advances the onset of recombination. Interpolation of the product can also overestimate radiation within the table and distort the argon emission map in Figure 14 of [Nardon et al. (2021)](https://doi.org/10.1088/1361-6587/ac234b).

### [RMHD-007](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) · Deuterium ionization can consume energy twice

The energy balance includes 13.60 eV per deuterium ion when the model loads ionization energies for a mixture. The neutral gas calculation can remove another 13.71 eV for the same event. Together they remove 27.31 eV per ionization. If both ran in the deuterium–neon injection of [Bandaru et al. (2024)](https://doi.org/10.1063/5.0213962), the excess loss could advance the cooling front and change the runaway current. The reviewed model600 lacks the runaway electron option used by the authors. Their reported timing discrepancy cannot be attributed to this error without checking their version.

### [RMHD-021](../rmhd_core/RMHD-021_model600_viscous_heating_second_law_violation.md) · Transport of energy is counted as local viscous heating

The ion energy equation treats the negative of the local viscous work as irreversible heating. This includes the divergence of the viscous energy flux and can produce local cooling even when the volume integral is correct. Equation 11 of [Bonfiglio et al. (2026)](https://doi.org/10.1088/1741-4326/ae2c09) specifies a nonnegative squared velocity gradient. If the run used the full work, the change in ion heating could propagate through electron–ion equilibration to the electron temperature and hence to the JET fragment ablation rate.

## Plasma stability and rotation

### [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) · The pressure-driven current can have the wrong sign and distribution

The Sauter bootstrap current calculation takes an absolute value before subtracting the equilibrium contribution. This can suppress a sign reversal. For a uniform source on a flux surface, the projection also assigns a constant parallel current magnitude where a divergence-free field-aligned current would scale with the local field strength. The flux-surface average can agree while the local current and magnetic shear differ.

In [Nyström et al. (2026)](https://doi.org/10.1063/5.0318152), a roughly 25% density increase destabilized the n = 15 edge mode. Repeat the density ramp with the signed projection and compare the edge current profile, magnetic shear and growth rate at the original threshold.

### [RMHD-004](../rmhd_core/RMHD-004_vpar_inertia_missing_Bpol2.md) · The flow equation omits part of the inertia

The parallel inertia term uses the toroidal field squared, while the transport terms use the full field squared. In conservative form this mismatch prevents cancellation of density advection terms and can produce spurious acceleration. Equation 7 of [S.L. Hu et al. (2023)](https://doi.org/10.1063/5.0163120) retains the full field. Check the implemented coefficient before reassessing the parallel contribution to radial particle flux in Table I. In [Bonfiglio et al. (2026)](https://doi.org/10.1088/1741-4326/ae2c09), the reduced inertia could overestimate the parallel expansion speeds on both sides of the SPI plume in Figure 24.

### [STEL-001](../stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) · The stellarator model loses a magnetic force along the flow

Missing parentheses in the generated model183 equations replace the squared vacuum field strength by unity in the leading term of the squared parallel speed. The parallel momentum equation then loses the corresponding field gradient term, altering flow and compression. The W7-AS benchmark with zero parallel flow in [Ramasamy et al. (2024)](https://doi.org/10.1088/1741-4326/ad56a1) is insensitive to this error. The runs with finite parallel flow can test its effect on the saturation value of beta.

### [STEL-003](../stellarator/STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md) · The rotation drive can persist after the target is reached

[Ramasamy et al. (2025)](https://doi.org/10.1017/S0022377825100512) drove rotation in W7-AS by restoring the electric potential toward a prescribed profile. JOREK omits parts of that profile when calculating the force, so the drive can persist at the target. Incorrect signs in the implicit update can also amplify a deviation. A change in rotational shear could alter high-n mode suppression. Compare the magnetic energy spectra at matched rotation profiles.

### [FMHD-005](../full_mhd/FMHD-005_parallel_viscosity_broken_ibp_rigid_rotation_braking.md) · Viscosity can brake a rigidly rotating plasma

In the full MHD parallel momentum equation, integration by parts omits derivatives of the magnetic field in the vector test function. The resulting viscous torque can brake even rigid toroidal rotation. In the viscosity scan of [Zhang et al. (2026)](https://doi.org/10.1088/1741-4326/ae7613), excess braking could change the dynamo and current redistribution, shifting the transition from steady flux pumping to sawtooth crashes.

## Kinetic deuterium in a nitrogen-seeded divertor

### [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md) · Recombination omits electrons supplied by nitrogen

The clearest test is the stationary X-point radiator in ASDEX Upgrade. At 50 ms, [Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) show nitrogen ions and recombining deuterium in the same 1–2 eV region. Compare the density maps in Figure 7 with the recombination and temperature maps in Figure 8. The kinetic model reviewed here counts only electrons from deuterium in both the recombination coefficient and the electron density multiplying it. Ion loss can agree with neutral production while both rates are too low.

The paper reports impurity ions at 10–15% of the electron density. The number of electrons those ions supply depends on their charge states. At 1.7 eV and a total electron density of 3 × 10²⁰ m⁻³, [local tests](../verification/kinetic_recombination/README.md) assuming singly charged nitrogen gave rates 12.6% and 18.7% below the mixed-plasma reference at the two concentrations. These are illustrative cases. The published maps do not establish the charge distribution needed to infer an error in the discharge.

First recover the simulation version. Reconstruct the nitrogen charge in each cell and recompute Figure 8(b) at fixed fields. Keep charge exchange unchanged. Compare the deuterium continuum term separately from nitrogen radiation. For the later transition, the paper turns recombination off below 0.2 eV and the [reviewed routine](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L375-L385) below 1 eV. Reproduce the original cutoff before interpreting the cold regions at 61 and 64 ms.

## When does recombination add deuterium nuclei?

[PART-044](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md) affects the number of atoms transferred from the plasma to kinetic neutrals. In a [controlled torus](../verification/kinetic_recombination/coupled.md) below the ion density threshold, the neutral gain was 33.948 times the ion loss. Lowering the threshold restored balance. A second receiving deuterium group doubled the births even at high density.

Neither condition is established in the ASDEX Upgrade study. A nitrogen group does not receive deuterium. The ITER study by [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) also describes kinetic births, but predates the reviewed model600 coupling. In an [earlier implementation](https://github.com/iterorganization/JOREK/blob/e95d3b1c440180a8b594f9eaae251a0061209528/models/model307/mod_elt_matrix_fft.f90#L953-L956), both sides used the smoothed density. Verify the original source and compare deuterium birth weights with ion losses before repeating the inner and outer divertor power scan in Figure 7.

For the nitrogen-seeded divertor, distinguish three effects. Test recombination at fixed charge state populations, count deuterium nuclei before transport and repeat charge exchange separately. The [study assessments](./publication_assessments.csv) identify the original figures and the information needed for each test.

## Ionization during a gas puff

### [PART-047](../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) · The fluid ion gain can lag the loss of neutral atoms

In ITER PFPO-1 simulations, [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) report a fall of about 8.3 MW in divertor power during the first 5 ms after gas reached the plasma. Upstream density rose by about 50%. Figure 12 and Figure 3.12 of Korving’s 2024 thesis show the same trajectory. These two publications provide one test.

The calculation uses kinetic neutrals and the Gears method for the plasma. In the reviewed implementation, ionization removes atoms over one interval, while the fluid density update retains part of its preceding increment. At fixed step this can shift the timing of the transfer even if the inventories agree later. The paper’s steady power balance cannot resolve that difference.

Figure 12 shows points 100 fluid steps apart. In a [controlled pulse](../verification/kinetic_gears/fixed_step.md) at the implied 2.246 μs interval, 99.08% of the pulse ionized during the first active step. The plasma gained ions equal to 66.05% of the pulse. Including the previous source restored the 99.08% gain. By step 100 after injection the difference was below one part per million of the pulse. This experiment measures the exchange in a closed torus. It gives no estimate of the change in megawatts in ITER.

The first check is to recover the accepted fluid intervals and source history. The captions of Figures 12 and 13 imply different intervals. Compare the ion gain from this source with the lost marker weight on every step. Then rerun the first 5 ms with only the source history corrected and compare density and power at equal times.

## Which other runs need checking?

For the [ASDEX Upgrade radiator](https://doi.org/10.1063/5.0326876), the fluid time integrator remains unknown. If it was Gears, repeat the fueling ramp and track the moving ionization front in Figures 9(e) and 11(e). The separate particle and collision intervals do not establish a change in the fluid step.

The [two-temperature correction](../particles_and_rng/PART-046_kinetic_2t_temperature_correction.md) requires separate ion and electron temperatures in the JOREK particle calculation. Both the ITER and ASDEX Upgrade examples used one temperature. None of the 29 works examined for this mechanism establishes its use in a kinetic hydrogen reaction.

## Particle collisions, erosion and vessel forces

### [PART-003](../particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) · The wall model treats deuterium as doubly charged

The sputtering routine takes the absolute value of the isotope identifier and assigns charge 2 to deuterium. At an electron temperature of 10 eV, the yield lookup therefore uses 80 eV instead of 50 eV. The error can move impacts across the physical sputtering threshold. For the HL-3 simulations of [Z. Liang et al. (2026)](https://doi.org/10.1016/j.nme.2026.102206), recompute the inner and outer target carbon yields at fixed temperature and incidence angle. The yield response need not scale with the 60% energy error.

### [PART-043](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) · Charge exchange counts too many collision partners

The kinetic charge exchange routine uses electron density both to look up the rate coefficient and to count deuterium ion collision partners. Only the lookup requires electron density. In a nitrogen-seeded plasma, the excess partner count increases the event probability and changes neutral momentum and energy feedback.

In an illustrative mixture at 10 eV with an electron density of 10²⁰ m⁻³, half supplied by nitrogen, this raises the collision probability over 0.5 μs from 36% to 59%. [Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) found that radiation peaked 6.8 cm above the X-point in ASDEX Upgrade. Excess collisions could shift that peak by moving the region where the plasma cools. An [earlier thesis](https://pure.mpg.de/pubman/item/item_3628051_2/component/file_3628052/IPP%202025-01.pdf#page=34) reports the same height and predates this routine in the available code history. The calculation used in the paper must therefore be identified before attributing any shift to this bug.

### [PART-027](../particles_and_rng/PART-027_wall_collision_double_alloc_octree_ub_diag_bin_and_initialiser_bugs.md) · The wall search can follow an undefined pointer

The octree used for wall intersections leaves child pointers undefined in some terminal cells. Checking pointer association during traversal or cleanup can fail. [Bergström et al. (2024)](https://doi.org/10.1088/1361-6587/ad5fb5) assigned runaway electron energy to the struck wall triangles in ITER. A missed or misassigned hit would change the local heat load and incidence angle. Replay the same trajectories with initialized pointers and compare the hit identifiers with an exhaustive triangle search. No misplaced hit has been demonstrated.

### [VAC-003](../fem_vacuum_and_diagnostics/VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) · Wall currents can use the wrong time step or coil current

The resistive wall update can use the next step size or coil drive to reconstruct the preceding wall current increment. This can shift the amplitude and phase of the induced field. Preserve the increment from the accepted step and compare the vertical displacement during the thermal quench in [Cipolletta et al. (2024)](https://doi.org/10.1088/1361-6587/ad728a) and the vessel forces after the transition to 3D in [Artola et al. (2021)](https://doi.org/10.1063/5.0037115).

## Verification priorities

For RMHD-002, compare the original parallel momentum routines with Smith (Eq. 4), Artola (COMPASS, Eq. 2), Liu (Eq. 8), Wieschollek (Eq. 7) and S.L. Hu (Eq. 7). Check the conservative and velocity formulations separately. In each reproducible case, change one term at a time and compare the shift in the published observable with the uncertainty from spatial resolution, time stepping and particle sampling.

## Three checks that require the original run files

We made 108 comparisons across 58 works for three further errors. In 104 comparisons the reported method rules out the error. Four depend on missing run settings, including two accounts of the same ASDEX Upgrade study. The number of testable predictions remains 62.

## Did the nitrogen scan reload a checkpoint?

[Y.C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) increased nitrogen seeding fivefold or switched it off from the same 50 ms plasma state. If the team reloaded both fluid and particle files, [PART-048](../particles_and_rng/PART-048_kinetic_restart_impurity_charge.md) could have suppressed deuterium ionization as the runs resumed. The code omits impurity electrons for one interval. Excess neutrals can persist longer.

Figures 9(e) and 11(e) first sample the evolving profiles 8 and 25 ms after the split. They cannot resolve the first interval. Compare continuous and restarted runs with identical seeding, first at the split and then at those plotted times. The stationary profile at 50 ms precedes any error from this split.

## Did a particle hit a pump or a reflecting surface?

The ASDEX Upgrade runs omitted pumping. The ITER study by [Korving et al. (2023)](https://doi.org/10.1063/5.0135318) removed diffusing neutrals at a boundary and predates the local particle pump. Both cases exclude a pump loss from [PART-049](../particles_and_rng/PART-049_kinetic_pump_crossing.md). The same code can select a wall action for returning carbon ions. [Z. Liang et al. (2026)](https://doi.org/10.1016/j.nme.2026.102206) found little carbon from self-sputtering in HL-3. Check whether a polygon restricted this process before comparing the carbon density in Figure 7.

## How many shards contained neon?

[Stein-Lubrano et al. (2024)](https://doi.org/10.1088/1741-4326/ad1d10) report a neon core with a deuterium shell in JET. Their four simulations include a change from 111 to 32 shards. [SRC-007](../sources_and_injection/SRC-007_spi_impurity_shard_count.md) can remove one neon shard when the code assigns separate species by volume. The printed atom counts give a ratio of 30 to 7. With equal solid number densities, 111 shards require exactly 90 neon shards.

In a [controlled initialization](../verification/spi_shard_count/README.md), roundoff reduced the count to 89 for one choice of equal densities. Correcting only the rounding restored 90. The default densities gave a fractional target of 89.9229. Mixing neon into every fragment also avoided the error. Recover the four initial plumes before comparing simulated brightness and radiated power in Figures 27 and 28.

## Supplementary material

[Study index and numerical evidence](./publication_evidence.md) · [Study assessments with error mechanisms](./publication_assessments.csv) · [Bibliography](./publication_bibliography.csv) · [Source figures](./publication_figures.md) · [Coupled recombination tests](../verification/kinetic_recombination/coupled.md) · [Time-resolved ionization test](../verification/kinetic_gears/fixed_step.md)
