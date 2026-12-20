# Supplementary figures from JOREK studies

Boxes mark quantities to recompute in the original runs. A solid outline indicates that the paper specifies a testable calculation. A dashed outline means at least one proposed mechanism depends on an unverified setting, code version or diagnostic. Neither style establishes that a published result changed. Select a figure to open the original without annotations.

The [figure index (CSV)](./publication_plots.csv) identifies 183 figures in 98 works, including those referenced without reproduction. PDF page numbers include cover sheets. Each row links a plotted quantity to one error and its [evidence classification](./publication_evidence.md).

## Edge stability and heat transport

![Artola 2021, Fig. 8. Electron temperature and density along the wall at 70% of initial plasma current for minimum angles of one and two degrees.](./figures/14_artola_2021_fig8.png)

**Figure S1.** The peak electron temperature near contact is up to 25% higher at 1° than at 2°. [RMHD-003](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) can reduce the minimum sheath heat loss. Repeat the 1° and 2° cases with the particle flux condition held fixed to isolate the thermal effect. [Artola et al. (2021), manuscript Fig. 8](https://arxiv.org/abs/2101.01755v1).

![Smith 2020, Fig. 11. Upper and lower outer target traces and poloidal maps during the edge-localized mode.](./figures/01_smith_2020_fig11.png)

**Figure S2.** Before the ELM crash, the lower target is cooler and denser. The box in (a) marks the upper and lower density traces during recovery at 10–12 ms. [RMHD-002](../rmhd_core/RMHD-002_neutral_momentum_double_count_and_recomb_antidrag.md) can change parallel particle transport. Test [SRC-005](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) separately because misplaced sources can preferentially feed the upper divertor. [Smith et al. (2020), Fig. 11](https://doi.org/10.1088/1741-4326/ab826a).

![Cathey 2021, Fig. 7. Magnetic energies, inner and outer divertor powers and edge pressure gradient during a pellet-triggered event.](./figures/12_cathey_2021_fig7.png)

**Figure S3.** The pedestal gradient collapses in (c) just before the outer and inner divertor power peaks of 20.2 MW and 10.8 MW in (b). A change in the bootstrap current from [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) could shift the crash time and the subsequent power pulses. [Cathey et al. (2021), Fig. 7](https://doi.org/10.1088/1361-6587/abf80b).

![Y. L. Liu 2025, Fig. 2. Electron density, electron temperature and ion temperature at the inboard and outboard targets versus distance from the strike point in centimetres.](./figures/07_liu_2025_fig2.png)

**Figure S4.** The outboard electron and ion temperatures peak near 53 and 56 eV in (b) and (c). Check whether correcting the upper private flux sources in [SRC-005](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) changes these temperatures before recomputing tungsten sputtering. [Y. L. Liu et al. (2025), Fig. 2](https://doi.org/10.1088/1741-4326/adde70).

![Nyström 2026, Fig. 5. Growth rate of the n = 15 mode versus pedestal pressure, with electron pressure and radial electric field profiles.](./figures/11_nystrom_2026_fig5.png)

**Figure S5.** In (a), the green density scan becomes unstable about 25% above the measured pedestal electron pressure. Recompute the n = 15 threshold with the signed bootstrap current projection in [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md). [Nyström et al. (2026), Fig. 5](https://doi.org/10.1063/5.0318152).

![Bécoulet 2026, Fig. 26. Time-averaged effective heat conductivity profiles for the magnetic field scan in (a) and the size scan in (b).](./figures/17_becoulet_2026_fig26.png)

**Figure S6.** Context only. Larger plasmas have higher peak effective heat conductivity in panel (b). The particle projection check in [PART-019](../particles_and_rng/PART-019_project_particles_mpi_rank_crash_swapped_rhs_dims_and_empty_rank_io_oob.md) concerns the TCV linear growth rates in Figure S35. [Bécoulet et al. (2026), Fig. 26](https://doi.org/10.1088/1361-6587/ae533d).

## Particle injection, radiation and current decay

![Bandaru 2024, Fig. 2. GO and JOREK electron temperature profiles for neon injection in (a) and mixed deuterium and neon injection in (b).](./figures/02_bandaru_2024_fig2.png)

**Figure S7.** The solid GO and JOREK temperature profiles separate at 64.6 ms in the mixed deuterium–neon case (b). Check whether both ionization losses in [RMHD-007](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) were active before attributing the cooling front displacement to excess energy loss. [Bandaru et al. (2024), Fig. 2](https://doi.org/10.1063/5.0213962).

![Kong 2024, Fig. 20. Three snapshots of neutral density, electron density, temperature and radiated power density from 5.3 to 7.184 ms.](./figures/05_kong_2024_fig20.png)

**Figure S8.** At 7.1 ms in row (b), compare the same region in the electron density and radiated power maps. Check local densities and impurity emission against the table limit in [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md). The colour scales alone cannot establish clipping. [Kong et al. (2024), Fig. 20](https://doi.org/10.1088/1741-4326/ad3b1c).

![Kong 2026, Fig. 11. Measured and simulated power beside two injection-plane snapshots with temperature scales in keV.](./figures/04_kong_2026_fig11.png)

**Figure S9.** In (a), the bolometer signal rises above the simulated power after about 2.5 ms. Check the coronal tables and local densities for background impurities before testing [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) against the simulated plateau. [Kong et al. (2026), Fig. 11](https://doi.org/10.1088/1361-6587/ae72c7).

![Bonfiglio 2026, Fig. 30. Eight time histories for 50% neon injection, including line-integrated density, total radiated power and the radiation peaking factor.](./figures/03_bonfiglio_2026_fig30.png)

**Figure S10.** Compare the power rise in (g) and toroidal peaking in (h). At 50% neon, the green and red curves both use local ablation. Only the green curve uses coronal equilibrium. Retest that curve with [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) corrected to separate interpolation error from the difference between charge state models. [Bonfiglio et al. (2026), Fig. 30](https://doi.org/10.1088/1741-4326/ae2c09).

![Stein-Lubrano 2024, Fig. 28. Total radiated power and toroidal peaking factor for four JOREK simulations and the Emis3D reconstructions of Joint European Torus pulses 95709 and 95711.](./figures/22_steinlubrano_2024_fig28.png)

**Figure S11.** Simulation 4 matches the early power rise. Compare the later power rise at 4.8–6.7 ms and the toroidal peaking factor at 3–5 ms. Confirm the radiation tables and fragment depletion law used for the simulated emissivities before testing [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) and [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) against the Emis3D reconstructions. For [SRC-007](../sources_and_injection/SRC-007_spi_impurity_shard_count.md), check the initial neon and deuterium inventories for each plume. A difference between the 111-shard and 32-shard runs alone cannot isolate rounding because their velocity distributions also differ. [Stein-Lubrano et al. (2024), Fig. 28](https://doi.org/10.1088/1741-4326/ad1d10).

![Kant 2026, Fig. 2. Current quench duration, avalanche gain, peak halo current and radiated fraction versus hydrogen density at five neon loadings.](./figures/16_kant_2026_fig2.png)

**Figure S12.** For the two highest neon densities, the radiated fraction in (d) falls as the hydrogen density increases, while the quench duration in (a) changes little. [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) depends on the local electron density in the emitting plasma. The hydrogen density on the horizontal axis cannot establish clipping. [Kant et al. (2026), preprint Fig. 2](https://arxiv.org/abs/2612.26539v1).

## Magnetic islands, mode evolution and equilibrium

![Wieschollek 2022, Fig. 18. Island width in centimetres over four milliseconds for different injection phases and a case without an initial island.](./figures/09_wieschollek_2022_fig18.png)

**Figure S13.** Between 1.0 and 1.9 ms, the island grows for 180° injection and narrows for 0° injection. Compare the phase dependence with the signed bootstrap current in [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) and, separately, with fragment inventory conserved in [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md). [Wieschollek et al. (2022), Fig. 18](https://doi.org/10.1063/5.0075473).

![Wieschollek 2022, Fig. 20. Radial current density gradient versus time and normalized flux for no island, O-point injection and X-point injection.](./figures/08_wieschollek_2022_fig20.png)

**Figure S14.** Compare the current density gradient near the green q = 2 contour at 0.9–1.9 ms for O-point injection in (b) and X-point injection in (c). [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) can change the bootstrap contribution to the total current gradient. [Wieschollek et al. (2022), Fig. 20](https://doi.org/10.1063/5.0075473).

![Ramasamy 2025, Fig. 9. Magnetic and kinetic energies and pressure maps for two mode initialization schedules, with panels (a–c) above (d–f).](./figures/15_ramasamy_2025_fig9.png)

**Figure S15.** Compare the dominant n = 5 magnetic energy near 1.15 ms in (a) with the emergence of n = 1 around 2.7–3.0 ms in (d). Hold each initialization schedule fixed while testing parallel flow in [STEL-001](../stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) and the rotation drive in [STEL-003](../stellarator/STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md) separately. [Ramasamy et al. (2025), Fig. 9](https://doi.org/10.1017/S0022377825100512).

![Cipolletta 2024, Fig. 9. Four magnetic energy harmonics for several wall matrix compression settings. The narrow violet interval marks the thermal quench.](./figures/20_cipolletta_2024_fig9.png)

**Figure S16.** The k = 1 and 2 energy traces separate around the violet thermal quench interval. Test [VAC-003](../fem_vacuum_and_diagnostics/VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) across the restart with a smaller time step. The curves compare matrix compression settings and could share the same wall current error. [Cipolletta et al. (2024), Fig. 9](https://doi.org/10.1088/1361-6587/ad728a).

![Bergström 2025, Fig. 1. Radial shift profiles at 50 MeV and the magnetic axis shift versus electron energy, comparing JOREK with an analytical model.](./figures/19_bergstrom_2025_fig1.png)

**Figure S17.** Context only. The simulated and analytical magnetic axis shifts differ by millimetres. The prescribed current profile is nonnegative, whereas the sampling reversal in [PART-012](../particles_and_rng/PART-012_initializer_pdf_inversion_maxwell_hang_and_recomb_energy.md) requires negative current. The historical sampling routine remains unverified. [Bergström et al. (2025), Fig. 1](https://doi.org/10.1088/1361-6587/adaee7).

## Fragment ablation and parallel expansion

![M. Kong 2025, Fig. 6. The line density of a deuterium cloud and the electron density along a magnetic field line at six times after injection.](./figures/kong_2025_fig6.png)

**Figure S18.** The line density peaks near 6 × 10²⁰ m⁻² at about 0.35 μs as the cloud spreads along the magnetic field. [RMHD-004](../rmhd_core/RMHD-004_vpar_inertia_missing_Bpol2.md) omits the poloidal field contribution to parallel inertia. Faster expansion could change the line density used to estimate the limiting drift speed. Compare the same field line at fixed source width. [M. Kong et al. (2025), Fig. 6](https://doi.org/10.1088/1741-4326/ad96ca).

![D. Bonfiglio 2026, Fig. 24. Parallel velocity along a magnetic field line on the q = 3 surface in JET, plotted against toroidal angle from the injection point for five neon fractions.](./figures/bonfiglio_2026_fig24.png)

**Figure S19.** As the leading fragments cross q = 3, plasma flows in opposite directions on either side of the plume. Both speeds fall with increasing neon content. Equation (9) includes the full field in the inertia. If the implementation had the defect in [RMHD-004](../rmhd_core/RMHD-004_vpar_inertia_missing_Bpol2.md) and omitted the poloidal contribution, the same pressure force would drive excessive acceleration. [D. Bonfiglio et al. (2026), Fig. 24](https://doi.org/10.1088/1741-4326/ae2c09).

![D. Bonfiglio 2026, Fig. 20. JET time histories at five neon fractions. Panel (f) compares cumulative ablated deuterium and neon atoms with the initial inventories shown by horizontal lines.](./figures/bonfiglio_2026_fig20.png)

**Figure S20.** In (f), cumulative deuterium ablation decreases as the neon fraction rises. [RMHD-021](../rmhd_core/RMHD-021_model600_viscous_heating_second_law_violation.md) includes viscous energy transport in local ion heating. Energy exchange can then change the electron temperature that sets the ablation rate. Test [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) separately by comparing each species’ integrated source with the loss of solid material over the same time interval. [D. Bonfiglio et al. (2026), Fig. 20](https://doi.org/10.1088/1741-4326/ae2c09).

![S.-J. Lee 2024, Fig. 16. Double-pass line-integrated electron density at two KSTAR interferometer channels. Coloured curves show JOREK and black curves show the 20% neon experiment.](./figures/lee_2024_fig16.png)

**Figure S21.** In channel SCDI01 the simulated line density peaks earlier and higher than the measurement in KSTAR discharge 29320. [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) can deposit more atoms than the decrease in solid shard volume supplies. Recompute the blue curve with each source limited to the atoms removed from its shard before attributing any excess to ablation. [S.-J. Lee et al. (2024), Fig. 16](https://doi.org/10.1088/1741-4326/ad6ea1).

![W. Tang 2026, Fig. 12. Thermal energy, deuterium inside the last closed flux surface and radiated power versus time for 53 and 1,105 pellet fragments in ASDEX Upgrade.](./figures/tang_2026_fig12.png)

**Figure S22.** With 1,105 fragments, deuterium accumulates faster and radiation peaks near 3.2 ms, compared with about 5 ms for 53 fragments. [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) can release more atoms than a shrinking fragment loses. The timing comparison could change if the excess differs between fragment sizes. [W. Tang et al. (2026), Fig. 12](https://doi.org/10.1088/1741-4326/ae9966).

![W. Xia 2025, Fig. 14. Radiated power and outward energy loss versus time after neon injection in five EAST simulations. Case 2 has the highest early radiation peak.](./figures/xia_2025_fig14.png)

**Figure S23.** The first radiation peak exceeds 200 MW in case 2 around 0.6 ms after injection. [SRC-005](../sources_and_injection/SRC-005_all_models_upper_pfr_core_source_injection.md) could have applied core heating to open field lines above the upper X-point, changing the initial edge temperature. Heating stops at injection, so any effect on this peak is indirect. [W. Xia et al. (2025), Fig. 14](https://doi.org/10.1088/1741-4326/adcacf).

![V. Bandaru 2024, Fig. 4. Electron temperature and runaway current density versus radius and time for mixed deuterium and neon injection. Panel (b) shows the late inward cooling front in JOREK.](./figures/bandaru_2024_fig4.png)

**Figure S24.** The cooling front reaches mid-radius late in the mixed injection case. In panel (b), [RMHD-039](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) could shift its timing if deuterium rates were evaluated at a density inferred from plasma mass. Check that lookup and the duplicate ionization cost in [RMHD-007](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md) separately against the GO temperature map in panel (a). [V. Bandaru et al. (2024), Fig. 4](https://doi.org/10.1063/5.0213962).

## Impurity transport, radiation and erosion

![Y.C. Liang 2026, Fig. 6. Impurity radiation around the ASDEX Upgrade X-point and the corresponding vertical profile at 50 ms, with a peak 6.8 cm above the X-point.](./figures/ycliang_2026_fig6.png)

**Figure S25.** At 50 ms the radiation peaks 6.8 cm above the X-point in (b). [PART-043](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) counts electrons supplied by nitrogen as additional deuterium ions, increasing the probability of charge exchange. Check where nitrogen overlaps neutral deuterium above the 1 eV cutoff and recompute the vertical position of the peak at fixed fueling and seeding. [Y.C. Liang et al. (2026), Fig. 6](https://doi.org/10.1063/5.0326876).

![Y.C. Liang 2026, Fig. 13. Impurity radiation in the collisional ASDEX Upgrade simulation, with a narrow bright band above the X-point.](./figures/ycliang_2026_fig13.png)

**Figure S26.** The collisional calculation shows a narrow band of nitrogen radiation above the X-point. Clipping the heat flux correction in [PART-006](../particles_and_rng/PART-006_homma_sign_folding_and_takizuka_abe_collisions.md) could bias sampled ion velocities. Omitting the background electric drift in [PART-028](../particles_and_rng/PART-028_coupled_ics_ncs_exb_galilean_invariance_cx_cooling_and_enorm.md) could produce artificial drag. Check the collision sampler and its reference frame separately at fixed gas rates and transport coefficients. [Y.C. Liang et al. (2026), Fig. 13](https://doi.org/10.1063/5.0326876).

![S.Q. Korving 2026, Fig. 10. Radial profiles and time histories of normalized tungsten density for four ITER pedestal scenarios with applied magnetic perturbations. The vertical dash-dotted lines mark the separatrix.](./figures/korving_2026_fig10.png)

**Figure S27.** In scenario 1a the tungsten density peak continues moving inward between 6 and 25 ms. [PART-006](../particles_and_rng/PART-006_homma_sign_folding_and_takizuka_abe_collisions.md) can bias the directions of background ions sampled in collisions and change the thermal force opposing inward transport. Its relevance depends on the sampler and how often the angular correction reached its limit. [S.Q. Korving et al. (2026), Fig. 10](https://doi.org/10.1088/1741-4326/ae4042).

![Y.L. Liu 2025, Fig. 9. Tungsten sputtering yield and gross erosion flux at the outboard target for monoenergetic and Maxwellian deuterium.](./figures/liu_2025_fig9.png)

**Figure S28.** The Maxwellian calculation gives a higher peak yield in (a) and gross erosion flux in (b). The paper specifies unit charge for deuterium. [PART-003](../particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) would instead use a charge of two in the sheath energy, raising the incident energy. Verify the actual charge in the yield calculation for each distribution before interpreting the separation. [Y.L. Liu et al. (2025), Fig. 9](https://doi.org/10.1088/1741-4326/adde70).

![N. Schwarz 2023, Fig. 20. Current density, electron temperature and safety factor at two tungsten densities in ASDEX Upgrade. Panels (a) and (d) compare the central current profiles.](./figures/schwarz_2023_fig20.png)

**Figure S29.** At a tungsten density of 3 × 10¹⁶ m⁻³, the central current profile flattens during a secondary crash. [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) interpolates the product of electron density and the cooling coefficient. Interpolating the coefficient alone could change the cooling, resistivity and timing of current redistribution. The tungsten concentration alone cannot establish electron density clipping. [N. Schwarz et al. (2023), Fig. 20](https://doi.org/10.1088/1361-6587/acc358).

## Edge modes and magnetic response

![A. Cathey 2022, Fig. 7. Magnetic energy of the n = 8 mode at four heating powers with and without diamagnetic flow.](./figures/cathey_2022_fig7.png)

**Figure S30.** At 2.51 times the reference heating power, the orange trace in (a) grows more slowly than the others. If the single-temperature model included temperature-dependent diamagnetic viscosity, [RMHD-011](../rmhd_core/RMHD-011_diamagnetic_viscosity_Wdia_gradTi_and_R2_mismatch.md) could halve the temperature-gradient contribution and change the damping. Compare the slopes at fixed heating power with the diamagnetic term corrected. Panel (b) omits diamagnetic flow. [A. Cathey et al. (2022), Fig. 7](https://doi.org/10.1088/1361-6587/ac5b4b).

![A. Cathey 2024, Fig. 10. Growth rates of JT-60SA edge modes with and without flows at two resistivities.](./figures/cathey_2024_fig10.png)

**Figure S31.** At nominal resistivity, the filled purple squares show unstable n = 3 and 6 modes with flows. [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) can change the bootstrap current that drives these modes. Compare growth rates at matched pressure gradients during the pedestal ramp. Separately, check whether the pointwise sonic boundary condition in [RMHD-012](../rmhd_core/RMHD-012_mach1_bc_ExB_spurious_Btot.md) changed the parallel flow established before the scan. [A. Cathey et al. (2024), Fig. 10](https://doi.org/10.1088/1741-4326/ad5e97).

![Z. Liang 2025, Fig. 6. Radial electric field and toroidal current density during the axisymmetric preparation of an HL-3 quiescent H-mode simulation.](./figures/zliang_2025_fig6.png)

**Figure S32.** At 12.72 ms the toroidal current density in panel (b) reaches about −1.4 MA/m² near normalized flux 0.93. [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) can distort the local bootstrap current by neglecting variation in magnetic field strength. Recalculate this minimum at fixed Ohmic drive before comparing mode saturation. [Z. Liang et al. (2025), Fig. 6](https://doi.org/10.1063/5.0238464).

![V. Mitterauer 2022, Fig. 9. Toroidal variation of the ASDEX Upgrade separatrix displacement for two magnetic boundary treatments and a fit to lithium beam measurements.](./figures/mitterauer_2022_fig9.png)

**Figure S33.** The free-boundary displacement reaches about −8 mm near zero toroidal angle, close to the lithium beam fit. [CORE-002](../core_physics/CORE-002_bootstrap_current_divj_and_spline_errors.md) can distort the bootstrap current by omitting local magnetic field variation. Correct the current in both simulations to test whether the closer agreement persists. [V. Mitterauer et al. (2022), Fig. 9](https://doi.org/10.1088/1742-6596/2397/1/012008).

![L. Wang 2024, Fig. 7. Poloidal harmonics of the toroidal mode n = 1 in HL-2A. Panels (c) and (d) show radial profiles and the amplitudes at rational surfaces.](./figures/wang_2024_fig7.png)

**Figure S34.** Several flux harmonics have minima near their rational surfaces in panel (c). If the authors used the diagnostic in [DIAG-022](../fem_vacuum_and_diagnostics/DIAG-022_jorek2_four_100pct_resonant_mode_erasure_nyquist_aliasing_uninit_es_and_complex4_overflow.md), retaining only one sign of the toroidal Fourier index could suppress the resonant component and make screening appear stronger. Reconstruct both helical directions before comparing the amplitudes in (d). The published spectrum includes both signs of the poloidal index, so the transform used here needs confirmation. [L. Wang et al. (2024), Fig. 7](https://doi.org/10.1088/1741-4326/ad645c).

![M. Bécoulet 2026, Fig. 7. Linear growth rates versus normalized poloidal wavenumber in TCV geometry. Open diamonds and squares mark the JOREK-GK calculations for positive and negative triangularity.](./figures/becoulet_2026_fig7.png)

**Figure S35.** At a normalized wavenumber near 0.63, JOREK-GK predicts faster growth for positive triangularity than for negative triangularity. If the TCV runs used the harmonic partition in [PART-019](../particles_and_rng/PART-019_project_particles_mpi_rank_crash_swapped_rhs_dims_and_empty_rank_io_oob.md), uneven MPI groups could prevent assembly of particle moments. Compare the projected densities and growth rates for the same particles with different group sizes. [M. Bécoulet et al. (2026), Fig. 7](https://doi.org/10.1088/1361-6587/ae533d).

## Viscosity, magnetic relaxation and pressure

![H. Zhang 2025, Fig. 7. Early evolution of core safety factor and pressure in two and three dimensions, with the parallel dynamo electric field in three dimensions.](./figures/zhang_2025_fig7.png)

**Figure S36.** The three-dimensional safety factor in (a) drops by about 0.03 near 1.4 ms as the core dynamo field in (b) changes sign. [FMHD-005](../full_mhd/FMHD-005_parallel_viscosity_broken_ibp_rigid_rotation_braking.md) can introduce spurious viscous torque and alter the flow that sustains this field. Compare the first oscillation and the later mean safety factor with the viscous projection corrected. [H. Zhang et al. (2025), Fig. 7](https://doi.org/10.1088/1741-4326/adcfb4).

![H. Zhang 2026, Fig. 7. ASDEX Upgrade plasma states plotted against viscosity and resistivity, magnetic Prandtl number and Hartmann number. Circles denote flux pumping, diamonds a single crash and squares sawteeth.](./figures/zhang_2026_fig7.png)

**Figure S37.** At ten times the reference resistivity, increasing viscosity takes cases 18, 21 and 23 from flux pumping through a single crash to sawteeth. Artificial braking in [FMHD-005](../full_mhd/FMHD-005_parallel_viscosity_broken_ibp_rigid_rotation_braking.md) could shift these transitions by changing the flow that redistributes current. [FMHD-022](../full_mhd/FMHD-022_model750_impurity_thermalization.md) could also alter resistivity through electron heating if the simulation included impurity mass. [H. Zhang et al. (2026), Fig. 7](https://doi.org/10.1088/1741-4326/ae7613).

![F.N. Antlitz 2026, Fig. 12. Growth rates and frequencies of the internal kink mode from JOREK and other codes across a beta scan.](./figures/antlitz_2026_fig12.png)

**Figure S38.** In (b), the orange JOREK frequencies approach the green CASTOR3D values as β increases. [FMHD-004](../full_mhd/FMHD-004_diamagnetic_hall_neo_halved_tau_IC.md) can halve a diamagnetic contribution if a total-pressure coefficient multiplies a species pressure gradient. Verify the pressure variable and normalization in the JOREK run before using this agreement to constrain the error. [F.N. Antlitz et al. (2026), Fig. 12](https://doi.org/10.1063/5.0306888).

![R. Ramasamy 2024, Fig. 9. Volume-averaged plasma β against time in W7-AS simulations with five initial pressures and three resistivities for the 10 kPa case.](./figures/ramasamy_2024_fig9.png)

**Figure S39.** The 1, 4 and 8 kPa cases approach a similar β near 2% after 3 ms. [STEL-001](../stellarator/STEL-001_semianalytical_gencode_precedence_drops_Bv2.md) drops the squared vacuum field strength from the squared speed along the field. Restoring it could change compression and the saturated pressure if the scan used the affected momentum equation. [R. Ramasamy et al. (2024), Fig. 9](https://doi.org/10.1088/1741-4326/ad56a1).

![E. Nardon 2023, Fig. 2. Flux-surface averages of toroidal current density at four times in the disruption, with three-dimensional and axisymmetric profiles.](./figures/nardon_2023_fig2.png)

**Figure S40.** The solid curves flatten in the interior as the current redistributes. If the averaging routine in [DIAG-027](../fem_vacuum_and_diagnostics/DIAG-027_postproc_flux_av_68pct_psin_inflation_backwards_bnd_pos_sides34_rhs_terms_vtk_and_average_h5.md) supplied the horizontal coordinates, geometric weighting could shift the apparent extent of flattening. Reconstruct the flux labels independently. This coordinate error alone would leave the time interval between profiles unchanged. [E. Nardon et al. (2023), Fig. 2](https://doi.org/10.1088/1741-4326/acc417).

## Particle orbits and current reconstruction

![S.-J. Liu 2026, Fig. 1. Magnetic axis displacement versus runaway electron energy and radial shifts of orbits and flux surfaces at 20 MeV.](./figures/liu_2026_fig1.png)

**Figure S41.** The magnetic axis shifts by about 10 cm at 20 MeV and 12.5 cm at 30 MeV in (a). [PART-008](../particles_and_rng/PART-008_coupled_projection_filter_and_rep_epf_overcounting.md) can overstate the runaway pressure force if the particle solver returns several batch averages per fluid step. Check the batch count in the equilibrium calculation before interpreting the energy dependence. [S.-J. Liu et al. (2026), Fig. 1](https://doi.org/10.1088/1361-6587/aeb626).

![S.-J. Liu 2026, Fig. 8. Radial profiles of field-line and particle connection lengths for several runaway electron energies.](./figures/liu_2026_fig8.png)

**Figure S42.** Particle connection lengths in (b) fall rapidly near the edge. If the orbit integrator continued with undefined fields after an intermediate step left the mesh, [PART-026](../particles_and_rng/PART-026_coupled_slot_overwrite_rel_pusher_uninit_bcast_oob_and_clogee.md) could shift the recorded exit point. Repeat the marker calculation with a resolved first crossing. The field lines in (a) use a different tracing method. [S.-J. Liu et al. (2026), Fig. 8](https://doi.org/10.1088/1361-6587/aeb626).

![D. Jánosi 2026, Fig. 4. Survival probability of runaway electron tracers in frozen JET fields and fitted transition between loss regimes.](./figures/janosi_2026_fig4.png)

**Figure S43.** The fit places the crossover in particle survival at 33.78 μs. [PART-026](../particles_and_rng/PART-026_coupled_slot_overwrite_rel_pusher_uninit_bcast_oob_and_clogee.md) could change recorded exit times if a guiding-centre step sampled undefined fields outside the mesh. Verify the integrator, replay trajectories near the boundary and refit the crossover with the same initial markers. [D. Jánosi et al. (2026), Fig. 4](https://doi.org/10.1088/1361-6587/aea70a).

![F. Wouters 2026, Fig. 5. Runaway current isosurfaces before resampling and after resampling with 18 or 3 toroidal bins.](./figures/wouters_2026_fig5.png)

**Figure S44.** The island pattern in (a) survives resampling with 18 toroidal bins in (b) and blurs with three in (c). [PART-009](../particles_and_rng/PART-009_kinetic_gc_conversion_missing_1_over_R_and_pusher_bugs.md) could move markers across bin boundaries if the orbit conversion added a length to a toroidal angle. Confirm the conversion routine and repeat at each fixed bin count to separate this effect from coarse sampling. [F. Wouters et al. (2026), Fig. 5](https://doi.org/10.1063/5.0353836).

## Wall loads and vertical displacement

![H. Bergström 2024, Fig. 8. ITER runaway-electron wall loads, wetted area, area above the damage threshold and deposited energy from 52.0 to 52.9 ms.](./figures/bergstrom_2024_fig8.png)

**Figure S45.** The peak load reaches 49 MJ/m². A wall area of 0.47 m² receives more than 14 MJ/m². [PART-027](../particles_and_rng/PART-027_wall_collision_double_alloc_octree_ub_diag_bin_and_initialiser_bugs.md) leaves some wall search pointers undefined. Verify each struck triangle by exhaustive search. Check [PART-026](../particles_and_rng/PART-026_coupled_slot_overwrite_rel_pusher_uninit_bcast_oob_and_clogee.md) separately if the impact energy came from a particle lost before the orbit solver restored physical momentum units. [H. Bergström et al. (2024), Fig. 8](https://doi.org/10.1088/1361-6587/ad5fb5).

![H. Corvoysier 2027, Fig. 13. Final and initial parallel and perpendicular velocities of WEST ions assigned to baffle and antenna strikes.](./figures/corvoysier_2027_fig13.png)

**Figure S46.** The final velocities cluster near zero parallel velocity for baffle strikes in (a) and at positive parallel velocity for antenna strikes in (b). If the classification used wall patch indices, [PART-025](../particles_and_rng/PART-025_epf_charge1_phi_collapse_edge_elements_oob_and_omp_projection_race.md) could assign a strike to the wrong component. Regroup the same trajectories by their final coordinates and compare the two distributions. [H. Corvoysier et al. (2027), Fig. 13](https://doi.org/10.1088/1741-4326/aeabb5).

![F.J. Artola 2026, Fig. 2. Wetted areas of six ITER first wall panels calculated by SMITER and JOREK.](./figures/artola_2026_fig2.png)

**Figure S47.** The wetted area of panel 4 differs by less than 4% between SMITER and JOREK. In the JOREK map (b), [PART-034](../particles_and_rng/PART-034_3d_wall_loads_trial_push_50pct_strike_shadowing_frozen_sim_time_and_exb_sign_flip.md) could leave edge triangles unmarked if a first field-line step outside the grid prevented tracing in the reverse direction. Verify the tracing routine and repeat from each original launch point with the equilibrium held fixed. [F.J. Artola et al. (2026), Fig. 2](https://doi.org/10.1088/1741-4326/ae80e3).

![S.Q. Korving 2023, Fig. 10. Inner and outer divertor heat flux profiles with and without drifts for a scan in upstream density.](./figures/korving_2023_fig10.png)

**Figure S48.** Compare the inner target peaks at the lowest upstream densities, with drifts above and without drifts below. [RMHD-012](../rmhd_core/RMHD-012_mach1_bc_ExB_spurious_Btot.md) could suppress the normal drift correction to sonic outflow if the pointwise condition was used. Match the densities before repeating the comparison. A finite incidence-angle floor would also warrant a separate test of sheath heat loss under [RMHD-003](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md). [S.Q. Korving et al. (2023), Fig. 10](https://doi.org/10.1063/5.0135318).

![C. Wang 2025, Fig. 1. Current density and magnetic flux contours during an upward displacement in an ITER mitigated disruption.](./figures/wang_2025_fig1.png)

**Figure S49.** The red last closed flux surface contracts and moves upward between 44.53 and 76.88 ms. After neon injection, [RMHD-006](../rmhd_core/RMHD-006_singleT_impurity_pressure_gradient_factor2.md) could halve the contribution of changing mean charge to the pressure gradient. Check the single-temperature force calculation before comparing vertical motion and flux loss at fixed runaway seed. [C. Wang et al. (2025), Fig. 1](https://doi.org/10.1088/1741-4326/ad8d66).

![R. Sparago 2025, Fig. 8. Growth rates for an axisymmetric vertical displacement in NSTX versus wall resistivity. Green and blue curves compare full and reduced magnetohydrodynamics.](./figures/sparago_2025_fig8.png)

**Figure S50.** The reduced and full MHD growth rates agree within 5% across the wall resistivity scan. [CORE-008](../core_physics/CORE-008_f_profile_fb_force_balance_xpoint_overwrite_and_neutral_dz.md) can leave the toroidal field inconsistent with an adjusted equilibrium current. [SOLV-009](../solvers_and_timestepping/SOLV-009_broadcast_phys_num_fprofile_fullmhd_split_altcs_rmp_and_live_data.md) can give MPI ranks different field scalings. Check for a current adjustment and a separate field profile file before testing the initial vertical acceleration and fitted growth. [R. Sparago et al. (2025), Fig. 8](https://doi.org/10.1088/1361-6587/adbfb9).

## Volume recombination of deuterium

![Y.C. Liang 2026, Fig. 7. Electron, neutral and nitrogen ion densities and the nitrogen ion fraction in the stationary X-point radiator at 50 ms.](./figures/ycliang_2026_fig7.png)

**Figure S51.** In the core just above the X-point the authors report nitrogen ion densities of 10–15% of the electron density. For [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md), compare the electron map (a) with the nitrogen ion map (c). Reconstruct the charge-weighted density from all ionization stages before using the fraction in (d) to estimate the electron contribution. [Y.C. Liang et al. (2026), Fig. 7](https://doi.org/10.1063/5.0326876).

![Y.C. Liang 2026, Fig. 8. Ionization, recombination, temperature and electrostatic potential in the same stationary plasma.](./figures/ycliang_2026_fig8.png)

**Figure S52.** Use the 1–2 eV region in (c) to locate the source in (b) at 50 ms. For [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md), compare the local deuterium recombination rate with and without nitrogen electrons at the same deuterium density and temperature. Compare the integral as well as the peak. The impurity radiation in Figure S25 is a separate observable. [Y.C. Liang et al. (2026), Fig. 8](https://doi.org/10.1063/5.0326876).

![Y.C. Liang 2026, Fig. 9. Vertical profiles of radiation, temperature, neutral and impurity density, ionization and recombination during increased nitrogen seeding.](./figures/ycliang_2026_fig9.png)

**Figure S53.** At 64 ms the recombination peak in (f) lies below the impurity radiation maximum in (a). Recover the original low-temperature cutoff before testing [PART-045](../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md) in this cold region (b). For [PART-044](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md), separate deuterium volume births from recycling and gas fueling before comparing the neutral profiles in (c). The plotted neutral density cannot determine the ion density threshold. If the fluid used Gears, compare the moving ionization peak in (e) after matching the source history for [PART-047](../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md). If the 50 ms branch used a paired restart, check [PART-048](../particles_and_rng/PART-048_kinetic_restart_impurity_charge.md) separately at the first resumed interval. The next profile in (e) is 8 ms later. [Y.C. Liang et al. (2026), Fig. 9](https://doi.org/10.1063/5.0326876).

![S.Q. Korving 2023, Fig. 7. Kinetic neutral calculations of inner, outer and total target power versus upstream density with and without drifts.](./figures/korving_2023_fig7.png)

**Figure S54.** The inner target load with drifts falls toward zero as upstream density rises. For [PART-044](../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md), first check the original ion sink, marker weights and group list. If the integrated sources differ, repeat the scan and compare the density at which the inner target load falls. The impurity-free benchmark cannot test the contribution of impurity electrons. [S.Q. Korving et al. (2023), Fig. 7](https://doi.org/10.1063/5.0135318).

![S.Q. Korving 2023, Fig. 12. Total divertor power against upstream density after the gas puff. The color scale indicates time and red points show steady states.](./figures/korving_2023_fig12.png)

**Figure S55.** The descending curve up to the 5 ms line is the first comparison for [PART-047](../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md). Record the ionization transfer at every fluid step. The displayed transient points are 100 steps apart. Red points are separate steady states. Korving’s thesis (PDF 137, Figure 3.12) reports the same trajectory. [S.Q. Korving et al. (2023), Fig. 12](https://doi.org/10.1063/5.0135318).

Figures S18–S55 reproduce the cited plots under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), except for Figure S33, which uses [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). The captions and removable boxes are our annotations.

[Main article](./publication_impact_report.md) · [Study selection and evidence](./publication_evidence.md)
