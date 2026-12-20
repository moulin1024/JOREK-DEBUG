# Supplementary figures from JOREK studies

In the interactive figures, boxes mark the quantities to recheck in the original simulations. They do not measure the effect of a correction. Select a figure to open the unmarked original at full resolution.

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

**Figure S6.** Context only. Larger plasmas have higher peak effective heat conductivity in panel (b). The particle projection check in [PART-019](../particles_and_rng/PART-019_project_particles_mpi_rank_crash_swapped_rhs_dims_and_empty_rank_io_oob.md) concerns a separate linear growth rate comparison in TCV. [Bécoulet et al. (2026), Fig. 26](https://doi.org/10.1088/1361-6587/ae533d).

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

**Figure S11.** Simulation 4 matches the early power rise. Compare the later power rise at 4.8–6.7 ms and the toroidal peaking factor at 3–5 ms. Confirm the radiation tables and fragment depletion law used for the simulated emissivities before testing [CORE-001](../core_physics/CORE-001_adas_radiation_clamped_density_cancellation.md) and [SRC-003](../sources_and_injection/SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md) against the Emis3D reconstructions. [Stein-Lubrano et al. (2024), Fig. 28](https://doi.org/10.1088/1741-4326/ad1d10).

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

[Main article](./publication_impact_report.md) · [Study selection and evidence](./publication_evidence.md)
