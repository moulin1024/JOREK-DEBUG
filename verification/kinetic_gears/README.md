# Coupled ionisation pulse for PART-047

[PART-047](../../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) compares the actual loss of kinetic D atoms with the integrated change of the model600 ion density. [pulse.py](pulse.py) advances the full particle and fluid equations on a 60-element circular mesh. It uses the [same input template](../kinetic_recombination/circular.in), quadrature and SI normalisation as PART-044.

The [sustained puff and Crank–Nicolson controls](sustained.md) test a step change midway through steady injection and compare the default integrator with Gears. The [fixed-step follow-up](fixed_step.md) tracks the decay after a pulse.

## Reproduction

Use JOREK [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). Follow the [build instructions](../kinetic_recombination/coupled.md#build-the-fluid-and-particle-programs) for one or both temperature builds. Supply both `jorek_model600` and `kinetic_main` in each build directory. Use Python 3.10 or later with NumPy and h5py. Place the [five hydrogen tables](../kinetic_recombination/SHA256SUMS) in one directory using the [data instructions](../kinetic_recombination/coupled.md#prepare-the-atomic-data). The script checks their SHA-256 digests.

From the JOREK-DEBUG root, run with fresh output directories. Replace the build and data paths.

```sh
python3 verification/kinetic_gears/pulse.py /path/to/1T /path/to/adf11 /tmp/pulse-1T
python3 verification/kinetic_gears/pulse.py /path/to/2T /path/to/adf11 /tmp/pulse-2T
```

The recorded runs used GNU Fortran 15.2 at `-O0`, Open MPI 5.0.7 with `OMPI_MCA_btl=self`, one rank, one thread and the local macOS MUMPS and serial HDF5 build adjustments described in the linked instructions. The particle restart reader is unused. The pulse uses `restart_particles=.false.` throughout. The original particle driver and the version with the serial particle restart read adjustment gave identical density gains to the ten decimals recorded here.

The script retains each input, log, HDF5 state and a combined `results.csv` with 84 rows per build. A pass at this revision ends with `PASS. Reproduced PART-047 and the Euler controls.` This checks for the reported discrepancy. A corrected scheme should instead track the cumulative ionisation loss throughout the run.

## Experiment

The script generates a circular magnetic equilibrium and sets uniform deuterium density to 5 × 10¹⁹ m⁻³ and both temperatures to 100 eV. It clears the restart increments and parallel velocity. Density and temperature are free at the fixed boundary. There is no prescribed fluid source, diffusion, thermalisation, recombination, charge exchange, neutral collision or radiation. A single neutral group has a fixed random seed and `part_kill_ratio=0` for continuous weight reduction.

Steps 1 and 2 have no particles. A valve inside the plasma injects 384 neutral markers at step 3. The pulse has area 10¹⁵ atoms and the log confirms the realised weight. The requested particle step is 0.5 μs and JOREK adjusts the substeps to fit each fluid interval. The first three fluid intervals are 20 μs. The next eleven are all 2, 20 or 40 μs. The runner repeats each schedule with Gears and implicit Euler.

## What to check

In [1T](pulse_1T.csv) and [2T](pulse_2T.csv), `ratio` is the fourth fluid interval divided by the third. The runner checks each fluid interval from HDF5 and the cumulative kinetic time from the log.

- `lost_D` is the reported number of ionisations during the interval. `live_D` is the sum of remaining marker weights after the step. The script checks the particle balance after each step and independently sums active D weights in the final particle restart.
- `projected_D` is the integral of the first kinetic auxiliary field, converted to a number of D atoms with the normalised fluid interval and density scale. The phase-space loss and the projected transfer agree to within 10⁻⁸ of the pulse.
- `gain_over_puff` is the integral of the fluid density change since initialisation divided by 10¹⁵. The calculation subtracts the initial 0.5 normalised density at the 4 × 4 Gauss points before volume integration. It also checks the reconstructed total against `density_tot_t`.
- `recurrence_over_puff` is the gain predicted from the projected transfers and the time coefficients in [the report](../../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md#2-where-the-exchange-changes). The allowed absolute difference from the observed gain fraction is 2 × 10⁻⁶.

The marker weight remaining at step 3 is below 0.001 atoms. At step 14 the Gears gain fractions are 0.675000, 0.999998 and 1.466662. The Euler gains stay within 2 × 10⁻⁶ of unity from step 3 onwards for all schedules. These fractions describe the isolated pulse transferred into the plasma.

The [source history control](control.md) gives the temporary Fortran change and a second run that recovers the transferred inventory at each step.

The [fixed-step comparison](fixed_step.md) samples the first 100 intervals of a pulse at two time resolutions reported in the literature.
