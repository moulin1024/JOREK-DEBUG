# Sustained deuterium injection and the Crank–Nicolson control

The [PART-047 report](../../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) derives the closed particle balance. This experiment asks whether a step change can leave an inventory difference when it occurs **during steady injection**, well before switch-off. Each temperature build uses six sustained runs and three additional single-pulse controls.

## Reproduction

Use the [same executables and atomic data](README.md#reproduction) as the pulse experiment at JOREK [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). The runs use one MPI rank and one OpenMP thread, GNU Fortran 15.2 at `-O0` and the macOS serial HDF5 and MUMPS adjustments documented in the [build instructions](../kinetic_recombination/coupled.md). The particle restart reader is inactive. From JOREK-DEBUG, choose fresh directories and set `tables` to the directory containing the five verified hydrogen 96 files.

```sh
export OMPI_MCA_btl=self
python3 verification/kinetic_gears/sustained.py /path/to/1T "$tables" /tmp/sustained-1T
python3 verification/kinetic_gears/sustained.py /path/to/2T "$tables" /tmp/sustained-2T
```

The [driver](sustained.py) writes inputs, logs and HDF5 states in the run directories. It produces [1T](sustained_1T.csv) and [2T](sustained_2T.csv) sustained-puff measurements, plus [1T](pulse_cn_1T.csv) and [2T](pulse_cn_2T.csv) single-pulse controls. In JOREK the input spelling for Crank–Nicolson is `Crank-Nicholson`.

## Timing and checks

The [pulse setup](pulse.py) supplies a closed circular plasma at 100 eV and $5\times10^{19}$ ions/m³. The first two 20 μs intervals contain no particles. Each active interval introduces 64 deuterium markers. JOREK samples the [valve rate at the end of the interval](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_puffing.f90#L425-L435). Short linear ramps give a sampled rate of $5\times10^{19}$ atoms/s during injection and zero outside it. The measured marker weight introduced is $8\times10^{15}$ atoms in every run.

The first four active intervals are 20 μs each. Starting at step 7, the next 80 μs take eight, four or two intervals. The new interval remains in use for eleven further steps without injection. The final times differ because the same number of steps is allowed for decay in each case.

- `ratio` is the step size from step 7 onward divided by 20 μs. `injected_D` and `live_D` come from the weight diagnostics. `lost_D` equals the injected weight minus the change in surviving weight. The driver checks this against the printed ionisation count and checks the final particle restart.
- `projected_D` is the integral of the projected ionisation rate times the actual interval. It agrees with the marker loss to within $10^{-8}$ of the dose per step. `cumulative_projected_D` sums these contributions.
- `ion_gain` integrates the fluid density change since initialisation. `recurrence_gain` sums the increments predicted from the projected transfers and the actual time coefficients. Their allowed difference is $2\times10^{-6}$ of the dose at each step. This criterion tests the original implementation. A corrected Gears calculation should instead track the cumulative transfer.
- `error_over_dose` is the difference between `ion_gain` and `cumulative_projected_D` divided by the total dose. Positive values mean excess fluid ions.

## Observations

| Interval from step 7 | Gears at switch-off, 1T | Gears at final step, 1T | Gears at final step, 2T |
|---|---:|---:|---:|
| 10 μs | −6.20% | −3.08% | −3.08% |
| 20 μs | −6.25% | under 0.00002% | under 0.00002% |
| 40 μs | −6.34% | +6.14% | +6.14% |

The percentages refer to the transferred count. Doubling the interval gives an excess of about $4.91\times10^{14}$ ions, roughly $5\times10^{-8}$ of the initial plasma inventory. At fixed interval the late residual is comparable to the numerical error. The Crank–Nicolson control agrees with cumulative transfer within $2\times10^{-6}$ of the dose throughout. Repeating the original single-interval pulse with Crank–Nicolson gives a largest discrepancy below $1.7\times10^{-7}$ of that pulse.

**Limit of the isolated calculation.** An exploratory 1T calculation used the X-point input's puff rate of $7\times10^{22}$ atoms/s, 40 markers per active interval and a starting interval of 10 code units (6.483 μs here), still on the small circular mesh. At step 4, before any scheduled change, the integrated fluid gain differed from the isolated recurrence by about $2.46\times10^{-4}$ of one interval's dose. That exceeds the balance tolerance. The cause was not isolated. This trial is excluded from the reported comparisons. The controlled measurements establish the time-integration mechanism only. Quantifying a discharge requires the full density balance, including other sources, transport and wall fluxes.
