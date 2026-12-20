# Reproducing the temperature dependence of deuterium ionisation

The [PART-046 report](../../particles_and_rng/PART-046_kinetic_2t_temperature_correction.md) compares two representations of the same plasma. [temperature.py](temperature.py) runs `jorek_model600` and `kinetic_main`. It reuses the circular input, mesh integration and atomic tables from the recombination tests. Recombination is disabled in this experiment.

## Run the two builds

Use [the 1T and 2T build procedure](coupled.md#build-the-fluid-and-particle-programs) at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) and [prepare the five hydrogen tables](coupled.md#prepare-the-atomic-data). The measurements used GNU Fortran 15.2 at `-O0`, one rank and one thread, with the macOS MUMPS and serial HDF5 adaptations detailed there. Run from JOREK-DEBUG with Python 3.10 or later, NumPy and h5py. Supply fresh output directories and absolute paths to the builds and tables. With Open MPI the recorded runs used `export OMPI_MCA_btl=self`.

```sh
python3 verification/kinetic_recombination/temperature.py /path/to/1T /path/to/adf11 /tmp/temp-1T
python3 verification/kinetic_recombination/temperature.py /path/to/2T /path/to/adf11 /tmp/temp-2T
```

The driver leaves the input, log, seeded restart, particle restart and fluid state in each case directory. Compare `results.csv` with [1T](temperature_1T.csv) and [2T](temperature_2T.csv). The `xpoint` label denotes only the threshold taken from the X-point input.

## Measure the transfer

Start each run with a uniform ion density of $5\times10^{19}$ m⁻³, no plasma flow and a neutral density of $10^{17}$ m⁻³. Place one stationary D marker at each of the 960 quadrature points with a weight proportional to its volume. Use one implicit Euler step with one particle interval, deterministic weight reduction and no puffing, charge exchange, background impurity charge or wall source.

1. Subtract the final sum of active neutral weights from their initial sum to obtain `ionised_D`. The 960 markers remain active. Use $-\log(1-N_{\rm ionised}/N_{\rm initial})/(n_e\Delta t)$ to recover `scd_m3_s`.
2. Integrate the final density minus its initial value using the toroidal volume element at each Gauss point. The driver requires `fluid_gain` and `ionised_D` to agree within $2\times10^{-8}$ of the initial neutral inventory. The disabled-reaction control leaves a residual of about two million ions in a plasma containing about $10^{22}$ ions.
3. Read `line_W` from the particle radiation log, in watts. The driver checks the ionisation and radiation responses independently. The 10 eV rate coefficients are $9.70108\times10^{-15}$ and $1.48113\times10^{-14}$ m³/s in 1T and 2T. They remain unchanged at 0.25 μs.

## Compare temperatures just above the atomic cutoff

For equal raw temperatures $t$ and correction scale $H=19.86734$ eV, the `_expected` cases run with $C_H(2t)/2$ as the input temperature and negligible smoothing. The `_effective` cases instead use $C_H(t)$. These independent lookups use the same atomic data as the coupled run. The driver requires each original 2T result to agree with the `_effective` case and each 1T or corrected 2T result to agree with the `_expected` case.

| Label | Raw temperature (eV) | Expected lookup (eV) | 2T lookup (eV) | Ratio of 2T to 1T ionisation coefficients |
|---|---:|---:|---:|---:|
| `near_cutoff` | 1.01 | 5.79060 | 11.42193 | 3.609 |
| `edge` | 2 | 5.97230 | 11.57789 | 3.414 |
| `cool` | 5 | 6.80627 | 12.15758 | 2.714 |

In `below_cutoff`, both raw temperatures are 0.99 eV and both reactions switch off. In `near_cutoff_reference`, they are 1.01 eV and `T_min_neg=1.d-8` sets the correction scale explicitly to the value obtained from the default `T_1`. The three builds agree at $7.21164\times10^{-20}$ m³/s. With `T_min_neg=4.d-4` the 1.01 eV rate coefficients are $3.27386\times10^{-15}$ and $1.18147\times10^{-14}$ m³/s in 1T and 2T. Their ratio isolates the temperature convention at a fixed correction scale. Changing the scale globally also changes the baseline physics.

At 10 eV compare `xpoint` with `reference` (negligible smoothing), `half_threshold` and `effective` (the temperature predicted by the full threshold applied to one species). At 25 eV compare `warm` with `warm_reference`.

## Isolate the temperature conversion

In a disposable copy of the **2T build only**, replace the two corrected returns at [lines 323 and 328](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L320-L329) with the following expressions, keeping each line in its original location. Leave the raw returns and all other calculations unchanged.

```fortran
  T_e = corr_neg_temp(2.d0 * P(ii_Te)) * (0.5d0 * T_norm)
    if (present(T_i)) T_i = corr_neg_temp(2.d0 * P(ii_Ti)) * (0.5d0 * T_norm)
```

Rebuild `kinetic_main` in that copy with `make -j5 kinetic_main`. Run from JOREK-DEBUG.

```sh
python3 verification/kinetic_recombination/temperature.py /path/to/2T-control /path/to/adf11 /tmp/temp-control --corrected
```

The [corrected 2T data](temperature_corrected_2T.csv) recover the 1T ionisation and line power at all five temperatures above the cutoff. The `below_cutoff` case stays inactive. The option changes only the expected comparisons in the Python driver.

## Separate observation at cold ion temperatures

With $T_e=10$ eV and `T_min_neg=1e-8`, lowering $T_i$ from 1.01 to 0.99 eV switches off both reactions. The `warm_ion` and `cold_ion` rows reproduce this in both 2T builds. The [raw ion temperature cutoff](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L393-L401) was [added explicitly](https://github.com/iterorganization/JOREK/commit/f09338aea76684fd42d5a04478ba243705ef7706). The electron rate tables take density and electron temperature, but the code applies the same cutoff to multiple processes. Whether the model intends to suppress all reactions in this region requires clarification. This observation is outside PART-046 and has no separate severity rating.
