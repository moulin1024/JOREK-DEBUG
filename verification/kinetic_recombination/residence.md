# PART-050 reproduction for deuterium line radiation

[PART-050](../../particles_and_rng/PART-050_neutral_line_radiation.md) compares the original line energy with the integral of a decaying neutral population. The tests use the coupled fluid and particle programs at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be).

## Build and run

Follow the [coupled build and atomic data instructions](coupled.md) for 1T and 2T, including the serial HDF5 setting if needed. These runs used GNU Fortran 15.2 at `-O0`, MUMPS, one MPI rank and one OpenMP thread, Python with NumPy and h5py, and the five checked hydrogen 96 tables. For each configuration keep an original build and make a disposable copy. The [control script](residence_control.py) edits the particle source file in the copy. It scales the line energy by the mean survival fraction under the ionisation law already in the code. For $x\le10^{-6}$ it uses $1-x/2$. It leaves the ionisation probability unchanged.

From the JOREK-DEBUG root, use absolute paths for `original`, `control` and `tables`. Repeat with the other temperature build and a fresh output directory.

```sh
v="$PWD/verification/kinetic_recombination"
out=$(mktemp -d)
export OMPI_MCA_btl=self
python3 "$v/residence_control.py" "$control"
make -C "$control" -j4 kinetic_main
python3 "$v/residence.py" "$original" "$control" "$tables" "$out/uniform"
```

Run the X-point test with the **1T** paths only. Keep the original wall code in both builds.

```sh
python3 "$v/residence_xpoint.py" "$original" "$control" "$tables" "$out/xpoint"
```

## Independent checks

The [uniform runner](residence.py) fills a circular mesh with 960 stationary deuterium markers at quadrature points. The starting neutral density is $10^{17}$ m⁻³. For each plasma state it first measures the fraction $f$ of the neutral population lost to ionisation with radiation off, then measures emission $E_0$ with ionisation off. The reference loss over the fluid step is $E_0 f/[-\log(1-f)]$. This uses the measured survival and power without reading the rate coefficients from the control. In a split step with $k$ equal particle intervals, the original line loss divided by that reference should be $x/(1-e^{-x})$ with $x=-\log(1-f)/k$.

* `results.csv` gives the [1T](residence_1T.csv) and [2T](residence_2T.csv) single-interval comparisons. `line_J` integrates the logged power over 0.5 μs. `fluid_loss_J` subtracts the final integrated thermal energy from that of the ionisation-only run. It measures total thermal energy for 1T and electron energy for 2T. Small differences from the logged loss include the [finite pressure update](../../rmhd_core/RMHD-040_model600_pressure_time_update.md). `preset_kill` restores the preset marker removal threshold. The 500-step case omits the particle step setting to use the 1 ns preset.
* `pulse.csv` gives the [1T](residence_pulse_1T.csv) and [2T](residence_pulse_2T.csv) six-interval histories for 100 times the initial neutral density. `fluid_gain` is cumulative. `line_J` is per interval. `mean_Te_eV` is density weighted. The seeded restart, fluid fields, inputs and logs are retained in the output tree.
* [`residence_xpoint.csv`](residence_xpoint.csv) gives the first coupled interval for two fluid initial states. The [X-point runner](residence_xpoint.py) uses the [wall test setup](../kinetic_wall_flux/README.md) with deuterium only, hydrogen 96 coefficients and synthetic D reflection fits. It prepares the equilibrium before and after the regression case's 30 fluid steps and compares the two line integrals independently for each state. The recorded power excludes the separate charge exchange diagnostic. Ion counts agree within the precision of the log.

## Cross-check with the two wall controls

For the additional warm pairs, set `side` and `clip` to the [two diagnostic wall builds](../kinetic_wall_flux/README.md). Make separate copies of the 1T line control at `both_side` and `both_clip`. The two added pairs each hold the wall treatment fixed while changing the radiation calculation.

```sh
w="$PWD/verification/kinetic_wall_flux"
git -C "$both_side" apply "$w/side.patch"
git -C "$both_clip" apply --unidiff-zero "$w/clip.patch"
make -C "$both_side" -j4 kinetic_main
make -C "$both_clip" -j4 kinetic_main
python3 "$v/residence_xpoint.py" "$original" "$control" "$tables" "$out/pairs" \
    --side "$side/kinetic_main" "$both_side/kinetic_main" \
    --clip "$clip/kinetic_main" "$both_clip/kinetic_main"
```

This full command generates all rows of the saved CSV. Without the two additional flags, the script produces just the four rows marked `native`. Compare the first wall rate, the ion count and the emission within each pair. The recycling rates also provide an independent comparison with the first interval of [PART-051](../kinetic_wall_flux/flux.csv).
