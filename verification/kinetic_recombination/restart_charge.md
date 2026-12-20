# Reproducing PART-048 in the coupled kinetic driver

The [1T results](restart_charge_1T.csv) and [2T results](restart_charge_2T.csv) compare an uninterrupted calculation, an ordinary restart and a restart with only the projected impurity charge restored. The [report](../../particles_and_rng/PART-048_kinetic_restart_impurity_charge.md) traces the rate change into the fluid.

## Build and run

Follow the [model600 build and atomic data instructions](coupled.md) at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). The same one-rank builds were used here, including the serial HDF5 restart read on macOS, GNU Fortran 15.2 at `-O0`, Open MPI 5.0.7 and one OpenMP thread. Use Python 3.10 or later with NumPy and h5py. Set `tables` to the directory containing the five verified [hydrogen 96 files](SHA256SUMS). Run from the JOREK-DEBUG root with new output directories.

```sh
export OMPI_MCA_btl=self
v=verification/kinetic_recombination
python3 "$v/restart_charge.py" /path/to/1T "$tables" /tmp/charge-1T
python3 "$v/restart_charge.py" /path/to/2T "$tables" /tmp/charge-2T
```

These commands test the original physics and produce `results.csv` in each output directory. To reproduce the `restored` rows, first make disposable copies of both configured build trees. In each copy insert the [single-group charge control](restore_charge.inc) immediately before the main loop counter is set. Run the following in the same shell from JOREK-DEBUG.

```sh
for b in /path/to/1T-control /path/to/2T-control
do
    python3 - "$b/particles/kinetic_main.f90" "$v/restore_charge.inc" <<'PY'
from pathlib import Path
import sys
source, control = map(Path, sys.argv[1:])
text = source.read_text()
key = "\nsim%istep_fluid = 0\n"
assert text.count(key) == 1 and "RESTORED_CHARGE" not in text
source.write_text(text.replace(key, "\n" + control.read_text() + key))
PY
    make -C "$b" -j3 kinetic_main
done
python3 "$v/restart_charge.py" /path/to/1T "$tables" /tmp/full-1T --control /path/to/1T-control
python3 "$v/restart_charge.py" /path/to/2T "$tables" /tmp/full-2T --control /path/to/2T-control
```

The driver creates `restore_imp_q` only for the control restart. The extra code reads `aux_values` and copies one mapped charge component to the new projection. It retains the original source accumulators, reaction rates, time integration and particle restart. This control assumes one rank, a matching mesh, unchanged group order and a single kinetic impurity species.

## How to read the measurements

The [runner](restart_charge.py) starts with 60 bicubic elements, 960 stationary deuterium markers at quadrature points and the same number of nitrogen markers. Initial ion and neutral densities are $5\times10^{19}$ and $10^{17}$ m⁻³, respectively. Both temperatures start at 10 eV. Only deuterium ionisation and line radiation are enabled. Nitrogen has fixed charge 1 or 0. No wall interaction, charge exchange, volume recombination, puff or stochastic killing contributes. Implicit Euler avoids the Gears source history effect.

For each case a short run produces a pair of checkpoints. The runner compares `values`, `deltas` and `aux_values` at the split against the same snapshot in the uninterrupted run. Both continuations use the same end index, particle time and fluid time. The [known clock offset](../../particles_and_rng/PART-015_kinetic_main_step1_double_tnow_and_variable_dt_inductive_ephi.md) is present in both branches. For example, at step 2 the particle time is 1 μs and the fluid timestamp is 1.5 μs with 0.5 μs intervals. The first common interval builds the initial projection. All differences quoted here occur after the split.

| Case | Nitrogen charge density (m⁻³) | Fluid interval (μs) | Particle steps per interval | Compared intervals |
|---|---:|---:|---:|---|
| charged | $5\times10^{19}$ | 0.5 | 1 | 2 |
| neutral | 0 | 0.5 | 1 | 2 |
| dilute | $5\times10^{18}$ | 0.5 | 1 | 2 |
| half | $5\times10^{19}$ | 0.25 | 1 | 2 |
| subcycle | $5\times10^{19}$ | 0.5 | 4 | 2 |
| later | $5\times10^{19}$ | 0.5 | 1 | 4–8 |

`ionised_D` is the loss of surviving marker weight between the split and the end. `fluid_gain` independently integrates the increase in deuterium ion density over the same intervals. They agree within the runner's relative tolerance of $10^{-6}$. `first_ionised_log` is the lower precision count from the first compared interval. `first_line_W` and `last_line_W` are the reported powers for the first and last compared intervals. `max_field_delta` is the largest absolute difference from the uninterrupted fluid `values` array in code units. It is zero for all twelve restored cases and both ordinary neutral restarts.
