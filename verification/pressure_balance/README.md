# Cold fueling and pressure balance in model600

[RMHD-040](../../rmhd_core/RMHD-040_model600_pressure_time_update.md) compares the full `jorek_model600` executable with a diagnostic build. Both use the default Crank–Nicolson settings and one linear solve per step. The runner uses Python 3, NumPy, h5py, the [circular input](../kinetic_recombination/circular.in) and [quadrature and launcher](../kinetic_recombination/coupled.py). Only the fluid program runs. There are no atomic data files or particle groups.

## Build and run

Prepare two clean build trees at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) with machine-specific `Makefile.inc` files for MPI, MUMPS, FFTW and HDF5. In each JOREK root, run the following commands with `with_TiTe=.false.` for 1T and `with_TiTe=.true.` for 2T.

```sh
./util/config.sh model=600 n_tor=1 n_coord_tor=1 l_pol_domm=0 n_plane=1 \
    n_period=1 n_coord_period=1 with_vpar=.true. with_rho=.true. \
    with_TiTe=.false. with_neutrals=.false. with_impurities=.false. with_refluid=.false.
make -j3 jorek_model600
```

The recorded runs used GNU Fortran 15 at `-O0`, one MPI rank and one OpenMP thread, with local macOS build settings and MUMPS and serial HDF5 compatibility changes. The stock energy rows match the pinned source. Keep the four-point quadrature rule in each poloidal direction and the default bicubic elements.

From the JOREK-DEBUG root, set the build directories and run with fresh output paths.

```sh
one=/path/to/1T
two=/path/to/2T
out=$(mktemp -d)
testdir=verification/pressure_balance
python3 "$testdir/pressure.py" "$one/jorek_model600" 1T "$out/stock_1T"
python3 "$testdir/pressure.py" "$two/jorek_model600" 2T "$out/stock_2T"
```

For the diagnostic controls, make disposable copies of both configured source trees. [mass_control.py](mass_control.py) edits three mass coefficients in the supplied copy in place. It adds `tstep*particle_source(ms,mt)` to the density multiplying each temperature increment at lines 3389, 3758 and 4202. This equals the density increment only in the uniform experiment with this prescribed source. Use it solely to isolate the missing product.

```sh
one_control=/path/to/disposable-1T
two_control=/path/to/disposable-2T
python3 "$testdir/mass_control.py" "$one_control"
python3 "$testdir/mass_control.py" "$two_control"
make -C "$one_control" -j3 jorek_model600
make -C "$two_control" -j3 jorek_model600
python3 "$testdir/pressure.py" "$one_control/jorek_model600" 1T "$out/control_1T" --control
python3 "$testdir/pressure.py" "$two_control/jorek_model600" 2T "$out/control_2T" --control
```

Each output directory contains `pressure.csv` and case subdirectories with inputs, logs and HDF5 restarts. Compare with [stock 1T](stock_1T.csv), [stock 2T](stock_2T.csv), [control 1T](control_1T.csv) and [control 2T](control_2T.csv). Run `python3 verification/verify_all_derivations.py` for a separate recurrence check on the recorded data.

## What the experiment measures

[pressure.py](pressure.py) initializes a circular equilibrium and sets uniform density 0.5 and total temperature 0.002 in the restart. In 2T each species starts at 0.001. The stream function, vorticity, parallel velocity and prior increments are zero. Density and temperature have free boundary values. Particle diffusion, heat conduction, viscosity, resistivity, external heating and thermalization are off. Density and temperature stay above the regularization thresholds. The only imposed source is a flat particle profile with `particlesource_psin=5` and `particlesource_sig=0.02`.

Every fueling interval lasts ten normalized time units, about 6.48 μs on this mesh and normalization. For total fractional addition $f$ the prescribed normalized source is $0.5 f/10$. The script uses `n_on` equal steps. For selected cases it continues from the final restart with the source off for another ten steps of the same size, reported as `n_off=10`.

The script checks the logged scheme and Newton flag and reconstructs $∫ρT dV$ from the final fields at 4 × 4 Gauss points on each element. It independently checks JOREK's `thermal_tot_t` at every step relative to the zero-source run. For $k$ elapsed fueling steps and $a=f/N$, the predicted fraction is $1-ka^2/[1+(k-1)a]$. The hold leaves $k$ fixed. The diagnostic build predicts unity. The script also checks density gain, equality of both species temperatures in 2T and small stream function and parallel velocity.

In both stock builds, doubling density over 20 steps gives `p_over_p0=0.9743589744` after fueling and after the hold. The diagnostic builds give unity within $10^{-9}$. The one-step and sixfold-density cases are stress tests. These data quantify the chosen forcing and step sizes only.
