# Reproducing SRC-007

Both tests use JOREK [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). Run the commands from this directory. The CSV files record GNU Fortran 15.2 on Apple Silicon. Optimisations that reassociate the volume ratio may move the rounding boundary.

[SRC-008](size_order.md) uses the same fluid setup to isolate the effect of unequal radii while keeping species counts exact.

## Initialisation only

```sh
python3 probe.py /path/to/JOREK
```

[`probe.py`](probe.py) compiles [lines 696–816 of the original initialiser](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L696-L816) with `-O2 -fdefault-real-8 -fdefault-double-8 -DWITH_Impurities -fcheck=all`. This needs Python and GNU Fortran. There is no MPI or atomic data dependency. The driver supplies the scalar inputs, local arrays and a shard type containing the two fields used in the block. It reconstructs inventories from the resulting species fractions and radii.

Compare with [`probe.csv`](probe.csv). All cases use equal radii and both solid number densities set to $6\times10^{28}$ atoms per cubic metre. Case 1 requests $10^{19}$ Ar and $1.9\times10^{20}$ D atoms. Case 2 increases only Ar to the next larger binary64 number. Cases 3 and 4 use Ne at the original dose with ablation models 2 and 3. Case 5 uses 100 shards with $10^{19}$ Ar and $9.9\times10^{20}$ D. Case 6 multiplies both original requests by ten. The sum of species fractions counts pure impurity shards in all cases except case 4, where all shards are mixed.

## Three fluid steps

The tested executable used a fresh source copy, local macOS build settings and HDF5/MUMPS compatibility changes. The SPI and model600 source files were unchanged. Use a configured build with MUMPS, FFTW, HDF5, double precision and the following model options.

```sh
./util/config.sh model=600 n_tor=1 n_coord_tor=1 l_pol_domm=0 n_plane=1 \
  n_period=1 n_coord_period=1 with_vpar=.true. with_rho=.true. \
  with_TiTe=.true. with_neutrals=.false. with_impurities=.true. with_refluid=.false.
make -j5 jorek_model600
```

The measured executable used `-O0`. Use Python 3.9 or later with NumPy and h5py. Provide the two [OPEN-ADAS](https://open.adas.ac.uk/adf11) ADF11 charge-balance tables listed below in one directory. The runner copies only those files. The [input](input) starts at about 2 eV, below JOREK's default `Te_eV_min=5` radiation threshold. Messages about absent optional radiation and charge-exchange files are expected in this controlled test. Supply the complete atomic data when studying hotter plasmas.

| File | SHA-256 of tested data |
|---|---|
| `acd89_ar.dat` | `3ba8acbc35e003c965b9a028453fa5d5d9528f3fe5059dda58835dda6eef6d77` |
| `scd89_ar.dat` | `e2ac77e05fc5ac8f68ffdde261f8d13b1abc6d626cfc9cbc471ff66a83e1447a` |

```sh
python3 run_model.py /path/to/jorek_model600 /path/to/tables /tmp/new_spi_run
```

Choose a new output directory. [`run_model.py`](run_model.py) launches the executable directly as one MPI rank with one OpenMP thread, writing separate inputs, logs and HDF5 snapshots in `exact/` and `next/`. The sole input change is `spi_quantity`. The small circular geometry uses implicit Euler, an initially uniform D plasma and a single injector at $R=10.10$ m, $Z=0.10$ m. The 20 shards have identical velocities and no angular spread.

Compare the rows with [`measured.csv`](measured.csv). Step 0 is the saved state before ablation. Steps 1–3 are 10 ns apart. The reader uses `spi_species_arr`, `spi_radius_arr` and `spi_abl_arr`. For impurity fraction $f_i$ and radius $r_i$, the number of Ar atoms in the solids is $(4\pi/3)(6\times10^{28})\sum_i f_i r_i^3$. Substituting $1-f_i$ gives the D inventory. The ablation rate is $\sum_i f_i\,\mathrm{spi\_abl}_i$. The last column is the maximum absolute nodal value of the ninth field, `rho_imp`, from `values[8,0,0,:]` in this build. It measures the evolved mass density in code units.

## Holding the requested dose fixed

The [count control](round_count.py) edits a disposable build tree. It replaces the computed count $x$ with its nearest integer when their difference is at most $8\epsilon\max(1,|x|)$, where $\epsilon$ is the binary64 machine epsilon. It leaves the original truncation in place for other values. This is one way of testing the cause. The choice of tolerance is illustrative.

```sh
python3 round_count.py /path/to/disposable-copy
make -C /path/to/disposable-copy -j3 jorek_model600
python3 run_model.py /path/to/disposable-copy/jorek_model600 /path/to/tables /tmp/new_spi_control
```

Compare [the results](rounded.csv) with [the original run](measured.csv). With unchanged input the nominal case now has one Ar shard, and its ablation and density agree with the adjacent-dose calculation at every reported step. The neighbouring case itself is unchanged.

## Sensitivity to the JET inventories

[Stein-Lubrano et al. (2024), Table 1 and Section 7](https://doi.org/10.1088/1741-4326/ad1d10) give experimental inventories for JET pulses 95709 and 95711 and the change in simulated shard count from 111 to 32. The [probe](jet_probe.py) treats the printed values of 2.46 × 10²² Ne atoms and 5.74 × 10²¹ D atoms as exact inputs. The paper describes a distribution of shard sizes and velocities. Here all relative radii are equal so the inventory change from one reassigned shard is easy to interpret. The original plume data and solid densities are unknown.

```sh
python3 jet_probe.py /path/to/JOREK
```

The runner compiles the original initialization block and a second copy with the same near-integer tolerance as [the count control](round_count.py). It leaves the checkout unchanged. The [eight comparisons](jet_probe.csv) give solid number densities in units of 10²⁰ m⁻³. For solid densities $d_{Ne}$ and $d_D$ the exact volume target is $N(30d_D)/(30d_D+7d_{Ne})$. The runner checks the control against that rational expression for separate shards. In the mixed branch every shard contains neon and the target is diagnostic only.

Only case 3 changes under the correction. With 111 separate shards and both densities set to 5.958 × 10²⁸ m⁻³, the binary64 target falls just below 90. The original assignment gives 89 neon shards and 22 deuterium shards. The control restores 90 and 21 at the same input. With 32 shards the equal-density target is 960/37, so truncation to 25 is unchanged. The two default densities give fractional targets for both counts. With mixed fragments the two inventories agree with the inputs to floating-point precision. These checks cover initialization only. They do not measure ablation or radiation in the JET runs.
