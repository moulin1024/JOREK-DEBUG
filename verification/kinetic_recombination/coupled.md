# Coupled runtime checks for PART-044 and PART-045

Both findings reproduced with `jorek_model600` and `kinetic_main` built in one- and two-temperature configurations. The source revision is [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). The [1T measurements](coupled_1T.csv) and [2T measurements](coupled_2T.csv) contain the volume, initial conditions, integrated counts and continuum comparisons. The tests use a small controlled torus. They do not measure changes in a specific experimental discharge.

## Reproduction

### Build the fluid and particle programs

Start with two clean JOREK source trees at the revision above. In each root, prepare a machine-specific `Makefile.inc` with MUMPS, FFTW and HDF5. Run the following commands from that root. The configuration script edits the build settings in place.

```sh
./util/config.sh model=600 n_tor=1 n_coord_tor=1 l_pol_domm=0 n_plane=1 \
    n_period=1 n_coord_period=1 with_vpar=.true. with_rho=.true. \
    with_TiTe=.false. with_neutrals=.false. with_impurities=.false. with_refluid=.false.
make -j5 kinetic_main jorek_model600
```

Use `with_TiTe=.true.` for the second build. Keep the default bicubic elements and four Gauss points in each poloidal direction. The tested builds used GNU Fortran 15.2 at `-O0`, Open MPI 5.0.7, one rank and one thread. Use the normal JOREK build settings for your machine. The macOS run used the local build, MUMPS and serial HDF5 compatibility changes. For serial HDF5, the temporary builds also selected the existing serial file-access path at [the particle restart read](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L130-L134) with `read_action(filename='part_restart.h5',use_hdf5_access_properties_in=.true.)`. The [reader negates this flag](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L461-L480). A parallel HDF5 build can use the original call. All reaction, projection, marker, assembly and time-stepping calculations used the original physics code.

### Prepare the atomic data

Use Python 3.10 or later with NumPy and h5py. Place all five hydrogen `.dat` files listed in [SHA256SUMS](SHA256SUMS) directly in one directory. The runner checks each file before starting. If the tables are unavailable locally, run the following from the JOREK-DEBUG root to fetch them from [OPEN-ADAS](https://open.adas.ac.uk/adf11) into a fresh directory.

```sh
tables=$(mktemp -d)
(
    cd verification/kinetic_recombination
    python3 -c 'from pathlib import Path; import sys; from run import load_tables; load_tables(Path(sys.argv[1]), None)' "$tables"
)
```

### Run the two configurations

Run from the JOREK-DEBUG root. Replace the build paths with the directories containing the executables. If using existing tables, set `tables` to their absolute directory. Use new output paths for every run. The runner launches each executable directly as a single MPI rank. The tested Open MPI runs used `export OMPI_MCA_btl=self` in the same shell.

```sh
python3 verification/kinetic_recombination/coupled.py /path/to/1T "$tables" /tmp/recomb-1T
python3 verification/kinetic_recombination/coupled.py /path/to/2T "$tables" /tmp/recomb-2T
```

The [runner](coupled.py) first computes a fixed-boundary circular equilibrium using the [input template](circular.in). Each case receives a fresh copy. The runner sets the density and temperature fields to uniform values, zeros their derivative degrees of freedom, parallel velocity and restart increments, and retains the magnetic equilibrium. The fluid advances with implicit Euler, with free density and temperature at the boundary, zero imposed particle and heat sources, zero heat and particle diffusion and thermalisation off. The test removes the default ion and electron heating terms separately in 2T. Leaving those sources on changes the temperature in the dilute case and obscures the constant-state comparison.

The grid has 60 elements, 72 nodes and a volume of 197.350679 m³. Each build runs 29 coupled cases including the empty particle restart template and controls. The output directory retains every input, log, seed file where applicable, HDF5 restart and `results.csv`. The 14 rows of `results.csv` summarise the active cases with matched recombination-off controls. The other cases include those controls, the template and the ionisation check.

Both runs should end with `PASS. Reproduced PART-044 and PART-045 with coupled particle and fluid steps.` Here a pass means the numerical discrepancies are present at the pinned revision. For PART-044, compare the `ratio` column in `floor` and `lowered`. For PART-045, compare `charged_1.7` with `neutral_1.7` and half of `dense_1.7` in the 2T `pressure_estimate_W_m3` column. A second run of all 58 cases produced byte-identical CSV files on the test machine. Across machines use the numerical tolerances in the runner.

## PART-044 · Check the number of deuterium nuclei

For each state the runner integrates the difference between the recombination-off and recombination-on density fields after one fluid step. It evaluates the bicubic functions and $2\pi R J$ at the Gaussian points. Subtracting the fields before integration avoids subtracting two large total inventories. Each integrated test inventory is also checked against `density_tot_t`. The runner sums active D marker weights from `part_restart.h5` and checks them against the summed creation counts. Wall reactions, puffing and ionisation are off.

At $T_e=2$ eV the measured ratios of neutral gain to ion loss were

| $n_D$ (m⁻³) | `rho_min_neg` | Groups | 1T, 0.5 μs | 2T, 0.5 μs | 1T, 0.25 μs | 2T, 0.25 μs |
|---|---:|---:|---:|---:|---:|---:|
| $10^{16}$ | 0.001 | 1 | 33.948038 | 33.948038 | 33.948037 | 33.948037 |
| $10^{16}$ | 0.00001 | 1 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| $5\times10^{19}$ | 0.001 | 1 | 1.000031 | 1.000035 | 1.000015 | 1.000017 |
| $5\times10^{19}$ | 0.001 | 2 | 2.000061 | 2.000069 | 2.000031 | 2.000035 |

At 0.5 μs the dilute case created $8.08376\times10^{10}$ neutral atoms and lost $2.38122\times10^9$ ions. Lowering the threshold alone restored agreement. Adding a second receiving group doubled the marker sum while the ion loss remained unchanged. The small departure from unity in the high-density single-group control decreases with timestep, as expected for explicit births and an implicit fluid update.

### Twenty-interval density study

Run the optional study from JOREK-DEBUG with the same executables and atomic data. It writes one `results.csv` per build. Compare the [1T measurements](density_1T.csv) and [2T measurements](density_2T.csv).

```sh
export OMPI_MCA_btl=self
python3 verification/kinetic_recombination/coupled.py /path/to/1T "$tables" /tmp/density-1T --density-study
python3 verification/kinetic_recombination/coupled.py /path/to/2T "$tables" /tmp/density-2T --density-study
```

Each build runs six pairs of 20 intervals with recombination on and off. The density and temperature fields start uniform. Both species temperatures start at 2 eV. One group receives the neutral source. Twenty 0.5 μs intervals span 10 μs of particle evolution. We match the fluid step indices, avoiding any dependence on the [fluid timestamp offset](../../particles_and_rng/PART-015_kinetic_main_step1_double_tnow_and_variable_dt_inductive_ephi.md).

Omitting `rho_min_neg` activates the [fallback to the input value of `rho_1`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/corr_neg_include.f90#L267-L276). The driver checks the startup warning and the reported `rho_1`. The `explicit` case uses the X-point scale of 0.001. The `fallback_001` case omits the scale while retaining the X-point value `rho_1=0.01`. These two examples have different initial plasma densities. To isolate the effect of omitting the scale, compare `fallback_1` with `explicit_1` at $10^{19}$ m⁻³ and `near` with `near_control` at $8\times10^{19}$ m⁻³. Both pairs use the preset `rho_1=1`.

`ion_loss` integrates the difference between the two runs at the same step. `neutral_gain` is the logged birth count after the first step and the total surviving deuterium marker weight after step 20. The latter must match the sum of all birth counts. For initial density $n_D$, volume $V$ and $k$ steps of length $\Delta t$, the cumulative `excess_fraction` is $(B-L)/(n_D V)$ and the mean `excess_m3_s` is $(B-L)/(k\Delta t V)$. These quantities use the count $B$ of new neutrals and the loss $L$ of fluid ions. They distinguish the reaction ratio from the change in the initial particle inventory.

| Case | Excess fraction after 10 μs in 1T | Excess fraction after 10 μs in 2T |
|---|---:|---:|
| explicit | 7.951 × 10⁻⁷ | 7.951 × 10⁻⁷ |
| fallback_001 | 8.410 × 10⁻⁶ | 8.410 × 10⁻⁶ |
| fallback_1 | 1.13937 × 10⁻³ | 1.13935 × 10⁻³ |
| explicit_1 | 1.546 × 10⁻¹⁰ | 1.656 × 10⁻¹⁰ |
| near | 3.35236 × 10⁻⁵ | 3.35241 × 10⁻⁵ |
| near_control | 2.039 × 10⁻⁸ | 2.340 × 10⁻⁸ |

The small residuals above the explicit threshold include the time discretisation difference between explicit marker creation and an implicit sink. The study deliberately imposes cold plasma below an equilibrium profile scale. It does not establish how often such conditions occur in production.

## PART-045 · Vary the electron count at fixed deuterium density

The runner places one nitrogen marker at each of the 960 quadrature points, with weight proportional to the quadrature volume. It changes only the initial charge between the neutral and singly ionised cases. The nitrogen reactions and collisions are off. The program performs the particle push, charge projection and fluid solve. The test reconstructs the projected field from `aux_values` on each step. For $n_D=q=5\times10^{19}$ m⁻³, the projected charge agrees with the prescribed value within $2\times10^{-12}$ relative. In both builds the neutral and charged cases gave identical saved fluid fields, D creation counts and corrected continuum loss over two steps.

The first births precede projection. The second step tests an existing projection. A separate pair turns on D ionisation at 2 eV with deterministic weight reduction. First-step ionisation is the same. On step two, ionisation increases from $2.20604\times10^{14}$ to $5.20738\times10^{14}$ atoms in 1T and from $2.20607\times10^{14}$ to $5.20746\times10^{14}$ in 2T. D recombination still gives equal birth counts in each pair. The charge is active in the reverse reaction.

The dense control sets $n_D=10^{20}$ m⁻³ with neutral nitrogen. Its electron density matches the charged case, with twice as many D ions. Under the documented $n_D n_e$ law the reference for the initial source is therefore half the dense control. Use the first-step rates for this comparison because the control temperatures subsequently evolve differently.

| Quantity | Charged run | Half of dense control |
|---|---:|---:|
| Recombination rate at 2 eV (m⁻³ s⁻¹) | 1.07897 × 10²¹ | 2.41440 × 10²¹ |
| Corrected continuum loss at 1.7 eV (W m⁻³) | +27.030 | −100.286 |
| 2T electron energy loss from the first fluid update at 1.7 eV (W m⁻³) | +27.042 | −100.196 |

The last row integrates the recombination-off minus recombination-on change in $r T_e / [\mu_0(\gamma-1)]$, divided by volume and timestep. This independently checks the sign in the solved electron pressure field. The 1T estimate subtracts the implemented ion thermal term from the total pressure change. It gives +27.031 and −100.262 W m⁻³. Finite-step pressure estimates are approximate. The sign comparison is for the corrected continuum contribution under the mixed electron-density law. It does not imply negative emitted power or a reversal of total plasma heating.
