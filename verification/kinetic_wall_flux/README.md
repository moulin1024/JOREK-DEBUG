# PART-051 reproduction on the X-point mesh

[wall.py](wall.py) compares fluid-to-neutral wall recycling on the mesh of JOREK’s `particle_imp_xpoint_600` regression case. The [measured fluxes](flux.csv) and [20 affected samples per initial state](sites.csv) come from one-temperature model600 and `kinetic_main` at [963d5790a](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be).

## Run the comparison

Follow the [1T build and atomic data instructions](../kinetic_recombination/coupled.md) using the five checked hydrogen 96 tables. The runs used GNU Fortran 15.2 at `-O0`, MUMPS, serial HDF5, one MPI rank and one OpenMP thread. Particle restarts are disabled. Keep the original build and make two disposable copies. Apply each diagnostic patch separately to a fresh copy. Set `native`, `side`, `clip` and `tables` to absolute paths before running from the JOREK-DEBUG root.

```sh
v="$PWD/verification/kinetic_wall_flux"
git -C "$side" apply "$v/side.patch"
git -C "$clip" apply --unidiff-zero "$v/clip.patch"
make -C "$side" kinetic_main
make -C "$clip" kinetic_main
export OMPI_MCA_btl=self
python3 "$v/wall.py" --repo "$native" --fluid "$native/jorek_model600" \
    --native "$native/kinetic_main" --side "$side/kinetic_main" \
    --clip "$clip/kinetic_main" --tables "$tables" --output /tmp/xpoint-recycling
```

Choose a fresh output directory. The script retains the fluid restart, input, logs, wall projections and post-step restarts in separate subdirectories. Python 3.10 or later, NumPy and h5py are required.

## What changes

The **warm** restart uses the regression test’s 30 fluid steps in three blocks of ten at normalized step lengths 10, 100 and 1000. The **unrelaxed** restart takes zero fluid steps after solving for the equilibrium. It measures startup sensitivity. Both use the shipped grid, default boundary flags, 1° minimum sheath angle, density, temperature and transport settings. The kinetic stage omits nitrogen, uses hydrogen 96 in place of hydrogen 12 and uses the synthetic D reflection fits from [the pump test](../kinetic_pump/wall.py). The first wall source is evaluated before the resulting particles interact. These runs measure the recycling response in a reduced case.

* **Native** uses all four cell vertices for the boundary decision.
* **Side** uses the two endpoints of the sampled edge at strictly interior points with `s = 0` or `s = 1`. Every shared corner retains native handling. On this mesh only four faces change, each at five samples. The diffusive flux can be inward.
* **Clip** makes the same reassignment and bounds those four faces’ diffusive-branch yields below by zero. This measures sensitivity to the sign of the flux.

Both patches are diagnostic controls specific to this mesh. A general correction should pass the actual wall side through to the boundary selector and account for the two adjacent faces separately at a shared corner.

## Cross-checks

The runner verifies the HDF5 face endpoints, their boundary labels and their coordinates against the wall VTK file. For each of the 181 points, it weights the reported `fluid_flux` by π times the major radius times the sum of neighboring segment lengths. The resulting total reproduces the logged D atoms per second. At the first step of each state, it requires all 161 unaffected values to agree exactly. [sites.csv](sites.csv) contains the other 20 weights and fluxes with zero-based VTK indices. Elements and local face numbers are one-based.

The `_D_s` columns in [flux.csv](flux.csv) give the rate in atoms per second and the `_D` columns give the actual total weight of 200 new markers per step. Only the first row for each initial state compares identical fluid fields. The next four warm steps include the response of the coupled simulation and differences in sampling.
