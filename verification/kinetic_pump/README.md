# Reproducing PART-049 with a ballistic wall crossing

[PART-049](../../particles_and_rng/PART-049_kinetic_pump_crossing.md) compares the actual loss of kinetic D atoms across a pump edge. The [original](original.csv) and [contact control](contact.csv) measurements were identical in 1T and 2T. Each CSV contains the results common to both builds.

## Run

Use the [coupled build and atomic data instructions](../kinetic_recombination/coupled.md) for JOREK [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be). The tests used the same macOS serial HDF5 adjustment with GNU Fortran 15.2 at `-O0`, one MPI rank and one OpenMP thread. The shared [mesh setup](../kinetic_gears/pulse.py) takes the same five verified hydrogen 96 files. Use Python 3.10 or later, NumPy and h5py. From the JOREK-DEBUG root, set `tables` to the directory containing those files and choose fresh output directories.

```sh
export OMPI_MCA_btl=self
v=verification/kinetic_pump
python3 "$v/wall.py" /path/to/1T "$tables" /tmp/wall-1T
python3 "$v/wall.py" /path/to/2T "$tables" /tmp/wall-2T
```

To reproduce the contact control, make a **disposable copy** of each configured build. The [control script](contact.py) edits the particle wall routine in the specified copy. It interpolates the saved boundary contact into local variables for the polygon test. All yields, step lengths and wall positions remain unchanged.

```sh
for b in /path/to/1T-control /path/to/2T-control
do
    python3 "$v/contact.py" "$b"
    make -C "$b" -j2 kinetic_main
done
python3 "$v/wall.py" /path/to/1T-control "$tables" /tmp/wall-contact-1T --corrected
python3 "$v/wall.py" /path/to/2T-control "$tables" /tmp/wall-contact-2T --corrected
```

## Geometry and controls

The [driver](wall.py) starts 32 uncharged markers at distinct toroidal angles at $(s,t)=(0.985,0.5)$ in element 60. Each has weight $10^{14}$. The poloidal velocity is $(40000,30000)$ m/s with zero toroidal velocity. No atomic reactions, puffing or collisions change their number. Synthetic reflection tables allow the code to choose a reflected energy. Both reflection branches return the full weight. The test makes no predictions about reflected energies.

The runner independently verifies the boundary markers and missing neighbour at $s=1$, reconstructs the bicubic edge from the mesh and bisects its intersection with the straight trajectory. It checks the returned position against that intersection to within 0.1 mm. Both are well separated from the mask edge. The mask spans $10.4 < R < 11.2$ m. The `inside` and `outside` masks select the regions below and above $Z=-0.244$ m respectively. The `all` and `none` controls put the contact and trial endpoint on the same side of the mask.

The fluid interval remains 0.5 μs. Suffixes `-1` and `-2` denote one and two particle steps per fluid interval. The `delayed` case starts three intervals earlier on the same line and checks the inventory a further interval after the hit. The runner compares the number of atoms removed in the log against the weights in the actual particle checkpoints. A loss fraction of 0.30 represents $9.6\times10^{14}$ atoms from this packet.
