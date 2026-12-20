# Reproduce three mixed-plasma checks

From the repository root, run

```sh
python3 verification/mixed_species/run.py /path/to/JOREK /path/to/adf11
```

The second directory contains the nine files in [SHA256SUMS](SHA256SUMS). Omit it to fetch them from [OPEN-ADAS](https://open.adas.ac.uk/adf11) with curl. Each file must match its recorded digest. Use Python 3.9 or later, Git, GNU Fortran and LAPACK/BLAS or macOS Accelerate.

The [runner](run.py) reads Git objects at `963d5790afd65acc1ee8d770ae205dab9f04b2be` into a temporary directory. It compiles selected Fortran statements with bounds checks and floating-point traps. A small parameter module supplies the inputs to the deuterium routine. No full simulation, MPI runtime or working tree changes are required.

| Record | Compiled comparison | Expected result |
|---|---|---|
| [RMHD-039](../../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) | Change the lookup argument in the original call and evaluate both reaction rows at unit geometric weights. | The net source switches sign under both temperature treatments. The rows cancel. Pure D, fitted and fixed-density controls agree. |
| [FMHD-022](../../full_mhd/FMHD-022_model750_impurity_thermalization.md) | Compute argon moments from `89_ar`, then compare model750 exchange with the model600 species sum at common logarithm and masses. | The heating ratio is 1.357009 at 50% Ar by mass. Both pressure rows sum to zero. |
| [PART-043](../../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) | Prescribe projected charge and a fixed draw in the 1T and 2T neutral update. Change only the probability multiplier. | The event at 10 eV changes the feedback from −5 eV to zero. Both pure-D cases agree. The table is `96_h`. The regression selects `12_h`. |

The reader may report missing optional files for unused processes. The kinetic test checks for the reader's generic CCD warning and verifies a nonzero rate. The [standard suite](../verify_all_derivations.py) uses recorded coefficients for independent arithmetic checks and runs offline.
