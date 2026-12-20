# Deuterium recombination in model600 and kinetic_main

See also the [1T and 2T temperature comparison](temperature.md) for PART-046 and the [ionisation pulse](../kinetic_gears/README.md) for PART-047. The [restart test](restart_charge.md) for PART-048 and the [pump crossing](../kinetic_pump/README.md) for PART-049 reuse this mesh and atomic data.

The [line emission experiment](residence.md) for PART-050 and [wall recycling experiment](../kinetic_wall_flux/README.md) for PART-051 share a deuterium-only X-point case. Paired runs isolate the two effects.

## Coupled simulation

The [runtime report](coupled.md) gives the build and run commands for the full particle and fluid steps. It compares the integrated ion loss with the weights of the surviving neutral markers, verifies the nitrogen charge projection and measures the pressure response in [1T](coupled_1T.csv) and [2T](coupled_2T.csv).

The [density study](coupled.md#twenty-interval-density-study) compares prescribed and fallback density scales for one group over 20 intervals.

## Isolated source terms

From the JOREK-DEBUG root, run

```sh
python3 verification/kinetic_recombination/run.py /path/to/JOREK /path/to/adf11
```

Use Python 3.9 or later, Git, GNU Fortran and LAPACK/BLAS or macOS Accelerate. The second directory contains the five hydrogen `96_h` tables in [SHA256SUMS](SHA256SUMS), also used by the [mixed-species tests](../mixed_species/README.md). Omit that directory to download them from [OPEN-ADAS](https://open.adas.ac.uk/adf11) with curl.

[run.py](run.py) reads JOREK Git objects at `963d5790afd65acc1ee8d770ae205dab9f04b2be` into a temporary directory. It compiles the table reader, interpolation and atomic routines plus the selected Fortran statements for the global switch, receiver list, dispatch, marker weight, density smoothing, birth integral, pressure and continuity rows and kinetic electron count. [balance.F90](balance.F90) supplies one uniform cell, one free marker per receiving group, prescribed impurity charge and the [parameter module](phys_module.f90). It compares single and separate temperature builds at the same electron temperature.

The volume is 1 m³. The geometric weights integrate to one, with a constant test function and unit equation factors. The default comparison uses a fluid interval of 0.5 μs. This is a chosen interval. The regression input's `tstep_particles` is a separate setting. The reference uses direct SI interpolation of ACD and PRB and the existing ionisation-energy subtraction. The reference density is the physical input before smoothing, plus any prescribed positive impurity charge. Charge tests stay above all smoothing thresholds.

At the explicit threshold of 10¹⁷ m⁻³, the single-receiver case `floor_edge` uses 1.5 × 10¹⁶ m⁻³ and 1.00001 eV. Subtract the first count from the second and divide by 0.5 μs and 1 m³. Both builds give 1.45 × 10¹⁵ excess atoms m⁻³ s⁻¹ in this cold cell.

| Record | Tests | Expected at the pinned revision |
|---|---|---|
| [PART-044](../../particles_and_rng/PART-044_kinetic_recombination_particle_balance.md) | `one`, `only_second`, `two`, `floor`, `combined`, half steps and threshold controls | Births / ion loss are 1, 1, 2, 33.9480 and 67.8961. Halving the interval halves both counts. Disabled and below-cutoff cases have zero exchange. |
| [PART-045](../../particles_and_rng/PART-045_kinetic_recombination_impurity_electrons.md) | `mixed_10pct`, `mixed`, `mixed_cool`, `mixed_hot` and pure-D controls | The ion loss matches neutral gain but misses the extra electrons. At 2 eV the rate is 5.51–26.28% too low for the tested charge ratios from 0.05 to 0.30 relative to deuterium. |

### Fixed deuterium density

The [PART-045 measurements](charge_sensitivity.csv) hold $n_D=5\times10^{19}$ m⁻³ fixed and vary the ratio $q/n_D$ of impurity charge to deuterium density. To regenerate this file, add `--rates-csv /tmp/charge_sensitivity.csv` to the command above. Each row represents both builds, which must agree. The two rate columns divide the corresponding counts by the volume and the 0.5 μs interval. The shortfall uses the mixed reference rate as its denominator.

At 1.7 and 2 eV the driver checks that the original reaction rate and corrected continuum term remain independent of impurity charge, while the reference rate increases. At 1.7 eV it brackets the zero of the corrected reference term with `cool_299` and `cool_30pct`, measuring +0.05863 and −0.04931 W m⁻³ respectively. For both cases and for $q/n_D=1$, the driver runs pure D at the same $n_e$ and $T_e$. Multiplying its rate and corrected continuum loss by $n_D/n_e$ must recover the mixed reference. The continuum comparison includes an absolute tolerance near zero.

### Fixed electron density

The same command runs `xpr_q00`, `xpr_q10`, `xpr_q15`, `xpr_q20` and `xpr_q30` for [Table S3a in the publication assessment](../../reports/publication_evidence.md). The suffix is the assumed percentage of electrons supplied by nitrogen. Hold $n_e=3\times10^{20}$ m⁻³ and $T_e=1.7$ eV fixed and set $n_D=n_e-q$. All cases use one receiving group. Divide the printed ion loss and reference loss by 0.5 μs and 1 m³ to obtain the rates in m⁻³ s⁻¹. Divide the two continuum columns by 1000 for kW m⁻³. The percentage shortfall is 100 times one minus the ratio of ion loss to reference loss.

At fixed electron density and temperature the reference terms must equal their pure-deuterium values multiplied by $n_D/n_e$. The driver checks this relation, the sign of the continuum terms and equality of the 1T and 2T results. These are isolated calculations with imposed charge, separate from the coupled runs and the original ASDEX Upgrade simulations.

A pass means the measured discrepancies and controls reproduce at the pin. The short checks in [verify_all_derivations.py](../verify_all_derivations.py) use recorded coefficients offline. These two short tests measure isolated source terms at a common state. The coupled simulations above include the mesh, particle push, charge projection and implicit evolution on one rank.
