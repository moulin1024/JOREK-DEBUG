# Can a 100-step output interval hide a transfer error?

[PART-047](../../particles_and_rng/PART-047_kinetic_gears_ionisation_balance.md) predicts a lag between neutral loss and plasma ion gain even at fixed fluid step. [Korving et al. (2023), Figure 12](https://doi.org/10.1063/5.0135318) show transient samples separated by 100 steps or 0.2246 ms. We tested the implied interval of 2.246 μs using the closed circular model600 experiment. This is a sensitivity test at a published time resolution. The geometry, atomic inputs, source and plasma are those of the [controlled pulse](README.md). The published ITER discharge was not reconstructed.

## Method and observations

The 1T calculation starts with two empty steps, followed by a single puff of 10¹⁵ deuterium atoms. Each active interval in the table starts counting from injection, so interval 1 is step 3 in the CSV and interval 100 is step 102. All values are cumulative fractions of the puff. Neutral loss and fluid gain are measured separately. The source-history control changes only the density feedback used by Gears.

| Intervals since puff | Elapsed μs | Neutral loss in original Gears run | Ion gain in original Gears run | Ion gain with source history | Ion gain with implicit Euler |
|---:|---:|---:|---:|---:|---:|
| 1 | 2.246 | 0.99080705 | 0.66053804 | 0.99080706 | 0.99080706 |
| 2 | 4.492 | 0.99991549 | 0.88678965 | 0.99991546 | 0.99991544 |
| 3 | 6.738 | 0.99999922 | 0.96226264 | 0.99999915 | 0.99999915 |
| 5 | 11.230 | 1.00000000 | 0.99580685 | 0.99999988 | 0.99999990 |
| 10 | 22.460 | 1.00000000 | 0.99998264 | 0.99999988 | 0.99999991 |
| 13 | 29.198 | 1.00000000 | 0.99999927 | 0.99999990 | 0.99999991 |
| 100 | 224.600 | 1.00000000 | 0.99999995 | 0.99999994 | 0.99999996 |

The first-step gain is two thirds of the realized neutral loss. By interval 13 the difference is below one millionth of the injected count. The [full series](fixed_2p246us.csv) resolves this lag, which a comparison of the initial state with the state 100 intervals later could miss. A continuing, spatially varying gas source can give a different response. The relative change of divertor power cannot be calculated from these fractions.

At fixed interval the unmodified calculation should satisfy $3D_n-D_{n-1}=2Q_n$, where $D_n$ is the ion gain over interval $n$ and $Q_n$ is the neutral loss to ionization. The runner checks the source, the recurrence and its cumulative form at every step. The [history control](fixed_history_2p246us.csv) instead projects $(3Q_n-Q_{n-1})/2$, and the driver checks that the ion inventory follows the realized transfer. The plotted or tabulated ion count comes from the post-step HDF5 density.

The [2 μs run](fixed_2us.csv) tests the other interval quoted in the [ASDEX Upgrade study](https://doi.org/10.1063/5.0326876), which leaves the fluid integrator unspecified. In this separate circular test the first-step gains are 65.64% of the puff for Gears and 98.46% for implicit Euler. These fractions do not describe the ASDEX Upgrade simulation.

## Reproduction

Use the [same two executables, environment and tables](README.md#reproduction) as the 1T pulse test. Build a separate copy for the [source-history control](control.md). Run from the JOREK-DEBUG root with new output directories.

```sh
python3 verification/kinetic_gears/pulse.py /path/to/1T /path/to/adf11 /tmp/pulse-2246 --fixed-us 2.246
python3 verification/kinetic_gears/pulse.py /path/to/1T-control /path/to/adf11 /tmp/pulse-2246-history --fixed-us 2.246 --history-control
python3 verification/kinetic_gears/pulse.py /path/to/1T /path/to/adf11 /tmp/pulse-2000 --fixed-us 2
```

The requested particle step is 20 ns. JOREK uses 113 particle steps of about 19.876 ns per 2.246 μs fluid interval and 100 steps of 20 ns per 2 μs interval. The fixed-step option calculates `lost_D` from the injected weight plus the difference between successive live marker sums. It cross-checks these transfers against the more coarsely rounded ionization log and the final particle restart. The script compares the projected sources and reconstructed plasma inventory with the predicted increments, allowing a cumulative numerical error of 2 × 10⁻⁶ of the puff.

For published open-boundary cases, record the accepted intervals and individual sources. Track injection, wall fluxes, recycling and recombination separately. Only the part of the density increment due to kinetic ionization belongs in this test. See the [evidence and source history](../../reports/publication_evidence.md) for the corresponding figures and version checks.
