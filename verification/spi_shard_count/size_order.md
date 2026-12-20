## Relative radii and species inventories

The [runner](size_order.py) uses the [same input](input) and [model600 build](README.md#three-fluid-steps) as the shard-count experiment. Supply the two argon tables listed there and these additional [OPEN-ADAS](https://open.adas.ac.uk/adf11) charge-balance tables.

| File | SHA-256 of tested data |
|---|---|
| `acd96_ne.dat` | `7dc53505f8cc627a0c0caa4c7843f73b133a6df1280d757b16253e68520b796a` |
| `scd96_ne.dat` | `781878666489fb371f13acb4f8c0118cbed1296a071cfc38b9318170b18a29c3` |

```sh
python3 size_order.py /path/to/jorek_model600 /path/to/tables /tmp/new_size_order > /tmp/size_results.csv
```

The runner creates nine three-step simulations. It requests $10^{19}$ atoms of each species with equal solid densities of $6\times10^{28}$ atoms per cubic metre. For each of three species treatments it permutes the same distribution of ten unit radii and ten double radii. All shards start at the same position with the same velocity. The angular, speed and position spreads vanish. This isolates species assignment from differences in trajectories and reaction conditions. No interpolation or sorting of radii occurs before assignment.

Compare the [recorded results](size_order.csv) with the generated CSV. The runner reads the species, radius, ablation rate and evolved fluid fields from HDF5 for steps 0 through 3. It reconstructs inventories from the radii cubed and checks the total, assigned species, original radius order and model-specific ablation ratios. With separate species the first ten radii always belong to the impurity. Alternating the sizes gives exactly five small and five large shards to each species, proving both inventories are simultaneously achievable with this distribution. With mixed Ne and D in model 3, every fragment receives the same composition and all three orderings agree to numerical precision.

The 10 ns steps start near 2 eV. The runner checks that the saved radiation power, radiative cooling and ionization energy histories remain zero. These controls isolate the changes to ablation and deposition. They do not measure disruption cooling or establish overall energy conservation.
