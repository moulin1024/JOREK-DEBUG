# SRC-008: Reordering shard radii changes the injected species inventories

| Field | Value |
|---|---|
| **Bug ID** | `SRC-008` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. In the standard shattered pellet injection (SPI) model, reordering a size distribution changed the initial argon inventory eightfold and the first argon ablation rate by a factor of 2.52. All runs completed with the requested total number of atoms. |
| **Category** | Species inventory and impurity deposition in SPI |
| **Affected File(s)** | [Relative radii](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L705-L719), [species assignment](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L731-L799), [radius normalisation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L806-L816), [deposition](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L383-L392) |
| **Affected Models** | [`model600`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L396-L402) and [`model750`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L345-L351) share the initialiser. The measured runs used `model600` with separate electron and ion temperatures, impurities enabled and fluid neutrals disabled. |
| **Trigger Conditions** | One injector requests both species, reads unequal relative radii from `spi_shard_file` and assigns separate pure shards. This occurs for Ar and D, or for Ne and D outside the mixed Parks branch. The first group of radii represents a different volume fraction from the requested one. |
| **Git Provenance** | [`3d6560762`](https://github.com/iterorganization/JOREK/commit/3d656076272fbd0981946fc6aff025173c6efc19) first assigned species by index but truncated the mixture fraction before multiplying. [`2feb4395b`](https://github.com/iterorganization/JOREK/commit/2feb4395b6ee84bf87b543a3cdb4a6ead3138c27) made partial counts possible and normalised the combined inventory on 9 October 2018. [`3aa2f45eb`](https://github.com/iterorganization/JOREK/commit/3aa2f45eb8ceee5f601f4b27caeffc0f7f2f302d) introduced the mixed Ne exception on 15 April 2019. |

---

## 1. The same size distribution gives three different mixtures

Request $10^{19}$ Ar atoms and $10^{19}$ D atoms at equal solid number densities. Give the injector ten small shards and ten with double the radius. The code always assigns the first ten to Ar. Putting the small shards first gives Ar just **11.11%** of all atoms. Alternating the sizes gives the requested **50%**. Putting the large shards first gives **88.89%**. Each run starts with exactly ten Ar shards and ten D shards.

The [input reference](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/compiling/input.md#L329-L330) and [variable declarations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/phys_module.f90#L496-L497) specify separate injected atom totals. The [size file](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/compiling/input.md#L343-L344) supplies relative radii. The input reference gives no species ordering rule for it. The startup line `Real injection quantity (atom)` prints the actual D and impurity totals without flagging a discrepancy.

The [shipped SPI case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/SPI_600/input#L29-L38) uses 20 shards and no size file. **No shipped regression activates this error.** Equal radii, a single species and [fully specified plume files](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L625-L637) are outside this mechanism.

## 2. The count is exact but the volume is wrong

For requested atom totals $Q_s$ and solid number densities $d_s$, let $f$ denote the requested impurity volume fraction. For $N$ shards with relative radii $a_i$, the [code](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L732-L746) computes

$$
f=\frac{Q_{\rm imp}/d_{\rm imp}}{Q_{\rm imp}/d_{\rm imp}+Q_{\rm D}/d_{\rm D}},
\qquad k=\lfloor N f\rfloor.
$$

The [reader](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L705-L719) preserves file order. The [separate species branches](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L769-L799) assign the first $k$ entries to the impurity. The [common radius factor](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L806-L816) fixes the combined atom count and cancels in the ratio of the two inventories. For $0<k<N$ the realised ratio is

$$
\frac{\widehat Q_{\rm imp}}{\widehat Q_{\rm D}}
=\frac{d_{\rm imp}\sum_{i=1}^{k}a_i^3}{d_{\rm D}\sum_{i=k+1}^{N}a_i^3}.
$$

With equal densities and $N=20$, the example gives $Nf=10$ exactly. The first ten shards contain 10, 45 or 80 of the 90 relative volume units. The code describes the count as approximate. In this example the alternating order attains both target inventories exactly with the same radius distribution. Correcting [SRC-007](SRC-007_spi_impurity_shard_count.md) leaves the count and this discrepancy unchanged. [Random sampling](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L848-L878) begins after species and radii have been assigned. It affects velocities and positions and never shuffles the radii.

## 3. Coupled measurements

The [nine runs](../verification/spi_shard_count/size_order.md) use the same positions and velocities for every shard, solid densities of $6\times10^{28}$ atoms per cubic metre and three 10 ns steps. The [saved inventories and fluid fields](../verification/spi_shard_count/size_order.csv) show the effect for Ar with ablation model 3.

| Order in size file | Initial Ar atoms | Initial D atoms | Ar ablation at 10 ns (atoms/s) | Max absolute nodal `rho_imp` at 20 ns |
|---|---:|---:|---:|---:|
| Small first | 2.22222 × 10¹⁸ | 1.77778 × 10¹⁹ | 7.55985 × 10¹⁷ | 3.08809 × 10⁻¹¹ |
| Alternating | 1.00000 × 10¹⁹ | 1.00000 × 10¹⁹ | 1.33047 × 10¹⁸ | 5.43479 × 10⁻¹¹ |
| Large first | 1.77778 × 10¹⁹ | 2.22222 × 10¹⁸ | 1.90496 × 10¹⁸ | 7.78149 × 10⁻¹¹ |

The [Ar ablation law](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L522-L528) scales as $r^{4/3}$. Doubling the Ar radii multiplies the first release by $2^{4/3}=2.51984$. The [impurity density equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2190-L2196) receives that release on the next step. The peak absolute nodal impurity mass density changed by the same factor. For [Ne model 2](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L477-L487) the measured ratio was $2^{1.44}=2.71321$. With [mixed Ne model 3](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L752-L768) every fragment contains both species. Both initial inventories, the ablation rates and the measured fluid maxima then agree across all three permutations.

These runs start near 2 eV. The saved radiation power, radiative cooling and ionisation energy remained zero. The test isolates composition and deposition. It gives no quantitative estimate for disruption cooling or any published case.

## 4. Correction and regression test

Assign pure shards by their cumulative volumes and the requested species inventories. Retain the radius distribution when an exact partition exists. When no exact partition exists, report the residual for each species and require an explicit choice of approximation or separate radius normalisation. Keep fully specified plumes and mixed Ne fragments on their existing paths.

Test ascending, descending and alternating radii at fixed positions and velocities. Verify both inventories separately before the first step, then compare the first ablation rates and the resulting impurity density. Retain equal radii, single-species and mixed-fragment controls.
