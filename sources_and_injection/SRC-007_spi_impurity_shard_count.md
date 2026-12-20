# SRC-007: Roundoff removes the only impurity shard from an exactly representable SPI mixture

| Field | Value |
|---|---|
| **Bug ID** | `SRC-007` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. An accepted mixed shattered pellet injection (SPI) can supply zero impurity for the entire injection. The total number of atoms still agrees with the input. |
| **Category** | Species inventory and impurity deposition in SPI |
| **Affected File(s)** | [Volume fraction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L732-L746), [separate Ne and Ar shards](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L769-L799), [radius normalisation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L806-L816), [deposition](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L383-L392) |
| **Affected Models** | [`model600`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L396-L402) and [`model750`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L345-L351) share this initialisation. The fluid experiment used `model600` with impurities enabled and fluid neutrals disabled. |
| **Trigger Conditions** | Parameter-based mixed injection with separate Ar and D shards, or Ne and D shards outside the Parks mixed-Ne branch. The computed impurity shard count rounds just below an integer before `INT`. |
| **Git Provenance** | [`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5) contains the volume ratio, Ar count and common radius normalisation. [`3aa2f45eb`](https://github.com/iterorganization/JOREK/commit/3aa2f45eb8ceee5f601f4b27caeffc0f7f2f302d) contains the Ne count. |

---

## 1. The requested argon dose disappears

A request for $10^{19}$ Ar atoms and $1.9\times10^{20}$ D atoms gives **zero Ar and $2\times10^{20}$ D** in the saved initial state. Increasing the Ar request by just 2,048 atoms, the smallest possible increase in binary64 at this magnitude, restores the requested species split. Both runs complete. The startup line `Real injection quantity (atom)` prints the realised D and impurity inventories in that order. There is no separate warning when the Ar inventory vanishes.

The [input reference](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/compiling/input.md#L329-L330) and [variable declarations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/phys_module.f90#L496-L497) specify separate atom totals. The [shipped SPI case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/SPI_600/input#L29-L38) uses 20 shards, `spi_quantity=1.d19`, `pellet_density=6.d8`, `spi_shard_file='none'` and Parks ablation. The experiment retains these settings, changes Ne to Ar and adds `spi_quantity_bg=1.9d20` and `pellet_density_bg=6.d8` in a small circular simulation. **The shipped pure Ne case does not trigger this error.** No external shard distribution or plume file is involved.

## 2. Why the distinction persists

The [initialiser](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L705-L719) assigns equal relative radii. Let $Q_s$ and $d_s$ denote each species' requested atom count and solid number density. The target Ar count is

$$
k=20\,\frac{Q_{\rm Ar}/d_{\rm Ar}}{Q_{\rm Ar}/d_{\rm Ar}+Q_{\rm D}/d_{\rm D}}
=20\,\frac{1}{1+19}=1.
$$

The code describes the division into whole shards as approximate. This case admits an exact assignment, one Ar shard and nineteen D shards. The [ratio calculation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L732-L738) gives a product of `0.99999999999999978` in the tested build. [`INT`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L784-L797) truncates it to zero. The [common radius factor](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L806-L816) distributes both species' combined inventory across twenty D shards. This happens before the first radius update, independently of [SRC-003](SRC-003_spi_radius_euler_mass_creation_and_2t_pellet_t0corr.md).

[Each shard's species](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L522-L528) determines its ablation law. The [impurity source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L383-L392) multiplies the local release by this species fraction. With zero Ar shards, the contribution to [the model600 impurity density equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2190-L2196) remains zero for the entire injection. Shorter time steps cannot recover the missing inventory.

## 3. Runtime checks

The [compiled initialisation test](../verification/spi_shard_count/probe.csv) reproduces the lost shard for Ar with 20 and 100 equal shards, and for Ne with ablation model 2. [Parks mixed Ne](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L752-L768) assigns each shard an atomic fraction and recovers both inventories. A tenfold increase in both Ar and D requests at the same ratio also restores one Ar shard on this build. The precise input at which the rounding occurs can vary with floating-point evaluation.

The [full model600 results](../verification/spi_shard_count/measured.csv) use the saved radii and species to reconstruct the inventory. They also measure the Ar ablation rate and the largest absolute nodal value of the evolved, normalised impurity mass density.

| Requested Ar atoms | Initial Ar shards | Initial D atoms | Ar ablation after 10 ns (atoms/s) | Max nodal `rho_imp` at 20 ns | At 30 ns |
|---|---:|---:|---:|---:|---:|
| `1.d19` | 0 | $2.0\times10^{20}$ | 0 | 0 | 0 |
| `1.0000000000000002d19` | 1 | $1.9\times10^{20}$ | $4.10463\times10^{17}$ | $1.67668\times10^{-11}$ | $3.35336\times10^{-11}$ |

The [three-step experiment](../verification/spi_shard_count/README.md) starts near 2 eV, below the 5 eV radiation threshold, to isolate deposition. The first step establishes the ablation rate. The second and third steps show the change in fluid density. The 100% deficit refers to the requested Ar inventory. These runs do not quantify radiative cooling, disruption outcomes or the effect on any particular publication.

**Same dose, corrected count.** In a separate build, [rounding only counts within floating-point tolerance of an integer](../verification/spi_shard_count/round_count.py) restored one Ar shard at the original request of $10^{19}$ atoms. The [measured ablation rates and fluid densities](../verification/spi_shard_count/rounded.csv) then matched the neighbouring-dose run through step 3.

## 4. Correction and regression

Before converting a volume fraction to a count, snap values within a small floating-point tolerance of an integer to that integer. Use the same rule for Ar and separate Ne shards. Preserve the chosen modelling convention for genuinely fractional counts. Compare both realised species totals with the requests and flag a positive dose that vanishes.

Test the exact mixture, its adjacent binary64 values, common rescalings, single-species limits and the mixed-Ne control. Verify the initial inventory from the radii and species, then check that the fluid receives an impurity source. A check on total atom count alone passes in both runs above.
