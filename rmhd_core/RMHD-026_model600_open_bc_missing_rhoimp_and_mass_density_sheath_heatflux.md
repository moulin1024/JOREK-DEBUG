# RMHD-026: Missing impurity flux and composition-independent sheath terms in `model600`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-026` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Core Reduced-MHD Impurity Open-Boundary Sheath Physics (`models/model600/`) |
| **Affected File(s)** | [models/model600/mod_boundary_matrix_open.f90:127-140](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L127-L140), [models/model600/mod_elt_matrix_fft.f90:5429-5445](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5429-L5445), [models/model600/initialise_parameters.f90:22-242](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L22-L242) |
| **Affected Models** | `model600` |
| **Trigger Conditions** | Fluid impurities, parallel flow and natural open boundaries with relevant rows enabled. |
| **Git Provenance** | [`4cd97c6015`](https://github.com/iterorganization/JOREK/commit/4cd97c6015024b068acdd40937ca38d4e4b62a00) (2021-08-02), [`6015532335`](https://github.com/iterorganization/JOREK/commit/6015532335322519075e79e9b45294b4679582f8) (2022-02-16), [`fd1dcba6e9`](https://github.com/iterorganization/JOREK/commit/fd1dcba6e9d5d33f0856aca8f1010d9185a08c42) (2022-02-17), [`8aff630a63`](https://github.com/iterorganization/JOREK/commit/8aff630a63c50c09a93e275d5bf625729ea4e541) (2022-03-16) |

---

At JOREK `963d5790a` the `model600` sheath adds a total-density sink without a corresponding fluid-impurity sink. The temperature terms depend on total mass even at fixed temperature and changing composition. These are leading-order residual errors when open boundaries and fluid impurities coincide. They meet the catalog's T1 criterion for `bc_natural_open`.

**Reproduction.** The isolated test compiled the unmodified pinned `models/model600/mod_boundary_matrix_open.f90` and configures the pinned model settings for 1T and 2T with fluid impurities and parallel flow. It uses minimal dependency stubs and a synthetic single-point Hermite edge (boundary type 1, $R=3$, unit length, $T_i=T_e=1$, $\rho=21$, default sheath coefficients). These are isolated boundary entries. No full simulation was run.

| First-node RHS | Total density | Impurity density | 1T temperature | 2T ion | 2T electron |
|---|---:|---:|---:|---:|---:|
| 1° floor, no parallel flux | −1.003754 | 0 | −7.026278 | +1.115171 | −2.007508 |
| 0° floor, no parallel flux | 0 | 0 | 0 | 0 | 0 |
| 0° floor, unit parallel flux factor | 0 | 0 | −73.5 | +11.6655 | −21 |

At 1°, varying `rhoimp` from 0 to 20 left every RHS and matrix entry unchanged. Switching off `natural%rho_imp` and setting `imp_reflection` directly to 0.9 also produced no change. The impurity row and column remained zero in all five cases.

**Reach.** `matrix/construct_matrix_mod.f90:85–102,146–188` requires `bc_natural_open` and a recognized boundary edge. Use `with_rho`, `with_vpar` and `with_impurities`, with the appropriate natural rows enabled at either endpoint. `models/preset_parameters.f90:79–97,472–519` defaults to open BC off, 1° floor, reflection coefficients zero and natural impurity types **1, 4, 5, 9, 11, 15, 19**. The angle term is additive wherever enabled. At 0° only the floor term disappears. `SPI_600` and `SPI_600_rhon_TiTe` enable fluid impurities in `settings.sh:3` but leave open BC off. Both `AUGSPI_600_vpar_*` cases activate open BC in `input:10` with fluid impurities disabled in `settings.sh:3`. No checked regression tests this combination.

**Corrections to the record.** The [boundary kernel](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L168-L179) interpolates *all* fields at lines 168–179, then excludes the impurity from the mask (127–140), RHS (340–375) and matrix (416–503). `models/model600/initialise_parameters.f90:22–242,252–263` lacks `imp_reflection` in `/in1/`, so it cannot be set by that input. There is no established requirement to return impurities as main-species neutrals. Volume advection still acts in `mod_elt_matrix_fft.f90:2169–2183`. A simplified sink with frozen impurity mass can drive the inferred main mass negative. No such trajectory was measured in a simulation.

The [volume equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5429-L5445) use `r0-rimp0` for main mass and composition-dependent pressures (`mod_elt_matrix_fft.f90:1234,5338–5353,5429–5445,5647,5662,5681`). At `central_mass=2.01455279245`, Ar mean charge 2, total mass 21 and impurity mass 20, the incident sheath pressure factors are 10.5× (ion), 7× (electron), and 8.4× (equal-temperature 1T). These are local coefficient ratios. `gamma_sheath_i=-0.111` makes the isolated ion contribution positive. The 2.90× speed ratio assumes equal temperatures and a particular single-fluid acoustic closure. Neither compounded net losses nor tungsten exposure are established. The species switch handles D2, Ar and Ne, with D2 fallback. A separate nodal Mach condition (`mod_boundary_conditions.f90:311,496–540`) also uses a composition-independent speed and should be checked when revising the closure.

## Git history

Parent diffs and ancestry show that [`d1652f0a27`](https://github.com/iterorganization/JOREK/commit/d1652f0a2793468fb2681bebef9e0c7893124227) (2022-04-07) changed boundary array strides relative to its first parent. The row mask predates fluid impurities ([`4cd97c6015`](https://github.com/iterorganization/JOREK/commit/4cd97c6015024b068acdd40937ca38d4e4b62a00), 2021-08-02). [`8b2871abab`](https://github.com/iterorganization/JOREK/commit/8b2871abab8ce189d64f75191fac7efed013a804) added the natural impurity flag on 2021-08-10. [`e0e73b33a2`](https://github.com/iterorganization/JOREK/commit/e0e73b33a299396e44b8812f75a75e5737fc20f1) introduced the volume pressure formulas on 2021-08-18, and [`e2702dde76`](https://github.com/iterorganization/JOREK/commit/e2702dde765841a795ecf93a08f48183fc91355c) switched the sheath from corrected to raw density on 2021-10-11. The impurity continuity implementation [`6015532335`](https://github.com/iterorganization/JOREK/commit/6015532335322519075e79e9b45294b4679582f8) (2022-02-16), option exposure [`fd1dcba6e9`](https://github.com/iterorganization/JOREK/commit/fd1dcba6e9d5d33f0856aca8f1010d9185a08c42) (2022-02-17) and index fix [`8aff630a63`](https://github.com/iterorganization/JOREK/commit/8aff630a63c50c09a93e275d5bf625729ea4e541) (2022-03-16) left that boundary unextended. The `develop` snapshot `cf39b4a7c^2` lacks the option. The feature merge [`cf39b4a7c2`](https://github.com/iterorganization/JOREK/commit/cf39b4a7c2a899ec5f3bf912ed6b479eacb332e4) (2023-01-25) leaves the boundary file identical to its second parent, and is present in `53075a709^2`, the 2023-01-26 `develop` snapshot.

## Suggested correction

Implement the matching impurity floor flux and Jacobian, specify reflection bookkeeping across species, use the same pressure definitions as the volume, and test 1T/2T and zero-impurity controls. The model's existing routines are `construct_imp_charge_states` and `construct_pressure`.
