# RMHD-039: The model600 deuterium lookup uses total mass density

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-039` |
| **Status** | Open (verified against `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical (T0)**. The wrong lookup density can reverse the net deuterium source while preserving the combined plasma and neutral count. The error enters the physical source even at convergence. |
| **Category** | Reduced MHD, deuterium atomic rates and plasma composition |
| **Affected File(s)** | [model600 call](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1355-L1358), [ADAS rates](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L221-L233), [coronal interpolation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coronal.f90#L224-L245) |
| **Affected Models** | `model600` in one or two temperatures |
| **Trigger Conditions** | Fluid neutrals and impurities with `deuterium_adas=.true.`, `deuterium_adas_1e20=.false.` and distinct mass and electron densities in a density-sensitive region. |
| **Git Provenance** | [`507bce723`](https://github.com/iterorganization/JOREK/commit/507bce7237074603e5e2651ec3df1f59d81583c0) added the original pure-D call. [`98367df1c`](https://github.com/iterorganization/JOREK/commit/98367df1cdcc13e7f0ef86e20104e094f73272b5) had mixed reaction factors by 18 February 2022 and retained the mass argument. [`67f303374`](https://github.com/iterorganization/JOREK/commit/67f30337480bccedbf625fc39e0789c5eb32aa7f) retained it during later corrections. |

---

## 1. Mechanism and reach

**Why this matters.** A partially ionized neon mixture can be ionizing in the calculation while the same rate tables predict recombination at the local electron density. The plasma and neutral changes still cancel. The sign of the individual source needs its own test.

Both the [2T path](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1091) and [1T path](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1123) compute the impurity charge before [the common call](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1355-L1358). The caller supplies `r0` for [the electron-density argument](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L44-L46). The [interpolator](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L221-L233) uses that value to sample SCD, ACD, PRB and PLT. [OPEN-ADAS ADF11](https://open.adas.ac.uk/adf11) tabulates coefficients against electron density and temperature. Above floors, JOREK's [electron density](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5433-L5446) is `ne = r0 + alpha_e*rimp0`. The [plasma](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1668-L1669) and [neutral](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2154-L2155) equations already use this quantity outside the coefficients. The [2T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1910-L1911) and [1T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2047-L2048) radiation terms also consume these coefficients.

**Reach.** Use fluid neutrals and impurities with `deuterium_adas=.true.` and `deuterium_adas_1e20=.false.`. The [SPI regression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/SPI_600_rhon_TiTe/settings.sh#L1-L9) provides a mixed 2T build. Its usual input needs the extra switch and the [hydrogen files](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/model_extensions/atomic_phyisc.md#L23-L27). The [default fit](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L91-L92) avoids the error.

## 2. Controlled comparison

At N₀ = 10²⁰ m⁻³, take normalized total mass 1, neon mass 0.8, neutral D density 0.028 and raw electron temperature 1.5 eV. Use one neon species, the 96_ne charge tables and 96_h hydrogen rates. The [SPI temperature parameters](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/SPI_600_rhon_TiTe/input#L139-L148) and [model correction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L653) give 8.6834 eV for the impurity charge calculation. The deuterium call uses raw temperature in both runs. Mean neon charge is 2.68055 and normalized electron density is 0.41444. SCD and ACD are the ionization and recombination coefficients. PRB and PLT describe continuum and line power. With densities normalized to N₀, the D⁺ source in SI units is `N₀² ne [rn0 SCD − (r0 − rimp0) ACD]`.

The only change in this comparison is the density argument.

| Quantity | Total mass argument `r0` | Electron argument `ne` |
|---|---:|---:|
| Ionization coefficient (m³/s) | 5.74871 × 10⁻¹⁸ | 4.49675 × 10⁻¹⁸ |
| Recombination coefficient (m³/s) | 7.75243 × 10⁻¹⁹ | 6.44339 × 10⁻¹⁹ |
| **Net D⁺ source (m⁻³ s⁻¹)** | **+2.45162 × 10¹⁹** | **−1.22625 × 10¹⁹** |

The source reverses because the chosen neutral density lies between the two balance points `rn0 = (r0 − rimp0) ACD / SCD`. The original SCD, ACD, PRB and PLT differ from the electron-density values by +27.84%, +20.32%, +16.82% and −4.54%. With the temperature correction inactive the source still reverses, from +1.321 × 10¹⁹ to −1.752 × 10¹⁹ m⁻³ s⁻¹. Pure D, fixed-density tables and fitted rates agree exactly. Both cases use densities above all floors. The compiled check evaluates both reaction rows against the local balance. The unmodified SPI test does not activate this lookup.

## 3. Correction and regression coverage

Pass the same composition-aware electron density used by the source, retain the lookup limits, and check derivatives under density and temperature perturbations. [`RMHD-009`](../rmhd_core/RMHD-009_recombination_ion_energy_gamma_factor_and_density.md) concerns the external heat-loss factor, [`CORE-003`](../core_physics/CORE-003_deuterium_atomic_lowT_recomb_heating_and_scd.md) concerns the cold cutoff and [`RMHD-034`](../rmhd_core/RMHD-034_model600_multi_impurity_hardcoded_imp_adas1_charge_states.md) concerns the impurity table slot.

The same argument also feeds the [low-density safeguard](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_atomic_coeff_deuterium.f90#L268-L281). Test the floor separately to avoid silently changing the fitted path. Preserve the opposite plasma and neutral signs and check line and continuum radiation independently. To screen past runs, inspect the [full parameter log](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_log_params.f90#L888-L890) and the hydrogen file hashes. An impurity radiation table alone does not establish exposure.

Run `python3 verification/verify_all_derivations.py` for the numerical check. The [compiled test](../verification/mixed_species/README.md) extracts the pinned Fortran expressions and validates the input tables. The [publication assessment](../reports/publication_impact_report.md#three-new-t0-findings) separates this local test from evidence about specific runs.
