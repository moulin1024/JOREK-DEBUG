# FMHD-022: Model750 thermalization ignores the impurity mixture

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-022` |
| **Status** | Open (verified against `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical (T0)**. The pressure sources conserve total heat but silently change the thermal relaxation rate in mixed plasmas. |
| **Category** | Full MHD, electron–ion heat exchange |
| **Affected File(s)** | [thermalization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1351-L1372), [ion row](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1912), [electron row](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1941), [composition](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5138-L5172) |
| **Affected Models** | `model750` in two temperatures |
| **Trigger Conditions** | `with_TiTe`, `with_impurities` and `thermalization` enabled, finite impurity mass and unequal ion and electron temperatures. |
| **Git Provenance** | [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) imported the model and [`d75a378c0`](https://github.com/iterorganization/JOREK/commit/d75a378c0ade9f3235cea23403a401dae7f948e7) exposed the relevant model750 configuration by 10 February 2023. |

---

## 1. Mechanism and reach

The [energy exchange](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1351-L1372) treats all mass as background ions and also uses total normalized mass for the electrons. [Impurity modeling](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1572) runs later. Its [electron density and charge moments](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5138-L5172) never update the exchange. The [total mass row](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1884-L1889) and [impurity mass row](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2058-L2065) each include the same impurity source. The difference between total mass and impurity mass gives the main-ion mass. The exchange term enters the [ion](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1912) and [electron](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1941) pressure equations with opposite signs. A total-energy check passes even when the relaxation rate is wrong.

**Reach.** Enable `with_TiTe`, `with_impurities` and `thermalization`, with a finite impurity density and unequal temperatures. The [shipped model](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_model_settings.f90#L6-L19) disables fluid impurities and [thermalization defaults on](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L873-L875). The [inxflow regression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inxflow_750_TiTe_rhon/settings.sh#L1-L5) omits impurities and its [input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inxflow_750_TiTe_rhon/input#L49) switches thermalization off.

## 2. Controlled comparison

Set N₀ = 10²⁰ m⁻³, total normalized mass 1, Tₑ = 1 keV, Tᵢ = 1.5 keV and masses 2 and 40 u. The [coronal interpolation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L5105-L5107) with 89_ar gives mean charge 15.97499 and mean squared charge 255.34092. Use the [model600 species sum](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5522-L5540) with model750's mass ratio and the same Coulomb logarithm for both species to isolate composition. For mass fraction f, the background and argon ion densities are `1 − f` and `f/20`. Each contributes its own collision frequency. Their sum multiplies the electron density and temperature difference.

For a common Coulomb logarithm, the mixed rate divided by the pure-D rate at the same total mass and temperatures is

$$
n_e\left[n_D+n_{Ar}\langle Z^2\rangle
\sqrt{\frac{m_{Ar}}{m_D}}
\left(\frac{m_e T_i+m_D T_e}{m_e T_i+m_{Ar} T_e}\right)^{3/2}\right].
$$

Here each number density is normalized by N₀ and all masses use the same units. At half argon by mass the electron density is 0.899375 and the D density is 0.5. The pinned code returns the same heating for all four compositions. Heating is given in JOREK units.

| Ar mass fraction | Normalized electron density | Model750 | Species sum | Excess |
|---:|---:|---:|---:|---:|
| 0 | 1 | 5.79737 × 10⁻⁷ | 5.79737 × 10⁻⁷ | 0% |
| 0.10 | 0.979875 | 5.79737 × 10⁻⁷ | 5.47547 × 10⁻⁷ | 5.88% |
| 0.50 | 0.899375 | 5.79737 × 10⁻⁷ | 4.27217 × 10⁻⁷ | 35.70% |
| 0.90 | 0.818875 | 5.79737 × 10⁻⁷ | 3.20375 × 10⁻⁷ | 80.96% |

Equal temperatures give zero in both calculations. The comparison isolates the species weights. Other Coulomb-log prescriptions could change the numerical difference.

## 3. Correction and regression coverage

Compute charge and ion fractions before exchange, assemble one physical rate for the two rows and update its linearization. [`FMHD-015`](../full_mhd/FMHD-015_model750_pjac_ti_eion_default_uz0_explicit_thermalization_and_openbc.md) covers the Jacobian, [`FMHD-011`](../full_mhd/FMHD-011_model750_double_d_ionization_hardcoded_imp1_hall_ne_and_missing_zk_namelist.md) covers neutral reactions and Hall terms, and [`RMHD-001`](../rmhd_core/RMHD-001_thermalization_missing_density.md) covers the pure-background model600 factor and Coulomb logarithms.

Sweep the impurity fraction at fixed total mass. Check the individual pressure derivatives and the sum, then swap the two temperatures to test the direction of exchange. Reducing the time step cannot restore a missing collision partner.

Run `python3 verification/verify_all_derivations.py` for the numerical check. The [compiled test](../verification/mixed_species/README.md) extracts the pinned Fortran expressions and validates the input tables. The [publication assessment](../reports/publication_impact_report.md#three-new-t0-findings) separates this local test from evidence about specific runs.
