# RMHD-034: Model600 takes fluid impurity charge states from the first ADAS species

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-034` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Flagship Reduced-MHD Multi-Impurity Charge-State Physics (`models/model600/mod_elt_matrix_fft.f90`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90:364-370](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L364-L370), [models/model600/mod_elt_matrix_fft.f90:5368-5401](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5368-L5401), [models/model600/mod_elt_matrix_fft.f90:5456-5494](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5456-L5494), [models/model600/initialise_parameters.f90:365-379](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L365-L379) |
| **Affected Models** | `model600` |
| **Trigger Conditions** | Build with `with_impurities=.true.` and use ADAS with `2 <= index_main_imp <= n_adas` and different atomic data in slot 1. |
| **Git Provenance** | [`cd93c00aad`](https://github.com/iterorganization/JOREK/commit/cd93c00aad2ec9032eab2d5ac796da90d07fcbfe) (2021-11-30), [`e807e4945a`](https://github.com/iterorganization/JOREK/commit/e807e4945a9a4bf638f02bf7af2809db84a5f444) (2022-02-07), [`a426737aac`](https://github.com/iterorganization/JOREK/commit/a426737aac295b901c862c64341c95fc843e866e) (2022-02-09), [`3714a37a88`](https://github.com/iterorganization/JOREK/commit/3714a37a882d95fe9286f51e315afce18d7ba433) (2022-11-16) |

---

**The charge distribution changes when the same fluid species moves between ADAS slots.** Model600 [selects the mass](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5338-L5353) by `index_main_imp`, passes that index to `total_imp_source` (lines 1379 and 1452), and [selects its radiation tables](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5797-L5806) accordingly. Yet [both work arrays](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L364-L370), [both interpolation branches and ionization energies](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5368-L5401), and [charge moments, derivatives and limits](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5456-L5494) use slot 1. These matching bounds explain why a different atomic number can silently give a plausible result.

## Reach

[Fluid impurities default off](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L7-L10). Enabling them [defaults to one species in slot 1](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L796-L805), as in `SPI_600` and `SPI_600_rhon_TiTe` with Ne. The [namelist](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L187-L189) allows [multiple species with ADAS](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L365-L379). [Initialization preserves their order](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L36-L69) even with zero background concentration. Model600 [uses unified assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_model_settings.f90#L91-L92), which [dispatches to the same matrix procedure](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L61-L67) for [both temperature models](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1083-L1125) independently of injection.

## Slot swap test

A bounds-checked Fortran probe used the pinned allocation and charge routine, density correction and coronal modules with OPEN-ADAS ACD/SCD `96_ne` and `89_ar`. The two-temperature case used corrected electron temperature 1 keV, coronal density $10^{20}$ m$^{-3}$, corrected total and fluid impurity mass densities 1 and 0.1 in code units, and mass ratio 0.05.

| Slots | Fluid Ar index | Mean charge | `Z_eff_imp` | `ne_JOREK` | `Z_eff` |
|---|---:|---:|---:|---:|---:|
| Ar, Ne | 1 | 15.975 | 255.341 | 0.979875 | 2.22141 |
| Ne, Ar | 2 | 9.953 | 99.114 | 0.949766 | 1.46938 |

The [electron density includes main ions](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5433-L5464), so its decrease was only 3.1%. The impurity second moment `Z_eff_imp` fell 61%. Assumed single charges for Be/C–Ar or W–Ne cannot establish general error factors. Consequences include [electron pressure](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5662-L5665), [optional thermalization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5509-L5527) and [temperature-dependent resistivity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L188-L200).

With [optional energies](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_openadas.f90#L153-L181) absent, both orders yielded zero ionization energy. Supplying synthetic 1 eV steps only for Ar gave `E_ion=1.60817e-5` and `dE_ion_dT=1.84776e-5` in code units for index 1 and zeros for index 2.

## Correction

Use the selected index throughout allocation and evaluation. This restored both controls in the probe. Reject zero for fluid impurities before any lookup, retaining zero for background-only operation. Regress both permutations in each temperature model.

## Git history

On 2021-11-30 [`cd93c00aad`](https://github.com/iterorganization/JOREK/commit/cd93c00aad2ec9032eab2d5ac796da90d07fcbfe) replaced scalar mass selection with `imp_type(i_main_imp)` while retaining slot 1 for charge. On 2022-02-07 [`e807e4945a`](https://github.com/iterorganization/JOREK/commit/e807e4945a9a4bf638f02bf7af2809db84a5f444) introduced the scalar namelist selector. On 2022-02-09 [`a426737aac`](https://github.com/iterorganization/JOREK/commit/a426737aac295b901c862c64341c95fc843e866e) applied it to mass. On 2022-11-16 [`3714a37a88`](https://github.com/iterorganization/JOREK/commit/3714a37a882d95fe9286f51e315afce18d7ba433) moved existing allocations outside the loop. The discrepancy was present in the 2023-01-26 develop snapshot [`7ddd95a498`](https://github.com/iterorganization/JOREK/commit/7ddd95a4980df8e2ad76458b28ec12e93d037375).
