# FMHD-014: High-order model750 initialization projects disabled fields and full-MHD bootstrap uses undefined flux

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-014` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Full-MHD Bootstrap Current & High-Order Initialization (`models/model7{10,11,12,50}/mod_elt_matrix_fft.f90`, `models/model750/initial_conditions.f90`) |
| **Affected File(s)** | [models/model750/initial_conditions.f90:170-179](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initial_conditions.f90#L170-L179), [models/model710/mod_elt_matrix_fft.f90:637-697](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L637-L697), [models/model711/mod_elt_matrix_fft.f90:544-607](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L544-L607), [models/model712/mod_elt_matrix_fft.f90:578-641](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L578-L641), [models/model750/mod_elt_matrix_fft.f90:721-815](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L721-L815) |
| **Affected Models** | `model750` (high-order initialization), `710`, `711`, `712`, `750` (dormant bootstrap) |
| **Trigger Conditions** | Fresh model750 initialization at `n_order>=5` with 1T or neutrals disabled passes index zero, while the bootstrap defect requires enabling a source-only branch. |
| **Git Provenance** | [`dda6aa20da`](https://github.com/iterorganization/JOREK/commit/dda6aa20dafff0fe6828fe2811169b1ff3ec9300) (2020-10-08), [`9e36098cea`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280) (2020-10-09), [`0ead5e8683`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (2020-10-10), [`1a3d38441c`](https://github.com/iterorganization/JOREK/commit/1a3d38441c09d6012e28a64e83ce31dcd3868cc7) (2023-04-12) |

---

## 1. Bootstrap is dormant in stock full-MHD runs

[The preset](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L201-L202) disables `bootstrap`. None of the four `initialise_parameters.f90` files includes it in `/in1/`. The MPI broadcast copies the flag. Neither regression suite enables it. The claim that a normal full-MHD input can trigger this is refuted. GNU Fortran also rejects the separate [logical comparison in 712](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/initialise_parameters.f90#L246).

If enabled in source, [both calls](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L637-L697) consume the same local `psi_norm` before assignment. With `NEO`, later points inherit the preceding point's flux. Otherwise it stays undefined throughout this loop. The added source is `Jb_0 - Jb`, weighted by resistivity in [the induction equation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1446-L1451). A value above the default cutoff 0.9995 suppresses both currents. Zero [clamps to 1e-10](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L125-L150), close to the zero trapped-fraction knot. Neither zero initialization nor complete cancellation is guaranteed.

## 2. Invalid high-order projection

[Fresh initialization on rank zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L461-L469) [projects density, Ti, Te and neutrals unconditionally](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initial_conditions.f90#L170-L179). Disabled [field indices](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_model_settings.f90#L68-L80) are zero, also aliasing `var_zj`. [The first invalid read](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_projection.f90#L74-L84) precedes the profile checks. If execution continues through the solve, [writeback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L780-L798) updates slot zero at each eligible node. Refinement can exclude constrained nodes. The 1T slot 8 misses initialization and can retain [its allocated zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/data_structure.f90#L231-L234). The [SPI restriction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L348-L352) concerns background injection specifically.

The defaults are cubic, two temperatures and neutrals. The order-five `inxflow_750_TiTe_rhon_n_order_5_BCopen` regression uses a restart with both extensions.

## Checks and fixes

GNU Fortran extracts with `-fcheck=all` accepted targets (7,8,9,10) and stopped on index zero for (7,0,0,9), (7,8,9,0) and (7,0,0,0). The [spline routine](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L1098-L1118) returned 1e-10 for a linear trapped fraction at the floor and hit knot zero for quiet NaN. Signaling NaN can trap earlier.

Select Ti and Te or T, guard neutrals and reject invalid projection indices. There is no impurity profile case to call blindly. Compute normalized flux before both bootstrap calls.

## Git history

[`dda6aa20da`](https://github.com/iterorganization/JOREK/commit/dda6aa20dafff0fe6828fe2811169b1ff3ec9300) introduced the call order in 710 on 2020-10-08. [`9e36098cea`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280) and [`0ead5e8683`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) copied it into 711 and 712 on October 9 and 10. [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) carried it into 750 on 2023-02-09. [`1a3d38441c`](https://github.com/iterorganization/JOREK/commit/1a3d38441c09d6012e28a64e83ce31dcd3868cc7) added unconditional high-order projections on 2023-04-12. The 2024-04-29 develop snapshot [`6c477af5c8`](https://github.com/iterorganization/JOREK/commit/6c477af5c8472c563ed552a16e6c0ec92d19917e) already had the projection and omitted the bootstrap input.
