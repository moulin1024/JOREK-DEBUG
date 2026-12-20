# RMHD-003: The grazing sheath minimum adds ion pressure in two-temperature `model600`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-003` |
| **Status** | Open (verified against `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — T0**. The AUG shattered pellet injection (SPI) configuration silently adds an ion pressure source at a boundary where the minimum flux should remove energy. |
| **Category** | Reduced-MHD natural sheath boundary conditions and Jacobian |
| **Affected File(s)** | [model600 boundary residual](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L340-L375), [model600 matrix](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L411-L460), [model500 residual](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_boundary_matrix_open.f90#L260-L268), [model500 matrix](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_boundary_matrix_open.f90#L331-L336) |
| **Affected Models** | `model600` (two or one temperature), `model500` (one temperature) |
| **Trigger Conditions** | Enable `bc_natural_open` on an open edge. In `model600` enable `with_vpar`, the relevant natural temperature row and a positive `min_sheath_angle`. The ion sign reversal occurs with `with_TiTe` and `gamma_sheath_i < 1`. |
| **Git Provenance** | [`57da210e4`](https://github.com/iterorganization/JOREK/commit/57da210e4b49a0c0abbdb862160eeab81a56f5da) (`model500`), [`410a75142`](https://github.com/iterorganization/JOREK/commit/410a75142207550a0731ad9c4f1411f0e925e351) and [`f1a6f283f`](https://github.com/iterorganization/JOREK/commit/f1a6f283f7a5912463763a3bb4c801b7f07eb71d) (`model600` introduction and restoration) |

---

## 1. Which flux changes

The [boundary dispatcher](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L85-L93) uses `bc_natural_open`, [off by default](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L79-L97). In `model600` a natural temperature flag on [either endpoint](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L132-L140) selects the whole edge. The [defaults](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L479-L498) include types 1, 4, 5, 9, 11, 15 and 19. [AUGSPI_600_vpar_TiTe_rhon](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/AUGSPI_600_vpar_TiTe_rhon/settings.sh#L2-L4) enables parallel flow, fluid neutrals and two temperatures. Its [input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/AUGSPI_600_vpar_TiTe_rhon/input#L10-L28) enables open boundaries. `gamma_stangeby=8` sets only the single-temperature option, so the two-temperature defaults remain in force.

The [sheath guide](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/physics_options/boundary_conditions/sheath_heatflux_bc.md#L220-L236) specifies an additive, purely diffusive minimum even at zero parallel flux. The [species split](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/physics_options/boundary_conditions/sheath_heatflux_bc.md#L127-L146) describes the parallel flux separately. The code reuses the conductive coefficient `1 - gamma_sheath_s` in both terms. The parallel contribution accounts for energy already carried by flow. At zero normal parallel flux that transport vanishes, but the subtraction remains in the minimum.

## 2. Isolated boundary control

A compiled unit-edge test set density and both temperatures to one, $R=2$, zero normal parallel flux and unit time step. Normalize by $R\,dl\,c_s\,c_{\rm angle}$ at the unperturbed state. Use [the code's angle in radians](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L77) in both columns to isolate the coefficient. Applying the species split to the documented minimum gives pressure coefficients $-(\gamma-1)\gamma_{sh,s}$ with $\gamma=5/3$ and the [converted physical factors](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L288-L305).

| Contribution | Pinned minimum | Minimum with species split |
|---|---:|---:|
| Ion pressure | +1.111 | −1.66678 |
| Electron pressure | −2.000 | −3.66667 |
| Pressure sum | −0.889 | −5.33344 |

The density contribution is −1. The ion row gains energy while the sum still cools. Setting `min_sheath_angle=0` or disabling `with_vpar` removes these terms. Disabling only the natural ion row leaves the electron sink. These local results do not establish a hot boundary layer, a discharge outcome or any change to stored regression data.

## 3. Single-temperature controls

Here $T=T_i+T_e$ and the reference coefficient per unit $T$ is $-(\gamma-1)\gamma_{sh}/2$. At physical `gamma_stangeby=8` the code gives −0.44444 versus −2.66667, a sixfold shortfall. Both [AUGSPI_600_vpar_T_rhon](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/AUGSPI_600_vpar_T_rhon/input#L10-L27) and [particle_imp_xpoint_600](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L32-L34) specify that value. The default internal 4.5 gives a 1.63× shortfall. The sign reverses below physical $20/3$.

`model500` [fixes the angle factor at 0.0174524](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_boundary_matrix_open.f90#L69). [SPI_500](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/SPI_500/input#L222-L223) sets **internal** `gamma_sheath=8`, [equivalent to](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/initialise_parameters.f90#L233-L238) physical 27.6667. The result is −7 versus −9.22222, a 1.32× shortfall. [model307](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_boundary_matrix_open.f90#L253-L254) and [model502](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_boundary_matrix_open.f90#L291-L304) contain similar expressions. Their configurations were outside these controls.

## 4. Correction and verification

Keep the parallel term unchanged. Use the physical coefficients above for the minimum only, document the species split and reconcile the small-angle convention with the guide. Update the matching density and temperature columns in both models. In two temperatures include both cross derivatives of $c_s=\sqrt{\gamma(T_i+T_e)}$. At the test state with implicit weight one, the pinned matrix has zeros for (ion, electron) and (electron, ion). Negative finite differences of the pinned residual give −0.27775 and +0.5. Recompute those derivatives with the new coefficients. Run `python3 verification/verify_all_derivations.py` for the independent `verify_rmhd_003` check.

## Git history

[`57da210e4`](https://github.com/iterorganization/JOREK/commit/57da210e4b49a0c0abbdb862160eeab81a56f5da) added the `model500` minimum on 2020-09-08, present on `develop` by 2020-09-26 ([`da0a3e0c4`](https://github.com/iterorganization/JOREK/commit/da0a3e0c49e4137275e34086bc80584a2040a959), parent of [`4273c29b3`](https://github.com/iterorganization/JOREK/commit/4273c29b311b47612dd6f36324426fa3acd5c3c9)). [`410a75142`](https://github.com/iterorganization/JOREK/commit/410a75142207550a0731ad9c4f1411f0e925e351) added it to `model600` on 2021-06-02. [`985da52b4`](https://github.com/iterorganization/JOREK/commit/985da52b4bb4c3c7c54601186e30a88fac90a496) disabled it on June 10. [`f1a6f283f`](https://github.com/iterorganization/JOREK/commit/f1a6f283f7a5912463763a3bb4c801b7f07eb71d) restored it with an input angle on July 30 and [`a0c59156a`](https://github.com/iterorganization/JOREK/commit/a0c59156a9241cc56f9d96db7fe40efa5c2e10cc) renamed the parameter on August 3. The restored form was on `develop` by 2021-08-04 ([`16dfdcdd9`](https://github.com/iterorganization/JOREK/commit/16dfdcdd9c9580289d43cb52634009396d628e48), parent of [`ebb927f6a`](https://github.com/iterorganization/JOREK/commit/ebb927f6a1d5b5febbe2d51452786b04223f889b)).
