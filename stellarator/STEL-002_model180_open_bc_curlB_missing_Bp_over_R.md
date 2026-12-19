# STEL-002: Model 180 omits the cylindrical curl correction and bypasses the selected vacuum field on open edges

| Field | Value |
|---|---|
| **Bug ID** | `STEL-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** |
| **Category** | Stellarator JOREK3D Equilibrium Initialization (`models/model180/`) |
| **Affected File(s)** | [models/model180/mod_boundary_matrix_open.f90:111-178](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_matrix_open.f90#L111-L178), [models/mod_chi.f90:243-251](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L243-L251), [models/mod_chi.f90:278-341](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L278-L341) |
| **Affected Models** | Model 180, conditionally model 183 via the retained current profile |
| **Trigger Conditions** | Model 180 assembles an eligible open edge with `bc_natural_open` and a nonzero vertical vacuum field, or uses a non-Dommaschk build. |
| **Git Provenance** | [`ac3790f1c1`](https://github.com/iterorganization/JOREK/commit/ac3790f1c18fb0ea31d7d987c41c9b47975c4a7d) (2021-07-09), [`9e006f5e36`](https://github.com/iterorganization/JOREK/commit/9e006f5e36f4986b25cd0cd40c1209440b492170) (2023-03-30), [`76ed902d4a`](https://github.com/iterorganization/JOREK/commit/76ed902d4ae33a36058b68287649b22da776eea8) (2023-04-04), [`192b82eec2`](https://github.com/iterorganization/JOREK/commit/192b82eec26a7ef423d2acbc4b46f4496387ce8d) (2026-05-07) |

---

## Local error and projection

[GVEC import](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_gvec.f90#L420-L423) supplies $B_\phi$. [Boundary assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_matrix_open.f90#L111-L147) interpolates its derivatives alone. In JOREK's $(R,Z,\phi)$ orientation the vertical curl is

$$
j_Z=R^{-1}\partial_\phi B_R-\partial_R B_\phi-B_\phi/R.
$$

Omitting the last term adds $B_\phi/R$. For the analytic field $B_\phi=4.726/R$ at $R=2$ m, a GNU Fortran extract gives $1.1815$ T/m, equivalent to $0.940$ MA/m² before projection. The exact curl vanishes. This is a scale estimate, not a measured W7-A current.

[The penalty](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_matrix_open.f90#L157-L178) uses $-\nabla\chi\cdot\mathbf j$. With unit test, edge and penalty factors the same extract gave zero error for a toroidal vacuum gradient and $\mp0.2363$ for $\partial_Z\chi=\pm0.2$. Integration can also cancel contributions.

With [nondefault `use_domm=.false.`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_model_settings.f90#L9-L10), the boundary bypasses [the correction used in the volume](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L243-L251). The remaining gradient is purely toroidal. With [external field enabled](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L335-L341) it vanishes, removing both penalty terms.

## Reach and remedy

Four of six model 183 `input_init` files enable [open assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L84-L95). The two interchange cases disable it. The [ballooning script](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/w7a_ballooning_183/settings.sh#L24-L42) distinguishes model 180 preparation from ordinary model 183 restart tests. [Copying `zj`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L485-L493) requires `init_current_prof` and an uninitialized profile. [Retention](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_elt_matrix_fft.f90#L213-L216) and [resistivity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_equations.f90#L238-L242) determine subsequent forcing. A measured change to an evolved mode requires a paired rerun.

Interpolate $B_\phi$, subtract $B_\phi/R$ and [pass the element index](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L181-L189) and mapped edge coordinates to `get_chi`.

## Git history

[`ac3790f1c1`](https://github.com/iterorganization/JOREK/commit/ac3790f1c18fb0ea31d7d987c41c9b47975c4a7d) added the incomplete curl in model 083 (authored 2021-07-07, committed July 9). [`46688a0370`](https://github.com/iterorganization/JOREK/commit/46688a0370c50178c18e3cf5e6b3d9f0e6024552) retained it on 2022-02-23. [`9e006f5e36`](https://github.com/iterorganization/JOREK/commit/9e006f5e36f4986b25cd0cd40c1209440b492170) introduced volume corrections on 2023-03-30. [`76ed902d4a`](https://github.com/iterorganization/JOREK/commit/76ed902d4ae33a36058b68287649b22da776eea8) made the boundary's Dommaschk-only call explicit on April 4. [`e55ff600ba`](https://github.com/iterorganization/JOREK/commit/e55ff600ba743854525e0303b6a801951c063c40) renamed 083 to 180 unchanged on 2024-07-03. [`192b82eec2`](https://github.com/iterorganization/JOREK/commit/192b82eec26a7ef423d2acbc4b46f4496387ce8d) introduced the external-field branch on 2026-05-07.
