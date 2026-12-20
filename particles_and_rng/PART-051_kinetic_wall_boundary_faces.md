# PART-051: Wall recycling uses a sheath condition from a neighboring face

| Field | Value |
|---|---|
| **Bug ID** | `PART-051` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. Four wall faces in a reduced X-point case increase the recycled D source by 3.31–3.74% in the first coupled interval after fluid preparation. |
| **Category** | Kinetic neutral source, wall boundary conditions |
| **Affected File(s)** | [Particle boundary selection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1784-L1814), [fluid boundary selection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L127-L134), [wall yield](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1822-L1835), [marker generation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1114-L1123) |
| **Affected Models** | `kinetic_main` with `model600`. The boundary test is common to both temperature builds. The coupled measurements use 1T. |
| **Trigger Conditions** | A fluid wall action samples a face whose two endpoints have Dirichlet density conditions. Another vertex of the same element has a natural density condition. The sheath and diffusive fluxes differ. |
| **Git Provenance** | [`178d27a02`](https://github.com/iterorganization/JOREK/commit/178d27a02afdda95e801bdd8b072d058866e26e8) introduced the four-vertex decision on 15 June 2026. Its parent applied the sheath expression unconditionally. [`cd9759206`](https://github.com/iterorganization/JOREK/commit/cd9759206fa312357d2f67468caf2dbeb27f9ec6) merged this change into `develop` on 10 November 2026. |

## 1. Boundary selection

The [X-point case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L187-L200) recycles the incident D ion flux into 200 neutral markers per fluid step. The fluid solver [tests the two endpoints of each face](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L120-L134) and [applies the natural density term](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L372-L377) if either endpoint requires it. By [default](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L391-L410), labels 2 and 3 prescribe density. [Label 1](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L464-L476) applies a natural density condition.

The particle code instead [counts boundary labels on all four vertices](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1784-L1808) of the quadrilateral containing the sample. Any vertex with a natural density condition selects the sheath branch, even at points strictly inside an edge joining labels 2 and 3. The four affected faces are element 169 side 4, 172 side 4, 181 side 2 and 184 side 2.

This changes the flux used to create particles. With outward normal $\mathbf n$, magnetic direction $\mathbf b$ and the code's minimum angle factor $c_{\rm angle}$, the [two branches](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1764-L1814) give

$$
\begin{aligned}
\Gamma_{\rm sheath} &= \Gamma_{\rm conv} + n_e c_s c_{\rm angle},\\
\Gamma_{\rm Dirichlet} &= \Gamma_{\rm conv} -
  (D_\parallel-D_\perp)(\mathbf b\cdot\nabla n_e)(\mathbf b\cdot\mathbf n)
  -D_\perp\,\mathbf n\cdot\nabla n_e .
\end{aligned}
$$

For `wall recomb` the yield is one. The integrated flux fixes the total weight of the new neutrals before they travel to a wall or a [pump](PART-049_kinetic_pump_crossing.md). The same selector also feeds fluid sputtering. Only the recycling effect was measured.

## 2. Coupled comparison

The [runner](../verification/kinetic_wall_flux/README.md) uses the shipped X-point grid and the 30-step fluid preparation. The kinetic stage retains deuterium, uses the hydrogen 96 tables and synthetic reflection fits, and omits nitrogen. The following runs start from identical fluid fields. They keep all shared corners unchanged. The two controls change only the interior samples on the four faces.

| Wall calculation | Recycled D per second | D atoms in 200 new markers | Original excess relative to control |
|---|---:|---:|---:|
| Original | 2.406025 × 10²³ | 1.559805 × 10¹⁸ | — |
| Two endpoints, signed flux | 2.319231 × 10²³ | 1.503537 × 10¹⁸ | 3.74% |
| Two endpoints, negative flux set to zero on those faces | 2.329037 × 10²³ | 1.509894 × 10¹⁸ | 3.31% |

Only [20 of 181 samples](../verification/kinetic_wall_flux/sites.csv) change. Their surface integral accounts for the difference in the [logged rates](../verification/kinetic_wall_flux/flux.csv). The signed control gives inward flux at 13 of these 20 samples. The second control tests the sensitivity to excluding that inward contribution. The excess is equivalent to **11.0–12.4% of the prescribed D puff** of $7\times10^{22}$ atoms per second. That comparison gives a scale for the error in recycling. The puff itself is unchanged.

The [paired radiation runs](../verification/kinetic_recombination/residence_xpoint.csv) reproduce all three first-interval recycling rates when the line emission integral changes. The original source exceeds both controls in all five measured coupled intervals. After the first interval the fields and marker trajectories can differ, so only the first isolates the boundary choice. Starting from the unrelaxed equilibrium instead gives a much larger 114% excess over the signed control. This is a startup sensitivity. The sign and size in other plasmas depend on the gradient, the field geometry and the wall mesh.

## 3. Correction and regression coverage

Carry the local side number to the wall quadrature routine and select the boundary condition from the same two nodes as the fluid code. At a shared corner evaluate each side with its own normal and boundary condition before summing the contributions. Decide how to treat inward flux when constructing a nonnegative particle source.

Test a face joining two Dirichlet nodes with and without a natural condition on an opposite vertex. The calculated flux must agree in the two cases for identical local fields. Then put a natural condition on one endpoint and check that the sheath branch activates. Verify both the surface integral and the marker weight in the X-point case.
