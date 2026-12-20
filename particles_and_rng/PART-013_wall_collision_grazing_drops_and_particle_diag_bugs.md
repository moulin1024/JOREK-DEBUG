# PART-013: Neutral density double counting across groups and particle diagnostic errors

| Field | Value |
|---|---|
| **Bug ID** | `PART-013` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2**. A repeated contribution changes the density used by opt-in neutral self-collisions with multiple `ncs` groups. Other findings affect printouts, examples or optional projections. |
| **Category** | 3D Wall Collisions, Kinetic Diagnostics & Tokamak Projections (`particles/`) |
| **Affected File(s)** | [particles/mod_wall_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L76), [L151-L193](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L151-L193), [L317-L396](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L317-L396); [particles/diagnostics/mod_output_file_routines.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_output_file_routines.f90#L112-L163); [particles/diagnostics/mod_particle_diagnostics.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_particle_diagnostics.f90#L491-L529); [particles/diagnostics/mod_uncoupled_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L224-L288), [L684-L795](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L684-L795), [L1110-L1142](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L1110-L1142); [particles/diagnostics/mod_neutral_density.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_neutral_density.f90#L36-L72); [particles/diagnostics/mod_particle_conservation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_particle_conservation.f90#L52-L53) |
| **Affected Models** | `kinetic_main` uses the neutral density, conservation output and uncoupled feedback projection. The 3D triangulated wall API and `write_particle_diagnostics` are used by examples. The main wall path uses `mod_particle_wall_interaction`. |
| **Trigger Conditions** | Two or more `ncs` groups with neutral self-collisions. Multi-species conservation output uses the first mass. Relativistic energy output requires `do_conservation_checks` and corner constraints require `apply_dirichlet_proj`. Both options default to false (`preset_parameters.f90` L928 and L898). |
| **Git Provenance** | **#1 wall module:** [`c68457b38`](https://github.com/iterorganization/JOREK/commit/c68457b38baa5c42f079a29e9e4a82814491e11b) (2022-11-07; file stub [`61855b823`](https://github.com/iterorganization/JOREK/commit/61855b8230d250329354f9cd2f4cefeb61d2ae8a), 2022-09-23), `acos`/`iangle` [`dea050b93`](https://github.com/iterorganization/JOREK/commit/dea050b93e6d015e08d216d6f51b5dc4462f73c7) (2022-12-19). **#2 relativistic block:** [`d8e9bb670`](https://github.com/iterorganization/JOREK/commit/d8e9bb670795834a004f76091ec733388e81c18e) (2026-01-19). **#3 GC ordering:** [`694c36404`](https://github.com/iterorganization/JOREK/commit/694c36404d7e0ae665587ec958dbbd7d36c660cc) (2016-12-14); signed-`mu` formula [`fe0f3f01f`](https://github.com/iterorganization/JOREK/commit/fe0f3f01f51057224d491e1d5512b64a59b6f495) (2016-12-12). **#4 corner `elseif` and zonal Dirichlet:** [`a1ab1029e`](https://github.com/iterorganization/JOREK/commit/a1ab1029e0bc1442d328490a18c12a017f6dca02) (2021-06-08, in `mod_project_particles`), moved by [`996d2197b`](https://github.com/iterorganization/JOREK/commit/996d2197bed1885ddb38c88c21a4e1b078591999) (2025-06-11); `nnz` broadcast [`9c298e19b`](https://github.com/iterorganization/JOREK/commit/9c298e19b7dc00cb69b8d82fff494b6101699e4d) (2025-03-11); zonal `values(1,k,2)` write [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08). **#5 neutral density:** [`004331ff5`](https://github.com/iterorganization/JOREK/commit/004331ff54abe4a139f4ef2d7bd893e44be489a9) (2025-12-01); `mod_particle_conservation` [`19afee0b8`](https://github.com/iterorganization/JOREK/commit/19afee0b8a356c7252be97ae0117931e7dd0918b) (2025-05-27, pattern from the 2020 example [`f81333892`](https://github.com/iterorganization/JOREK/commit/f8133389207ffe81a2031e50fdd5086c97c2aba4)); `mod_count_particles` [`127174e9c`](https://github.com/iterorganization/JOREK/commit/127174e9c9dba192bc702e4cb28091df45c29c67) (2017-04-10). The record previously cited only the baseline `963d5790a`. |

---

## 1. Findings

### Neutral self-collisions and group masses

In `mod_neutral_density.f90` L33–72, `feedback_rhs` is zeroed before the group loop. Each OpenMP reduction adds to its previous value, then the code adds the running total to the projection. For $K$ qualifying `ncs` groups, contribution $m$ appears $K-m+1$ times. With two equal groups the resulting density is 1.5 times the intended value. With contributions 1 and 3, reversing their order changes the result from 5 to 7 even though the correct sum is always 4. Groups using other coupling schemes and particles with nonpositive element numbers are skipped.

[`kinetic_main.f90` L397–405](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L397-L405) passes this projection to neutral self-collisions. The single-`ncs` regression cases cannot expose the repeated contributions. A density error by itself does not quantify the change in collision outcomes.

Separately, `mod_particle_conservation.f90` L52–53 uses `sim%groups(1)%mass` for every group in the printout called from `kinetic_main.f90` L441. In `particle_imp_xpoint_600`, this uses deuterium mass for N01, about seven times too small. The similar `proj_mu` issue and the unused particle counting and phase-space tools are covered in [PART-020](PART-020_fieldline_euler_uninit_b_stellarator_phi_phase_space_and_particle_diag_bugs.md).

### Wall tracking in the standalone API

- In `mod_wall_collision.f90` L369–393 the determinant magnitude is twice the triangle area times the sine of the grazing angle. For a right triangle with 5 mm legs at 2°, the value is $8.7\times10^{-7}$ m². The fixed cutoff of $10^{-6}$ rejects the hit. The routine divides by the segment length and determinant before checking degeneracy. Roundoff outside the domain of `acos` can also invalidate the angle.
- L317–349 checks only the endpoint leaves, returns early for an endpoint outside the octree and accepts the first matching triangle. Intervening or closer intersections can be missed.
- At L76, `children` has no initial association status. At L151–153 a failed lookup can leave `energy(k)` unset. The `maxid == 0` test at L193 misses an all-negative maximum.

### Energy and guiding-centre diagnostics

- `mod_output_file_routines.f90` L112 converts mass to kilograms. L162 multiplies it by `ATOMIC_MASS_UNIT` again when subtracting the rest energy. The optional relativistic conservation log includes about 511 keV extra per electron, giving 11.22 times the kinetic energy at 50 keV and about 51% excess at 1 MeV.
- In `mod_particle_diagnostics.f90` L491–494 the guiding-centre branch reads `particle%E` and `particle%mu` before copying `particle_in`. These values can be unset or stale. The sign of $\mu$ encodes direction. For a negative value, $E-\mu B$ gives $E+|\mu|B$, twice the perpendicular energy at a turning point where the parallel energy should vanish. The resulting parallel velocity enters $P_\phi$. L529 also leaves `psi_bar` unset for neutral particles. These are example HDF5 diagnostics.

### Uncoupled projection

In `mod_uncoupled_projection.f90` L224–288 the `elseif` skips the second boundary constraint on corners 3 and 9 when `apply_dirichlet_proj` is enabled. The separate zonal path writes `values(1,k,2)` for a single right-hand side and has incompatible shapes for multiple right-hand sides. L730 and L795 can also redistribute the larger zero-mode nonzero count to smaller harmonic buffers. These zonal issues are latent because `kinetic_main.f90` L238 and L259 pass `.false.`.

## 2. Minimal reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_013` checks the group counts and order, the grazing determinant, the relativistic log and the signed magnetic moment. The remaining findings come from source inspection.

## 3. Proposed fixes

1. Reset `feedback_rhs` immediately before each qualifying group reduction, or add the completed sum once after the loop. Use the current group's mass in the conservation output.
2. Reject zero-length segments and degenerate triangles before division. Use an area-scaled determinant threshold, clamp the cosine before `acos`, and keep the nearest intersection across all traversed leaves. Initialize `children` to null and define all export values on failed lookups. Handle nonpositive maximum IDs.
3. Subtract the already converted mass at L162. Copy the guiding centre before computing parallel velocity, use $E-|\mu|B$ for its magnitude and retain the sign for direction. Define the neutral `psi_bar` output explicitly.
4. Apply both corner constraints independently. Check the right-hand-side dimensions and harmonic buffer sizes before enabling zonal projection.
