# PART-020: Field-line stage errors, phase-space coordinates and particle diagnostics

| Field | Value |
|---|---|
| **Bug ID** | `PART-020` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. The `poincare` postprocessor and two examples use a tracer that can normalize an unset field or locate the wrong cross-section. The other findings affect examples or unused routines. |
| **Category** | Particle Pushers & Diagnostics (`particles/pushers/mod_fieldline_euler.f90`, `particles/diagnostics/mod_phase_space_project.f90`, `mod_diag_print_kinetic_energy.f90`, `mod_rhs_projections.f90`, `mod_count_particles.f90`) |
| **Affected File(s)** | [particles/pushers/mod_fieldline_euler.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_fieldline_euler.f90#L113-L131), [L153-L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_fieldline_euler.f90#L153-L168); [particles/diagnostics/mod_phase_space_project.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_phase_space_project.f90#L280-L300), [L363-L368](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_phase_space_project.f90#L363-L368), [L546](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_phase_space_project.f90#L546); [particles/diagnostics/mod_diag_print_kinetic_energy.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_diag_print_kinetic_energy.f90#L28-L58), [L115](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_diag_print_kinetic_energy.f90#L115); [particles/diagnostics/mod_rhs_projections.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_rhs_projections.f90#L69), [L112](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_rhs_projections.f90#L112); [particles/diagnostics/mod_count_particles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_count_particles.f90#L111-L154), [L251-L254](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_count_particles.f90#L251-L254), [L305-L308](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_count_particles.f90#L305-L308) |
| **Affected Models** | No production path. The field-line tracer serves the `poincare` postprocessor and the `phi_zero`/`phi_zero_write` examples; `mod_diag_print_kinetic_energy` serves `particles/examples/ex3`–`ex9` and `test_convert_particles`; `mod_phase_space_project` is used only by the unbuilt `tae_phase_space_project.f90_dep`; `proj_mu`/`proj_min_rad` and `count_particles` have no callers (the `kinetic_main` feedback uses `mod_projection_functions`). No regression test builds any of them. |
| **Trigger Conditions** | Tracer lookup failure or angle-dependent mesh geometry. Optional phase-space output with binary32 default `real` on a large grid, mismatched groups or inactive particles. Example energy output for leapfrog particles, inactive guiding centres or mixed types. The remaining findings require a caller of the unused diagnostics. |
| **Git Provenance** | **Field-line tracer:** unset `B` from [`3a31259b0`](https://github.com/iterorganization/JOREK/commit/3a31259b03bf6d9c18103b9c9e915cbc3253b015) (2021-08-04, `mod_fieldline_runge_kutta.f90`), moved here by [`8c17cbdfc`](https://github.com/iterorganization/JOREK/commit/8c17cbdfcf6bce0ca3f6b621a454cae2d581029f) (2022-01-31), with the `ifail = 0`-without-return form from [`d9feea2f5`](https://github.com/iterorganization/JOREK/commit/d9feea2f5891509496fb87befa767839e3b6af78) (2022-11-28); stellarator φ from [`b6c979db8`](https://github.com/iterorganization/JOREK/commit/b6c979db8c377d915bf8e1979203f8aff973b80c) (2024-10-06; before it, stellarator builds stopped here). **Phase space:** `real*4` stride [`b0771b29c`](https://github.com/iterorganization/JOREK/commit/b0771b29cbdfde037da3d6896cfe7d4c32835cb9) (2022-01-07); dead group check and dropped `i_elm` guard [`a9b017795`](https://github.com/iterorganization/JOREK/commit/a9b017795a7eacf099ad4f54116e09a9becbd218) (2022-03-29). **Kinetic energy:** $v^2$ [`fed16cef2`](https://github.com/iterorganization/JOREK/commit/fed16cef214090bca5f32bc4e210ba282d22665e) (2016-09-22); unguarded GC call [`028becd6b`](https://github.com/iterorganization/JOREK/commit/028becd6bd023c664fd3cc2d929c8f05bc0eb435) (2020-02-10). **`proj_mu`/`proj_min_rad`:** [`b0771b29c`](https://github.com/iterorganization/JOREK/commit/b0771b29cbdfde037da3d6896cfe7d4c32835cb9), moved by [`996d2197b`](https://github.com/iterorganization/JOREK/commit/996d2197bed1885ddb38c88c21a4e1b078591999) (2025-06-11). **`count_particles`:** [`127174e9c`](https://github.com/iterorganization/JOREK/commit/127174e9c9dba192bc702e4cb28091df45c29c67) (2017-04-10); the $N\times N$ allocation [`a3dbe5d48`](https://github.com/iterorganization/JOREK/commit/a3dbe5d48729011c0d4969a293683b83a79e1b7c) (2018-05-31). The record previously cited only the baseline `963d5790a`. |

---

## 1. Findings

### Field-line tracer

`compute_field_line_rhs` in `mod_fieldline_euler.f90` L113–131 sets `ifail = 0` for a lookup outside the mesh and continues to normalize an unset `B`. The Cash–Karp loop stops taking stages after the failure (`tools/mod_runge_kutta.f90` L437), but the wrapper at L153–168 proceeds to locate and store `solution_new` without handling that failure. The last point can be unreliable. The `poincare` postprocessor checks the final element number at L194 and L334.

The stage lookup at L116 also passes `solution_old(3)` while field evaluation uses `solution(3)`. In stellarator geometry the other five stages can therefore locate a different cross-section from the one used for interpolation. The synthetic warped-cell control demonstrates a face crossing. No model183 run was performed.

### Phase-space output

`calc_reverse_index_phase_proj` L546 computes `floor(real(index_tmp)/real(this%mult_index(it)))`. With binary32 default `real`, integers above $2^{24}$ can round to a neighboring value. On the documented grid `[90,95,50,75]`, 22 of 32,062,500 cells get a first coordinate one bin too high. For the last cell, 32,062,499 rounds to 32,062,500. Division by 356,250 gives 90 and the one-based index becomes 91. This selects the first entry of dimension two inside the 310-entry packed `grids` array, corrupting `mgrid_1` in optional grid output.

- L280–285 assigns both group IDs from `f_proj`, so the check cannot detect a mismatch with `f_grids`.
- L296–300 passes inactive particles to user-defined callbacks. The effect depends on whether the callback needs a valid element.
- L341–342 leaves unused dimensions of `res_tmp(7)` at zero. For `ndim < 7` the `RESHAPE` expressions at L402 and L415 therefore have zero size even though the HDF5 extent uses just the populated dimensions.

### Example kinetic-energy output

`mod_diag_print_kinetic_energy.f90` L115 interpolates fields for relativistic guiding centres without checking for nonpositive element numbers. L54–58 returns speed squared for leapfrog particles while both relativistic routines return eV. For mass 2 u and speed $10^6$ m/s, the code returns $10^{12}$ m²/s² and the kinetic energy is 10,364.27 eV. L36–42 stops processing groups on the first unsupported type. Every rank also prints statistics even though `MPI_Reduce` populates the result only on rank zero.

### Unused projection callbacks

`mod_rhs_projections.f90` L112 uses the first group's mass for `proj_mu`, which changes the inferred moment for other masses. L69 computes `proj_min_rad` with $Z$ where $Z-Z_\mathrm{axis}$ is needed. The live feedback code uses `mod_projection_functions`.

### Unused particle counting library

- `mod_count_particles.f90` L147–151 allocates `sum_counts` with shape $(N,N)$ for `counts` of shape $(N,n_\mathrm{tor})$. With 10,000 elements and four subdivisions on each axis this requests 102.4 GB of four-byte reals. The assignment on rank zero is nonconforming when the dimensions differ.
- The `intent(out)` argument at L111 is undefined on entry even if the caller initialized the storage. The update at L143 reads it before initialization.
- L130–132 maps a zero reference coordinate to bin zero. This can select a previous bin or fall below the array lower bound in the first element. L133 treats mode 1 as the constant harmonic when `n_period = 1`.
- L251–254 reuses scalar-name slots for `n_tor >= 5`. L305–308 divides subcell counts by the parent area. Equal-area subdivisions with `nsub = 4` give densities 16 times too small.

## 2. Minimal reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_020` compares stage angles in fixed and warped cells, checks binary32 rounding near stride boundaries and verifies the example energy and allocation arithmetic. Other findings follow from source inspection.

## 3. Proposed fixes

1. Use the current stage angle for localization. On failure define the derivatives and return before normalizing the field. Propagate failure before locating or storing the new point.
2. Use integer quotient and remainder for positive grid strides, compare against `f_grids%group` and reject invalid elements before callbacks that require them. Give unused reshape dimensions extent one.
3. Exclude inactive particles before field evaluation and statistics. Convert speed squared using half the group mass in kilograms divided by the elementary charge. Skip unsupported groups, reduce on all ranks and print on rank zero.
4. Use the requested group mass and both magnetic-axis coordinates in projection callbacks.
5. Initialize `counts` inside the routine, allocate a matching reduction buffer, bound the subcell bins and keep every positive harmonic. Use distinct scalar names and the actual area of each subcell.
