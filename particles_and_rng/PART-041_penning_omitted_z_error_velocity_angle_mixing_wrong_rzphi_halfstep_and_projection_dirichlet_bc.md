# PART-041: The projection benchmark applies a zero boundary condition to targets with nonzero boundary values

| Field | Value |
|---|---|
| **Bug ID** | `PART-041` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. The default penalty biases the projection benchmark’s reported error. Production `kinetic_main` uses `apply_dirichlet_proj`, which defaults to false at `preset_parameters.f90` line 898. The Penning issues are latent. |
| **Category** | Particle Pusher & FEM Projection Verification Benchmarks (`particles/benchmarks/**`) |
| **Affected File(s)** | [particles/benchmarks/jorek_fields/penning_test/penning.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/jorek_fields/penning_test/penning.f90#L115-L220); [particles/benchmarks/pusher/penning.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher/penning.f90#L75-L150); [particles/benchmarks/pusher/mod_penning_case_jorek.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher/mod_penning_case_jorek.f90#L45-L135); [particles/benchmarks/pusher_cartesian/mod_penning_case.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/mod_penning_case.f90#L50-L145); [particles/benchmarks/pusher_cartesian/mod_gradb_case.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/mod_gradb_case.f90#L45-L125); [particles/benchmarks/pusher_cartesian/pusher_test.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/pusher_test.f90#L80-L115); [particles/benchmarks/projection/projection_helpers.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/projection/projection_helpers.f90#L180-L395) |
| **Affected Subsystem** | Particle pusher and projection benchmark programs under `particles/benchmarks/`; `jorek_fields/penning_test/` is not in the Makefile `DIRS` (L81–L83) and cannot be built. The unit tests `mod_pusher_boris_penning_spec_test` and `mod_penning_case_jorek_spec_mpi_test` use `mod_penning_case`/`mod_penning_case_jorek` but are not affected by these items. |
| **Trigger Conditions** | Only when a benchmark program is built and run explicitly; no runtime switch. |
| **Git Provenance** | Z-less `err_norm` and `RZPhiToXYZ(v0)`: [`c413d6e6f`](https://github.com/iterorganization/JOREK/commit/c413d6e6fb93030075cbcce6a66bff3f0843c670) (2015-09-03, "create penning testcase"), moved to `jorek_fields/penning_test/penning.f90` with `cylindrical_to_cartesian(v0)` in [`7f44b8113`](https://github.com/iterorganization/JOREK/commit/7f44b8113f71deb9afad3cb00a04eb3d02a8ce90) (2017-04-03). `vector_rotation(cartesian_to_cylindrical(v0))`: [`fea70853f`](https://github.com/iterorganization/JOREK/commit/fea70853f15ba4d565575402ec46594bf6faeea3) (2016-10-12). `case4` RZPhi half-step: [`a007594d3`](https://github.com/iterorganization/JOREK/commit/a007594d35a824cb64efc6e5c1d72916a0e0e3c0) (2016-10-18), moved to `pusher_cartesian/` in [`f3686b337`](https://github.com/iterorganization/JOREK/commit/f3686b3370d778103475280526bbc4d85a0f78bf) (2018-09-06). `project_f`: [`052ce75fd`](https://github.com/iterorganization/JOREK/commit/052ce75fd64863c9ad0f2d7918f0dde1670a0af7) (2017-04-14); the Dirichlet default `.true.` arrived with [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08), when the clamp started. |

---

## 1. Findings and scope

### Boundary conditions in the projection benchmark

[The assembly calls](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/projection/projection_helpers.f90#L240-L370) in `project_f` omit `apply_dirichlet_condition_in`. The [low-level default](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L793-L795) is true and the [boundary assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L1106-L1140) adds a diagonal penalty of $10^{12}$. The targets $1,R,RZ,R^4$ have nonzero values on at least part of the boundary. Driving their projection toward zero there introduces a boundary error in the reported norm.

A 1D analogue projects the constant 1 on a unit interval using cubic Hermite elements. Without a penalty the space reproduces the constant to roundoff. Penalizing the two endpoint values leaves an order-one error over a region of width proportional to the mesh spacing. The $L^2$ norm then scales approximately as $\sqrt h$. The 2D Fortran benchmark was not run.

### Penning controls

The built `pusher/penning.f90` (125–127) and `pusher_cartesian/mod_penning_case.f90` (84, 86) measure the full 3D Cartesian error with `norm2`. Only the unbuilt `jorek_fields/penning_test/penning.f90` at line 159 uses the horizontal chord $\sqrt{R_e^2+R_a^2-2R_eR_a\cos(\phi_e-\phi_a)}$. That expression misses a pure axial error. The old driver also has an unallocated `fields%node_list` pointer.

Some routines apply position conversions to velocities at `jorek_fields/.../penning.f90` line 194, `pusher/penning.f90` line 154 and `mod_penning_case.f90` line 69. The conversions happen to give the correct velocity for the hard-coded Cartesian $[50,0,20]$ at $\phi_0=0$. They need review before changing the initial conditions. `mod_penning_case_jorek` never transforms the initial velocity.

### Half-step control

In [the demonstration plot](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/pusher_test.f90#L85-L110), line 95 calls `boris_initial_half_step_backwards_RZPhi` on case 4. Its body matches the XYZ version in `mod_boris.f90` lines 103–119 and 124–140. The name has no numerical effect. The convergence loop uses XYZ at line 79. Cases 1 and 3 use cylindrical coordinates.

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_041` solves the 1D constant projection with and without the boundary penalty. The measured order between 16 and 32 elements is 0.500. A separate unit axial displacement distinguishes the 3D norm from the horizontal chord.

## 3. Fix Proposals

1. Pass `apply_dirichlet_condition_in=.false.` to both assembly paths in `project_f` for these unconstrained targets. Check constant reproduction and measure convergence separately for each function in 2D.
2. If the old Penning driver is restored, initialise its field data and use the full Cartesian norm. Rotate velocities in the basis at the initial position and add a test with nonzero azimuthal speed. The built 3D error norms already include axial motion.
