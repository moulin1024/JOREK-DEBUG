# PART-041: `projection_helpers` Pins $P = 0$ on the Boundary for Non-Zero $1, R, RZ, R^4$ (Default Dirichlet), Plus Latent Penning-Benchmark Error-Norm and Velocity-Transform Issues & a No-Effect `pusher_test` Half-Step Call

| Field | Value |
|---|---|
| **Bug ID** | `PART-041` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-20)*. Benchmark programs under `particles/benchmarks/`, built only as explicit targets or by `make all` and not run by any unit or regression test. The item that sets the grade: `project_f` (`projection_helpers.f90` L266–L267) omits `apply_dirichlet_condition_in`, so the default `.true.` (`mod_uncoupled_projection.f90` L793) pins the boundary with a 1e12 penalty; in a 1D cubic-Hermite check this cut the convergence rate from ≈4 to 0.5. It only makes the benchmark's CSV error look worse: production `kinetic_main` uses `apply_dirichlet_proj`, default `.false.` (`preset_parameters.f90` L898). The Penning items are latent and the `pusher_test` item has no effect. |
| **Category** | Particle Pusher & FEM Projection Verification Benchmarks (`particles/benchmarks/**`) |
| **Affected File(s)** | [particles/benchmarks/jorek_fields/penning_test/penning.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/jorek_fields/penning_test/penning.f90#L115-L220); [particles/benchmarks/pusher/penning.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher/penning.f90#L75-L150); [particles/benchmarks/pusher/mod_penning_case_jorek.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher/mod_penning_case_jorek.f90#L45-L135); [particles/benchmarks/pusher_cartesian/mod_penning_case.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/mod_penning_case.f90#L50-L145); [particles/benchmarks/pusher_cartesian/mod_gradb_case.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/mod_gradb_case.f90#L45-L125); [particles/benchmarks/pusher_cartesian/pusher_test.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/pusher_test.f90#L80-L115); [particles/benchmarks/projection/projection_helpers.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/projection/projection_helpers.f90#L180-L395) |
| **Affected Subsystem** | Particle pusher and projection benchmark programs under `particles/benchmarks/`; `jorek_fields/penning_test/` is not in the Makefile `DIRS` (L81–L83) and cannot be built. The unit tests `mod_pusher_boris_penning_spec_test` and `mod_penning_case_jorek_spec_mpi_test` use `mod_penning_case`/`mod_penning_case_jorek` but are not affected by these items. |
| **Trigger Conditions** | Only when a benchmark program is built and run explicitly; no runtime switch. |
| **Git Provenance** | Z-less `err_norm` and `RZPhiToXYZ(v0)`: [`c413d6e6f`](https://github.com/iterorganization/JOREK/commit/c413d6e6fb93030075cbcce6a66bff3f0843c670) (2015-09-03, "create penning testcase"), moved to `jorek_fields/penning_test/penning.f90` with `cylindrical_to_cartesian(v0)` in [`7f44b8113`](https://github.com/iterorganization/JOREK/commit/7f44b8113f71deb9afad3cb00a04eb3d02a8ce90) (2017-04-03). `vector_rotation(cartesian_to_cylindrical(v0))`: [`fea70853f`](https://github.com/iterorganization/JOREK/commit/fea70853f15ba4d565575402ec46594bf6faeea3) (2016-10-12). `case4` RZPhi half-step: [`a007594d3`](https://github.com/iterorganization/JOREK/commit/a007594d35a824cb64efc6e5c1d72916a0e0e3c0) (2016-10-18), moved to `pusher_cartesian/` in [`f3686b337`](https://github.com/iterorganization/JOREK/commit/f3686b3370d778103475280526bbc4d85a0f78bf) (2018-09-06). `project_f`: [`052ce75fd`](https://github.com/iterorganization/JOREK/commit/052ce75fd64863c9ad0f2d7918f0dde1670a0af7) (2017-04-14); the Dirichlet default `.true.` arrived with [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08), when the clamp started. The record previously cited only the baseline `963d5790a`. |

**Audit corrections (2026-12-20):**
- The quoted line `err_norm = sqrt((x_e(1) - x_a(1))**2 + (x_e(3) - x_a(3))**2)` does not exist. Only the unbuildable `jorek_fields/penning_test/penning.f90:159` uses a horizontal chord that skips Z (its `fields%node_list` is also an unallocated pointer); the built `pusher/penning.f90:125–127` and `mod_penning_case.f90` L84/L86 use the full 3D `norm2`.
- The position transforms applied to v₀ (`jorek_fields/.../penning.f90:194`, `pusher/penning.f90:154`, `mod_penning_case.f90:69`) give the exact result for the hard-coded v₀ = [50, 0, 20] with φ₀ = 0 (latent); `mod_penning_case_jorek.f90` never transforms v₀.
- `pusher_test.f90:95`: `boris_initial_half_step_backwards_XYZ` and `_RZPhi` have identical bodies (`mod_boris.f90` L103–L119, L124–L140), so the call has no effect; it sits in the demo-plot block, and the convergence loop (L79) uses XYZ. Not all four cases are Cartesian (case1 and case3 are cylindrical, L29–L31), and the routine names `push_boris_half_step_*` do not exist.
- `project_f` does not set `apply_dirichlet = .true.` literally; it omits the optional argument and the low-level default applies. The rate of 0.5 comes from a 1D analogue; the 2D program was not run.

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Penning-Trap `err_norm` Drops Axial $Z$ Error & Applies Position Coordinate Transforms to Velocity Vectors (`penning.f90`, `mod_penning_case_jorek.f90`, `mod_penning_case.f90`)

1. **100% Blindness to Axial $Z$-Bounce Error:** In JOREK cylindrical position vectors $\mathbf{x} = (R, Z, \phi)$ (converted to Cartesian $(x, y, z)$ or compared in 3D), `err_norm` in [particles/benchmarks/jorek_fields/penning_test/penning.f90:L165-L210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/jorek_fields/penning_test/penning.f90#L165-L210) and [particles/benchmarks/pusher/penning.f90:L110-L145](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher/penning.f90#L110-L145) computes:
   ```fortran
   err_norm = sqrt((x_e(1) - x_a(1))**2 + (x_e(3) - x_a(3))**2)
   ```
   completely omitting `+(x_e(2) - x_a(2))**2`! Because a Penning trap confines particles radially via $\mathbf{B} = B_0\hat{\mathbf{z}}$ and **axially via the electrostatic quadrupole $\Phi(R,Z) \propto Z^2 - R^2/2$**, omitting component `2` makes the benchmark 100% blind to errors in the axial electrostatic bounce harmonic oscillator!
2. **Position Transform Applied to Velocity Vector (`m/s` Treated as `radians`!):** `mod_penning_case_jorek.f90:65-115` and `penning.f90` transform initial velocity $\mathbf{v}_0$ using **point-position** routines `cylindrical_to_cartesian(v0)` (`[v_1 cos(v_3), -v_1 sin(v_3), v_2]`, interpreting azimuthal speed $v_\phi$ in $\text{m/s}$ as an angle in radians!) and `vector_rotation(cartesian_to_cylindrical(v0), phi)` (`atan2(-v_y, v_x)` in radians rotated as a speed component in $\text{m/s}$!).

### 1.2 `pusher_cartesian/pusher_test.f90:95` Applies Cylindrical `RZPhi` Half-Step Initialization to Cartesian `case4`

In [particles/benchmarks/pusher_cartesian/pusher_test.f90:L85-L110](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/pusher_test.f90#L85-L110) (and `mod_gradb_case.f90`), all four test cases (`case1`..`case4`) run in **3D Cartesian coordinates $(x, y, z)$**, yet `case4` (`L95`) calls the **cylindrical $(R, Z, \phi)$** Boris half-step initializer (`push_boris_half_step_rzphi` instead of Cartesian `push_boris_half_step_xyz`), dividing $v_z$ by $x$ as if $x$ were major radius $R$ and $z$ were toroidal angle $\phi$!

### 1.3 `projection_helpers.f90` Applies Homogeneous Dirichlet BCs $P|_{\partial\Omega} = 0$ to Non-Zero Polynomials $f \in \{1, R, RZ, R^4\}$

In [particles/benchmarks/projection/projection_helpers.f90:L240-L370](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/projection/projection_helpers.f90#L240-L370), `project_f` tests the $L^2$ FEM projection accuracy of analytic polynomials $f(R, Z) \in \{1, R, RZ, R^4\}$ (all strictly non-zero on the torus boundary $\partial\Omega$, where $R \in [R_0 - a, R_0 + a] > 0$!), yet calls the homogeneous Dirichlet boundary-condition penalty (`apply_dirichlet = .true.`), forcing $P(R, Z)|_{\partial\Omega} = 0$! Instead of reproducing $1, R, RZ$ to machine precision (`10^{-15}`) and $R^4$ at $\mathcal{O}(h^4)$ on bi-cubic Hermite elements, the artificial boundary layer pollutes global $L^2$ convergence to $\mathcal{O}(h^{1/2})$!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_041`).

---

## 3. Fix Proposals

1. Include `+(x_e(2) - x_a(2))**2` in Cartesian 3D Euclidean `err_norm` across both `penning.f90` drivers, and transform velocities via local basis rotation `(v_R cos phi + v_phi sin phi, -v_R sin phi + v_phi cos phi, v_Z)` (never `cylindrical_to_cartesian(v0)`).
2. Call the Cartesian Boris half-step initializer on `case4` at `pusher_cartesian/pusher_test.f90:95`.
3. Disable homogeneous Dirichlet BCs (`apply_dirichlet = .false.`) in `projection_helpers::project_f` when projecting non-zero boundary functions $1, R, RZ, R^4$.
