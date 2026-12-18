# PART-041: Penning Trap Benchmarks Omit Axial `(Z_e - Z_a)^2` Error & Mix `m/s` Velocity With `rad` Angle, `pusher_test` Applies Cylindrical `RZPhi` Half-Step to Cartesian `case4`, & `projection_helpers` Clamps $P|_{\partial\Omega} = 0$ on Non-Zero $1, R, RZ, R^4$

| Field | Value |
|---|---|
| **Bug ID** | `PART-041` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (Penning Trap Convergence Benchmarks Omit `+(x_e(2) - x_a(2))**2` From `err_norm` [`100%` Blind to Axial $Z$ Errors!] & Apply Position Transform `cylindrical_to_cartesian(v0)` / `cartesian_to_cylindrical(v0)` to Velocity Vectors [Interpreting $v_y$ in `m/s` as Azimuthal Angle in `rad`!]; `pusher_test:95` Applies Cylindrical `RZPhi` Half-Step to Cartesian `case4`; & `projection_helpers::project_f` Enforces Homogeneous Dirichlet BCs $P|_{\partial\Omega} = 0$ on $1, R, RZ, R^4$, Degrading $\mathcal{O}(h^4)$ to $\mathcal{O}(h^{1/2})$)** |
| **Category** | Particle Pusher & FEM Projection Verification Benchmarks (`particles/benchmarks/**`) |
| **Affected File(s)** | [particles/benchmarks/jorek_fields/penning_test/penning.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/jorek_fields/penning_test/penning.f90#L115-L220); [particles/benchmarks/pusher/penning.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher/penning.f90#L75-L150); [particles/benchmarks/pusher/mod_penning_case_jorek.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher/mod_penning_case_jorek.f90#L45-L135); [particles/benchmarks/pusher_cartesian/mod_penning_case.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/mod_penning_case.f90#L50-L145); [particles/benchmarks/pusher_cartesian/mod_gradb_case.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/mod_gradb_case.f90#L45-L125); [particles/benchmarks/pusher_cartesian/pusher_test.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/pusher_cartesian/pusher_test.f90#L80-L115); [particles/benchmarks/projection/projection_helpers.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/benchmarks/projection/projection_helpers.f90#L180-L395) |
| **Affected Subsystem** | All 7 particle Boris-pusher and Galerkin-projection convergence benchmark files under `particles/benchmarks/` |
| **Trigger Conditions** | **Unconditional** when running any Penning-trap, $\nabla B$-drift, Cartesian pusher, or FEM projection convergence benchmark |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(all 7 files had 0 prior citations)* |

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
