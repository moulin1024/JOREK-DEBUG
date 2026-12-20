# VAC-006: Vacuum boundary quadrature reads beyond four weights with eight Gauss points

| Field | Value |
|---|---|
| **Bug ID** | `VAC-006` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** |
| **Category** | Free-Boundary STARWALL/CARIDDI Vacuum Coupling (`vacuum/vacuum_response.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90:1938-1940](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1938-L1940), [vacuum/vacuum_response.f90:1998-2000](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1998-L2000), [vacuum/vacuum_response.f90:2074-2093](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2074-L2093), [vacuum/vacuum_response.f90:2593-2603](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2593-L2603) |
| **Affected Models** | Free-boundary matrix assembly with active response harmonics (GNU Fortran) |
| **Trigger Conditions** | Free-boundary matrix assembly reaches the GNU Fortran weight loop with active response harmonics and a custom eight-point rule. |
| **Git Provenance** | [`40d8708fc3`](https://github.com/iterorganization/JOREK/commit/40d8708fc3a3995be500e50fd7b0cd338508b6f0) (2014-05-19), [`544eb3d4a3`](https://github.com/iterorganization/JOREK/commit/544eb3d4a3f183a23f81e4ffd4996df75a7e410d) (2018-08-02), [`4cd2b9e7c2`](https://github.com/iterorganization/JOREK/commit/4cd2b9e7c233ff7e506ca3f9b9bd2cbf39ae23a7) (2020-05-21), [`85a5f1257d`](https://github.com/iterorganization/JOREK/commit/85a5f1257d0b12633343006a1ecc9bfa60b9a272) (2023-07-03) |

---

## 1. Wall-current reduction

[Matrix assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L799-L803) requires free boundary and a nonzero response. [Wall evolution](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1947-L1971) further requires a resistive wall and positive harmonic count. Outside CARIDDI and minimal vacuum mode, the [local assignment](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2593-L2603) tests `index_now > 0`, but its in-place reduction does not. A hypothetical call at zero would reference an unallocated trace or precede its one-based lower bound. Neither a particular address nor a crash is guaranteed.

**The reported equilibrium-only trigger is refuted.** [Initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2341-L2351) guards both operations. [Main stepping](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L665-L681) increments before [assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L729), as does the [alternate stepper](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L335-L384). With zero steps, as in [the VDE input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/freebound_vde_iter_199/input#L6-L14), the main loop never assembles this matrix.

## 2. Weight access and control

[GNU Fortran storage](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1938-L1940) holds four entries. [The copy](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1998-L2000) explicitly slices both sides to four. It is the [subsequent read](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2074-L2093) through `n_gauss` that exceeds the bound. Other compilers use the full weights directly.

I compiled the [pinned Gauss module](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/gauss.f90#L11-L28) with a standalone copy and accumulation loop under `gfortran -fcheck=bounds`. Macro values 4 and 6 both selected four weights summing to 1. With 8 the copy summed to 0.5 and the first invalid read stopped at 5. This isolates the read, without exercising MPI.

[Defaults](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/defaults.mk#L228-L232) leave [cubic order](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_settings.f90#L11) at four points. Higher order enables eight, but [startup rejects free boundary above cubic](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L188-L197). Free boundary itself [defaults off](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L466-L470). A cubic build explicitly selecting eight points bypasses that order restriction.

Use a full `n_gauss` copy and guard assignment and reduction together with the same valid trace index on every rank.

## Git history

[`40d8708fc3`](https://github.com/iterorganization/JOREK/commit/40d8708fc3a3995be500e50fd7b0cd338508b6f0) added the four-entry workaround on 2014-05-19. [`544eb3d4a3`](https://github.com/iterorganization/JOREK/commit/544eb3d4a3f183a23f81e4ffd4996df75a7e410d) introduced selectable eight-point quadrature on 2018-08-02. [`4cd2b9e7c2`](https://github.com/iterorganization/JOREK/commit/4cd2b9e7c233ff7e506ca3f9b9bd2cbf39ae23a7) changed the collective from the entire trace to one indexed entry on 2020-05-21. [`85a5f1257d`](https://github.com/iterorganization/JOREK/commit/85a5f1257d0b12633343006a1ecc9bfa60b9a272) reactivated it under the current mode guard on 2023-07-03.
