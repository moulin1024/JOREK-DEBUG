# PART-019: Particle projection uses incompatible MPI partitions and basis dimensions, and empty particle output can fail

| Field | Value |
|---|---|
| **Bug ID** | `PART-019` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Particle Projection, MPI Communicators & Particle Serialization (`particles/diagnostics/mod_project_particles.f90`, `particles/diagnostics/mod_uncoupled_projection.f90`, `particles/mod_particle_types.f90`) |
| **Affected File(s)** | [particles/diagnostics/mod_project_particles.f90:91-125](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L91-L125), [particles/diagnostics/mod_uncoupled_projection.f90:213-262](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L213-L262), [particles/diagnostics/mod_project_particles.f90:309-377](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L309-L377), [particles/mod_particle_types.f90:250-278](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L250-L278), [particles/mod_particle_types.f90:640-645](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L640-L645) |
| **Affected Models** | Kinetic projection, particle output and Qin copies |
| **Trigger Conditions** | Non-stellarator projection with uneven harmonic groups, sampled projection with noncubic elements, empty local particle output or Qin assignment activate separate faults. |
| **Git Provenance** | [`88f871fd0a`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08), [`5315df05c3`](https://github.com/iterorganization/JOREK/commit/5315df05c398446e46048cf4349ed392400ae6a0) (2022-04-04), [`6adc71a2c2`](https://github.com/iterorganization/JOREK/commit/6adc71a2c2d2e29e3d46d0ae6b67c24ccff5d98c) (2022-03-08), [`7e7c8221ed`](https://github.com/iterorganization/JOREK/commit/7e7c8221ed556ae072ddde62267ba12732724127) (2024-03-25) |

---

## 1.1 MPI partition

[Feedback setup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L235-L251) constructs a projection even without optional neutral collisions. [Non-stellarator setup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L91-L125) assigns $M=(n_{tor}+1)/2$ masters at multiples of $s=\lceil P/M\rceil$ for $P$ ranks.

- With one rank and three harmonics the second master is invalid. With 31 harmonics and 24, 36 or 40 ranks the last requested ranks are 30, 45 and 45 respectively.
- Even when every master exists, [the gather](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L240-L262) allocates $\lfloor P/s\rfloor$ counts and displacements but fills $M$. Three ranks and three harmonics select ranks 0 and 2, yet allocate only one entry. The [two-rank, three-harmonic regression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_rep_600/settings.sh#L5-L24) avoids both errors.

Reject insufficient ranks or support multiple groups per rank. Share a balanced partition among communicator creation, [reductions](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L213-L221) and gathers. These are arithmetic checks. MPI error handling varies.

## 1.2 Sampled projection

[Function sampling](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L309-L377) allocates vertex then degree, but writes degree then vertex. [Consumers](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L190-L203) use the latter order too. With [cubic elements](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_settings.f90#L27-L28) both extents are four. At order five, nine degrees exceed four slots. Allocate both arrays degree-first. [Radiation projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/proj_f_rad.f90#L69-L72) supplies a sampling function. The main feedback constructor omits it and has a separate shape issue in PART-030.

## 1.3 Particle records

[Partitioning](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_allocation.f90#L99-L127) can assign zero particles. [Output](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_io.f90#L138-L169) checks allocation but accepts zero length. Compiling the pinned particle module with GNU Fortran bounds checks stopped on [element one at line 645](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L640-L645) for an allocated empty Qin list. Select the dynamic type of the array and keep empty ranks in collective output.

[Qin assignment](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L250-L278) omitted inherited `B_norm`. A second check copied `mu=3` but returned zero for `B_norm=17`. Copy it explicitly. [Serialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L734-L743) reads this field.

## Git history

[`88f871fd0a`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) imported the rank arithmetic and reversed indexing on 2020-10-08. [`5315df05c3`](https://github.com/iterorganization/JOREK/commit/5315df05c398446e46048cf4349ed392400ae6a0) substituted `n_degrees` on 2022-04-04 without reordering. [`996d2197be`](https://github.com/iterorganization/JOREK/commit/996d2197bed1885ddb38c88c21a4e1b078591999) split the gather on 2025-06-11. [`6adc71a2c2`](https://github.com/iterorganization/JOREK/commit/6adc71a2c2d2e29e3d46d0ae6b67c24ccff5d98c) added the inherited field on 2022-03-08 without extending the Qin copy. [`7e7c8221ed`](https://github.com/iterorganization/JOREK/commit/7e7c8221ed556ae072ddde62267ba12732724127) introduced empty-list indexing on 2024-03-25.
