# PART-031: Radiation-Reaction $B = 0$ / $q = 0$ `0/0 = NaN`, `supers_weight = 0` Division-by-Zero & Spurious Marker Creation, `setup_shared_rngs` `intent(in)` `MPI_Bcast` Mutation, & `mod_simpson` `54.5×` Tolerance Failure

| Field | Value |
|---|---|
| **Bug ID** | `PART-031` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) — **`mod_simpson` Live Reproduced With `gfortran-15`**) |
| **Severity** | **Severe — T1 (In-Domain $B = 0$ / $q = 0$ `0/0 = NaN`/`SIGFPE` in `mod_radreactforce.f90`, `supers_weight = 0` Division-by-Zero & Spurious Zero-Weight Spawning in `mod_particle_create.f90`, ISO-Violating `MPI_Bcast` Into `intent(in) :: seed` in `tools/mod_rng.f90`, & Local-Relative `eps * abs(S)` Violating Absolute Tolerance by `54.5×` / `1.18M`-Call Tail Blowup in `tools/mod_simpson.f90`)** |
| **Category** | Relativistic Radiation Reaction, Superparticle Creation, MPI RNG Setup, & Collision Quadrature (`particles/pushers/mod_radreactforce.f90`, `particles/mod_particle_create.f90`, `tools/mod_rng.f90`, `tools/mod_simpson.f90`, `tools/mod_random_seed.f90`, `tools/mod_clock.f90`) |
| **Affected File(s)** | [particles/pushers/mod_radreactforce.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_radreactforce.f90#L19-L30), [L55-L66](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_radreactforce.f90#L55-L66), [L89-L96](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_radreactforce.f90#L89-L96), [L121-L128](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_radreactforce.f90#L121-L128); [particles/mod_particle_create.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_create.f90#L78-L98), [L129-L151](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_create.f90#L129-L151); [tools/mod_rng.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_rng.f90#L48-L78); [tools/mod_simpson.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_simpson.f90#L56-L75); [tools/mod_random_seed.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_random_seed.f90#L48-L88); [tools/mod_clock.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_clock.f90#L14-L16), [L54-L84](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_clock.f90#L54-L84) |
| **Affected Models** | Coupled `kinetic_main` (puffing, wall sputtering/recycling, relativistic runaway electrons) & particle tracers |
| **Trigger Conditions** | **Bug 1:** Relativistic radiation reaction encountering $B = 0$ (3D magnetic null / X-point) or $q = 0$. **Bug 2:** `supers_weight = 0.d0`, `supers_num = 0`, or zero-weight puffing/wall event. **Bug 3:** Multi-rank `setup_shared_rngs` (literal `seed` or `-O3 -flto`). **Bug 4:** Adaptive Simpson quadrature (`eval_L0L1` relativistic collision tables) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Quantitative Proofs

*(Strictly distinct from [PART-026](PART-026_coupled_slot_overwrite_rel_pusher_uninit_bcast_oob_and_clogee.md) §1.2 [out-of-domain RK stage `i_elm_new <= 0` in `mod_gc_relativistic.f90:493-511`] and [PART-001](PART-001_pcg32_jump_ahead_mpi_overlap.md) [`pcg32` `jump_ahead`].)*

1. **Unprotected In-Domain $B = 0$ / $q = 0$ `0/0 = NaN` (`SIGFPE`) in `mod_radreactforce.f90` (`L27-28, L60-64, L93, L125`):**
   Physically, synchrotron radiation reaction $\mathbf{F}_{\text{RR}} \propto q^4 B^2$ vanishes smoothly ($\mathbf{F}_{\text{RR}} = \mathbf{0}$) as $B \to 0$ or $q \to 0$. Instead, `radreactforce_chartime` divides by `(charge * EL_CHG)**4 * B**2` (`+Inf` at $B = 0$ or `charge == 0`), and `radreactforce_kinetic` (`L61`) evaluates `pperp = p - Bxyz * dot_product(Bxyz, p) / Bnorm**2 = 0.d0 / 0.d0 = NaN`, immediately trapping under `-ffpe-trap=invalid,zero` or permanently `NaN`-poisoning `particle%p`.
2. **`supers_weight = 0.d0` Division-by-Zero & Spurious `n_supers = 1` Spawning (`particles/mod_particle_create.f90:L79, L87, L95, L138-L149`):**
   `part_create_scheme` validates `< 0` instead of `<= 0` for `supers_num` (`L79`), `supers_weight` (`L87`), and `supers_ratio` (`L95`), allowing `supers_weight = 0.d0` through to `supers_to_create` (`L139`), which crashes on `nint(weight / 0.d0)`. Lines `143-149` also clamp `if (n_supers < 1) n_supers = 1`, spawning unphysical markers even when `weight == 0.d0` or `supers_num == 0`.
3. **`MPI_Bcast` Writes Into `integer, intent(in) :: seed` on Non-Root Ranks (`tools/mod_rng.f90:L52, L63, L76`):**
   ```fortran
   integer, intent(in) :: seed !< Only used on mpi ID 0, discarded on others
   ...
   call MPI_Bcast(seed, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
   ```
   Mutating an `intent(in)` dummy via `MPI_Bcast` violates ISO Fortran §15.5.2.4: passing a literal constant `seed` triggers an immediate `SIGSEGV` writing `.rodata` on `my_id > 0`, while under `-O3 -flto` the compiler may legally keep each rank's local `my_seed = random_seed()` (`mod_particle_wall_interaction.f90:473-478`, `mod_particle_puffing.f90:287-293`) in a register across `MPI_Bcast`, breaking cross-rank PCG32/Sobol stream partitioning.
4. **`mod_simpson.f90` Implements Unscaled Local-Relative `eps * abs(S)` Instead of Documented Absolute `eps` (`L56, L74`) — Live `gfortran-15` Reproduced:**
   `eval_L0L1` (`mod_ccoll_relativistic.f90:85-91`) pre-scales `tol = 0.5 * def_tol * u`, which `simpson_helper:56` multiplies *again* by local `abs(S)`:
   - **Accuracy violation:** At $\theta = 2.0, u = 50.0, \text{eps} = 10^{-3}$, `L0 = 1.441002` vs exact `1.524109` (**`5.45%` relative error = `54.5×` above `eps`**); live `gfortran-15` test on $1000\,e^{-50(x-0.17)^2}$ with `eps = 0.1` returned `240.268885` vs exact `239.491923` (**`abs_err = 0.776963` = `7.77×` above `eps`**).
   - **Tail blowup:** On negligible Gaussian tails where $S_{\text{local}} \to 0$ (`eval_L0L1` `[u_cutoff, u]` at $\theta = 10^{-3}, u = 1.0, \text{maxDepth} = 20$), `eps * abs(S) -> 0` forces **`1,176,753` integrand calls** to integrate `4.15e-15`.
   - *(Companion `tools/` defects: `mod_random_seed.f90:48, 64-65, 85` has an OpenMP race on `save :: t`, 32-bit integer overflow `(dt(1)-1970)*365*24*60*60*1000`, and negative `mod()` seeds; `mod_clock.f90:14-16, 56, 61, 76, 82` omits `+ 1_8` on `system_clock` wraparound and truncates `real(...)` to `float32` without `-fdefault-real-8`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_031`).

---

## 3. Fix Proposals

1. In `mod_radreactforce.f90`, return zero radiation-reaction drag immediately when `Bnorm <= 0.d0 .or. particle%q == 0` (`charge == 0`).
2. In `mod_particle_create.f90`, tighten `L79, L87, L95` to `<= 0` (`<= 0.d0`) and return `n_supers = 0` when `weight <= 0.d0`.
3. In `tools/mod_rng.f90`, copy `root_seed = seed` into a local mutable `integer` before `MPI_Bcast`.
4. In `tools/mod_simpson.f90:56-60`, test `abs(S2 - S) <= 15.d0 * eps` and pass `0.5d0 * eps` to each recursive half-interval; use `1000_c_int64_t` + `modulo()` + `threadprivate` in `mod_random_seed.f90` and `+ 1_8` + `real(..., 8)` in `mod_clock.f90`.
