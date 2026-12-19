# PART-035: Particle Verification Drivers Substitute Lorentz $\gamma$ for $|\mathbf{p}|$ (`100%` `acos` `NaN` & Negative-Bin Segfault), Apply `ATOMIC_MASS_UNIT` Twice ($1.66\times 10^{-27}\times$) + `sqrt(-9.99d9)`, & Call `MSD2file` Before Allocation

| Field | Value |
|---|---|
| **Bug ID** | `PART-035` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-19)*. All defects sit in three standalone programs under `particles/examples/`; nothing in library code is wrong and `kinetic_main` is not affected. None is built by the default target (they are compiled only by `make objs all` in the compile tests, `reg_tests/run_test.sh` L287), and no test runs them. The item that sets the grade: the default text dump of `test_initialisation_gc_phase_space` uses the Lorentz factor γ where the momentum magnitude belongs, so its pitch columns are NaN for every marker; the particle state and the HDF5 restart are correct. |
| **Category** | Guiding-Center Phase-Space, Canonical $(H, \mu, P_\phi)$, & Neutral-Diffusion Verification Drivers (`particles/examples/`) |
| **Affected File(s)** | [particles/examples/test_initialisation_gc_phase_space.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L325), [L453-L464](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L453-L464), [L609-L613](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L609-L613); [particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L44-L63), [L128-L129](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L128-L129), [L358-L378](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L358-L378), [L470-L475](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L470-L475); [particles/examples/test_neutral_neutral_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_neutral_neutral_collision.f90#L108-L116), [L647-L669](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_neutral_neutral_collision.f90#L647-L669) |
| **Affected Models** | Kinetic particle phase-space & collision benchmark drivers (`particles/examples/`) |
| **Trigger Conditions** | Building and running the programs by hand. The γ dump runs by default (`write_txt = .true.`, L72); the out-of-bounds histogram and the `n5*n5` norm need `do_verification = .true.` (hard-coded `.false.`, L73/L225); the doubled AMU scaling inside `sqrt` needs `include_vpar = 1` (hard-coded 0, L42); L470/L474 need `particle_type` 2 or 3 (hard-coded 1, L39). |
| **Git Provenance** | Item 1: [`bebb8a1b1`](https://github.com/iterorganization/JOREK/commit/bebb8a1b18ad65e4adafdc23635abac69ebc71ad) (2023-01-20) introduced the γ expression at L454 and L610, the `atan2` at L455 and the `n5*n5` (the parent had `n5*n6`); [`da4c19bac`](https://github.com/iterorganization/JOREK/commit/da4c19bac443a54d65350082753cd18334c167f0) (2023-01-20) rewrote the `acos` line; the file was created as a copy in [`27d559ba7`](https://github.com/iterorganization/JOREK/commit/27d559ba7af2bb150f0efb9d382cb2564b06167e), and `do_verification` was added in [`abfbb28e2`](https://github.com/iterorganization/JOREK/commit/abfbb28e2c7ae127050115f244b582ce733e3ebc) (2023-03-09). Item 2: [`b99c79054`](https://github.com/iterorganization/JOREK/commit/b99c7905490d4124eaa8faf218ef04a3ab5435a5) (2023-06-01); `include_vpar = 0` from [`fe64e60fd`](https://github.com/iterorganization/JOREK/commit/fe64e60fd4811a68147cdd05eb968c58bdaef31f) (2023-06-01). Item 3: [`efc83681f`](https://github.com/iterorganization/JOREK/commit/efc83681f667fe73349ceda1b9fc65779034fee0) (2025-07-08) moved the near-wall marking into `MSD2file` and called it before allocation; the `N_test_pa` loop comes from [`83fd08a3b`](https://github.com/iterorganization/JOREK/commit/83fd08a3b6ddbd103b25d2bf04dc2d3eaf99c7c5) (2025-06-12, in `particles/tests/test_NNC.f90`), moved in [`adc1c4b7e`](https://github.com/iterorganization/JOREK/commit/adc1c4b7e092beb1592199c36b18d9364f89f26c) and renamed in [`4f4a2f314`](https://github.com/iterorganization/JOREK/commit/4f4a2f3140da88719022a4cf11a8fd9644a1108b) (2025-08-11). The record previously cited only the baseline `963d5790a`. |

**Audit corrections (2026-12-19):**
- The histogram indices are about `ids(4) ≈ -27291` (not `-26570`) and `ids(5)` between `-7589` and `-7043`: an out-of-bounds write (memory-safety; the segfault was not verified), only with `do_verification = .true.`. The `n5*n5` norm makes the printed average L2 norm about 8.9× too small (also gated).
- `sqrt(-9.99d9)`: a silent NaN in `Vbound(1)` in release builds, a trap only with `DEBUG=1`; `phase_space_bounds(4,:)` is never read.
- Mass: the group mass written to both output `.h5` files is $1.66\times 10^{-27}\times$ too small (output metadata). The second `ATOMIC_MASS_UNIT` at L378 sits inside a `sqrt` (a $4.07\times 10^{-14}$ factor) and needs `include_vpar = 1`; with the hard-coded defaults no particle momenta are corrupted.
- Withdrawn: the rank-1 constructor passed to a rank-2 argument in `find_theta_psi.f90` is legal sequence association, and the backslash continuations are joined by the `-cpp` build.
- `MSD2file` before allocation: with gfortran the `select type` on the unallocated array takes no branch, so there is no access; instead `start_near_wall` stays `.false.` and near-wall particles are never excluded from the MSD output (a silent benchmark bias). Separately, the loop to `N_test_pa = 1000` (L665) reads out of bounds when a rank holds fewer than 1000 particles.

---

## 1. Detailed Bug Cluster & Proofs

1. **Lorentz Factor $\gamma$ Substituted for Total Momentum $|\mathbf{p}|$ (`test_initialisation_gc_phase_space.f90:L325, L453-L464, L609-L613`):**
   ```fortran
   normB = norm2(B); pperp = sqrt(2d0*mass*plist(ii)%p(2)*normB);
   ptot  = sqrt(1d0+((plist(ii)%p(1)**2)+(pperp**2))/((mass*SPEED_OF_LIGHT)**2))
   pitch = acos(plist(ii)%p(1)/ptot)
   ```
   Both `dump_relativistic_gc_particles_in_txt` (`L610`, active by default `write_txt = .true.`) and `compute_cylindrical_spherical_histogram_pdf` (`L454`) compute $\gamma \approx 40.14$ (at $20\,\text{MeV}$) instead of $|\mathbf{p}| = \sqrt{p_\parallel^2 + p_\perp^2} \approx 6.60\times 10^6\,\text{AMU}\cdot\text{m/s}$, producing `acos(p_par / gamma) = acos(-1.6d5) = NaN` on **100% of dumped markers**, negative bin indices `ids(4) = -26570` & `ids(5) = -7330` (`atan2` radians binned against a $\cos\theta$ grid $\to$ OOB segfault), and 6 factors `n1*n2*n3*n4*n5*n5` in the 5D $L_2$ norm (`L325`).
2. **`sqrt(-9.99d9)` `NaN` & Double `ATOMIC_MASS_UNIT` Scaling ($1.66\times 10^{-27}\times$) (`test_generalised_initialisation_gc_H_mu_psi.f90:L44, L47, L60-L62, L128, L358-L378, L470-L474`):**
   - `L47, L62`: `Ekinbound = [-9.99d9, 9.99d9]` followed by `Vbound = sqrt(2.d0 * Ekinbound * EL_CHG / mass)` evaluates `sqrt(negative)` (`NaN` / `SIGFPE`).
   - `L44`: sets `mass = 2.01410177811 * ATOMIC_MASS_UNIT` (SI kg `3.34e-27`) instead of JOREK `[AMU]`, passing SI kg into `sim%groups(1)%mass` (`L60`), `initialise_particles_maxwell` (`L128`), `L378` (multiplying by `ATOMIC_MASS_UNIT` a **second** time!), `gc_to_kinetic_leapfrog` (`L470`), and `convert_gc_to_gc_vpar` (`L474`) — corrupting mass/momenta by $1.6605\times 10^{-27}\times$; `L358-L360` also passes a rank-1 constructor to rank-2 `psi_minmax_list(:,:)` with `\` continuations.
3. **Pre-Allocation `MSD2file(..., init=.true.)` Call & Per-Rank `N_test_pa = 1000` OOB (`test_neutral_neutral_collision.f90:L108-L115, L648-L668`):**
   Calls `MSD2file(..., init=.true.)` at `L108` **before** `sim%groups(1)%particles` is allocated (`L115`) and populated (`L135-L179`), accessing an unallocated polymorphic array (or failing to mark any near-wall particles for exclusion from the MSD diffusion benchmark), while `do i = 1, N_test_pa` (`1000`) indexes `pa(i)` OOB whenever `n_particles / n_mpi < 1000`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_035`).

---

## 3. Fix Proposals

1. In `test_initialisation_gc_phase_space.f90`, set `ptot = sqrt(plist(ii)%p(1)**2 + pperp**2)` (`L610`), `coord(4) = sqrt(particles(ii)%p(1)**2 + pperp_2)` and `coord(5) = particles(ii)%p(1) / coord(4)` (`L454-L455`), and remove the duplicate `* n5` on `L325`.
2. In `test_generalised_initialisation_gc_H_mu_psi.f90`, keep `mass = 2.01410177811d0` `[AMU]`, set `Ekinbound(1) = 0.d0`, divide `2*Ekinbound*EL_CHG` by `mass*ATOMIC_MASS_UNIT`, `reshape` `psi_minmax_list`, and replace `\` with `&`.
3. Move `call MSD2file(..., init=.true.)` after `L179`, bound `N_test_pa` by `size(pa)`, and format `MSD_file` with `(A,I0,A)`.
