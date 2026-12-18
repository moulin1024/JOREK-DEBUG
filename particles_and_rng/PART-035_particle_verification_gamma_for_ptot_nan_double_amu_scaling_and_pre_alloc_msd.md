# PART-035: Particle Verification Drivers Substitute Lorentz $\gamma$ for $|\mathbf{p}|$ (`100%` `acos` `NaN` & Negative-Bin Segfault), Apply `ATOMIC_MASS_UNIT` Twice ($1.66\times 10^{-27}\times$) + `sqrt(-9.99d9)`, & Call `MSD2file` Before Allocation

| Field | Value |
|---|---|
| **Bug ID** | `PART-035` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`test_initialisation_gc_phase_space.f90` Computes Dimensionless $\gamma$ Instead of $|\mathbf{p}|$, Producing `acos(-1.6d5) = NaN` on `100%` of Dumped Markers & `ids(4) = -26570` OOB Segfault; `test_generalised_initialisation_gc_H_mu_psi.f90` Evaluates `sqrt(-9.99d9)` [`NaN`/`SIGFPE`] and Scales Mass by `ATOMIC_MASS_UNIT` Twice [$1.66\times 10^{-27}\times$]; & `test_neutral_neutral_collision.f90` Calls `MSD2file(..., init=.true.)` Before Allocating `sim%groups(1)%particles`)** |
| **Category** | Guiding-Center Phase-Space, Canonical $(H, \mu, P_\phi)$, & Neutral-Diffusion Verification Drivers (`particles/examples/`) |
| **Affected File(s)** | [particles/examples/test_initialisation_gc_phase_space.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L325), [L453-L464](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L453-L464), [L609-L613](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L609-L613); [particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L44-L63), [L128-L129](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L128-L129), [L358-L378](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L358-L378), [L470-L475](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L470-L475); [particles/examples/test_neutral_neutral_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_neutral_neutral_collision.f90#L108-L116), [L647-L669](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_neutral_neutral_collision.f90#L647-L669) |
| **Affected Models** | Kinetic particle phase-space & collision benchmark drivers (`particles/examples/`) |
| **Trigger Conditions** | Unconditional when running `test_initialisation_gc_phase_space`, `test_generalised_initialisation_gc_H_mu_psi`, or `test_neutral_neutral_collision` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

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
