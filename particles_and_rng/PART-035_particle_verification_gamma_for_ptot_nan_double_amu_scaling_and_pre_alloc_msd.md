# PART-035: Particle verification drivers confuse momentum with γ, record mass in the wrong units and miss near-wall exclusions

| Field | Value |
|---|---|
| **Bug ID** | `PART-035` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. The default text dump of `test_initialisation_gc_phase_space` has an invalid pitch argument. This calculation affects diagnostic output only. The three example programs are compiled by the compile tests but are outside the default target and `kinetic_main`. |
| **Category** | Guiding-Center Phase-Space, Canonical $(H, \mu, P_\phi)$, & Neutral-Diffusion Verification Drivers (`particles/examples/`) |
| **Affected File(s)** | [particles/examples/test_initialisation_gc_phase_space.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L325), [L453-L464](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L453-L464), [L609-L613](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L609-L613); [particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L44-L63), [L128-L129](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L128-L129), [L358-L378](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L358-L378), [L470-L475](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_generalised_initialisation_gc_H_mu_psi.f90#L470-L475); [particles/examples/test_neutral_neutral_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_neutral_neutral_collision.f90#L108-L116), [L647-L669](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_neutral_neutral_collision.f90#L647-L669) |
| **Affected Models** | Kinetic particle phase-space & collision benchmark drivers (`particles/examples/`) |
| **Trigger Conditions** | Building and running the programs by hand. The γ dump runs by default (`write_txt = .true.`, L72); the out-of-bounds histogram and the `n5*n5` norm need `do_verification = .true.` (hard-coded `.false.`, L73/L225); the doubled AMU scaling inside `sqrt` needs `include_vpar = 1` (hard-coded 0, L42); L470/L474 need `particle_type` 2 or 3 (hard-coded 1, L39). |
| **Git Provenance** | Item 1: [`bebb8a1b1`](https://github.com/iterorganization/JOREK/commit/bebb8a1b18ad65e4adafdc23635abac69ebc71ad) (2023-01-20) introduced the γ expression at L454 and L610, the `atan2` at L455 and the `n5*n5` (the parent had `n5*n6`); [`da4c19bac`](https://github.com/iterorganization/JOREK/commit/da4c19bac443a54d65350082753cd18334c167f0) (2023-01-20) rewrote the `acos` line; the file was created as a copy in [`27d559ba7`](https://github.com/iterorganization/JOREK/commit/27d559ba7af2bb150f0efb9d382cb2564b06167e), and `do_verification` was added in [`abfbb28e2`](https://github.com/iterorganization/JOREK/commit/abfbb28e2c7ae127050115f244b582ce733e3ebc) (2023-03-09). Item 2: [`b99c79054`](https://github.com/iterorganization/JOREK/commit/b99c7905490d4124eaa8faf218ef04a3ab5435a5) (2023-06-01); `include_vpar = 0` from [`fe64e60fd`](https://github.com/iterorganization/JOREK/commit/fe64e60fd4811a68147cdd05eb968c58bdaef31f) (2023-06-01). Item 3: [`efc83681f`](https://github.com/iterorganization/JOREK/commit/efc83681f667fe73349ceda1b9fc65779034fee0) (2025-07-08) moved the near-wall marking into `MSD2file` and called it before allocation; the `N_test_pa` loop comes from [`83fd08a3b`](https://github.com/iterorganization/JOREK/commit/83fd08a3b6ddbd103b25d2bf04dc2d3eaf99c7c5) (2025-06-12, in `particles/tests/test_NNC.f90`), moved in [`adc1c4b7e`](https://github.com/iterorganization/JOREK/commit/adc1c4b7e092beb1592199c36b18d9364f89f26c) and renamed in [`4f4a2f314`](https://github.com/iterorganization/JOREK/commit/4f4a2f3140da88719022a4cf11a8fd9644a1108b) (2025-08-11). |

---

## 1. Findings and scope

### 1. Momentum and pitch in the GC verification driver

At lines 609–613 the text writer computes `ptot` as $\gamma=\sqrt{1+(p_\parallel^2+p_\perp^2)/(mc)^2}$ and calls `acos(p_parallel/ptot)`. At 20 MeV, $\gamma\simeq40.14$ while $p\simeq6.60\times10^6$ AMU m/s. Across the [configured energy and pitch bounds](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L72-L88), the magnitude of the argument exceeds $1.5\times10^5$. Every in-range marker violates the real `acos` domain. A nontrapping IEEE run typically writes NaN. This output operation leaves the particle state unchanged.

With `do_verification` enabled, lines 453–464 bin $\gamma^3$ against $p^3$ and an angle in radians against a cosine grid. The fourth index is about −27291 and the fifth runs from about −7589 to −7043. The out-of-bounds write can corrupt memory. A segmentation fault was not demonstrated. At line 325 a duplicate `n5` reduces the printed mean L₂ norm by roughly 8.9 for the configured mesh.

### 2. Generalised initialisation

`test_generalised_initialisation_gc_H_mu_psi` multiplies the deuterium mass by `ATOMIC_MASS_UNIT` at line 44 and stores the result in a group field expecting AMU at line 60. The two HDF5 outputs record a mass smaller than intended by a factor of $1.66\times10^{-27}$. At line 378 a second conversion under the square root scales the parallel-flow term by $4.07\times10^{-14}$ only with `include_vpar = 1`. The default skips that term and the type 2/3 conversions at lines 470–475. No default momentum error follows from this conversion.

The negative lower kinetic-energy bound causes `sqrt(-9.99d9 * 2 * EL_CHG / mass)` at line 62. The resulting lower velocity bound is unused and ordinarily NaN, though enabled floating-point traps can stop the run. The array constructor at lines 358–360 is valid sequence association and the default preprocessor joins the continuation lines.

### 3. Neutral-collision displacement output

At line 108 `test_neutral_neutral_collision` calls `MSD2file` before particle allocation (115) and population (135–179). In the reported gfortran behaviour, `select type` takes no particle branch, so `start_near_wall` remains false. Near-wall particles enter the mean-square displacement sample. Separately, the later output loop at line 665 accesses 1000 entries even when the rank has fewer particles. The one-digit rank field in the filename also cannot represent ranks above nine.

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_035` checks the text argument over the configured range, the optional histogram indices, and the separate mass and velocity factors. The displacement issue follows from the Fortran call order.

## 3. Fix Proposals

1. Use $p=\sqrt{p_\parallel^2+p_\perp^2}$ in both outputs. Use $p_\parallel/p$ for the cosine grid and compute the text angle with `atan2(p_perp,p_parallel)`. Handle zero momentum, validate bin bounds, and drop the duplicate `n5`.
2. Keep the group mass in AMU, convert once when SI units are needed, and compute velocity bounds with `mass*ATOMIC_MASS_UNIT` and a nonnegative lower energy. Check the optional conversions separately.
3. Initialise the displacement selection after population. Bound both loops by the local array size and use `I0` for the rank.
