# PART-033: Runaway-Electron Initializer `cos(theta_min + cos(theta_max))` Typo Inflates Weights by `7.19×` (`+618.6%`), Inverted Pitch-Angle CDF Samples `100%` Outside Bounds, Missing `1/n_mpi` Scaling, & Discarded RK45 `dt_try`

| Field | Value |
|---|---|
| **Bug ID** | `PART-033` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-19; `T2` only if the tutorial route below counts as a supported input path)*. All items are confirmed but sit only in three standalone example programs; none is built by default or used by a regression test, and none is in library code. The item that sets the grade: the `cos(x_min(5)+cos(x_max(5)))` typo silently inflates the weights written to `part_restart.h5` by 7.19×. `docs/physics/kinetic_models/runaway_electrons/rep_tutorial.md` L17 names `test_initialisation_phase_space` as a way to write a `kinetic_main` restart file (L19 warns that the scripts are outdated), and `kinetic_main` reads restart weights unchanged (L130–L134). |
| **Category** | Runaway-Electron Phase-Space Initialization & Adaptive Guiding-Center Drivers (`particles/examples/re_gc_current_density_initialisation.f90`, `test_initialisation_phase_space.f90`, `test_initialisation_gc_phase_space.f90`) |
| **Affected File(s)** | [particles/examples/re_gc_current_density_initialisation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L98-L103), [L148](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L148), [L339](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L339), [L360-L366](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L360-L366), [L662](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L662), [L710-L716](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L710-L716); [particles/examples/test_initialisation_phase_space.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L315-L317), [L462-L467](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L462-L467), [L1066](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L1066), [L1191-L1197](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L1191-L1197), [L1271-L1277](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L1271-L1277); [particles/examples/test_initialisation_gc_phase_space.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L1180-L1186), [L1260-L1266](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L1260-L1266) |
| **Affected Models** | Runaway-electron guiding-center current-density & phase-space initialization drivers (`particles/examples/`) |
| **Trigger Conditions** | Building (`make <name>` or `make all`; not the default `main` target) and running `re_gc_current_density_initialisation`, `test_initialisation_phase_space` or `test_initialisation_gc_phase_space`; their settings are hard-coded (`test_case = 'jorek_current_density_re'`, `gc_integrator_type = 1`). No regression test runs them. |
| **Git Provenance** | `re_gc_current_density_initialisation`: parenthesis typo, pitch-sampling sign and `n_particles` normalisation [`8a12e3df8`](https://github.com/iterorganization/JOREK/commit/8a12e3df80f386870559d4285e2b96dbb43f2fe3) (2023-04-11); `dt_try` was used in [`36db7527b`](https://github.com/iterorganization/JOREK/commit/36db7527be284a740d2887b131d6e725a4290c0c) (2023-05-11) and removed in [`8faf4543b`](https://github.com/iterorganization/JOREK/commit/8faf4543bf37e44f747acceb18a0f31d0cced9b2) (2023-05-12, "removed useless operations"). `test_initialisation_phase_space`: typo [`03c00569b`](https://github.com/iterorganization/JOREK/commit/03c00569bc58e6286298930d9c2cf0af9743bfd3) (2022-11-08), copied into the `n_phys` function by [`ab505475d`](https://github.com/iterorganization/JOREK/commit/ab505475dd5d25ae7afc5a66038749e3354d1ca8) (2022-11-09); pitch-sampling sign [`5ac44d40b`](https://github.com/iterorganization/JOREK/commit/5ac44d40bb8b273c4fe8590e1e0edf09b5e086ff) (2022-11-22); `error_L2` line [`722e3a92c`](https://github.com/iterorganization/JOREK/commit/722e3a92caf7190fe119168bfa521549a77153d4) (2022-10-19). `test_initialisation_gc_phase_space`: typo [`27d559ba7`](https://github.com/iterorganization/JOREK/commit/27d559ba7af2bb150f0efb9d382cb2564b06167e) (2023-01-20); its pitch-sampling sign was fixed in [`38c048727`](https://github.com/iterorganization/JOREK/commit/38c048727fa869137cb6299976f4205f9f677402) (2024-03-20), but the fix was never applied to the other two files. The record previously cited only the baseline `963d5790a`. |

**Audit corrections (2026-12-19):**
- The sign flip on $[\pi/2, \pi/2 + 0.2]$ does not produce negative weights: the library rejects `weight <= 0` (`mod_initialiser_functions.f90` L534), so the sampler rejects every candidate forever (a hang).
- `test_initialisation_gc_phase_space` has had the correct pitch-sampling sign since [`38c048727`](https://github.com/iterorganization/JOREK/commit/38c048727fa869137cb6299976f4205f9f677402); only the parenthesis typo applies there.
- The out-of-range histogram writes mostly land silently in the neighbouring gyro-angle slab; some fall before the array start (bounds-checked builds abort). Printout only.
- The dropped RK45 `dt_try` costs only speed: the step resets to $10^{-10}$ every interval and can only shrink, and error control is still enforced.
- The backslash continuations are portability-only: the default build passes `-cpp` (`-fpp` for Intel), which joins them.
- Not in the original record: `test_initialisation_gc_phase_space.f90` L325 uses `n5*n5` in the average-norm denominator (printout only).

---

## 1. Detailed Bug Cluster & First-Principles Proofs

1. **Misplaced Parenthesis `cos(x_min(5) + cos(x_max(5)))` Inflates RE Weights by `7.1858×` (`+618.6%`):**
   For a distribution uniform in spherical momentum volume $V_p = \frac{1}{3}(p_{\max}^3 - p_{\min}^3)(\cos\theta_{\min} - \cos\theta_{\max})\Delta\chi$, exact analytical integration of $j_\parallel = q \int \frac{p\cos\theta}{\gamma m} f\,p^2\sin\theta\,dp\,d\theta\,d\chi$ gives:
   $$\frac{j_\parallel}{n_{\text{RE}}} = \frac{q m^3 c^4 (\cos\theta_{\min} + \cos\theta_{\max})\bigl[(\gamma_{\max}^3 - 3\gamma_{\max}) - (\gamma_{\min}^3 - 3\gamma_{\min})\bigr]}{2(p_{\max}^3 - p_{\min}^3)}$$
   because $\frac{\cos^2\theta_{\min} - \cos^2\theta_{\max}}{\cos\theta_{\min} - \cos\theta_{\max}} = \cos\theta_{\min} + \cos\theta_{\max}$. All five weight/count routines (`re_gc_current_density_initialisation.f90:713`, `test_initialisation_phase_space.f90:1194, 1274`, `test_initialisation_gc_phase_space.f90:1183, 1263`) instead write:
   ```fortran
   weight = weight*(cos(x_min(5)+cos(x_max(5))))
   ```
   evaluating $\cos(\theta_{\min} + \cos\theta_{\max})$ (adding radians to a dimensionless cosine!). On the shipped pitch interval $[\pi - 0.295, \pi]$, exact $\cos(\pi - 0.295) + \cos(\pi) = -1.9568025$, whereas $\cos((\pi - 0.295) - 1) = \cos(\pi - 1.295) = -0.2723220$, **inflating every RE marker weight and $N_{\text{phys}}$ by `7.1858×` (`+618.6%`)** (and flipping weights negative on intervals such as $[\pi/2, \pi/2 + 0.2]$). The self-check `compute_error_tot_n_phys_particles` missed this because the identical typo was pasted into `n_physical_particle_current_density_uniform_phase`.
2. **Inverted Pitch-Angle CDF Sign Samples `100%` Outside `[theta_min, theta_max]` (`re_gc_current_density_initialisation.f90:662`, `test_initialisation_phase_space.f90:1066`):**
   ```fortran
   x(5) = acos(cos(x_min(5))-(cos(x_max(5))-cos(x_min(5)))*x(5))
   ```
   For $u \in (0, 1)$, using `-` instead of `+` maps $c(u)$ to $[-0.9568, -0.9136]$ instead of $[-1.0, -0.9568]$, placing **100% of sampled pitch angles in $[\pi - 0.4187, \pi - 0.2950]$ — completely outside $[\pi - 0.2950, \pi]$** (causing negative bin indices `ids(5) in [-79, 0]` and OOB writes in `test_initialisation_phase_space.f90:462-467`, or `acos(>1) = NaN` when $\theta_{\min} = 0$).
3. **Missing `sim%n_mpi` Weight Scaling, Discarded RK45 `dt_try`, Non-Fortran `\` Continuations, & Uninitialized `error_L2_avg_norm`:**
   `re_gc_current_density_initialisation.f90` spawns `n_particles = 32` *per MPI rank* yet divides total current by `n_particles` (`L148`, inflating total RE current by $N_{\text{MPI}}\times$); `push_guiding_center_loop_rk45_feedback` (`L360-L366`) never updates `local_dt = dt_try`; lines `98, 101-102, 339` use `\` line continuations instead of `&`; and `test_initialisation_phase_space.f90:315-316` assigns `error_L2_norm` twice while leaving `intent(out) :: error_L2_avg_norm` uninitialized.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_033`).

---

## 3. Fix Proposals

1. Replace `cos(x_min(5)+cos(x_max(5)))` with `(cos(x_min(5)) + cos(x_max(5)))` at all 5 locations.
2. Change `-` to `+` in `x(5) = acos(cos(x_min(5)) + (cos(x_max(5)) - cos(x_min(5))) * x(5))`.
3. Pass `real(n_particles * sim%n_mpi, kind=8)` in `real_weight_param(2)`, set `local_dt = dt_try` after `local_time = local_time + local_dt`, replace `\` with `&`, and assign `error_L2_avg_norm` on `test_initialisation_phase_space.f90:316`.
