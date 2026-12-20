# PART-033: Runaway initializers overstate marker weights and two sample pitch outside the requested interval

| Field | Value |
|---|---|
| **Bug ID** | `PART-033` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. Three standalone examples share the weight error. The runaway tutorial names `test_initialisation_phase_space` as a restart template and warns that the scripts are outdated. A manually generated restart can propagate the weights to `kinetic_main`, which reads them unchanged at lines 130–134. |
| **Category** | Runaway-Electron Phase-Space Initialization & Adaptive Guiding-Center Drivers (`particles/examples/re_gc_current_density_initialisation.f90`, `test_initialisation_phase_space.f90`, `test_initialisation_gc_phase_space.f90`) |
| **Affected File(s)** | [particles/examples/re_gc_current_density_initialisation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L98-L103), [L148](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L148), [L339](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L339), [L360-L366](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L360-L366), [L662](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L662), [L710-L716](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/re_gc_current_density_initialisation.f90#L710-L716); [particles/examples/test_initialisation_phase_space.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L315-L317), [L462-L467](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L462-L467), [L1066](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L1066), [L1191-L1197](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L1191-L1197), [L1271-L1277](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_phase_space.f90#L1271-L1277); [particles/examples/test_initialisation_gc_phase_space.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L1180-L1186), [L1260-L1266](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_initialisation_gc_phase_space.f90#L1260-L1266) |
| **Affected Models** | Runaway-electron guiding-center current-density & phase-space initialization drivers (`particles/examples/`) |
| **Trigger Conditions** | Building (`make <name>` or `make all`; not the default `main` target) and running `re_gc_current_density_initialisation`, `test_initialisation_phase_space` or `test_initialisation_gc_phase_space`; their settings are hard-coded (`test_case = 'jorek_current_density_re'`, `gc_integrator_type = 1`). No regression test runs them. |
| **Git Provenance** | `re_gc_current_density_initialisation`: parenthesis typo, pitch-sampling sign and `n_particles` normalisation [`8a12e3df8`](https://github.com/iterorganization/JOREK/commit/8a12e3df80f386870559d4285e2b96dbb43f2fe3) (2023-04-11); `dt_try` was used in [`36db7527b`](https://github.com/iterorganization/JOREK/commit/36db7527be284a740d2887b131d6e725a4290c0c) (2023-05-11) and removed in [`8faf4543b`](https://github.com/iterorganization/JOREK/commit/8faf4543bf37e44f747acceb18a0f31d0cced9b2) (2023-05-12, "removed useless operations"). `test_initialisation_phase_space`: typo [`03c00569b`](https://github.com/iterorganization/JOREK/commit/03c00569bc58e6286298930d9c2cf0af9743bfd3) (2022-11-08), copied into the `n_phys` function by [`ab505475d`](https://github.com/iterorganization/JOREK/commit/ab505475dd5d25ae7afc5a66038749e3354d1ca8) (2022-11-09); pitch-sampling sign [`5ac44d40b`](https://github.com/iterorganization/JOREK/commit/5ac44d40bb8b273c4fe8590e1e0edf09b5e086ff) (2022-11-22); `error_L2` line [`722e3a92c`](https://github.com/iterorganization/JOREK/commit/722e3a92caf7190fe119168bfa521549a77153d4) (2022-10-19). `test_initialisation_gc_phase_space`: typo [`27d559ba7`](https://github.com/iterorganization/JOREK/commit/27d559ba7af2bb150f0efb9d382cb2564b06167e) (2023-01-20); its pitch-sampling sign was fixed in [`38c048727`](https://github.com/iterorganization/JOREK/commit/38c048727fa869137cb6299976f4205f9f677402) (2024-03-20), but the fix was never applied to the other two files. |

---

## 1. Findings and scope

### Weight normalization

For a uniform distribution in spherical momentum volume, integrating $q p\cos\theta/(\gamma m)$ gives

$$\frac{j_\parallel}{n_{\rm RE}}=\frac{q m^3 c^4(\cos\theta_{\min}+\cos\theta_{\max})[(\gamma_{\max}^3-3\gamma_{\max})-(\gamma_{\min}^3-3\gamma_{\min})]}{2(p_{\max}^3-p_{\min}^3)}.$$

The angular factor follows from $(a^2-b^2)/(a-b)=a+b$ for the two endpoint cosines. The weight and count routines instead use `cos(x_min(5)+cos(x_max(5)))` at lines 713, 1194/1274 and 1183/1263 in the three files listed above. For $[\pi-0.295,\pi]$ the sum is −1.956802 and the nested expression is −0.272313. The erroneous denominator inflates the weight by **7.18585 times**. The particle-count self-check repeats the same expression.

For $[\pi/2,\pi/2+0.2]$ the denominator changes sign. If the intended weights are positive, the resulting nonpositive candidates are rejected at `mod_initialiser_functions.f90` line 534. The sampler can loop indefinitely.

### Pitch bounds

At `re_gc_current_density_initialisation` line 662 and `test_initialisation_phase_space` line 1066 the sampler uses $\arccos(a-(b-a)u)$ with $a=\cos\theta_{\min}$ and $b=\cos\theta_{\max}$. On the shipped interval $b<a$, every interior draw increases the cosine above $a$, giving an angle below the lower bound. If $\theta_{\min}=0$ the argument can exceed one. The GC phase-space test already uses the plus sign.

In the full-orbit verification histogram the reversed sign can produce fifth indices from −79 to 0 at lines 462–467. Many writes land in the preceding gyro-angle slab, while some precede the array. Bounds checks can abort. This affects the verification output.

### Additional driver issues

- `re_gc_current_density_initialisation` uses 32 markers per rank and divides the total current by the local count at line 148. With equal counts across ranks the aggregate weight gains another factor of `sim%n_mpi`.
- Lines 360–366 reset the RK45 step to $10^{-10}$ each interval and discard `dt_try`. The step can shrink and error control remains active. Ignoring proposed increases costs time. Backslash continuations depend on the default preprocessing flags.
- At lines 315–316 the full-orbit test assigns `error_L2_norm` twice, leaving `error_L2_avg_norm` undefined. The GC test duplicates `n5` at line 325. Both affect printed norms.

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_033` checks the weight ratio on the shipped interval, the alternate sign case and both pitch interpolation signs. It does not generate a restart.

## 3. Fix Proposals

1. Use `cos(x_min(5)) + cos(x_max(5))` in all five weight and count expressions. Normalize the current by the global marker count and independently integrate a reference distribution.
2. Interpolate the cosine with `a + (b-a)*u` in the two affected samplers. Test the histogram indices at both bounds.
3. Advance time by the accepted step before using the suggested next step. Use Fortran continuations, assign the full-orbit average norm separately and remove the extra GC dimension factor.
