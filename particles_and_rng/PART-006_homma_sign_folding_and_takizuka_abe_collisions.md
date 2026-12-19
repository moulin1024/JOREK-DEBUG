# PART-006: Impurity collision sampling folds clipped directions and can violate relative energy conservation

| Field | Value |
|---|---|
| **Bug ID** | `PART-006` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** |
| **Category** | Kinetic Coulomb Collisions (`particles/mod_collisions.f90`) |
| **Affected File(s)** | [particles/mod_collisions.f90:55-85](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L55-L85), [particles/mod_collisions.f90:317-352](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L317-L352), [particles/mod_particle_evolution.f90:582-623](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L582-L623) |
| **Affected Models** | Kinetic impurities with magnetized background collisions |
| **Trigger Conditions** | Enabled `ics` background collisions with positive charge and raw background temperature at least 1 eV reach the sampler. Each error has a separate velocity or scattering threshold. |
| **Git Provenance** | [`b173b5757a`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) (2025-03-05), [`a3dde57907`](https://github.com/iterorganization/JOREK/commit/a3dde579073427986c9c1ea26addf51705416511) (2025-03-05), [`6904dcad93`](https://github.com/iterorganization/JOREK/commit/6904dcad93d5d677ccd6979afe0d4731d50d3177) (2025-03-05), [`1d026bfbd2`](https://github.com/iterorganization/JOREK/commit/1d026bfbd26a4ba8e64fb27d34141e9a96b0e369) (2025-03-10) |

---

## Reach

[Collisions default off](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L943-L946). Both [ordinary](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L169-L177) and [fixed RNG](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600_fixed_rng/input#L178-L186) X-point inputs enable them for group 2. After the [temperature gate](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L393-L402), [charged particles](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L582-L623) use Homma2013 or the preset Homma2020 with the magnetized sampler. There are [20 draws](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L299-L301) per eligible particle substep. This establishes access, not threshold frequency.

## A. Clipped distribution

The [angular parameter](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L327-L341) is $\alpha=A|\mathbf q|w(1-w^2/5)$. The [Homma2020 parameter 1.5](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L182-L189) limits parallel flux and is distinct from $\alpha$.

When $|\alpha|>1$, Fortran `sign` takes the absolute value of $2\sqrt R-1$, folding the lowest quarter of uniform draws. The signed mean magnitude becomes $1/2$ instead of $1/3$. A compiled extract with $w=1$, $A|\mathbf q|=2$, $R=1/16$ returned $+0.5$ instead of $-0.5$. Use `(2*sqrt(R)-1)*sign(1.d0,alpha)`.

Integrating $\frac12w^3 E[\cos\theta|w]$ over Maxwell speeds gives relative increases of 47.6%, 95.7% and 78.6% for $|A\mathbf q|=0.5,1,1.5$. The clipped fraction at 0.005 is about $3\times10^{-22}$. These are sampler results. Predicting thermal screening or transport requires coupled comparisons.

## B. Rotation

[At $D_u\Delta t\ge1$](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L55-L75), $\theta=\pi U$ gives mean $\sin^2\theta=1/2$, versus $2/3$ for isotropic directions. Sample uniform cosine for isotropy. $D_u$ varies as relative speed to the power −3 and $\Delta t$ is the particle substep divided by 20. There is no fixed 3.4 ns threshold.

[Below transverse speed $10^{-14}$ m/s](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_collisions.f90#L76-L85), use `-v(3)` instead of `-nv` in either scattering regime. For exactly negative axial velocity the relative energy ratio is $5-4\cos\theta$, approaching nine at backscatter. A compiled right-angle collision gave five, versus one on the positive axis. Pair momentum is preserved. The ratio excludes center-of-mass motion.

## Git history

[`b173b5757a`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) introduced both defects behind a false guard on 2025-03-05. [`a3dde57907`](https://github.com/iterorganization/JOREK/commit/a3dde579073427986c9c1ea26addf51705416511) enabled that block and [`6904dcad93`](https://github.com/iterorganization/JOREK/commit/6904dcad93d5d677ccd6979afe0d4731d50d3177) made it selectable the same day. [`1d026bfbd2`](https://github.com/iterorganization/JOREK/commit/1d026bfbd26a4ba8e64fb27d34141e9a96b0e369) added the unified-loop call on March 10. [`19afee0b8a`](https://github.com/iterorganization/JOREK/commit/19afee0b8a356c7252be97ae0117931e7dd0918b) independently imported these expressions on May 27. Both histories are ancestors of the pin. The available history does not establish a 2022–2024 deployment.
