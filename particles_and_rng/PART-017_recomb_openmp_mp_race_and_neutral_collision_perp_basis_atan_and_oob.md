# PART-017: Radial neutral collision degeneracy and subcell volume sampling

| Field | Value |
|---|---|
| **Bug ID** | `PART-017` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Low — T4**. Exactly radial relative motion can collapse the scattering basis even for equal masses. Its incidence in runs is unknown. The sampling error affects only a volume sanity check. The recombination race and vertex-loop claims are withdrawn. |
| **Category** | Kinetic Recombination, Neutral Binary Collisions, & Particle Postprocessing (`particles/mod_particle_recomb.f90`, `particles/mod_neutral_collision.f90`, `particles/postprocessors/mod_vertices.f90`) |
| **Affected File(s)** | [particles/mod_particle_recomb.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L124-L150); [particles/mod_neutral_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L325-L328), [L690](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L690), [L701-L709](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L701-L709); [particles/postprocessors/mod_vertices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/mod_vertices.f90#L267) |
| **Affected Models** | Neutral self-collisions in `mod_neutral_collision`. The recombination and vertex modules were reviewed as controls. |
| **Trigger Conditions** | `use_kin_neutral_coll` defaults to false (`preset_parameters.f90` L938). A nonzero radial relative velocity triggers the basis degeneracy. Bins with multiple particles reach the volume check. The `particle_imp_xpoint_600` tests enable the module, with no evidence of exactly radial encounters. |
| **Git Provenance** | **Recombination `mp` loop:** [`afd1e2514`](https://github.com/iterorganization/JOREK/commit/afd1e2514838636d97434a0c4b82b199a583d705) (2025-11-12); the cited `cb2d3e1b1` (2026-04-08) only renamed `st_ran` to `phi_ran`. **`mod_neutral_collision`:** perpendicular basis, `(is+0.5)/ns` and the original `atan` from [`96b763947`](https://github.com/iterorganization/JOREK/commit/96b76394746d90e88cb2591e2d0c0495e13a08ca) (2024-12-16, as `mod_particle_collision.f90`); `nonzero` added to the `atan` line in [`8a6e6568c`](https://github.com/iterorganization/JOREK/commit/8a6e6568cd9de34212dfa670ccb422a7c108173b) (2025-05-27); the current `m1 = m2` assignment from [`4a98cf94c`](https://github.com/iterorganization/JOREK/commit/4a98cf94ceaba3624a691a51633b06cb336d85f6) (2025-06-16); file renamed in [`adc1c4b7e`](https://github.com/iterorganization/JOREK/commit/adc1c4b7e092beb1592199c36b18d9364f89f26c) (2025-06-18); `V_c` without `/n_period` is a deliberate fix, [`2bf78985b`](https://github.com/iterorganization/JOREK/commit/2bf78985b5621900de62a2b94d3e80d495c7ada2) (2026-04-15). The cited `3480b40c2` (2026-06-10) is a merge commit. **`mod_vertices`:** [`effc661e5`](https://github.com/iterorganization/JOREK/commit/effc661e563e56ba06a6f17a7b5bbf9e6029d9ee) (2022-01-10); the cited `b8ef9c703` (2023-04-12) only rewrote a distance expression. |

---

## 1. Findings

### Equal-mass collisions

`mod_neutral_collision.f90` L361–362 takes both masses from the same group. The sole call to `binary_elastic_collision` at L399 therefore has $m_1=m_2$. In L690 the denominator $1+\cos\Theta$ is nonnegative. Away from the near-zero regularization, `atan` and `atan2` agree for the sampled angles. A quadrant error would require an unequal-mass call with $m_1/m_2+\cos\Theta<0$, absent at the pin.

The basis construction at L701–709 has an independent problem. With a nonzero, exactly radial relative velocity, the cross product with the radial axis and the subsequent second cross product both vanish. The `nonzero` function at L846–849 floors small denominators at $10^{-10}$, leaving each zero vector unchanged. The transverse velocity components therefore disappear regardless of scattering azimuth.

For equal masses, particle 2 initially at rest and a 90° centre-of-mass deflection, the outgoing speeds in the scattering plane are each $v/\sqrt{2}$ at angles of ±45°. Losing both perpendicular components leaves speeds $v/2$ and $v/2$, retaining **half the initial pair energy**. This constructed case demonstrates the defect without establishing its frequency in a run. The conservation check at L717–723 prints an error and continues if its tolerance is exceeded.

### Volume sanity check

For bins with more than one particle, L325–330 evaluates `interp_RZ` at $(i+0.5)/n$ for each one-based subcell index. The last point is $1+0.5/n$, or 1.125 for four bins. This extrapolates outside the reference element. The coordinates are interpolation inputs and the volume feeds only `global_diag(i_V)`. The absence of a division by `n_period` is deliberate because the bins combine toroidal wedges (L280–282).

### Withdrawn OpenMP claims

In [`mod_particle_recomb.f90` L124–150](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L124-L150), `mp` is the iteration variable of a sequential loop inside the parallel region. Its predetermined private status survives `default(shared)`. The private index `k` is unique per `(ife, mp)`. In `mod_vertices.f90` L267 the enclosing `parallel` construct is separate from the `do collapse(2)` constructs at L268 and L279. The latter privatize their iteration variables. Neither finding warrants an OpenMP change.

## 2. Minimal reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_017` checks equal-mass angles, a hypothetical unequal-mass case, radial and nonradial energy controls and the last sampling coordinate. The VHS collision-rate issue is separate in [PART-002](PART-002_vhs_neutral_collision_missing_sqrt.md).

## 3. Proposed fixes

Handle zero relative speed explicitly. Otherwise cross the normalized relative velocity with the coordinate axis least aligned with it and normalize both perpendicular vectors. Check momentum and energy for exactly radial input as well as a generic direction. If unequal-mass collisions are introduced later, use a quadrant-aware angle and test limiting cases.

Use $(i-0.5)/n$ for both one-based subcell coordinates. Retain the current toroidal volume normalization.
