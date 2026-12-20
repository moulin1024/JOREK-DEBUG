# PART-017: Latent `atan` Quadrant Flip & Zero Perpendicular Basis in `mod_neutral_collision`, Out-of-Range Diagnostic Sampling Point; Withdrawn Recombination `mp` Race & `mod_vertices` `shared(ii,jj)` Claims

| Field | Value |
|---|---|
| **Bug ID** | `PART-017` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Low — T4** *(re-graded from T2 on 2026-12-19)*. No item changes simulated physics on a reachable path. The `mp` "race" does not exist (a sequential `do` index inside a parallel loop is private); the `atan` and degenerate-basis items need unequal masses, but the only caller passes equal ones; the out-of-range sampling point only feeds a sanity-check volume sum; and `shared(ii,jj)` with separate `!$omp do` constructs is legal OpenMP. |
| **Category** | Kinetic Recombination, Neutral Binary Collisions, & Particle Postprocessing (`particles/mod_particle_recomb.f90`, `particles/mod_neutral_collision.f90`, `particles/postprocessors/mod_vertices.f90`) |
| **Affected File(s)** | [particles/mod_particle_recomb.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L124-L150); [particles/mod_neutral_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L325-L328), [L690](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L690), [L701-L709](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L701-L709); [particles/postprocessors/mod_vertices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/mod_vertices.f90#L267) |
| **Affected Models** | Kinetic neutral recombination (`mod_particle_recomb`), neutral–neutral/ion–neutral collisions (`mod_neutral_collision`, distinct from [PART-002](PART-002_vhs_neutral_collision_missing_sqrt.md)), & vertex postprocessor (`mod_vertices`) |
| **Trigger Conditions** | **Bug 1 (withdrawn):** none. **Bug 2 (latent):** `binary_elastic_collision` with $m_1 \ne m_2$, which no caller produces: its only caller (L399) passes `m1 = m2 = sim%groups(this%group_num)%mass` (L361–L362); the degenerate basis also needs the Z and φ components of $\mathbf{v}_r$ below $10^{-10}$ m/s (`nonzero` tolerance, L846–L849). The sampling point feeds only `global_diag(i_V)`. The switches are `use_kin_recombination` and `use_kin_neutral_coll` (default `.false.`, `preset_parameters.f90` L936, L938; there is no `use_neutral_collisions`), both on in `particle_imp_xpoint_600(_fixed_rng)` with 8 OpenMP threads. **Bug 3 (withdrawn):** none. |
| **Git Provenance** | **Recombination `mp` loop:** [`afd1e2514`](https://github.com/iterorganization/JOREK/commit/afd1e2514838636d97434a0c4b82b199a583d705) (2025-11-12); the cited `cb2d3e1b1` (2026-04-08) only renamed `st_ran` to `phi_ran`. **`mod_neutral_collision`:** perpendicular basis, `(is+0.5)/ns` and the original `atan` from [`96b763947`](https://github.com/iterorganization/JOREK/commit/96b76394746d90e88cb2591e2d0c0495e13a08ca) (2024-12-16, as `mod_particle_collision.f90`); `nonzero` added to the `atan` line in [`8a6e6568c`](https://github.com/iterorganization/JOREK/commit/8a6e6568cd9de34212dfa670ccb422a7c108173b) (2025-05-27); the current `m1 = m2` assignment from [`4a98cf94c`](https://github.com/iterorganization/JOREK/commit/4a98cf94ceaba3624a691a51633b06cb336d85f6) (2025-06-16); file renamed in [`adc1c4b7e`](https://github.com/iterorganization/JOREK/commit/adc1c4b7e092beb1592199c36b18d9364f89f26c) (2025-06-18); `V_c` without `/n_period` is a deliberate fix, [`2bf78985b`](https://github.com/iterorganization/JOREK/commit/2bf78985b5621900de62a2b94d3e80d495c7ada2) (2026-04-15). The cited `3480b40c2` (2026-06-10) is a merge commit. **`mod_vertices`:** [`effc661e5`](https://github.com/iterorganization/JOREK/commit/effc661e563e56ba06a6f17a7b5bbf9e6029d9ee) (2022-01-10); the cited `b8ef9c703` (2023-04-12) only rewrote a distance expression. |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Unprivatized Toroidal-Plane Loop Index `mp` Inside `!$omp parallel do default(shared)` (`mod_particle_recomb.f90:L124-L150`)
**Withdrawn (2026-12-19): there is no race.** `mp` is a local variable of the subroutine (L37) and the index of a sequential `do` (L143) inside `!$omp parallel do`; OpenMP makes such an index private automatically, and `default(shared)` does not override that. `k` is private (L132) and unique per `(ife, mp)` (L149), so there is no slot overwrite and no read of `mp = n_plane + 1`. The original claim follows.

In [particles/mod_particle_recomb.f90:L124-L150](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L124-L150), both `#ifdef __GFORTRAN__` and `#else` OpenMP directives specify `default(shared)` while **omitting inner loop variable `mp`** (`do mp = 1, n_plane` at `L143`) from `private(...)` (`L132-L133`):
- Because `mp` is shared across all OpenMP threads, threads concurrently overwrite one another's `mp`, corrupting `phi_plane`, `rec_rate_local(ife, mp)`, and the target particle-array slot **`k = ife + (mp - 1) * size(rec_rate_local, 1)`** (`L145`) — causing multiple threads to overwrite the same newly spawned neutral slot `free_indices(k)` while leaving other slots unpopulated (or reading `mp = n_plane + 1` OOB at loop exit)!

### 1.2 Three Physics & Geometry Bugs in `particles/mod_neutral_collision.f90` (`L325-L328, L690, L701-L709`)
*(Distinct from [PART-002](PART-002_vhs_neutral_collision_missing_sqrt.md)'s VHS $\omega$ exponent bug:)*
1. **`atan` Backscattering Quadrant Flip Violates Momentum Conservation Whenever $m_1 < m_2$ (`L690`):**
   Lab-frame scattering angle $\theta_1 \in [0, \pi]$ is related to center-of-mass scattering angle $\Theta \in [0, \pi]$ by $\tan\theta_1 = \frac{\sin\Theta}{m_1/m_2 + \cos\Theta}$. Line `690` computes:
   ```fortran
   theta_1 = atan( sin(Theta) / nonzero(m1/m2 + cos(Theta)) )   ! BUG: atan in (-pi/2, pi/2) instead of atan2!
   ```
   For **any** light-on-heavy collision ($m_1 < m_2$, e.g. $\text{D}$ on $\text{Ne}$, $\text{Ar}$, or $\text{W}$ where $m_1/m_2 = 2/184 = 0.0109$) with obtuse backscattering $\cos\Theta < -m_1/m_2$ (which comprises **$\frac{1}{2}(1 - m_1/m_2) = 49.5\%$ of all isotropic CM collisions** for $\text{D}$–$\text{W}$!):
   - The denominator $m_1/m_2 + \cos\Theta < 0$ while $\sin\Theta > 0$, so `atan(...)` returns a **negative acute angle $\theta_1 \in (-\pi/2, 0)$** instead of the obtuse backscattering angle $\theta_1^{\text{exact}} = \text{atan2}(\sin\Theta, m_1/m_2 + \cos\Theta) = \theta_1 + \pi \in (\pi/2, \pi]$!
   - Consequently $\cos\theta_1^{\text{code}} = -\cos\theta_1^{\text{exact}} > 0$ **flips every backscattered light atom into forward scattering** ($\Delta\mathbf{p}_{\text{tot}} \neq \mathbf{0}$, systematically violating linear momentum conservation!).
   - **Latent (2026-12-19):** `binary_elastic_collision` is private to the module and its only caller (L399) passes `m1 = m2` (L361–L362), so $m_1/m_2 + \cos\Theta \ge 0$ and `atan` equals `atan2` to $2\times 10^{-16}$; D-on-W cannot occur. The $49.5\%$ figure also assumes isotropic scattering; with the code's sampling (`Theta = PI - 2*asin(RN(4))`, L395) it would be $70.3\%$.
2. **Degenerate Zero Perpendicular Basis Vector Violates Kinetic Energy Conservation (`L701-L709`):**
   `perp1 = cross_product(v_r, [1.d0, 0.d0, 0.d0])` vanishes (`perp1 = [0, 0, 0]`) whenever relative velocity $\mathbf{v}_r$ is radial ($\parallel \hat{\mathbf{e}}_R$, with `nonzero(norm2(perp1))` normalizing `0 / 1e-30 = 0`), collapsing `perp1 = perp2 = 0` and reducing post-collision speed from $|\mathbf{v}'_1|$ to $|\mathbf{v}'_1 \cos\theta_1|$ (destroying $\sin^2\theta_1$ of the scattered kinetic energy). **Latent:** it needs the Z and φ components of $\mathbf{v}_r$ below $10^{-10}$ m/s (the `nonzero` tolerance, L846–L849), which has essentially zero probability; for $m_1 = m_2$ at most $50\%$ of the kinetic energy would be lost, and the check at L717–L723 would print an `ERROR` and continue. The $-75.8\%$ figure was for D-on-W, which cannot occur.
3. **Out-of-Bounds Element Sampling $s, t > 1$ & Missing `/ n_period` in Subcell Volume (`L325-L328`):**
   Looping `do is = 1, ns` with `s = (real(is, 8) + 0.5d0) / real(ns, 8)` evaluates `s = 1.5 / ns .. (ns + 0.5) / ns` — sampling **`s = 1 + 0.5/ns > 1.0` outside the reference element `[0, 1]^2`** on `is = ns` and `it = nt` (instead of `(real(is, 8) - 0.5d0) / real(ns, 8)`). The point is only evaluated by `interp_RZ` (no out-of-bounds memory access), and `V_c` only feeds `global_diag(i_V)` (L330), which L324 calls "only present as a sanity check". *(Withdrawn: `V_c` without `/ real(n_period, 8)` is correct, because particles from all `n_period` wedges are folded into the same bins (L280–L282); `/n_period` was removed on purpose in [`2bf78985b`](https://github.com/iterorganization/JOREK/commit/2bf78985b5621900de62a2b94d3e80d495c7ada2).)*

### 1.3 Illegal OpenMP `shared(ii, jj)` on `collapse(2)` Loop Variables (`particles/postprocessors/mod_vertices.f90:L267`)
**Withdrawn (2026-12-19):** L267 is `!$omp parallel default(shared) firstprivate(n_vertex_new) shared(ii,jj)`, followed by separate `!$omp do collapse(2)` constructs (L268, L279); the `do` construct makes its loop indices private, which is legal OpenMP. The code is in a postprocessor. The original claim follows.

Line `267` declares `!$omp parallel do collapse(2) ... shared(ii, jj, ...)` on the two collapsed `do jj` / `do ii` loop indices themselves — violating the OpenMP specification (collapsed `do`-loop iteration variables must be `private`)!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_017`).

---

## 3. Fix Proposals

1. *(Not needed: `mp` is already private; see §1.1.)*
2. In `particles/mod_neutral_collision.f90`:
   - Replace `atan(...)` at `L690` with `atan2(sin(Theta), m1/m2 + cos(Theta))`.
   - Choose the cross-product reference axis orthogonal to the smallest component of $\mathbf{v}_r$ (`e_ref = merge([0,1,0], [1,0,0], abs(v_r(1)) > 0.9d0*norm2(v_r))`) at `L701` so `norm2(perp1) >= 0.43 * norm2(v_r) > 0` always.
   - Fix midpoint quadrature at `L325` to `(real(is, 8) - 0.5d0) / real(ns, 8)`. *(Do not divide `V_c` by `n_period`: that would undo [`2bf78985b`](https://github.com/iterorganization/JOREK/commit/2bf78985b5621900de62a2b94d3e80d495c7ada2).)*
3. *(Optional clean-up only: `shared(ii,jj)` is legal; see §1.3.)*
