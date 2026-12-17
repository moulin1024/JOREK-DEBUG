# PART-017: OpenMP Shared-`mp` Data Race in 3D Kinetic Recombination, Zero Perpendicular Basis & `atan` Quadrant Flip in `mod_neutral_collision`, & Illegal `shared(ii,jj)` in `mod_vertices`

| Field | Value |
|---|---|
| **Bug ID** | `PART-017` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (OpenMP Data Race Corrupting `mp` & Particle Slot `k` in 3D Kinetic Recombination; Energy & Momentum Non-Conservation via Zero `perp1` & `atan` Backscattering Flip in `mod_neutral_collision`; Illegal OpenMP `collapse(2)` Shared Indices)** |
| **Category** | Kinetic Recombination, Neutral Binary Collisions, & Particle Postprocessing (`particles/mod_particle_recomb.f90`, `particles/mod_neutral_collision.f90`, `particles/postprocessors/mod_vertices.f90`) |
| **Affected File(s)** | [particles/mod_particle_recomb.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L124-L150); [particles/mod_neutral_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L325-L328), [L690](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L690), [L701-L709](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_neutral_collision.f90#L701-L709); [particles/postprocessors/mod_vertices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/mod_vertices.f90#L267) |
| **Affected Models** | Kinetic neutral recombination (`mod_particle_recomb`), neutral–neutral/ion–neutral collisions (`mod_neutral_collision`, distinct from [PART-002](PART-002_vhs_neutral_collision_missing_sqrt.md)), & vertex postprocessor (`mod_vertices`) |
| **Trigger Conditions** | **Bug 1:** 3D (`n_plane > 1`) OpenMP kinetic recombination (`OMP_NUM_THREADS > 1`); **Bug 2:** `mod_neutral_collision` with light-on-heavy collisions ($m_1 < m_2$, e.g. $\text{D}$ on $\text{Ar}/\text{Ne}/\text{W}$), radial relative velocity, or subcell sampling; **Bug 3:** Compiling/running `mod_vertices` with OpenMP |
| **Git Provenance** | [`cb2d3e1b1`](https://github.com/iterorganization/JOREK/commit/cb2d3e1b177ea33903ac96a9f07119ec14044381) (2026-04-08, `mod_particle_recomb.f90`), [`3480b40c2`](https://github.com/iterorganization/JOREK/commit/3480b40c2c5677519d19764b6fe4ff029a6d056b) (2026-06-10, `mod_neutral_collision.f90`), & [`b8ef9c703`](https://github.com/iterorganization/JOREK/commit/b8ef9c703a8c700f16b3670c007575b8a0afcaeb) (2023-04-12, `mod_vertices.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Unprivatized Toroidal-Plane Loop Index `mp` Inside `!$omp parallel do default(shared)` (`mod_particle_recomb.f90:L124-L150`)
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
2. **Degenerate Zero Perpendicular Basis Vector Violates Kinetic Energy Conservation (`L701-L709`):**
   `perp1 = cross_product(v_r, [1.d0, 0.d0, 0.d0])` vanishes (`perp1 = [0, 0, 0]`) whenever relative velocity $\mathbf{v}_r$ is radial ($\parallel \hat{\mathbf{e}}_R$, with `nonzero(norm2(perp1))` normalizing `0 / 1e-30 = 0`), collapsing `perp1 = perp2 = 0` and reducing post-collision speed from $|\mathbf{v}'_1|$ to $|\mathbf{v}'_1 \cos\theta_1|$ (destroying $\sin^2\theta_1$ of the scattered kinetic energy!).
3. **Out-of-Bounds Element Sampling $s, t > 1$ & Missing `/ n_period` in Subcell Volume (`L325-L328`):**
   Looping `do is = 1, ns` with `s = (real(is, 8) + 0.5d0) / real(ns, 8)` evaluates `s = 1.5 / ns .. (ns + 0.5) / ns` — sampling **`s = 1 + 0.5/ns > 1.0` outside the reference element `[0, 1]^2`** on `is = ns` and `it = nt` (instead of `(real(is, 8) - 0.5d0) / real(ns, 8)`), while `V_c` omits `/ real(n_period, 8)` for `n_period > 1`.

### 1.3 Illegal OpenMP `shared(ii, jj)` on `collapse(2)` Loop Variables (`particles/postprocessors/mod_vertices.f90:L267`)
Line `267` declares `!$omp parallel do collapse(2) ... shared(ii, jj, ...)` on the two collapsed `do jj` / `do ii` loop indices themselves — violating the OpenMP specification (collapsed `do`-loop iteration variables must be `private`)!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_017`).

---

## 3. Fix Proposals

1. Add `mp` to the `private(...)` clause in both `#ifdef __GFORTRAN__` and `#else` blocks at `particles/mod_particle_recomb.f90:L132-L133`.
2. In `particles/mod_neutral_collision.f90`:
   - Replace `atan(...)` at `L690` with `atan2(sin(Theta), m1/m2 + cos(Theta))`.
   - Choose the cross-product reference axis orthogonal to the smallest component of $\mathbf{v}_r$ (`e_ref = merge([0,1,0], [1,0,0], abs(v_r(1)) > 0.9d0*norm2(v_r))`) at `L701` so `norm2(perp1) >= 0.43 * norm2(v_r) > 0` always.
   - Fix midpoint quadrature at `L325` to `(real(is, 8) - 0.5d0) / real(ns, 8)` and divide `V_c` by `real(n_period, 8)`.
3. Move `ii, jj` from `shared(...)` to `private(...)` in `particles/postprocessors/mod_vertices.f90:L267`.
