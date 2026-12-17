# PART-009: Missing $1/R$ Cylindrical Metric in All 6 Kinetic $\leftrightarrow$ GC Conversions, Spurious $R$ in `calc_Qin`, & `push_gc_rk4` / Relativistic Pusher Bugs

| Field | Value |
|---|---|
| **Bug ID** | `PART-009` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Dimensionally Invalid $\Delta\phi$ Off by $R=3\text{–}6.2\times$, $R\times$ Mirror Force Error, Dropped Superparticle Weights)** |
| **Category** | Particle Pushers & Phase-Space Conversions (`particles/pushers/`, `particles/mod_fields.f90`) |
| **Affected File(s)** | [particles/pushers/mod_boris.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_boris.f90#L267), [L318](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_boris.f90#L318); [particles/pushers/mod_pusher_tools.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_pusher_tools.f90#L132), [L165](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_pusher_tools.f90#L165); [particles/pushers/mod_gc_variational.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_gc_variational.f90#L88), [L224](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_gc_variational.f90#L224), [L442-L546](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_gc_variational.f90#L442-L546); [particles/mod_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L1065), [L1183-L1210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L1183-L1210); [particles/pushers/mod_kinetic_relativistic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_kinetic_relativistic.f90#L454-L461); [particles/pushers/mod_gc_relativistic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_gc_relativistic.f90#L422-L433), [L717-L790](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_gc_relativistic.f90#L717-L790) |
| **Affected Models** | **Live Production:** Kinetic/guiding-center conversions (`mod_particle_diagnostics`, `mod_rhs_projections`, `poincare.f90`) and relativistic GC pushers (`mod_gc_relativistic`). **Example / Latent:** Variational Qin & RK4 GC pushers (`particles/examples/orbits_3d.f90`, not `kinetic_main.f90`); `mod_kinetic_relativistic` public pusher (0 in-tree callers) |
| **Trigger Conditions** | **§1.1 (Live Production):** Any kinetic $\leftrightarrow$ GC conversion with $B_{\text{pol}} \neq 0$. **§1.3b(b)-(c) (Live):** Wall-crossing particles or relativistic GC type conversions. **§1.2 & §1.3a (Example-only):** `particles/examples/orbits_3d.f90` (`gyro_shift` at `L541` is latent, 0 callers). **§1.3b(a) (Latent):** `mod_kinetic_relativistic` has 0 current callers in-tree |
| **Git Provenance** | [`acd7606210`](https://github.com/iterorganization/JOREK/commit/acd76062108bd0a33c9d28cd09703af46c997ac0) (2020-02-06 — `mod_boris`), [`abe20b3185`](https://github.com/iterorganization/JOREK/commit/abe20b3185efc74eea7c213d5a3dd993d8593f89) (2020-12-18 — `calc_Qin`) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 Missing $1/R$ Metric Factor Across ALL Six Kinetic $\leftrightarrow$ GC Position Conversions
All six conversion routines (`mod_boris.f90:267, 318`, `mod_pusher_tools.f90:132, 165`, `mod_gc_variational.f90:88, 224`) directly add the physical gyroradius vector $\boldsymbol{\rho} = \frac{m(\mathbf{v}\times\hat{\mathbf{b}})}{q B}$ (in **meters**, `[m, m, m]`) to `x = (R, Z, phi)` (in **`[m, m, rad]`**):
```fortran
out%x = in%x + (mass*ATOMIC_MASS_UNIT*cross_product(in%v, B_hat)) / (in%q*EL_CHG*B_norm) ! BUG: adds meters to radians!
```
In cylindrical coordinates, $\Delta\phi = \mathrm{atan2}(\rho_\phi, R + \rho_R) \approx \rho_\phi / R$, NOT $\rho_\phi$!
- Error factor = **$R$** ($3\times$ in JET, **$6.2\times$ in ITER**): for a $3.5\,\text{MeV}$ $\alpha$-particle in ITER ($R = 6.2\,\text{m}, B_Z = 1\,\text{T}, B_\phi = 5.3\,\text{T}$), $\Delta\phi_{\text{bug}} = 0.531^\circ$ vs exact $0.086^\circ$.
- In relativistic conversions (`mod_kinetic_relativistic.f90:795`, `mod_gc_relativistic.f90:695`), `out%x(3)` is immediately passed to `vector_cylindrical_to_cartesian`, rotating momentum by the wrong angle and breaking canonical momentum & energy conservation!

### 1.2 `calc_Qin` Multiplies Already-Covariant `dBn(3) = ∂B/∂φ` by `R` *(Example-Only: `orbits_3d.f90`)* ([mod_fields.f90:L1183, L1210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L1183-L1210) & [L1065](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L1065))
```fortran
dBn(3) = 1.d0 /(R**2 * Bn) * (psi_R * psi_Rphi + psi_Z * psi_Zphi)  ! Already covariant ∂B/∂φ!
...
dBn(3) = R * dBn(3)                                                 ! BUG: spurious factor R!
```
*(Scope note: `push_gc_Qin` / `calc_Qin` are currently called only from `particles/examples/orbits_3d.f90`, not `kinetic_main.f90`.)* Corrupts the 3D toroidal mirror force $\mu\,\partial_\phi B$ and toroidal canonical momentum evolution in Qin's variational GC pusher by **$R$** ($3\text{–}6.2\times$)!

### 1.3 `push_gc_rk4` *(Example-Only)* & Relativistic Pusher Bugs *(Live + Latent)*
- **`push_gc_rk4` (`mod_gc_variational.f90:442, 468-546` — example-only via `particles/examples/orbits_3d.f90`, not `kinetic_main.f90`):** (a) `calc_RK4` & `calc_gyro_average_E` for stage 1 sit **outside** `do i = 1, n_steps`, freezing stage-1 fields to step 1 for all `i >= 2` (and `L529` passes initial `particle_gc%x` rather than pre-step `p_0%x`); (b) `time_0..3` are **uninitialized** (also `push_gc_Qin:304`); (c) early `return` on lost particles skips `copy_particle_gc_vpar`, leaving lost particles frozen at `i_elm > 0` forever; (d) `gyro_shift` (`L541`, **latent**, 0 callers) omits `/ real(particle_gc%q, 8)` (wrong sign for electrons, off by $Z$ for multi-charged ions!).
- **Relativistic pushers:** (a) **Latent (documented public pusher in `docs/physics/kinetic_models/pushers.md:15`, 0 current in-tree callers):** `mod_kinetic_relativistic.f90:454` checks `if (ifail .ne. 0)` instead of `if (ifail .gt. 0)`, passing **negative** element indices into `calc_EBpsiU` (OOB segfault when particles exit the wall); (b) **Live:** `mod_gc_relativistic.f90:422-433, 493-511` evaluate RHS on uninitialized fields when `i_elm_new <= 0`; (c) **Live:** `mod_gc_relativistic.f90:717-790` (`relativistic_gc_to_gc`, `gc_to_relativistic_gc`, `relativistic_gc_momenta_from_E_cospitch`) omit copying **`weight`, `i_life`, `t_birth`**, silently resetting marker weights to `1.d0` (off by $10^{10}\text{–}10^{16}\times$!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_009`).

---

## 3. Fix Proposals

1. Replace all 6 direct `out%x = in%x ± drho` conversions with exact cylindrical displacement: `R_tmp = in%x(1) + drho(1); out%x(1) = sqrt(R_tmp**2 + drho(3)**2); out%x(2) = in%x(2) + drho(2); out%x(3) = in%x(3) + atan2(drho(3), R_tmp)`.
2. Remove `dBn(3) = R * dBn(3)` at `mod_fields.f90:1210` and `1065`.
3. Move stage-1 `calc_RK4` + `calc_gyro_average_E` inside `do i = 1, n_steps` (and pass `p_0%x` at `L529`), initialize `time_0..3`, propagate `i_elm <= 0` before early `return`, and divide `gyro_shift` by `real(particle_gc%q, 8)`.
4. Guard `if (i_elm_new .gt. 0)` with `else; derivatives = 0.d0; return` in relativistic RK RHS wrappers, and copy `weight, i_life, t_birth` in `mod_gc_relativistic.f90:717-790`.
