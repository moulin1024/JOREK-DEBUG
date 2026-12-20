# SRC-002: Shattered Pellet Injection (SPI) Velocity Rotation Sign Error & `pellet_source2` Mutating Caller `phi`

| Field | Value |
|---|---|
| **Bug ID** | `SRC-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** *(re-graded from T2 on 2026-12-20)*. Driven by Bug A: for a toroidally inclined SPI injector (`spi_Vel_RxZref ≠ 0`), the `- cos` at L894 gives every shard a toroidal velocity of the wrong sign, so the material cloud starts at the wrong toroidal angle and drifts the wrong way in model600/750 (and 500/501/502). It is silent: the L917 printout does not show `V_RxZ`. Not T0 because it is a geometry sub-option that no in-repo SPI input uses (all set `spi_Vel_RxZref = 0`) and no test covers; a literal reading of the flagship-SPI rule would give T0. Bug B on its own would be T3 (rare combination). |
| **Category** | Shattered Pellet & Pellet Injection (`models/pellet_module.f90`) |
| **Affected File(s)** | [models/pellet_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L837-L842), [L883-L896](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L883-L896) (`init_spi`, L645–L944); [L66-L68, L83, L95, L99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L66-L99) (`pellet_source2`) |
| **Affected Models** | **Bug A:** `model500`, `model501`, `model502`, `model600`, `model750` use the shards in their equation sources; `model002`–`004` and `model401` also call `init_spi` but do not use the shards in their equations; `model712` never initialises SPI shards. **Bug B (`pellet_source2`):** `model500`, `model600`, `model712`, `model750` (`model501`/`502` do not call `pellet_source2`), plus `diagnostics/mod_integrals3D.f90` (diagnostic only) |
| **Trigger Conditions** | **Bug A:** `using_spi = .true.` (default `.false.`) with a toroidally inclined injector, `spi_Vel_RxZref /= 0` (default 0; all 7 in-repo SPI inputs set 0; `docs/compiling/input.md` L328 gives no sign convention), and no plume file (`spi_plume_file = 'none'`); purely radial injection is unaffected. **Bug B:** `use_pellet = .true.` (default `.false.`) with `pellet_amplitude > 0` or `pellet_particles > 0` (both default 0), combined with MGI/SPI in the same run and `n_period = 1` (with `n_period >= 2`, φ < π always). No in-repo input combines them. |
| **Git Provenance** | **Bug A:** [`44cb3afcb`](https://github.com/iterorganization/JOREK/commit/44cb3afcb97b184d31b401a42f068c49202fc3e6) (2017-02-02, in `model500/initialise_parameters.f90`), moved into `pellet_module.f90` by [`fd399d2b5`](https://github.com/iterorganization/JOREK/commit/fd399d2b5a8c83514bc4263490ef7ac4ff1b8651) (2018-04-04). The previously cited [`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5) (2019-08-24) only restructured the code into `init_spi` for several injectors; the sign was unchanged. **Bug B:** [`c77681d6c`](https://github.com/iterorganization/JOREK/commit/c77681d6c7db463e1c438cc3cf90da1cc0d810a8) (2011-05-10, `models/mod_pellet.f90`), renamed by [`d105bc586`](https://github.com/iterorganization/JOREK/commit/d105bc586f406c2b37701329480194053ddd374e) (2016-10-06); the previously cited [`0a65531be`](https://github.com/iterorganization/JOREK/commit/0a65531be458b097af976b7ca0c248a3660144f3) (2020-04-09) is a whitespace re-indent. `phi` is reused after the call in model600 since [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23), model750 since [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09), model712 since [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (2020-10-10) and the current model500 file since [`17eb570f6`](https://github.com/iterorganization/JOREK/commit/17eb570f61f8503caaa533a081e0627d6651bb14) (2020-04-21). |

**Audit corrections (2026-12-20):**
- Bug A confirmed: L893–L895 have `- cos(spi_rotation_02)*(…)`, while the code's own comment at L829 gives `+ cos`. At a 45° tilt the on-axis shard gets $V_{R\times Z} = -200$ m/s instead of $+200$ m/s. Shard motion (L263, L269) and `spi_phi_inj` (L835) both treat RxZ as +φ, so the cloud also starts off in φ.
- The cone-speed errors of −40.2% to +28.2% hold for a 20° cone half-angle (`spi_angle = 0.698`; L875 uses `spi_angle/2`). Every in-repo SPI input uses `spi_angle = 0.349` (10° half-angle), which gives −18.9% to +15.8% at a 45° tilt and −6.0% to +5.7% at a 10° tilt. The fixed matrix keeps the speed exactly.
- High-field-side injectors (`spi_Vel_Rref > 0`) shoot backwards because `acos` returns $\theta_2 \in [0, \pi]$; changing `- cos` to `+ cos` alone does not fix this, the `atan2` change is needed as well.
- Bug B effect, not in the original record: with `n_period = 1`, an MGI/SPI source at $\phi_s < \pi$ gets a mirror copy (doubled) and one at $\phi_s > \pi$ disappears. `pellet_source2` also zeroes the caller's global `pellet_particles` (L66).

---

## 1. Detailed Bug Description

### Bug A: Non-Orthogonal Rotation Matrix & Inverted Toroidal Velocity in `init_spi` ([pellet_module.f90:L837-L842, L887-L895](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L887-L895))
```fortran
! Angles (L837-842):
spi_rotation_01 = asin(spi_Vel_Zref/spi_Vel_totref)
spi_rotation_02 = acos(spi_Vel_RxZref/(spi_Vel_totref*cos(spi_rotation_01)))
! => cos(theta1)*cos(theta2) = Vel_RxZref / Vel_totref
! => cos(theta1)*sin(theta2) = -Vel_Rref / Vel_totref   (ONLY for LFS Vel_Rref <= 0; acos forces sin(theta2)>=0 so HFS Vel_Rref>0 also shoots backwards!)

! Local cone velocity around +z (L883-885): (Vx, Vy, Vz) with |V| = spi_Vel_i
! Rotation into (R, Z, RxZ) (L887-895 — BUGGY on L894!):
spi_Vel_R_tmp   = spi_Vel_x * cos(spi_rotation_02) &
                  - sin(spi_rotation_02) * (-sin(spi_rotation_01)*spi_Vel_y + cos(spi_rotation_01)*spi_Vel_z)
spi_Vel_Z_tmp   = cos(spi_rotation_01) * spi_Vel_y + sin(spi_rotation_01) * spi_Vel_z
spi_Vel_RxZ_tmp = spi_Vel_x * sin(spi_rotation_02) &
                  - cos(spi_rotation_02) * (-sin(spi_rotation_01)*spi_Vel_y + cos(spi_rotation_01)*spi_Vel_z)  ! BUG: `- cos` instead of `+ cos`!
```

### Bug B: `pellet_source2` Mutates Caller's `phi` In-Place & Writes Module Globals Inside OpenMP ([pellet_module.f90:L66-L99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L66-L99))
```fortran
if (phi .gt. PI) phi = 2*PI - phi   ! L68 and L83: mutates caller's `phi` in mod_elt_matrix_fft!
```
In `model600` ([mod_elt_matrix_fft.f90:L1339-L1382](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1339-L1382)), `pellet_source2` is called **before** `total_neutral_source` / `total_imp_source` using the **same** local variable `phi`. Mutating `phi` mirrors $\phi \in (\pi, 2\pi)$ onto $(0, \pi)$ for all subsequent MGI/SPI source evaluations! *(Note: `pellet_source2` also writes module globals `phys_pellet_volume`/`pellet_atomic` inside OpenMP, though every thread writes identical values so that race is benign — still good hygiene to make them thread-local.)*

---

## 2. Mathematical Derivation & Proof

Let $\theta_1 = \texttt{spi\_rotation\_01}$, $\theta_2 = \texttt{spi\_rotation\_02}$, and let $u = -\sin\theta_1\, V_y + \cos\theta_1\, V_z$ (which satisfies $u^2 + V_Z^2 = V_y^2 + V_z^2$).

Compute the squared norm of `(Vel_R, Vel_Z, Vel_RxZ)` from [L887-L895](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L887-L895):
$$V_R^2 + V_{R\times Z}^2 = \left(V_x \cos\theta_2 - u\sin\theta_2\right)^2 + \left(V_x \sin\theta_2 \mathbf{-} u\cos\theta_2\right)^2$$
$$= V_x^2 + u^2 \mathbf{- 4 V_x u \sin\theta_2 \cos\theta_2} \neq V_x^2 + u^2!$$

Two immediate mathematical failures follow:
1. **Inverted toroidal velocity on the cone axis ($V_x = V_y = 0$, $V_z = V_{\text{totref}}$):**
   - $u = V_{\text{totref}}\cos\theta_1$, so:
     $$V_{R\times Z} = -\cos\theta_2\cdot V_{\text{totref}}\cos\theta_1 = \mathbf{-V_{R\times Z,\text{ref}}}!!$$
   - The toroidal velocity component has the **exact opposite sign** from the user's input `spi_Vel_RxZref`! (For purely radial injection $V_{R\times Z,\text{ref}} = 0$, $\cos\theta_2 = 0$, so the bug is masked!)
2. **Non-orthogonal transformation breaks shard speed conservation for any cone spread (`spi_angle > 0`):**
   - Because the cross term $-4 V_x u \sin\theta_2\cos\theta_2$ does not cancel, $|\mathbf{V}_{\text{shard}}|^2 = V_i^2 - 4 V_x u \sin\theta_2\cos\theta_2 \neq V_i^2$!
   - By contrast, changing `- cos(spi_rotation_02)` to `+ cos(spi_rotation_02)` makes the matrix strictly orthogonal ($\det = \pm 1$):
     $$(V_x\cos\theta_2 - u\sin\theta_2)^2 + (V_x\sin\theta_2 + u\cos\theta_2)^2 = V_x^2 + u^2 \implies |\mathbf{V}_{\text{shard}}|^2 \equiv V_i^2,$$
     and on the cone axis yields $V_{R\times Z} = +\cos\theta_2\cos\theta_1 V_{\text{totref}} = +V_{R\times Z,\text{ref}}$!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_src_002`). For a $45^\circ$ toroidally inclined SPI barrel ($V_R = -200\,\text{m/s}$, $V_{R\times Z} = +200\,\text{m/s}$, $V_Z = 0$, cone half-angle $20^\circ$):
- Axis shard gets $V_{R\times Z} = -200\,\text{m/s}$ (inverted!) instead of $+200\,\text{m/s}$.
- Cone-edge shards have speed errors from **$-40.2\%$ to $+28.2\%$** ($|\mathbf{V}_{\text{shard}}|$ ranges from $169.0$ to $362.5\,\text{m/s}$ for nominal $282.8\,\text{m/s}$, since $|\mathbf{V}|/V_i = \sqrt{1 \mp \sin 40^\circ}$)!
- *(Audit 2026-12-20: these speeds are for a 20° half-angle, `spi_angle = 0.698`; with the in-repo `spi_angle = 0.349` they are −18.9% to +15.8%.)*

---

## 4. Impact Analysis

- **Affected studies (`2017–2026`):** Any SPI study with a **toroidally angled injector** (`spi_Vel_RxZref /= 0`; purely radial SPI is unaffected), or any combined `use_pellet = .true.` + MGI/SPI run.

---

## 5. Fix Proposal

```diff
--- a/models/pellet_module.f90
+++ b/models/pellet_module.f90
@@ -63,11 +63,12 @@
+    real*8 :: phi_loc
+    phi_loc = phi
+    if (phi_loc .gt. PI) phi_loc = 2.d0*PI - phi_loc
     if (pellet_amplitude .gt. 0.) then
-    pellet_particles = 0.0
-      if (phi .gt. PI) phi = 2*PI - phi
       ...
-      atn_phi = (0.5d0 - 0.5d0*tanh((phi- pellet_phi)/pellet_length))
+      atn_phi = (0.5d0 - 0.5d0*tanh((phi_loc - pellet_phi)/pellet_length))
@@ -838,7 +839,7 @@
         spi_rotation_01 = asin(spi_Vel_Zref/spi_Vel_totref)
-        spi_rotation_02 = acos(spi_Vel_RxZref/(spi_Vel_totref*cos(spi_rotation_01)))
+        spi_rotation_02 = atan2(-spi_Vel_Rref, spi_Vel_RxZref)
@@ -891,7 +892,7 @@
         spi_Vel_Z_tmp   = cos(spi_rotation_01) * spi_Vel_y &
                           + sin(spi_rotation_01) * spi_Vel_z
         spi_Vel_RxZ_tmp = spi_Vel_x * sin(spi_rotation_02) &
-                          - cos(spi_rotation_02) * (-sin(spi_rotation_01)*spi_Vel_y &
+                          + cos(spi_rotation_02) * (-sin(spi_rotation_01)*spi_Vel_y &
                           + cos(spi_rotation_01)*spi_Vel_z)
```
*(Replacing `acos` with `atan2(-spi_Vel_Rref, spi_Vel_RxZref)` at `L841` also ensures High-Field-Side injectors with outward `spi_Vel_Rref > 0` get $\sin\theta_2 < 0 \implies V_R = +V_{R,\text{ref}} > 0$ rather than shooting backwards into the inner wall!)*
Also mark `phi` as `intent(in)` in `pellet_source2` and make `phys_pellet_volume`/`pellet_atomic` local variables (not module globals) for OpenMP safety!
