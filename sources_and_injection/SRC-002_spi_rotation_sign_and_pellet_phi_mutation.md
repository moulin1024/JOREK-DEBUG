# SRC-002: Shattered Pellet Injection (SPI) Velocity Rotation Sign Error & `pellet_source2` Mutating Caller `phi`

| Field | Value |
|---|---|
| **Bug ID** | `SRC-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — Tier 1 (Inverted Toroidal Shard Velocity & Non-Orthogonal Speed Distortion; Corrupted $\phi$ Under Combined Pellet+MGI/SPI)** |
| **Category** | Shattered Pellet & Pellet Injection (`models/pellet_module.f90`) |
| **Affected File(s)** | [models/pellet_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L837-L842), [L883-L896](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L883-L896) (`init_spi_pellets`); [L66-L68, L83, L95, L99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L66-L99) (`pellet_source2`) |
| **Affected Models** | **Bug A:** `model500`, `model501`, `model502`, `model600`, `model712`, `model750`. **Bug B (`pellet_source2`):** `model500`, `model600`, `model712`, `model750` (`model501`/`502` do not call `pellet_source2`) |
| **Trigger Conditions** | **Bug A:** Any SPI run with non-zero toroidal injector inclination (`spi_Vel_RxZref /= 0`); unaffected if purely radial (`spi_Vel_RxZref == 0`). **Bug B:** `use_pellet = .true.` (`pellet_amplitude > 0` or `pellet_particles > 0`) combined with MGI/SPI in the same run |
| **Git Provenance** | [`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5) (2019-08-24 — SPI rotation); [`0a65531be`](https://github.com/iterorganization/JOREK/commit/0a65531be458b097af976b7ca0c248a3660144f3) (2020-04-09 — `pellet_source2`) |

---

## 1. Detailed Bug Description

### Bug A: Non-Orthogonal Rotation Matrix & Inverted Toroidal Velocity in `init_spi_pellets` ([pellet_module.f90:L837-L842, L887-L895](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L887-L895))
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

---

## 4. Impact Analysis

- **Affected studies (`2019–2026`):** Any SPI study with a **toroidally angled injector** (`spi_Vel_RxZref /= 0`; purely radial SPI is unaffected), or any combined `use_pellet = .true.` + MGI/SPI run.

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
