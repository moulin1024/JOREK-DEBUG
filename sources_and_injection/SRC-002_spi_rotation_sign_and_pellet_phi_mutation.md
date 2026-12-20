# SRC-002: SPI reverses the axial toroidal velocity and `pellet_source2` changes the caller’s angle

| Field | Value |
|---|---|
| **Bug ID** | `SRC-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** (regraded from T2 on 2026-12-20). Parameter-based shattered pellet injection (SPI) can silently aim an inclined injector in the wrong toroidal direction and distort shard speeds. The separate angle overwrite requires a later source evaluation on the same plane. |
| **Category** | Shattered pellet injection and pellet source evaluation |
| **Affected File(s)** | [models/pellet_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L818-L842) in [`init_spi`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L872-L907) and [`pellet_source2`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L27-L110) |
| **Affected Models** | Shard sources in models 500, 501, 502, 600 and 750. Reuse of the pellet angle in models 500, 600, 712 and 750 and in [3D diagnostics](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1362-L1467). |
| **Trigger Conditions** | SPI requires `using_spi=.true.`, `n_spi(i)>0`, `spi_plume_file(i)='none'` and a nonzero reference velocity. An inclined axis (`spi_Vel_RxZref /= 0`) or outward axis (`spi_Vel_Rref > 0`) exposes the direction error. Separately, `use_pellet=.true.` and either `pellet_amplitude>0` or `pellet_particles>0` can alter a subsequent φ-dependent source for planes above π. |
| **Git Provenance** | [`44cb3afcb`](https://github.com/iterorganization/JOREK/commit/44cb3afcb97b184d31b401a42f068c49202fc3e6) (2017-02-02) introduced the rotation sign. [`c77681d6c`](https://github.com/iterorganization/JOREK/commit/c77681d6c7db463e1c438cc3cf90da1cc0d810a8) (2011-05-10) introduced both writes to `phi`. |

---

## 1. Detailed Bug Description

### SPI rotation

[Initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L625-L636) reads a plume file when specified. Otherwise it generates velocities around a local axis and rotates them into $(R,Z,R{\times}Z)$ coordinates. The [documented transform](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L827-L835) has a positive cosine in the final row. The implementation uses a negative cosine and derives the azimuth from `acos`, losing the sign of the radial reference component.

```fortran
spi_rotation_02 = acos(spi_Vel_RxZref/(spi_Vel_totref*cos(spi_rotation_01)))
! ...
spi_Vel_RxZ_tmp = spi_Vel_x * sin(spi_rotation_02) &
                  - cos(spi_rotation_02) * (-sin(spi_rotation_01)*spi_Vel_y &
                  + cos(spi_rotation_01)*spi_Vel_z)
```

The result sets both the [initial angle and stored velocity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L897-L907). The [motion update](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L260-L269) treats positive `spi_Vel_RxZ` at the injection angle as increasing φ. The [shard printout](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L917-L918) omits this component.

### Caller state in `pellet_source2`

The fixed-amplitude and moving branches [both write to `phi`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L61-L95) before evaluating `atn_phi`.

```fortran
if (phi .gt. PI) phi = 2*PI - phi
```

[Model600](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1333-L1381) passes the same variable to the subsequent neutral or impurity source. The [impurity-only path](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1451-L1456) also reuses it. The fixed branch additionally clears the caller’s `pellet_particles`. The moving branch writes [module variables](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L9-L17) `phys_pellet_volume` and `pellet_atomic` during local source evaluation, creating a shared-write hazard in parallel execution.

---

## 2. Mathematical Derivation & Proof

Let $\theta_1,\theta_2$ denote the two rotation angles, $(x,y,z)$ the local velocity, $u=-y\sin\theta_1+z\cos\theta_1$, $c=\cos\theta_2$ and $s=\sin\theta_2$. With $V_R=xc-us$ and $V_{R\times Z}=xs-uc$, the pinned transform gives

$$
V_R^2+V_Z^2+V_{R\times Z}^2=x^2+y^2+z^2-4xusc.
$$

The plus sign cancels the cross term. For an axial shard with the reference speed, $x=y=0$ and $z=V_{\rm ref}$. The pinned transform gives $V_{R\times Z}=-V_{R\times Z,\rm ref}$ and $V_R=-\lvert V_{R,\rm ref}\rvert$ for a nonvertical axis. The off-axis $xs$ term can preserve the toroidal sign. A quadrant-aware $\theta_2=\operatorname{atan2}(-V_{R,\rm ref}, V_{R\times Z,\rm ref})$ restores the radial sign.

For equal flight distances $L$ and zero speed spread, the axial starting angle differs from `ns_phi` by $-2L V_{R\times Z,\rm ref}/(R V_{\rm ref})$. At a 45° tilt with zero vertical velocity, the limiting edge speed ratios are $\sqrt{1\pm\sin(2\alpha)}$, where the cone half-angle $\alpha$ is [`spi_angle/2`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L872-L885).

For the second defect, the caller's coordinate becomes $F(\phi)=\min(\phi,2\pi-\phi)$ on one full period. A later source with [periodic Gaussian shape](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_source_shape.f90#L27-L37) samples $G(F(\phi))$ in place of $G(\phi)$. The continuum integral becomes $2\int_0^\pi G(\phi)\,d\phi$. The ratio depends on width and center. Doubling and disappearance are limiting cases.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` and inspect `verify_src_002`. For the isolated rotation control use zero vertical velocity, $L=0.25$ m, $R=3$ m, zero speed and distance spreads, and `spi_angle=0.349` radians. Prescribe the axis or the limiting cone edge directly.

| Reference $(V_R,V_{R\times Z})$ in m/s | Shard | Pin | Corrected |
|---|---|---|---|
| $(−200,+200)$ | Axis | Toroidal velocity −200 m/s, offset −0.117851 rad | +200 m/s, zero offset |
| $(−200,+200)$ | Edge at azimuth 0 or π | Speed ratios 0.811198 and 1.158429 | Both 1 |
| $(−200,+10)$ | Edge at azimuth 0 | Toroidal velocity +24.875 m/s | +44.571 m/s |
| $(−200,0)$ | Axis | Radial velocity −200 m/s | −200 m/s |
| $(+200,0)$ | Axis | Radial velocity −200 m/s | +200 m/s |

For the angle control, call `pellet_source2` on 256 equally spaced planes over one period, then evaluate `source_shape` at the poloidal center with `ns_deltaphi=0.5`. Divide the sum by the sum using the original angles. The compiled fixed-amplitude control gave **1.22261549** and **0.77738451** at centers $\pi-0.1$ and $\pi+0.1$. At centers 1 and $2\pi-1$ the ratios were 1.99530567 and 0.00469433. The Python check exercises both pellet branches and verifies the unchanged caller state after the proposed correction.

---

## 4. Impact Analysis

Both [SPI](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L818-L844) and [pellet injection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L563-L579) default off. All seven files in `reg_tests` and `namelist` specifying `spi_Vel_RxZref` set it to zero with inward radial velocity. These settings mask the rotation error. Plume-file velocities bypass the transform. Evaluating a subsequent φ-dependent source requires an active downstream path, such as MGI or SPI. For the [model600 plane formula](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1333-L1334), `n_period>=2` keeps every sampled angle below π.

[`fd399d2b5`](https://github.com/iterorganization/JOREK/commit/fd399d2b5a8c83514bc4263490ef7ac4ff1b8651) moved the rotation in 2018 and [`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5) refactored it in 2019. [`d105bc586`](https://github.com/iterorganization/JOREK/commit/d105bc586f406c2b37701329480194053ddd374e) renamed the earlier pellet module in 2016. Source reuse appears in [model500](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L734-L776) at [`17eb570f6`](https://github.com/iterorganization/JOREK/commit/17eb570f61f8503caaa533a081e0627d6651bb14), [model712](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1260-L1276) at [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2), model600 at [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) and [model750](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4929-L4990) at [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520). The controls measure initial conditions and local source integrals. Assessing a discharge requires its injector data, enabled sources and paired runs.

---

## 5. Fix Proposal

Keep the pellet’s own angular profile and pass the original plane coordinate to later sources. Keep inventory changes in [`update_pellet`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L151-L183). Reject a zero direction before the first division and choose a fixed azimuth for a strictly vertical axis.

```diff
--- a/models/pellet_module.f90
+++ b/models/pellet_module.f90
@@ -13 +12,0 @@
-  real*8 :: phys_pellet_volume        !< the physical pellet volume (in m^3)
@@ -15 +13,0 @@
-  real*8 :: pellet_atomic             !< atomic number of pellet mass
@@ -35 +33 @@
-    real*8, intent(inout) :: phi                     ! toroidal position
+    real*8, intent(in)    :: phi                     ! toroidal position
@@ -38 +36 @@
-    real*8, intent(inout)  :: pellet_particles       !< total number of particles in the pellet
+    real*8, intent(in)     :: pellet_particles       !< total number of particles in the pellet
@@ -53,0 +52 @@
+    real*8  :: phi_loc, phys_pellet_volume, pellet_atomic
@@ -62,0 +62,2 @@
+    phi_loc = phi
+    if (phi_loc .gt. PI) phi_loc = 2*PI - phi_loc
@@ -66 +66,0 @@
-    pellet_particles = 0.0
@@ -68 +67,0 @@
-      if (phi .gt. PI) phi = 2*PI - phi
@@ -76 +75 @@
-      atn_phi = (0.5d0 - 0.5d0*tanh((phi- pellet_phi)/pellet_length))
+      atn_phi = (0.5d0 - 0.5d0*tanh((phi_loc - pellet_phi)/pellet_length))
@@ -83 +81,0 @@
-      if (phi .gt. PI) phi = 2*PI - phi
@@ -90 +88 @@
-      atn_phi = (0.5d0 - 0.5d0*tanh((phi- pellet_phi)/pellet_length))
+      atn_phi = (0.5d0 - 0.5d0*tanh((phi_loc - pellet_phi)/pellet_length))
@@ -831,0 +830 @@
+      if (spi_Vel_totref == 0.d0) error stop "SPI reference velocity must be nonzero"
@@ -838 +837 @@
-      if (cos(spi_rotation_01) == 0.) then
+      if (spi_Vel_Rref == 0.d0 .and. spi_Vel_RxZref == 0.d0) then
@@ -841 +840 @@
-        spi_rotation_02 = acos(spi_Vel_RxZref/(spi_Vel_totref*cos(spi_rotation_01)))
+        spi_rotation_02 = atan2(-spi_Vel_Rref, spi_Vel_RxZref)
@@ -894 +893 @@
-                          - cos(spi_rotation_02) * (-sin(spi_rotation_01)*spi_Vel_y &
+                          + cos(spi_rotation_02) * (-sin(spi_rotation_01)*spi_Vel_y &
```

Test both signs of radial and toroidal velocity, a vertical axis and a rejected zero vector. Check speed preservation over the cone, and verify that an axial shard at the reference speed starts at the specified center. For both pellet branches, require identical pellet profiles, unchanged caller inputs and a unit downstream source ratio. Include a two-period control and a run with both pellet branches inactive.
