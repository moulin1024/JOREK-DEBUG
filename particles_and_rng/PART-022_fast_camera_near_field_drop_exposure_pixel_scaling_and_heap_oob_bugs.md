# PART-022: Fast Camera Near-Field Particle Drop ($0<z<f$), `n_times` Exposure Overcounting, Unphysical `pixel_area` Scaling, Pixel/Light/RNG Heap Overflows, & Spectra/Gaussian Light Bugs

| Field | Value |
|---|---|
| **Bug ID** | `PART-022` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`POSTPROC` Synthetic Particle Fast-Camera Engine: Finite-Segment Intersection Drops All Forward Plasma Particles Closer Than Focal Plane $0 < z < f$; Exposure Overcounted by `n_times` [`11x`]; Unphysical `pixel_area` Multiplier Drops Total Energy `17.05x` on Resolution Increase & `4x` on $f \to 2f$; Unclamped `i_pixel = n_pixels + 1` OOB; `compute_images` Erases `100:1` Density Contrast; Multi-Group `active_particle_id` Heap Overflow [`39.2 KB`]; Monte Carlo `rngs(ii)` OOB Crash; Spectra Resize Overflows & OMP Races)** |
| **Category** | Synthetic Camera Optics, Light Containers & Spectral Integrators (`particles/postprocessors/{camera,lights,spectra}/`) |
| **Affected File(s)** | [particles/postprocessors/camera/mod_camera_static.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/camera/mod_camera_static.f90#L119-L139); [particles/postprocessors/camera/mod_camera_perspective_static.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/camera/mod_camera_perspective_static.f90#L88-L143); [particles/postprocessors/camera/mod_camera.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/camera/mod_camera.f90#L294-L308), [L415-L419](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/camera/mod_camera.f90#L415-L419); [particles/postprocessors/lights/mod_light_vertices.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_light_vertices.f90#L286-L310), [L425](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_light_vertices.f90#L425); [particles/postprocessors/lights/mod_omnidirectional_gaussian_lights.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_omnidirectional_gaussian_lights.f90#L118-L119), [L196-L258](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_omnidirectional_gaussian_lights.f90#L196-L258), [L320-L333](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lights/mod_omnidirectional_gaussian_lights.f90#L320-L333); [particles/postprocessors/spectra/mod_spectra.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/spectra/mod_spectra.f90#L110-L121); [particles/postprocessors/spectra/mod_spectra_deterministic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/spectra/mod_spectra_deterministic.f90#L102-L121), [L187-L192](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/spectra/mod_spectra_deterministic.f90#L187-L192); [particles/postprocessors/spectra/mod_spectra_monte_carlo.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/spectra/mod_spectra_monte_carlo.f90#L109-L115), [L157-L164](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/spectra/mod_spectra_monte_carlo.f90#L157-L164), [L207-L212](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/spectra/mod_spectra_monte_carlo.f90#L207-L212) |
| **Affected Models** | **100% of synthetic particle fast-camera postprocessing workflows** (`camera_RE_example`, `camera_RE_gyroaverage_synchrotron_example`, `find_light_sources_contributing_to_image`) |
| **Trigger Conditions** | Unconditional on shipped JET examples (Bugs 1–3); ray hitting `st_plane == 1` or `nextafter(1,0)` (Bug 4); multi-group sim with larger non-emitting group (Bug 5); `mod(n_points,25)/=0` with `n_spectra > n_threads` (Bug 6); calling `compute_images` / resizing spectra / omnidirectional Gaussian lights |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Optical Geometry & Radiometric Bugs (`mod_camera_static.f90`, `mod_camera_perspective_static.f90`, `mod_camera.f90`)
1. **Drops all forward near-field particles ($0 < z < f$) (`mod_camera_static.f90:L136-L138`)**: Calls `compute_plane_line_intersection_cart` which enforces **finite segment** $q \in [0, 1]$. For any particle in front of the pinhole closer than focal plane $f$, $q = f/z > 1$ is rejected! In the shipped JET examples ($f = 0.9998\text{ m}$), outer JET plasma particles dead-center on the optical axis at $z = 0.5\text{ m}$ ($R = 3.747\text{ m}$, $q = 2.00$) or $z = 0.8\text{ m}$ ($R = 3.553\text{ m}$, $q = 1.25$) are **silently dropped**!
2. **Exposure-time overcounting by `n_times` (`mod_camera_perspective_static.f90:L88, L103, L136-L139`)**: Multiplies **every** time snapshot `jj = 1..n_times` by the full `exposure_time = t(n_times) - t(1)` instead of per-snapshot $\Delta t_j$ — **`11×` too large** in the shipped 11-snapshot JET example (`camera_RE_gyroaverage_synchrotron_example.f90:66`).
3. **Unphysical `pixel_area` scaling & ignored lens PDF (`mod_camera_perspective_static.f90:L90-L92, L136-L139`)**: Multiplies aperture irradiance $I\cos\theta/R^2$ `[W/m^2]` by virtual `pixel_area` $\propto f^2/(N_x N_y)$ instead of aperture area $A_{\text{ap}}$ (and ignores lens sampling PDF `properties(1,ii,1)` / `n_vertices`): increasing resolution `120x176` $\to$ `600x600` cuts total collected energy by **`17.05×`**, and doubling virtual focal distance $f \to 2f$ quadruples pixel brightness **`4×`**!
4. **Pixel OOB `i_pixel = n_pixels + 1` & density-erasing `compute_images` (`mod_camera.f90:L294-L308, L415-L419`)**: Unclamped `floor(st_plane / (1.0/N)) + 1` evaluates to **`N + 1` OOB** for `st_plane == 1.0` (953/1024 resolutions incl. `600`, `176`, `120`) and even `nextafter(1.0, 0.0)` (302/1024 resolutions)! Meanwhile `compute_images` divides total particle flux by per-pixel hit count, **erasing `100:1` density contrast to `1:1`** and diluting directional synchrotron emitters `100×`.

### 1.2 Heap Buffer Overflows & Concurrency/Physics Bugs (`mod_light_vertices.f90`, `mod_spectra*.f90`, `mod_omnidirectional_gaussian_lights.f90`)
1. **Multi-group heap buffer overflow (`mod_light_vertices.f90:L286-L310`)**: Allocates `active_particle_id(n_particles_max, ...)` sized only to matching emitting groups, then passes all groups to `find_active_particle_id_type` which zeroes `1:n_particles(ii)` **before** checking group type! With `10,000` thermal + `100` RE particles, writes `9,800` integers (**`39.2 KB`**) past the heap buffer! *(Also `return_n_light_inputs` at `L425` declares `real*8` instead of `integer`.)*
2. **Monte Carlo `rngs(ii)` OOB crash (`mod_spectra_monte_carlo.f90:L160`)**: Indexes thread-sized `rngs(1:n_threads)` by spectrum index `ii = 1..n_spectra` in the `mod(n_points, 25) /= 0` residual loop $\implies$ **immediate OOB crash** at `OMP_NUM_THREADS=1` with `n_spectra >= 2` (including its own unit test!).
3. **Spectra resize heap overflows & OpenMP races**: `allocate_spectrum_base` (`mod_spectra.f90:L116-L120`), `set_spectrum_int_2nd_properties` (`L111-L116`), and `set_uniform_spectrum_interval` (`L109-L115`) overwrite `n_spectra`/`n_points` without reallocating `spectrum%points` (heap overflow on `generate_spectrum`); `integrate_spectrum_rectangle` (`L187-L192`) and `integrate_rng_uniform` (`L207-L212`) have OpenMP write-write data races on `shared(residual_id)`.
4. **`mod_omnidirectional_gaussian_lights.f90`**: Places `vector_cylindrical_to_cartesian` inside `#else` (`UNIT_TESTS_AFIELDS`, `L329-L330`) so production builds assign cylindrical $(0,0,B_\phi)$ to Cartesian $(p_x,p_y,p_z)$ ($90^\circ$ perpendicular to $\mathbf{B}$!); derives Gaussian width from `points(n_points) - points(1)` (`0/0 = NaN` at `n_points=1`, random for MC, resolution-dependent for deterministic); ignores `particle%weight` in irradiance and divides by `weight` in `directionality_funct` (integral $= 2\pi\gamma\Delta\lambda / w \ne 1$).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_022`).

---

## 3. Patch Proposals

```diff
--- a/particles/postprocessors/camera/mod_camera_static.f90
+++ b/particles/postprocessors/camera/mod_camera_static.f90
@@ -137,2 +137,4 @@
   call compute_plane_line_intersection_cart(camera_inout%image_plane(:,:,1),ray,intersect,local_coords)
+  intersect = all(local_coords(1:2) >= 0.d0) .and. all(local_coords(1:2) <= 1.d0) &
+              .and. (local_coords(3) > 0.d0)
--- a/particles/postprocessors/camera/mod_camera.f90
+++ b/particles/postprocessors/camera/mod_camera.f90
@@ -304,4 +304,7 @@
   st_pixel = st_plane/camera_inout%pixel_size
   i_pixel = floor(st_pixel)
+  where (camera_inout%n_pixels_spectra(2:3) > 0 .and. i_pixel >= camera_inout%n_pixels_spectra(2:3)) &
+    i_pixel = camera_inout%n_pixels_spectra(2:3) - 1
+  where (i_pixel < 0) i_pixel = 0
   st_pixel = st_pixel - real(i_pixel,kind=8)
   i_pixel = i_pixel + 1
--- a/particles/postprocessors/spectra/mod_spectra_monte_carlo.f90
+++ b/particles/postprocessors/spectra/mod_spectra_monte_carlo.f90
@@ -160,1 +160,1 @@
-        call rngs(ii)%next(rands(1:n_residual))
+        call rngs(1)%next(rands(1:n_residual))
```
*(In `mod_camera_perspective_static.f90`, replace `exposure_time` with trapezoidal per-snapshot `dt(jj)` and `pixel_area` with aperture weight `1/(n_vertices * lens_pdf)`; in `mod_light_vertices.f90`, allocate `active_particle_id` with `maxval(n_particles)` and fix `integer :: n_inputs`; reallocate `spectrum%points` on dimension change and fix `shared(residual_id)` OpenMP races in `mod_spectra*.f90`; move `vector_cylindrical_to_cartesian` outside `#endif` and fix weight/interval handling in `mod_omnidirectional_gaussian_lights.f90`.)*
