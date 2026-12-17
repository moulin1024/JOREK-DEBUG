# PART-023: Camera Postprocessor Utils `11x` Light OOB & Rank-0 `log10(0)` Crash, SOFT `618x` PDF Underestimation, Upside-Down B-Field Maps, & Image/Statistics Script Bugs

| Field | Value |
|---|---|
| **Bug ID** | `PART-023` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC` Synthetic Camera & SOFT Analysis Utilities: `find_light_sources_contributing_to_image` Up to `11x` Heap OOB & Rank-0 `log10(0)` `SIGFPE`; `plot_soft_pdf.py` Transposed `matmul` & `618x` Density Underestimation; `plot_soft_magnetic_field.py` Upside-Down B-Field & $\psi$ Maps; `plot_per_pixel_mean_variance_std.py` Guaranteed `IndexError`/`TypeError` & `2x` Broken Variance; `plot_jorek_particles_from_soft.py` Wrong $\phi$ Sign Extracting 0 Particles; Swapped Axes / Frame Overwrite / `65536x` Colormap Compounding Across Remaining 5 Camera Scripts)** |
| **Category** | Synthetic Camera & SOFT Postprocessing Utilities (`particles/postprocessors/utils/*`) |
| **Affected File(s)** | [particles/postprocessors/utils/find_light_sources_contributing_to_image.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/find_light_sources_contributing_to_image.f90#L122-L162), [L416-L421](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/find_light_sources_contributing_to_image.f90#L416-L421), [L602-L656](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/find_light_sources_contributing_to_image.f90#L602-L656); [particles/postprocessors/utils/plot_soft_pdf.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_soft_pdf.py#L26-L28); [particles/postprocessors/utils/plot_soft_magnetic_field.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_soft_magnetic_field.py#L9-L83); [particles/postprocessors/utils/plot_per_pixel_mean_variance_std.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_per_pixel_mean_variance_std.py#L30-L85); [particles/postprocessors/utils/plot_jorek_particles_from_soft.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_jorek_particles_from_soft.py#L24-L28), [L96](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_jorek_particles_from_soft.py#L96); [particles/postprocessors/utils/plot_camera_images.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_camera_images.py#L39-L155); [particles/postprocessors/utils/compute_plot_differences_between_images.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/compute_plot_differences_between_images.py#L38-L80); [particles/postprocessors/utils/plot_contributing_light_sources.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_contributing_light_sources.py#L35-L86); [particles/postprocessors/utils/plot_variance_standard_deviation_convergence.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_variance_standard_deviation_convergence.py#L40-L152); [particles/postprocessors/utils/plot_magnetic_field_error_particle_position.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_magnetic_field_error_particle_position.py#L22-L130) |
| **Affected Models** | All synthetic camera & SOFT runaway-electron postprocessing workflows |
| **Trigger Conditions** | Unconditional when running any of the 10 Fortran/Python utilities under `particles/postprocessors/utils/` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`find_light_sources_contributing_to_image.f90` (`L122-L162, L416-L421, L602-L656`)**:
   - **Up to `11×` OOB reads (`L122, L160, L416-L421`)**: Sets `n_particles = sum(n_active_vertices)` across all `n_times = 11` snapshots ($\approx 11M$), then loops `do ii = 1, n_particles` inside `do jj = 1, n_times`, indexing `lights_inout%x(:, ii, jj)` whose 2nd dimension is `maxval(...)` ($\approx M$)! Also compares particles at time `jj` against flat intensities from wrong time slices.
   - **Rank-0 `int(log10(0.0))` `SIGFPE` (`L602, L651`)**: Evaluates `int(log10(real(my_id))) + 1 = int(-Inf) + 1` **before** `if (my_id == 0) n_my_id = 1`, crashing on rank 0 under `-ffpe-trap=invalid,zero`, and truncates `"_<id>.h5"` on untrimmed `filename`.
   - **Axis/arg confusion (`L152-L162`)**: Mixes `camera%n_vertices` with `camera%n_times` and passes size-1 `signs_p_parallel_gc_ref` instead of `signs_p_gc_parallel`.
2. **`plot_soft_pdf.py` (`L26-L28`, `618×` density error)**:
   - `h5py` reads Fortran `pdf(n_momenta, n_pitch)` as `(n_pitch, n_momenta)`; `matmul(p_mesh**2, pdf)` crashes (`ValueError`) whenever `n_momenta != n_pitch` and contracts the wrong axis when equal!
   - Uses uniform `dxi = xi[1] - xi[0]` (`4.351e-6`) on SOFT's non-uniform $\cos\theta$ grid (mean spacing `4.320e-4`, **`98.29×` too small**) AND omits spherical factor $2\pi$ $\implies$ **`618×` density underestimation**!
3. **`plot_soft_magnetic_field.py` (`L9, L21-L83`)**: Missing `origin='lower'` on all 4 `imshow` calls **flips $B_R, B_Z, B_\phi, \psi$ maps upside-down** relative to overlaid LCFS/wall/axis; initializes unused `separatrix` instead of `lcfs` (`UnboundLocalError` if `'separatrix'` absent).
4. **`plot_per_pixel_mean_variance_std.py` (`L30, L46-L85`)**: Guaranteed `IndexError` indexing `-1000` on non-contributing lights (`i_pixel = -999`); `create_dataset('stat_size', 3, ...)` raises `TypeError` (bare `int` instead of tuple `(3,)`); variance formula omits $(N - K_{ij})\bar{I}_{ij}^2$ (**`2×` too small** at 50% hit fraction) and drops `n_lens_points` factor in `n_particles`.
5. **`plot_jorek_particles_from_soft.py` (`L24-L28, L96`)**: Computes `arctan2(y, x)` instead of JOREK's `arctan2(-y, x)` ($y = -R\sin\phi$), mapping $[0, \pi] \to [\pi, 2\pi]$ so default `--phi_poincare 90` extracts **0 particles**; clamps instead of wrapping modulo $2\pi$; string `markersize='1'`.
6. **Remaining 5 Python camera utilities**:
   - `plot_camera_images.py` (`L83, L153-L154`) & `compute_plot_differences_between_images.py` (`L38, L68-L80`): transpose `[3, 4, 0, 1, 2]` swaps `n_spectra` & `n_times` (`IndexError` whenever `n_spectra > n_times`); `plot_camera_images.py:153` omits `+ jorek_id`, overwriting all frames except the last!
   - `plot_contributing_light_sources.py` (`L35-L86`): reads `.shape[0]` (`n_lens_points`) as `n_spectra` (`IndexError`) and compounds `colormap_scaling` inside the dataset loop ($0.5^{16} = 1.5\times 10^{-5}$, **`65536×` decay** across 16 MPI files!).
   - `plot_variance_standard_deviation_convergence.py` (`L67, L126, L152`): typo `maker=markertype` (`AttributeError`), hardcoded `loglog=True`, and `type=bool` CLI bug (`bool("False") == True`, also in `compute_plot_differences_between_images.py:231` and `plot_magnetic_field_error_particle_position.py:130`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_023`).

---

## 3. Patch Proposals

```diff
--- a/particles/postprocessors/utils/plot_soft_pdf.py
+++ b/particles/postprocessors/utils/plot_soft_pdf.py
@@ -26,3 +26,2 @@
-    dxi = xi_mesh_list[pdf_id][1]-xi_mesh_list[pdf_id][0]
-    dp  = p_mesh[1]-p_mesh[0]
-    rho_r.append(npsum(matmul(power(p_mesh,2),pdf))*dp*dxi)
+    rho_r.append(2.0*np.pi*np.trapz(np.trapz(pdf * power(p_mesh,2)[None,:], p_mesh, axis=1), xi_mesh_list[pdf_id], axis=0))
--- a/particles/postprocessors/utils/plot_soft_magnetic_field.py
+++ b/particles/postprocessors/utils/plot_soft_magnetic_field.py
@@ -9,1 +9,1 @@
-  separatrix = np.array([])
+  lcfs = np.array([])
@@ -37,1 +37,1 @@
-  im0 = ax[0].imshow(Br, extent=[R_min,R_max,Z_min,Z_max], aspect='equal')
+  im0 = ax[0].imshow(Br, origin='lower', extent=[R_min,R_max,Z_min,Z_max], aspect='equal')
--- a/particles/postprocessors/utils/plot_jorek_particles_from_soft.py
+++ b/particles/postprocessors/utils/plot_jorek_particles_from_soft.py
@@ -26,1 +26,1 @@
-  phi = arctan2(x_pos[:,1],x_pos[:,0])
+  phi = arctan2(-x_pos[:,1],x_pos[:,0])
--- a/particles/postprocessors/utils/plot_per_pixel_mean_variance_std.py
+++ b/particles/postprocessors/utils/plot_per_pixel_mean_variance_std.py
@@ -30,1 +30,1 @@
-  dset = fhandler.create_dataset('stat_size',len(average.shape),dtype=int,data=average.shape)
+  dset = fhandler.create_dataset('stat_size',(len(average.shape),),dtype=int,data=average.shape)
--- a/particles/postprocessors/utils/plot_camera_images.py
+++ b/particles/postprocessors/utils/plot_camera_images.py
@@ -83,1 +83,1 @@
-  pixel_filter_intensities = transpose(pixel_filter_intensities,axes=[3,4,0,1,2])
+  pixel_filter_intensities = transpose(pixel_filter_intensities,axes=[3,0,4,1,2])
@@ -153,2 +153,2 @@
-        image_error[test_id*jorek_image.shape[0],spectra_id,:,:] = spectra-test_frame[spectra_id]
-        normalised_image_error[test_id*jorek_image.shape[0],spectra_id,:,:] = (spectra-test_frame[spectra_id])/amax(npabs(test_frame[spectra_id]))
+        image_error[test_id*jorek_image.shape[0]+jorek_id,spectra_id,:,:] = spectra-test_frame[spectra_id]
+        normalised_image_error[test_id*jorek_image.shape[0]+jorek_id,spectra_id,:,:] = (spectra-test_frame[spectra_id])/amax(npabs(test_frame[spectra_id]))
```
*(In `find_light_sources_contributing_to_image.f90`, loop `kk = 1..n_active_vertices(jj)` with per-slice offset `base_counter(jj)` and guard `my_id == 0` before `log10`; add `origin='lower'` to `ax[1..3]` in `plot_soft_magnetic_field.py`; skip `i_pixel < 1` and add `(n_rays - hit_count) * average**2` in `plot_per_pixel_mean_variance_std.py`; fix `colormap_scaling` outside loop in `plot_contributing_light_sources.py` and `marker=` in `plot_variance_standard_deviation_convergence.py`.)*
