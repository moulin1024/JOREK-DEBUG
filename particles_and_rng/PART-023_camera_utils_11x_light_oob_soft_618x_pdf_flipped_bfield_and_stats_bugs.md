# PART-023: Camera Postprocessor Utils Heap Out-of-Bounds Read & Debug-Build `log10(0)` Trap, SOFT `≈611x` PDF Underestimation, Upside-Down B-Field Maps, & Image/Statistics Script Bugs

| Field | Value |
|---|---|
| **Bug ID** | `PART-023` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-19)*. Standalone postprocessors only: no test, doc or CI step runs these utilities, and none feeds back into a simulation automatically. The item that sets the grade: a silent heap out-of-bounds read in the particle-reconstruction path of `find_light_sources_contributing_to_image` (garbage particles or a crash); next is the ≈611× density underestimate in `plot_soft_pdf.py` (output only). Several items were overstated or are latent; see the audit corrections below. |
| **Category** | Synthetic Camera & SOFT Postprocessing Utilities (`particles/postprocessors/utils/*`) |
| **Affected File(s)** | [particles/postprocessors/utils/find_light_sources_contributing_to_image.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/find_light_sources_contributing_to_image.f90#L122-L162), [L416-L421](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/find_light_sources_contributing_to_image.f90#L416-L421), [L602-L656](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/find_light_sources_contributing_to_image.f90#L602-L656); [particles/postprocessors/utils/plot_soft_pdf.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_soft_pdf.py#L26-L28); [particles/postprocessors/utils/plot_soft_magnetic_field.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_soft_magnetic_field.py#L9-L83); [particles/postprocessors/utils/plot_per_pixel_mean_variance_std.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_per_pixel_mean_variance_std.py#L30-L85); [particles/postprocessors/utils/plot_jorek_particles_from_soft.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_jorek_particles_from_soft.py#L24-L28), [L96](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_jorek_particles_from_soft.py#L96); [particles/postprocessors/utils/plot_camera_images.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_camera_images.py#L39-L155); [particles/postprocessors/utils/compute_plot_differences_between_images.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/compute_plot_differences_between_images.py#L38-L80); [particles/postprocessors/utils/plot_contributing_light_sources.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_contributing_light_sources.py#L35-L86); [particles/postprocessors/utils/plot_variance_standard_deviation_convergence.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_variance_standard_deviation_convergence.py#L40-L152); [particles/postprocessors/utils/plot_magnetic_field_error_particle_position.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/plot_magnetic_field_error_particle_position.py#L22-L130) |
| **Affected Models** | Standalone synthetic-camera and SOFT postprocessing utilities. The Fortran tool is in the Makefile `DIRS` (L79) and builds under `make all` or as an explicit target, not under `most`; the Python scripts are run by hand. No doc, regression test or CI step references any of them. The only output that could reach a simulation is the `reconstructed_particle_restart` file (L177–L183), and loading it is a manual step. |
| **Trigger Conditions** | Running the utilities by hand, with item-specific conditions: `write_particle_restart_from_light = .true.` (hard-coded, L64) for the out-of-bounds read; `DEBUG=1` builds for the `log10(0)` trap; `n_spectra > n_times` for the camera-script `IndexError`; `colormap_scaling > 1` for the colormap compounding; `do_write_particles_in_hdf5 = .true.` (default `.false.`) for the φ-sign item. |
| **Git Provenance** | All by the same author, 2023–2024: out-of-bounds loop [`f7fb37af5`](https://github.com/iterorganization/JOREK/commit/f7fb37af5e24c38bb356472320059e5e02b58f2c) (2024-01-11), current nested form [`cb6ddb1d1`](https://github.com/iterorganization/JOREK/commit/cb6ddb1d166d53e9d09c82f2bc839246597b21ad) (2024-01-11), `sum()` line [`a95b7c744`](https://github.com/iterorganization/JOREK/commit/a95b7c74419efe758c273ad34dc0334aed7c7e2f) (2023-02-23); `log10` [`0b23bef94`](https://github.com/iterorganization/JOREK/commit/0b23bef94dff76237cf20761038d402e1a16a4d7) (2023-02-16); `plot_soft_pdf.py` [`2568d0e1e`](https://github.com/iterorganization/JOREK/commit/2568d0e1e7f90903d46f5394c7bb9e01889e12fa) (2023-06-18); `imshow` [`5eea493b4`](https://github.com/iterorganization/JOREK/commit/5eea493b46d76ddc1ffd4200c50d4a0bb369b1df) (2023-03-08); per-pixel indexing [`b6658fb2c`](https://github.com/iterorganization/JOREK/commit/b6658fb2cb2245dbbc2bf9fe0ef9f5481a63a090) (2023-05-31), variance [`b606cb6de`](https://github.com/iterorganization/JOREK/commit/b606cb6def595b48e415b990c69429ac2eafa76a) (2023-06-13); φ sign [`f06560cbb`](https://github.com/iterorganization/JOREK/commit/f06560cbbf8778252f7cc87b2863d9c510a7b7de) (2023-03-28); camera transpose [`d604382c3`](https://github.com/iterorganization/JOREK/commit/d604382c38fb9a97c2e9194ed9b085b05bc87280) and `+jorek_id` [`0fae622d7`](https://github.com/iterorganization/JOREK/commit/0fae622d7b64ce90834bef05785388c8fdd46120) (2023-04-06); colormap [`1ed02b051`](https://github.com/iterorganization/JOREK/commit/1ed02b051d0b10d5316ae7fcf67a710ce046f991) (2023-04-14); `maker` typo [`fca74a515`](https://github.com/iterorganization/JOREK/commit/fca74a51513ab8cdb6e2fbaf77893481b2a34657) (2023-06-08). The record previously cited only the baseline `963d5790a`. |

**Audit corrections (2026-12-19):**
- The out-of-bounds read is silent (garbage reconstructed particles or a segfault); only `DEBUG=1` (`-fcheck=all`) builds stop on it.
- `log10(0)` traps only in `DEBUG=1` builds (`defaults.mk` L55); in a default build L603 overwrites the value, and in debug builds the out-of-bounds check fires first. The `_<id>.h5` truncation, the `n_vertices`/`n_times` mix-up and the size-1 sign array are latent (the names are exactly 29/30 characters; both counts are 1).
- `plot_soft_pdf.py`: the transposed `matmul` crashes only if `n_momenta ≠ n_pitch` (defaults 101/101) and is numerically negligible otherwise. The underestimate is ≈611× ($2\pi \times 97.3$), not 618×.
- `plot_soft_magnetic_field.py`: the `separatrix`/`lcfs` `UnboundLocalError` is latent, because the writer always writes `separatrix` (L381).
- `plot_per_pixel_mean_variance_std.py`: the `IndexError` is real (fail-loud); the `stat_size` `TypeError` does not occur (h5py accepts an integer shape). The variance error reaches 2× only at a 50% hit fraction (about K/N in practice), and the `IndexError` fires first; the dropped `n_lens` factor is inert (`n_lens = 1`).
- The φ-sign item is plot-only and needs `do_write_particles_in_hdf5 = .true.`.
- The "65536× colormap decay" is wrong as stated: at `colormap_scaling = 0.5` with equal maxima nothing compounds, and the default 1 is inert; compounding happens as growth for values above 1 (2 over 16 files gives 65536×).
- The patch hunks for `plot_soft_pdf.py` L26–L28, `plot_soft_magnetic_field.py` L37 and `plot_camera_images.py` L154 do not match the HEAD text, and the 65536 check in `verify_part_023` is tautological.

---

## 1. Detailed Bug Cluster & Proofs

1. **`find_light_sources_contributing_to_image.f90` (`L122-L162, L416-L421, L602-L656`)**:
   - **Up to `11×` OOB reads (`L122, L160, L416-L421`)**: Sets `n_particles = sum(n_active_vertices)` across all `n_times = 11` snapshots ($\approx 11M$), then loops `do ii = 1, n_particles` inside `do jj = 1, n_times`, indexing `lights_inout%x(:, ii, jj)` whose 2nd dimension is `maxval(...)` ($\approx M$)! Also compares particles at time `jj` against flat intensities from wrong time slices.
   - **Rank-0 `int(log10(0.0))` `SIGFPE` (`L602, L651`)**: Evaluates `int(log10(real(my_id))) + 1 = int(-Inf) + 1` **before** `if (my_id == 0) n_my_id = 1`, crashing on rank 0 under `-ffpe-trap=invalid,zero`, and truncates `"_<id>.h5"` on untrimmed `filename`.
   - **Axis/arg confusion (`L152-L162`)**: Mixes `camera%n_vertices` with `camera%n_times` and passes size-1 `signs_p_parallel_gc_ref` instead of `signs_p_gc_parallel`.
2. **`plot_soft_pdf.py` (`L26-L28`, ≈`611×` density error)**:
   - `h5py` reads Fortran `pdf(n_momenta, n_pitch)` as `(n_pitch, n_momenta)`; `matmul(p_mesh**2, pdf)` crashes (`ValueError`) whenever `n_momenta != n_pitch` and contracts the wrong axis when equal!
   - Uses uniform `dxi = xi[1] - xi[0]` (`4.351e-6`) on SOFT's non-uniform $\cos\theta$ grid (mean spacing `4.320e-4`, **`99.3×` too small**) AND omits spherical factor $2\pi$ $\implies$ **≈`611×` density underestimation** (originally given as `618×`).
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
