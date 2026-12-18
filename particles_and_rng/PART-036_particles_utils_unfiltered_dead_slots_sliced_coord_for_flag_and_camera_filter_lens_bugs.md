# PART-036: `particles/utils/*.py` Bin Unfiltered Dead/Lost Slots (`i_elm <= 0`), Truncate $Z < 0$ / $p_\parallel < 0$ Active Particles (`data > deathvalues`), & Crash on Slices/Volumes, Plus `mod_filter` Swapped Matrix Extents & Non-Root MPI Unallocated Reads

| Field | Value |
|---|---|
| **Bug ID** | `PART-036` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) — **`mod_filter_unity` Live Reproduced With `gfortran-15`**) |
| **Severity** | **High — T2 (`compare_particle_histograms.py` Bins All Dead/Wall-Lost `i_elm <= 0` Slots Into Regression Histograms & Crashes on 1D Velocity / Tuple `axis`; `plot_jorek_particles.py` Tests `data > deathvalues` Instead of `flags > deathvalues` [Silently Discarding All $Z \le 0$ / $p_\parallel \le 0$ Active Markers], Passes `spatial_slice_*` Into `'v'` Slicing, & Crashes Across Volume/Cartesian Helpers; `plot_jorek_particle_diag.py` Crashes on 1-Plot & Multi-Row Grids; & `mod_filter` / `mod_filter_unity` / `mod_pinhole_lens` Swap `(n_intervals, n_positions)` Array Extents, Leave `stencil_shape` Unallocated, & Skip Non-Root MPI Allocation)** |
| **Category** | Particle Restart Analysis Scripts & Synthetic-Camera Filter/Lens Modules (`particles/utils/*.py`, `particles/postprocessors/filters/`, `particles/postprocessors/lens/`) |
| **Affected File(s)** | [particles/utils/compare_particle_histograms.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/compare_particle_histograms.py#L9-L24), [L30-L56](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/compare_particle_histograms.py#L30-L56), [L83-L112](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/compare_particle_histograms.py#L83-L112); [particles/utils/plot_jorek_particles.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/plot_jorek_particles.py#L6-L25), [L78-L86](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/plot_jorek_particles.py#L78-L86), [L150-L169](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/plot_jorek_particles.py#L150-L169), [L295-L299](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/plot_jorek_particles.py#L295-L299); [particles/utils/plot_jorek_particle_diag.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/plot_jorek_particle_diag.py#L34-L63), [L103-L104](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/plot_jorek_particle_diag.py#L103-L104); [particles/postprocessors/filters/mod_filter.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/filters/mod_filter.f90#L84-L105), [L121-L148](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/filters/mod_filter.f90#L121-L148); [particles/postprocessors/filters/mod_filter_unity.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/filters/mod_filter_unity.f90#L31-L37), [L78-L97](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/filters/mod_filter_unity.f90#L78-L97); [particles/postprocessors/lens/mod_pinhole_lens.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/lens/mod_pinhole_lens.f90#L37-L68) |
| **Affected Models** | All particle HDF5 restart & diagnostic plotting/comparison tools (`particles/utils/`) and synthetic-camera filter/lens libraries (`particles/postprocessors/`) |
| **Trigger Conditions** | Running `compare_particle_histograms.py`, `plot_jorek_particles.py`, `plot_jorek_particle_diag.py`, or calling `mod_filter` / `mod_filter_unity` / `mod_pinhole_lens` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Live Evidence

*(Strictly distinct from [PART-022](PART-022_fast_camera_near_field_drop_exposure_pixel_scaling_and_heap_oob_bugs.md) and [PART-023](PART-023_camera_utils_11x_light_oob_soft_618x_pdf_flipped_bfield_and_stats_bugs.md) [`particles/postprocessors/utils/*`].)*

1. **`compare_particle_histograms.py` Bins Dead/Lost Slots (`i_elm <= 0`) & Crashes (`L35-L54, L111`):**
   - `mod_particle_io.f90` writes all allocated particle slots, including uninitialized (`i_elm = 0`, `x = (0,0,0)`, default `weight = 1.0`) and wall-lost (`i_elm < 0`) markers. `read_jorek_particle_restart_file` never filters `group['i_elm'] > 0` or wraps $\phi \bmod 2\pi$, corrupting `coordinate_ranges` down to `(0, 0, 0)` and biasing $L_1/L_2$ regression metrics.
   - `L39-L48` sets `ndim = ndim + 1` when `velocities.shape[0] == positions.shape[1]` (1D `velocities` of shape `(N,)` or $N = 2, 3$ markers) and crashes on `particles[3:3+velocities.shape[0], :] = velocities` (`ValueError`); `L111` calls undefined `prod(bins[axis])` (`NameError` + `TypeError` indexing Python `list` `bins` with a tuple).
2. **`plot_jorek_particles.py` Coordinate-for-Flag Substitution, Copy-Paste Velocity Slice Bug, & Volume Crashes (`L8, L13-L24, L81, L156-L165, L295-L298`):**
   - `create_phase_space_2d_sliced_histograms` (`L156-L157`) ignores `flags` (`i_elm`) and evaluates `data > deathvalues` (`data > 0`), **silently discarding 100% of active particles with $Z \le 0$ or $p_\parallel \le 0$** while retaining dead `i_elm <= 0` markers with $R > 0$!
   - `read_analyse_plot_jorek_restart` (`L296-L297`) passes `slice_data_ids=spatial_slice_ids, slice_data_intervals=spatial_slice_intervals` into the `'v'` velocity slice call instead of `velocity_slice_ids` / `velocity_slice_intervals`.
   - `cylindrical_to_cartesian` (`L8`) raises `NameError` on unimported `np` and typo `RZphip`; all four volume helpers (`L13, L16, L20, L24`) slice `r[2:]` (length $N-2$) minus `r[1:-2]` (length $N-3$), raising `ValueError: operands could not be broadcast together` (plus 2D `x[2,:]` on 1D `x`); and `homogenize_particle_structure` (`L81`) omits `'Vpar'` (`particle_gc_vpar` $\to$ `KeyError: 'v'`).
3. **`plot_jorek_particle_diag.py` (`L39-L56, L103`):**
   `subplots(nrows, ncols)` returns a scalar `Axes` when `nplots == 1` (`TypeError: 'Axes' object is not subscriptable`) and a 2D array when `nrows > 1` (`AttributeError` calling `.plot` on row `axs[idx]`), while `--ploerror` uses `type=bool` (`bool("False") == True`).
4. **Filter/Lens Matrix Dimension Swap, Unallocated `stencil_shape`, & Rank-0-Only MPI Readers (`mod_filter.f90:95, 138-146`; `mod_filter_unity.f90:31-37, 87`; `mod_pinhole_lens.f90:55-65`):**
   - `int_comp_fil_pos_matrix` and `compute_filter_unity_position_matrix` order scalar arguments `(n_intervals, n_positions)` while dimensioning `pos(n_dimensions, n_positions, n_intervals)` and `weights(n_positions, n_intervals)` — silently transposing sequence-associated memory in callers passing `(n_positions, n_intervals)` (`mod_filter_test.f90:212`).
   - `init_filter_unity` (`L31-L37`) never calls `allocate_filter` and ignores `stencil_shape_in` (live `gfortran-15` confirmed `allocated(f%stencil_shape) == .false.`).
   - `read_filter_inputs` and `read_pinhole_inputs` declare `allocatable, intent(out) :: int_param(:), real_param(:)` and allocate them only on `my_id == 0` with no `MPI_Bcast`, leaving non-root MPI ranks unallocated (`n_inputs = -1`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_036`).

---

## 3. Fix Proposals

1. Filter `active = array(group['i_elm']) > 0` and wrap `phi %= 2*pi` in `compare_particle_histograms.py`, reshape 1D `velocities` to `(1, -1)`, and use `np.prod(np.asarray(bins)[list(axis)])`.
2. In `plot_jorek_particles.py`, test `flags > deathvalues` in `slice_mask`, forward `velocity_slice_ids`/`velocity_slice_intervals` on `L296-L297`, fix `np`/`RZphi` and `r[1:]`/`r[:-1]`, and flatten `axs = np.atleast_1d(axs).ravel()` in `plot_jorek_particle_diag.py`.
3. Standardize `(n_positions, n_intervals)` in `mod_filter.f90:95` and `mod_filter_unity.f90:87`, call `allocate_filter` in `init_filter_unity`, and `MPI_Bcast` `n_inputs`, `int_param`, and `real_param` in `read_filter_inputs` / `read_pinhole_inputs`.
