# FEM-009: `LIVE DEFAULT` `tg02a` OOB Read / SIGSEGV, `find_crossing_on_surface_piece` False Convergence, `find_RZ` Unallocated `i_elms` Crash, `mod_polygon` Inverted Ray-Cast, `SPLINE` $N=3$ Error, & Surface-Search Bugs

| Field | Value |
|---|---|
| **Bug ID** | `FEM-009` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Spline OOB & X-Point Intersection False Convergence, Unallocated Array UB/Crash in `find_RZ`, Broken Polygon Point-in-Wall Ray-Casting Across Particles/Camera/Grids, & Surface-Finder Branch-Cut/NaN/OOB Failures)** |
| **Category** | Grid Spline, Polygon Ray-Casting, & Coordinate-Search Utilities (`grids/grid_utils/`) |
| **Affected File(s)** | [grids/grid_utils/mod_spline_routines.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_spline_routines.f90#L58-L70); [grids/grid_utils/spline.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/spline.f90#L71-L78), [L115-L123](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/spline.f90#L115-L123); [grids/grid_utils/mod_polygon.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_polygon.f90#L31-L38); [grids/grid_utils/check_point_is_inside_wall_contour.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/check_point_is_inside_wall_contour.f90#L51-L56); [grids/grid_utils/find_crossing_on_surface_piece.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_crossing_on_surface_piece.f90#L208-L247); [grids/grid_utils/find_crossing.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_crossing.f90#L23-L28); [grids/grid_utils/find_RZ.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_RZ.f90#L19-L21), [L77-L94](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_RZ.f90#L77-L94), [L202-L220](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_RZ.f90#L202-L220); [tools/mod_no_tree.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_no_tree.f90#L162-L172); [tools/mod_quadtree.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_quadtree.f90#L484-L511); [grids/grid_utils/find_theta_surface.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_theta_surface.f90#L38-L40), [L106-L126](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_theta_surface.f90#L106-L126); [grids/grid_utils/find_Z_surface.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_Z_surface.f90#L70-L112); [grids/grid_utils/find_R_surface.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_R_surface.f90#L69-L111); [grids/grid_utils/find_wall_crossing.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_wall_crossing.f90#L30-L91) |
| **Affected Models** | **All JOREK models** (`define_boundary`, `jorek_to_helena`, `grid_flux_surface`, `grid_xpoint*`, `grid_inside_wall`, `mod_particle_wall_interaction`, `jorek2_fast_camera`, `find_RZ` with `USE_NO_TREE`/`USE_QUADTREE`, and stellarator `find_RZ`) |
| **Trigger Conditions** | **Live Default (Bugs 1, 4):** Every boundary spline evaluation near $x \to x_0(n)^-$ (`tg02a`, `ix <= 0`) and every X-point flux-surface/ray intersection (`find_crossing_on_surface_piece`). **Live Opt-In:** `mod_polygon` / `check_point_is_inside_contour` on any query aligned with a horizontal wall edge or local $Z$-extremum vertex (Bug 3); `find_RZ` compiled with `USE_NO_TREE`/`USE_QUADTREE` on out-of-box queries or OpenMP regions (Bug 5); `SPLINE` with `TYP=0, N=3` (Bug 2); `find_{theta,R,Z}_surface` / `find_wall_crossing` near $\theta = 0, \pm\pi/2, 2\pi$ (Bug 6) |
| **Git Provenance** | [`8d7eb4747`](https://github.com/iterorganization/JOREK/commit/8d7eb4747f213c05e7396efa296fee41007b0777) (2026-07-31, `mod_spline_routines.f90`), [`c25402c66`](https://github.com/iterorganization/JOREK/commit/c25402c6693188acccf736b40d72c319220ad48c) (2016-10-10, `spline.f90`), [`b3f4a4b16`](https://github.com/iterorganization/JOREK/commit/b3f4a4b16e5d37b9336f015f8263603dd4a9b8b9) (2025-11-11, `mod_polygon.f90`), [`f8b59534a`](https://github.com/iterorganization/JOREK/commit/f8b59534a5eadcd695870e0dc72e967cdb2b7b37) (2026-07-31, `find_crossing_on_surface_piece.f90`, `find_RZ.f90`), [`01c28aa1d`](https://github.com/iterorganization/JOREK/commit/01c28aa1d2c8a089bde537bf3814fc457e4ccc49) (2020-08-31, `find_wall_crossing.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT`: `tg02a` OOB Read `x0(n+1)` & Runaway Loop to SIGSEGV (`mod_spline_routines.f90:58-70`)
`tg02a` is called directly by `define_boundary.f90:178` (`ix = -1`) and `jorek_to_helena.f90:215` (`ix = 0`). At `L59-60`:
```fortran
if (ix .gt. 0) j = max(min(ix,n-1),1)
if (ix .le. 0) j = (x-x0(1))/(x0(n)-x0(1))*(n-1)+1 ! initial guess of value
```
When `ix <= 0`, `j` is **not clamped** to `[1, n-1]`. Because IEEE-754 double precision rounds `(x - x0(1)) / (x0(n) - x0(1))` to exactly `1.0d0` for `x = nextafter(x0(n), -inf) < x0(n)` (for example on $[-\pi, +\pi]$ for **every** $n$, and on $[0, 2\pi]$ for $n \in \{65, 129, 257, \dots\}$), the integer truncation yields **`j = n`**. The loop at `L63` immediately evaluates `if (x .gt. x0(j+1))` $\to$ out-of-bounds read of **`x0(n+1)`**; if adjacent memory is smaller than `x` (such as zero-filled or negative data), `j` increments without bound (`n+1, n+2, ...`) until SIGSEGV.

### 1.2 `SPLINE` Not-a-Knot (`TYP = 0`) Fails on $N = 3$ with 25% Error & Uninitialized `C(3)` (`spline.f90:71-78, 115, 120-123`)
Called live by `grid_flux_surface.f90:121`. For $N = 3$, `N - 2 = 1`, so `A(1)` and `A(N-2)` alias the **same** scalar entry (likewise `D(1)` and `D(N-2)`):
- `L72-73` multiplies `A(1)` by **both** $\frac{h_2}{h_1+h_2}$ and $\frac{h_1}{h_1+h_2}$ instead of forming the single quadratic condition $c_1 = c_2 = c_3 = \frac{1}{h_1+h_2}(\frac{y_3-y_2}{h_2} - \frac{y_2-y_1}{h_1})$.
- `L74-75` subtracts both `H(1)` and `H(2)` from `D(1)`, leaving $D(1) = h_1 + h_2$ while $A(1) = 3\,\frac{h_1 h_2}{(h_1+h_2)^2}\Delta$.
- For $y = x^2$ on $x = [0, 1, 2]$ ($h_1 = h_2 = 1$, exact $c_2 = y''/2 = 1$), `SPLINE` computes $A(1) = 6 \cdot \frac{1}{2} \cdot \frac{1}{2} = 1.5$, $D(1) = 2.0 \implies C(2) = \mathbf{0.75}$ (**25% error**)!
- At `L115`, `DCOPY(1, A, 1, C(2), 1)` initializes only `C(2)`, so `L121` (`C(1) = C(2) + H(1)*(C(2)-C(3))/H(2)`) reads **uninitialized `C(3)`** before `L122` writes it!

### 1.3 `mod_polygon.f90:31-38` & `check_point_is_inside_wall_contour.f90:51-56`: Inverted Ray-Cast on All Horizontal & Extremum Wall Vertices
Used live across `mod_particle_wall_interaction.f90:1310`, `grid_inside_wall`, `jorek2_fast_camera`, and `reorder_and_clean_flux_surfaces`:
```fortran
if ( (z .ge. min(z1,z2)) .and. (z .le. max(z1,z2)) .and. (r .lt. max(r1,r2)) ) then
  if (z1 .ne. z2) then
    xinters = (z-z1)*(r2-r1)/(z2-z1) + r1
    if ((r .lt. xinters) .and. (z .ne. z2)) then
      counter = counter + 1
    endif
  endif
endif
```
Excluding only `z /= z2` (the directed edge endpoint) instead of the upper vertex of each edge `(z1 > z) .neqv. (z2 > z)` breaks topological parity on **every** horizontal edge and every local $Z$-extremum vertex:
- On the unit square $[(0,0), (1,0), (1,1), (0,1)]$, querying the strictly exterior point **$(r, z) = (-5, 1)$** skips `(1,0)->(1,1)` (`z == z2`) and `(1,1)->(0,1)` (`z1 == z2`), but **counts `(0,1)->(0,0)`** (`z = 1 /= 0 = z2`), returning `counter = 1` (odd) $\implies$ **`inside_polygon = .true.`**!
- Querying **$(r, z) = (-5, 0)$** similarly counts only `(1,0)->(1,1)` (`counter = 1`) $\implies$ **`inside_polygon = .true.`**!
- Every particle, ray, or flux-surface point to the left of a horizontal limiter/divertor baffle or local vertical wall peak is misclassified as inside the wall (or outside when inside).

### 1.4 `LIVE DEFAULT`: `find_crossing_on_surface_piece.f90:208-247` False Convergence (`ifail = 0`) & `find_crossing.f90:23-28` Uninitialized `ielm_flux`
1. **Spurious `ifail = 0` on disjoint collinear segments (`find_crossing_on_surface_piece.f90:211-247`):** When two segments are parallel/collinear, the $2\times 2$ Jacobian determinant `dis = 0`. Replacing `if (dis .eq. 0.d0) dis = 1.d-10` does **not** rescue a collinear residual: when the numerator $(J_{22} p_1 - J_{12} p_2, J_{11} p_2 - J_{21} p_1) = (0, 0)$ (exact for **any** two collinear segments regardless of separation!), the code computes `p = (0, 0)`, `errx = 0.0 <= tolx`, and immediately returns **`ifail = 0`** with a bogus midpoint `(R_out, Z_out)` and stale `(RR_tht, ZZ_tht)` **without checking `errf <= tolf`**! Even segments separated by **3 m** return `ifail = 0`!
2. **Uninitialized `ielm_flux` (`find_crossing.f90:23-28`):** When `i_start == i_stop`, `find_crossing` sets `ifail = 9` and returns without initializing `ielm_flux` (which callers such as `define_central_grid`/`define_leg_grid` pass straight into `interp_RZ` — see [FEM-011](FEM-011_update_boundary_types_and_central_leg_final_grid_bugs.md)).

### 1.5 `find_RZ.f90:19-21, 77-94, 202-220` + `tools/mod_no_tree.f90:162-172` & `tools/mod_quadtree.f90:484-511`
1. **Unallocated `i_elms` UB/Crash (`find_RZ.f90:78-94`, `mod_no_tree.f90:162-172`, `mod_quadtree.f90:484-511`):** Both `elements_containing_point_no_tree` and `elements_containing_point_quadtree` return early **without allocating `i_elms`** when the query lies outside the bounding box or hits an empty quadtree leaf (unlike `mod_element_rtree`, which allocates size 0). `find_RZ_general` then executes `do k = 1, size(i_elms)` and `checked_elms = size(i_elms)` on an **unallocated allocatable array** (Fortran UB / segfault). In addition, `mod_no_tree.f90:162` declares `logical :: do_filter = .true.` (implicit `SAVE`), creating an OpenMP data race if called concurrently with mixed optional `filter` arguments.
2. **Missing stellarator $\phi$ wrapping (`find_RZ.f90:19-21`):** Unlike `find_RZP` (`L41`), `find_RZ` passes `phi = 2*pi*(i_plane_rtree-1)/(n_period*n_plane)` directly to `find_RZ_general` without folding modulo $2\pi / n_{\text{coord\_period}}$.
3. **Pre-step `(R_out, Z_out)` with post-step clamped `(s_out, t_out)` (`find_RZ.f90:202-220`):** After clamping `x = min(max(x + p, 0.d0), 1.d0)`, `L207-219` checks only `errx <= tolx` (never `errf <= tolf`) and returns the **pre-step** `RRg1, ZZg1` paired with the **post-step clamped** `(s_out, t_out)`.

### 1.6 `find_theta_surface`, `find_Z_surface`, `find_R_surface`, & `find_wall_crossing`
- **`find_theta_surface.f90:38-40, 106, 116-126`:** `if (abs(tht_tmp - tht_find) .lt. 1.d-4)` rejects valid crossings across the $0/2\pi$ branch cut (`|0 - 2*pi| = 6.28 >> 1e-4`), divides by `dtheta_dt` without zero guard (`L106`), and stores only one cubic root while incrementing `n_find` without checking the size-8 stack buffer `t_find(8)`.
- **`find_Z_surface.f90:70-112` & `find_R_surface.f90:69-111`:** `find_Z_surface:90` tests step-limiter `if (delta_t .le. 0.25) t = t + delta_t` without `abs(...)` (unlike `find_R_surface:89` `abs(delta_t) .le. 0.25`, accepting arbitrarily large negative steps `delta_t < -0.25` unguarded!), both routines check `delta_t` before initialization when `dZ_dt == 0` / `dR_dt == 0`, both discard 2nd/3rd cubic roots (`L104-112`), and neither guards `n_find <= 8`.
- **`find_wall_crossing.f90:30-91`:** Computes `slope = tan(tht_p)` (blowing up at vertical rays $\theta = \pm\pi/2, 3\pi/2$), divides by `slope - slope_wall` without checking parallel segments (NaN/`Inf`), and **mutates caller argument `tht_p`** (`intent` omitted) when shifting by $\pm 2\pi$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_009`), which proves:
1. `tg02a`: `x = nextafter(pi, -inf)` on $[-\pi, \pi]$ yields `j = n` (`x0(n+1)` OOB) for every $n$.
2. `SPLINE` (`TYP=0, N=3`): exact $y = x^2$ yields `C(2) = 0.75` vs exact `1.0` (25% error) and reads uninitialized `C(3)`.
3. `mod_polygon`: exterior points `(-5, 1)` and `(-5, 0)` on the unit square both return `.true.` (`counter = 1`).
4. `find_crossing_on_surface_piece`: collinear disjoint segments $[0,1]\times\{0\}$ and $[4,5]\times\{0\}$ (3 m apart!) produce `p = (0, 0)`, `errx = 0`, false `ifail = 0`.

---

## 3. Fix Proposals

1. **`mod_spline_routines.f90:60`:** Clamp `j = max(min(int((x-x0(1))/(x0(n)-x0(1))*(n-1)) + 1, n-1), 1)`.
2. **`spline.f90:71-78, 120-123`:** Handle `N == 3` explicitly as the unique interpolating quadratic (`C(1:3) = ((Y(3)-Y(2))/H(2) - (Y(2)-Y(1))/H(1)) / (H(1)+H(2))`).
3. **`mod_polygon.f90` & `check_point_is_inside_wall_contour.f90`:** Replace the loop condition with standard half-open upper-vertex exclusion: `if ((z1 > z) .neqv. (z2 > z)) then; xinters = (z-z1)*(r2-r1)/(z2-z1) + r1; if (r < xinters) counter = counter + 1; end if`.
4. **`find_crossing_on_surface_piece.f90` & `find_crossing.f90`:** Abort Newton iteration on `abs(dis) < 1.d-14` (do not substitute `1.d-10`), require `errf <= tolf` before setting `ifail = 0`, and initialize `ielm_flux = 0` at entry to `find_crossing`.
5. **`find_RZ.f90`, `mod_no_tree.f90`, `mod_quadtree.f90`:** Always `allocate(i_elms(0))` on empty query results, remove implicit `SAVE` on `do_filter`, fold `phi` modulo `2*pi/n_coord_period` in `find_RZ`, and re-evaluate `(RRg1, ZZg1)` and check `errf <= tolf` after clamping `x`.
6. **`find_{theta,R,Z}_surface.f90` & `find_wall_crossing.f90`:** Use wrapped angular distance `abs(atan2(sin(d), cos(d)))`, guard derivatives & `abs(delta_t)`, cap `n_find <= 8`, and formulate ray-wall intersection parametrically using `(cos(tht_p), sin(tht_p))` with `intent(in) :: tht_p`.
