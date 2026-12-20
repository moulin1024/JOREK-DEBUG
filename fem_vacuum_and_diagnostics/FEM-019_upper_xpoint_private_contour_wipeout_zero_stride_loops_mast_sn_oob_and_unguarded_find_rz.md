# FEM-019: Unchecked X-point contour matches, single-null grid state and wall interpolation failures

| Field | Value |
|---|---|
| **Bug ID** | `FEM-019` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Wall-Aligned & Divertor Flux-Surface Grid Construction (`grids/grid_utils/{reorder_and_clean_flux_surfaces,find_strategic_points,define_new_grid_points}.f90`, `grids/grid_xpoint_data.f90`, `grids/grid_*xpoint_wall.f90`) |
| **Affected File(s)** | [grids/grid_utils/reorder_and_clean_flux_surfaces.f90:939-1009](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L939-L1009), [grids/grid_utils/reorder_and_clean_flux_surfaces.f90:1292-1815](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L1292-L1815), [grids/grid_utils/reorder_and_clean_flux_surfaces.f90:2072-2689](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2072-L2689), [grids/grid_utils/find_strategic_points.f90:493-565](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_strategic_points.f90#L493-L565), [grids/grid_utils/define_new_grid_points.f90:594-637](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_new_grid_points.f90#L594-L637), [grids/grid_xpoint_wall.f90:1873-1878](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L1873-L1878), [grids/grid_upper_xpoint_wall.f90:1798-1803](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L1798-L1803) |
| **Affected Models** | Shared X-point grid builders for wall grids and single-null MAST non-wall grids |
| **Trigger Conditions** | Wall grids with missing contour matches or failed point location, upper single-null wall blocks, or a single-null MAST device using grid_double_xpoint. |
| **Git Provenance** | [`963ef2ab6d`](https://github.com/iterorganization/JOREK/commit/963ef2ab6d7b7bd93adb7282913d2c925ba1fb9f) (2013-10-08), [`9e1510423b`](https://github.com/iterorganization/JOREK/commit/9e1510423bf343f0cdef72d1bfffdd4e6076c7df) (2018-07-04), [`c04b49f637`](https://github.com/iterorganization/JOREK/commit/c04b49f637c34e65decb44f7b259310ef1e63cf8) (2022-07-15), [`36c33307ee`](https://github.com/iterorganization/JOREK/commit/36c33307ee58e3c55a220344a91569e266804cf7) (2026-03-02) |

---

## 1. Findings

### 1.1 Upper private flux

[Normal dispatch](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_flux_grid.f90#L40-L64) sends upper single-null wall grids without blocks to the dedicated builder. With blocks, [the shared builder](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_double_xpoint_inside_wall.f90#L97-L102) zeros `n_private` and [calls the cleaner](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_double_xpoint_inside_wall.f90#L205-L206). The alleged contour loss is incorrect. [The swap](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2592-L2603) moves the active polygon intact to the upper slot used by [main separatrix selection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L755-L763). However, the old [upper count](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_data.f90#L23-L26) lacks initialization and only double-null builds the secondary contour. Reading it as a slice bound is unsafe. With a zero old count, 128 active points become 128 upper points.

[Neither private filtering loop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L939-L1009) processes upper single-null surfaces. The first is empty and the second requires double null. Extra branches can survive until [endpoint counting](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_strategic_points.f90#L1264-L1299), which stops unless exactly two endpoints lie above the axis.

### 1.2 Part selection

Four symmetric and six asymmetric double-null loops use the difference of two part indices. [The search](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2170-L2192) exits each part after its first matching X-point element. A checked Fortran extraction with three parts and element 9 as target visited only parts 1 and 3 for `[9,9 | 2 | 9]`, as intended. With `[9,9 | 3 | 2]`, it selected (1,0) and failed at `parts_index(0)`. No match gave (0,0) and a zero-step abort. [Equal positive assignments](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/reorder_and_clean_flux_surfaces.f90#L2072-L2091) instead feed a single-part traversal, also unsafe on a miss.

### 1.3 MAST

On the separate non-wall `grid_double_xpoint` path, [both wall indices](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_strategic_points.f90#L490-L565) require double null. [Their consumer](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/define_new_grid_points.f90#L594-L637) checks only the case-sensitive `MAST` prefix. A positive single-null leg count passes an undefined surface to `find_Z_surface`. Axis radius is irrelevant. The [MAST regression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inmast_coils_600/input#L628) uses double null.

### 1.4 Interpolation

The two dedicated builders each pass one unchecked [point lookup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/find_RZ.f90#L76-L98) to [interpolation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L1058-L1064). Failure can index element zero. The claimed 22 sites are unsupported. At line 626 of `define_new_grid_points`, zero intersections skip interpolation and can leave stale coordinates.

## 2. Repair

Assign the upper polygon directly for single null, filter present private regions, validate match counts before traversal, align MAST guards and reject failed lookups. Test missing and extra branches separately.

## 3. Git history

Parent diffs show [`0b977fe4a6`](https://github.com/iterorganization/JOREK/commit/0b977fe4a6655de22a101c45ed89f1dac53e78c4) (2012-07-20) added the lower lookup, [`963ef2ab6d`](https://github.com/iterorganization/JOREK/commit/963ef2ab6d7b7bd93adb7282913d2c925ba1fb9f) (2013-10-08) the MAST mismatch and [`6ef4c73159`](https://github.com/iterorganization/JOREK/commit/6ef4c73159669f846bf6b2f89e9e258f0938a639) (2013-11-22) the double-null upper filter guard. [`9e1510423b`](https://github.com/iterorganization/JOREK/commit/9e1510423bf343f0cdef72d1bfffdd4e6076c7df) (2018-07-04) added all ten loops, [`c04b49f637`](https://github.com/iterorganization/JOREK/commit/c04b49f637c34e65decb44f7b259310ef1e63cf8) (2022-07-15) the swap and [`36c33307ee`](https://github.com/iterorganization/JOREK/commit/36c33307ee58e3c55a220344a91569e266804cf7) (2026-03-02) the upper builder.
