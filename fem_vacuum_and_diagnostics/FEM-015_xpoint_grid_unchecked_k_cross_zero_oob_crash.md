# FEM-015: X-Point Grid Generators Unchecked `m = k_cross(i2, j2) == 0` Indexes `R_polar(0, ...)` / `Z_polar(0, ...)` (Live `DEBUG=1` Bounds Crash)

| Field | Value |
|---|---|
| **Bug ID** | `FEM-015` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`LIVE DEBUG=1` Out-of-Bounds Array Access `R_polar(0, 1:4, j2)` / `Z_polar(0, 1:4, j2)` Crashing Official `inxflow_600_novpar_TiTe_rhon_all` and Silently Reading Adjacent Heap Memory in Release Builds)** |
| **Category** | Flux-Aligned X-Point Grid Construction (`grids/`, `grids/grid_utils/`) |
| **Affected File(s)** | [grids/grid_xpoint.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint.f90#L957-L962), [L1009-L1014](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint.f90#L1009-L1014); [grids/grid_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L1089-L1094), [L1147-L1152](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_xpoint_wall.f90#L1147-L1152); [grids/grid_upper_xpoint_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L1014-L1019), [L1072-L1077](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_upper_xpoint_wall.f90#L1072-L1077); [grids/grid_utils/create_new_node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/create_new_node.f90#L29-L34) |
| **Affected Models** | **All JOREK models** building single-null or wall-extended flux-aligned X-point grids |
| **Trigger Conditions** | **Live Default** on any X-point equilibrium where a ray/flux-surface crossing lookup leaves `k_cross(i2, j2) == 0` (directly triggered on official `reg_tests/testcases/inxflow_600_novpar_TiTe_rhon_all` under `DEBUG=1`) |
| **Git Provenance** | X-point polar-ray cubic-spline node placement (`grid_xpoint*` & `create_new_node`, [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Analysis & Live `DEBUG=1` Reproduction

In all three X-point grid builders (`grid_xpoint.f90`, `grid_xpoint_wall.f90`, `grid_upper_xpoint_wall.f90`) and their shared helper `create_new_node.f90`, the crossing-segment lookup array `k_cross(i2, j2)` is zero-initialized (`0` = no crossing found on that ray/flux surface). However, when reconstructing the 1D cubic Bézier tangent along the polar ray (`R_polar(1:n_seg, 1:4, j2)`, lower bound `1`), **none** of the 7 call sites check `m > 0` before indexing `R_polar(m, ...)` and `Z_polar(m, ...)`:

```fortran
! grids/grid_xpoint.f90:957-962 (and L1009-1014; identical in grid_xpoint_wall, grid_upper_xpoint_wall, create_new_node)
 957:     m = k_cross(i2,j2)
 958:
 959:     R_cub1d = (/ R_polar(m,1,j2), 3.d0/2.d0 *(R_polar(m,2,j2)-R_polar(m,1,j2)), &
 960:                  R_polar(m,4,j2), 3.d0/2.d0 *(R_polar(m,4,j2)-R_polar(m,3,j2))  /)
 961:     Z_cub1d = (/ Z_polar(m,1,j2), 3.d0/2.d0 *(Z_polar(m,2,j2)-Z_polar(m,1,j2)), &
 962:                  Z_polar(m,4,j2), 3.d0/2.d0 *(Z_polar(m,4,j2)-Z_polar(m,3,j2)) /)
```

### Live `DEBUG=1` + MUMPS Crash Transcript
Running `jorek_model600` (`963d5790a`, compiled with `DEBUG=1`, `-fcheck=bounds,do,mem,pointer,recursion`) on official `reg_tests/testcases/inxflow_600_novpar_TiTe_rhon_all` aborts immediately during grid generation:
```text
At line 959 of file grids/grid_xpoint.f90
Fortran runtime error: Index '0' of dimension 1 of array 'r_polar' below lower bound of 1
```
In release builds (without `-fcheck=bounds`), `R_polar(0, 1:4, j2)` silently reads out-of-bounds memory before `R_polar(1, :, j2)` (which belongs to either `j2 - 1` or adjacent heap allocations), feeding garbage control points into `CUB1D` and silently corrupting the tangential Bézier derivatives `(dR/dt, dZ/dt)` of X-point mesh nodes!

---

## 2. Minimal Reproduction

1. **Analytical / Unit Check:** Run `python3 verification/verify_all_derivations.py` (test `verify_fem_015`).
2. **Live `DEBUG=1` JOREK Reproduction:** Build `jorek_model600` (`DEBUG=1`, `with_TiTe=.true., with_neutrals=.true.`) and run `reg_tests/testcases/inxflow_600_novpar_TiTe_rhon_all/input` $\to$ deterministic Fortran bounds crash at `grids/grid_xpoint.f90:959`.

---

## 3. Fix Proposals

1. In `grids/grid_xpoint.f90` (`L957`, `L1009`), `grids/grid_xpoint_wall.f90` (`L1089`, `L1147`), `grids/grid_upper_xpoint_wall.f90` (`L1014`, `L1072`), and `grids/grid_utils/create_new_node.f90` (`L29`): assert `m >= 1 .and. m <= size(R_polar, 1)` immediately after `m = k_cross(i2, j2)`.
2. Fix the upstream crossing search (`find_crossing`) so missing/tangent boundary intersections either clamp cleanly to the nearest valid segment or report a clean diagnostic error instead of leaving `k_cross(i2, j2) = 0`.
