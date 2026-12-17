# FEM-004: `LIVE DEFAULT` `RZ_minmax` & `root.f90` Dropping 2nd Cubic Extrema & All Quadratic Curved-Edge Bulges, `RZP_minmax` `intent(out) phi` UB, & `mod_element_rtree` 3D Bugs

| Field | Value |
|---|---|
| **Bug ID** | `FEM-004` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Undersized Element Bounding Boxes Dropping Valid Elements in R-Tree / `find_RZ`, Plus Stellarator `intent(out) phi` `sNaN`/UB & Unclamped Newton)** |
| **Category** | FEM Element Bounding Boxes & Spatial R-Tree (`diagnostics/RZ_minmax.f90`, `solvers/root.f90`, `tools/mod_element_rtree.f90`) |
| **Affected File(s)** | [diagnostics/RZ_minmax.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/RZ_minmax.f90#L1-L29), [L65-L69](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/RZ_minmax.f90#L65-L69), [L110-L128](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/RZ_minmax.f90#L110-L128); [solvers/root.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/root.f90#L9-L18); [tools/mod_element_rtree.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_element_rtree.f90#L373-L388), [L592-L601](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_element_rtree.f90#L592-L601), [L678-L691](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_element_rtree.f90#L678-L691), [L725-L728](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_element_rtree.f90#L725-L728) |
| **Affected Models** | **All tokamak & stellarator JOREK models** (`RZ_minmax` feeds `mod_element_rtree`, `mod_quadtree`, `mod_no_tree`, and `find_RZ`/`find_RZP` used by particles, pellets, field lines, equilibrium, & diagnostics) |
| **Trigger Conditions** | **Live Default (Bugs 1–2):** Any curved/bowed quadratic or S-shaped cubic element edge (ubiquitous on flux-surface-aligned tokamak & stellarator grids). **Live Default in `STELLARATOR_MODEL` (Bugs 3–6):** Every 3D R-tree build and query (`populate_element_rtree_3D`, `nearby_elements`, `elements_containing_point`) |
| **Git Provenance** | [`9716283f5`](https://github.com/iterorganization/JOREK/commit/9716283f56ad852086c3ea5fa0891e4d852f7d25) (2010-12-08, `root.f90`), [`b2344a8a2`](https://github.com/iterorganization/JOREK/commit/b2344a8a26a0d9aa0785918ba827801b54b61b71) (2026-01-27, `RZ_minmax.f90`), [`beae9eeab`](https://github.com/iterorganization/JOREK/commit/beae9eeabb6c2d5656cdbfd99342182c359f4c29) (2026-09-24, `mod_element_rtree.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `RZ_minmax_general` Drops the 2nd Interior Extremum of Every S-Shaped Cubic Edge (`diagnostics/RZ_minmax.f90:L116-L126`)
```fortran
IF (DET .GE. 0.d0) THEN
  R = ROOT(AA,BB,CC,DET,1.d0)
  IF (ABS(R) .GT. 1.d0) THEN
    R = ROOT(AA,BB,CC,DET,-1.d0)
  ENDIF
  IF (ABS(R) .LE. 1.d0) THEN
    CALL CUB1D(PSIM,PSIMR,PSIP,PSIPR,R,PSMIMA,DUMMY)
    psma = max(psma,psmima)
    psmi = min(psmi,psmima)
  ENDIF
ENDIF
```
When the derivative $X'(S) = A S^2 + B S + C = 0$ has **two** distinct roots $R_+, R_- \in [-1, 1]$, `ABS(R_+) <= 1.d0` causes the `IF (ABS(R) .GT. 1.d0)` block to be **skipped**, never evaluating $X(R_-)$!
- **Concrete proof:** Consider the cubic Hermite edge $X(S) = S(S^2 - 1)$ on $S \in [-1, 1]$ (`PSIM = 0, PSIP = 0, PSIMR = 2, PSIPR = 2`). Here $A = 3, B = 0, C = -1, \Delta = 12$. `ROOT(3, 0, -1, 12, +1) = +1/\sqrt{3} \approx +0.5774` gives $X(R_+) = -0.3849$. Because $|R_+| \le 1$, `R_- = -1/\sqrt{3}` is **never checked**, leaving `psimax = 0.0` instead of **`+0.3849`** — cutting off the entire upper lobe of the element from its R-tree bounding box!

### 1.2 `solvers/root.f90` Drops the Interior Vertex of EVERY Quadratic Curved Edge (`solvers/root.f90:L9-L12`)
```fortran
if(((B .EQ. 0.D0) .and. (D .EQ. 0.D0)) .or. (A .eq. 0.D0)) then
 root = 1.d20 ! ill defined
 return
endif
```
For **any symmetric bowed/parabolic curved element edge** (where `PSIM = PSIP` and `PSIMR = -PSIPR`, standard along curved tokamak flux-surface and wall arcs!), the cubic coefficient vanishes identically:
$$A = \frac{3}{4}(\text{PSIM} + \text{PSIMR} - \text{PSIP} + \text{PSIPR}) = 0, \qquad B = \frac{-\text{PSIMR} + \text{PSIPR}}{2} = -\text{PSIMR} \neq 0, \qquad C = 0.$$
The derivative is linear ($B S + C = 0$) with an **exact interior extremum** $S^* = -C/B \in [-1, 1]$ (e.g., $S^* = 0$ with bulge $\Delta X = \text{PSIMR}/2$)! Yet `root.f90:9` rejects `A == 0.d0` and returns `1.d20`, **discarding the entire curved bulge of every parabolic element edge**! Any particle, pellet, or field-line query falling inside the curved bulge outside the straight chord between vertices is missed by the R-tree and returns `find_RZ` `ifail = 99`!

### 1.3 `RZP_minmax` Declares `phi` as `intent(out)` (`diagnostics/RZ_minmax.f90:L16-L29`)
```fortran
subroutine RZP_minmax(node_list,element_list,i_elm,phi,Rmin,Rmax,Zmin,Zmax)
  ...
  real*8, intent(out) :: Rmin, Rmax, Zmin, Zmax, phi
  call RZ_minmax_general(node_list,element_list,i_elm,phi,Rmin,Rmax,Zmin,Zmax)
```
Called on every slice of `populate_element_rtree_3D` (`mod_element_rtree.f90:592, 600`) with `phi_planes(j)`, declaring `phi` as `intent(out)` makes `phi` **undefined on entry** by the Fortran standard — setting `phi = sNaN` under `-finit-real=snan` / `DEBUG=1` and permitting compilers to optimize out the caller's value! In addition, `RZ_minmax_general:65-69` calls `find_variable_minmax` for `n_order >= 5` **without passing `phi`**, ignoring 3D stellarator geometry for quintic elements; and `RZ_minmax:2, 13` imports `i_plane_rtree` yet hardcodes `phi = 0.d0`.

### 1.4 `tools/mod_element_rtree.f90`: Clamp-After-Copy in `solve_newton_2d`, Hardcoded `phi=0` in `nearby_elements`, & Unwrapped `phi` (`L373-L388, L678-L691, L725-L728`)
1. **Clamp-after-copy (`L374-388`):** `solve_newton_2d` assigns `t_loc = var_curr` / `s_loc = var_curr` at `L376-378` **before** clamping `var_curr` to `[0, 1]` at `L383-384`, then passes unclamped `(s_loc, t_loc)` directly to `interp_RZP`!
2. **`nearby_elements` plane mismatch (`L678-691`):** Computes `vertices` in plane `i_plane_rtree` (`get_vertex_pos_in_rtree_plane`), then under `STELLARATOR_MODEL` queries `min_bb(3) = max_bb(3) = 0.d0` instead of `phi_rtree`!
3. **Unwrapped `phi` (`L725-728`):** `elements_containing_point` inserts raw `phi` into `min_bb(3)/max_bb(3)` without wrapping modulo `2*pi / n_coord_period`, returning **0 elements** for any query with $\phi < 0$ or $\phi > 2\pi / n_{\text{coord\_period}}$!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_004`).

---

## 3. Fix Proposals

1. In `diagnostics/RZ_minmax.f90:116-126`: evaluate **both** `R1 = ROOT(AA,BB,CC,DET,+1.d0)` and `R2 = ROOT(AA,BB,CC,DET,-1.d0)` independently (removing `IF (ABS(R) .GT. 1.d0)`), and handle `abs(AA) == 0.d0` directly via `R = -CC / BB` when `BB /= 0.d0` (also fix `solvers/root.f90:9` to return `-C/B` when `A == 0 .and. B /= 0`).
2. Change `phi` to `real*8, intent(in) :: phi` in `RZP_minmax` (`L26`), pass `phi` into quintic minmax, and compute `phi` from `i_plane_rtree` in `RZ_minmax`.
3. In `tools/mod_element_rtree.f90`: clamp `var_curr` *before* assigning `s_loc`/`t_loc` (`L374-384`), use `phi_rtree` in `nearby_elements:689-690`, and wrap `phi_mod = modulo(phi, 2.d0*PI/n_coord_period)` in `elements_containing_point:726-727`.
