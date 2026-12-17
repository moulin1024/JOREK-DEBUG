# NUM-003: Transposed Bilinear Corners in SOFT Particle Restart Generator (`generate_particle_restart_from_SOFT.f90`)

| Field | Value |
|---|---|
| **Bug ID** | `NUM-003` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/2d-bilinear-interpolation`, [`ec5d83344`](https://github.com/moulin1024/JOREK/commit/ec5d833444a06a67247f6306831dd58dee65578f)); still open in `upstream/develop` (`963d5790a`) |
| **Severity** | **Medium — T3 (Standalone Post-Processing Utility; Transposed 2D Bilinear Weights in SOFT Restarts)** |
| **Category** | 2D Bilinear Interpolation (`particles/postprocessors/utils/`) |
| **Affected File(s)** | [particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90#L968-L975) *(Note: `tools/mod_interp_splinear.f90:L92` is cosmetic consistency only, not a bug; the real `mod_interp_splinear.f90` bug is `L2D2interp_grad` `L182`, tracked in [FEM-001](../fem_vacuum_and_diagnostics/FEM-001_interp_derivatives_and_stellarator_open_bc.md))* |
| **Affected Models** | Standalone SOFT runaway-electron particle restart utility (`generate_particle_restart_from_SOFT`) |
| **Trigger Conditions** | Unconditional in `bilinear_interp_cartesian` whenever the field varies in both `pos_1` and `pos_2` |
| **Git Provenance** | [`383d7d1323`](https://github.com/iterorganization/JOREK/commit/383d7d13230c6ff7e0197874012ed4a9f49fbf59) (2023-04-05 — SOFT) |

---

## 1. Detailed Bug Description

### Bug A: Swapped Off-Diagonal Corner Indices in `bilinear_interp_cartesian` ([generate_particle_restart_from_SOFT.f90:L970-L974](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90#L970-L974))
```fortran
! generate_particle_restart_from_SOFT.f90:970-974 (BUGGY on L971 and L973!)
f = (matrix(id_1(1),id_2(1))*(nodes_1(2)-pos_1)*(nodes_2(2)-pos_2) + &
    matrix(id_1(1),id_2(2))*(pos_1-nodes_1(1))*(nodes_2(2)-pos_2) + &   ! BUG: weight is for (x2, y1) = (id_1(2), id_2(1))!
    matrix(id_1(2),id_2(2))*(pos_1-nodes_1(1))*(pos_2-nodes_2(1)) + &
    matrix(id_1(2),id_2(1))*(nodes_1(2)-pos_1)*(pos_2-nodes_2(1)))/&    ! BUG: weight is for (x1, y2) = (id_1(1), id_2(2))!
    ((nodes_1(2)-nodes_1(1))*(nodes_2(2)-nodes_2(1)))
```

### Note on `L2Dinterp` ([tools/mod_interp_splinear.f90:L92](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_splinear.f90#L92)) — *Not a Bug (Consistency Only)*
Although `L2Dinterp` computes `iy1 = minloc(abs(ty - y), dim=1)` instead of `ty - yy`, lines `L93-L96` and `L100` all use clamped `yy`. For any strictly monotone grid `ty` (all callers in `mod_coronal.f90` pass monotone tables), the grid point nearest an out-of-range `y` is identical to the endpoint nearest clamped `yy`, so changing `y` to `yy` produces zero behavioral change (consistency tidying only). The real bug in `tools/mod_interp_splinear.f90` is `L2D2interp_grad(..., dim=2)` at `L182` (tracked in [FEM-001 §1.4](../fem_vacuum_and_diagnostics/FEM-001_interp_derivatives_and_stellarator_open_bc.md)).

---

## 2. Mathematical Derivation & Proof

Let $\xi = \frac{x - x_1}{x_2 - x_1} \in [0, 1]$ and $\eta = \frac{y - y_1}{y_2 - y_1} \in [0, 1]$. The exact 2D bilinear interpolant is:
$$f_{\text{exact}}(\xi, \eta) = (1-\xi)(1-\eta)\,f_{11} + \xi(1-\eta)\,f_{21} + (1-\xi)\eta\,f_{12} + \xi\eta\,f_{22},$$
which satisfies the cardinal node identities $f(1, 0) = f_{21}$ and $f(0, 1) = f_{12}$.

With the swapped off-diagonal corners in `L971` and `L973`, the code instead evaluates:
$$f_{\text{bug}}(\xi, \eta) = (1-\xi)(1-\eta)\,f_{11} + \xi(1-\eta)\,f_{12} + (1-\xi)\eta\,f_{21} + \xi\eta\,f_{22} = f_{\text{exact}}(\eta, \xi)!!$$

### Concrete Error on a Linear Function $f(x, y) = a x + b y$ on $[0, 1]^2$
- Exact: $f_{\text{exact}}(\xi, \eta) = a\xi + b\eta$.
- Buggy: $f_{\text{bug}}(\xi, \eta) = a\eta + b\xi$.
- Pointwise error:
  $$f_{\text{bug}}(\xi, \eta) - f_{\text{exact}}(\xi, \eta) = (b - a)(\xi - \eta)!$$
  At the cell corners $(1, 0)$ and $(0, 1)$, it returns the **wrong corner value** ($f_{12}$ at $(x_2, y_1)$ and $f_{21}$ at $(x_1, y_2)$), producing **jump discontinuities across every cell edge**!

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_num_003`).
2. **JOREK FRUIT Unit Test (updated on branch `bugfix/2d-bilinear-interpolation`):** [tools/tests/mod_l2d_interp_spec_test.f90](https://github.com/moulin1024/JOREK/blob/ec5d833444a06a67247f6306831dd58dee65578f/tools/tests/mod_l2d_interp_spec_test.f90).

---

## 4. Impact Analysis

- **SOFT-to-JOREK runaway-electron restarts (standalone post-processing utility):** Every cell in the 2D momentum/spatial distribution imported from SOFT gets locally transposed within each grid cell (`f(x, y) -> f(y, x)` locally!), introducing sawtooth discontinuities across every cell boundary whenever $\partial_1 f \neq \partial_2 f$.

---

## 5. Fix Proposal (Branch `bugfix/2d-bilinear-interpolation`, `ec5d83344`)

```diff
--- a/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90
+++ b/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90
@@ -968,9 +968,9 @@ mesh_1,mesh_2,matrix) result(f)
   f = (matrix(id_1(1),id_2(1))*(nodes_1(2)-pos_1)*(nodes_2(2)-pos_2) + &
-      matrix(id_1(1),id_2(2))*(pos_1-nodes_1(1))*(nodes_2(2)-pos_2) + &
+      matrix(id_1(2),id_2(1))*(pos_1-nodes_1(1))*(nodes_2(2)-pos_2) + &
       matrix(id_1(2),id_2(2))*(pos_1-nodes_1(1))*(pos_2-nodes_2(1)) + &
-      matrix(id_1(2),id_2(1))*(nodes_1(2)-pos_1)*(pos_2-nodes_2(1)))/&
+      matrix(id_1(1),id_2(2))*(nodes_1(2)-pos_1)*(pos_2-nodes_2(1)))/&
       ((nodes_1(2)-nodes_1(1))*(nodes_2(2)-nodes_2(1)))

--- a/tools/mod_interp_splinear.f90
+++ b/tools/mod_interp_splinear.f90
@@ -89,7 +89,7 @@ if (xx .ge. tx(ix1)) ix2 = ix1 + 1 ! find other index
-iy1 = minloc(abs(ty - y), dim=1)
+iy1 = minloc(abs(ty - yy), dim=1)
```
