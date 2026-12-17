# NUM-003: Transposed Bilinear Corners in SOFT Particle Restart Generator & Unclamped `y` in `L2Dinterp`

| Field | Value |
|---|---|
| **Bug ID** | `NUM-003` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/2d-bilinear-interpolation`, [`ec5d83344`](https://github.com/moulin1024/JOREK/commit/ec5d833444a06a67247f6306831dd58dee65578f)); still open in `upstream/develop` (`e0b2b812d`) |
| **Severity** | **High — Tier 1 (Transposed 2D Interpolation Weights Corrupting SOFT Runaway-Electron Restarts)** |
| **Category** | 2D Bilinear Interpolation (`particles/postprocessors/utils/`, `tools/`) |
| **Affected File(s)** | [particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90#L968-L975); [tools/mod_interp_splinear.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_interp_splinear.f90#L89-L96) |
| **Affected Models** | SOFT runaway-electron particle restart generator (`generate_particle_restart_from_SOFT`); any caller of `L2Dinterp` evaluating outside `[ty(1), ty(end)]` |
| **Trigger Conditions** | **Bug A:** Unconditional in `bilinear_interp_cartesian` whenever the field varies in both `pos_1` and `pos_2`. **Bug B:** `L2Dinterp` called with `y` outside the tabulated grid `[ty(1), ty(N)]` |
| **Git Provenance** | `383d7d1323` (2023-04-05, C. Sommariva — SOFT); `083d5fac17` (2018-05-28, Di Hu — `L2Dinterp`) |

---

## 1. Detailed Bug Description

### Bug A: Swapped Off-Diagonal Corner Indices in `bilinear_interp_cartesian` ([generate_particle_restart_from_SOFT.f90:L970-L974](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/postprocessors/utils/generate_particle_restart_from_SOFT.f90#L970-L974))
```fortran
! generate_particle_restart_from_SOFT.f90:970-974 (BUGGY on L971 and L973!)
f = (matrix(id_1(1),id_2(1))*(nodes_1(2)-pos_1)*(nodes_2(2)-pos_2) + &
    matrix(id_1(1),id_2(2))*(pos_1-nodes_1(1))*(nodes_2(2)-pos_2) + &   ! BUG: weight is for (x2, y1) = (id_1(2), id_2(1))!
    matrix(id_1(2),id_2(2))*(pos_1-nodes_1(1))*(pos_2-nodes_2(1)) + &
    matrix(id_1(2),id_2(1))*(nodes_1(2)-pos_1)*(pos_2-nodes_2(1)))/&    ! BUG: weight is for (x1, y2) = (id_1(1), id_2(2))!
    ((nodes_1(2)-nodes_1(1))*(nodes_2(2)-nodes_2(1)))
```

### Bug B: Unclamped `y` Used in `minloc` Inside `L2Dinterp` ([tools/mod_interp_splinear.f90:L92](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_interp_splinear.f90#L92))
```fortran
! tools/mod_interp_splinear.f90:89-95 (BUGGY on L92!)
iy1 = minloc(abs(ty - y), dim=1)    ! BUG: uses unclamped `y` instead of clamped `yy` (cf. L128 in L2D2interp)!
if (yy .ge. ty(iy1)) iy2 = iy1 + 1
```
*(Note: the same `ty - y` pattern also exists in `L2D2interp_grad` at `L170` and `L2D2interp_fast` at `L222` — check during follow-up cleanup.)*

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

- **SOFT-to-JOREK runaway-electron restarts:** Every cell in the 2D momentum/spatial distribution imported from SOFT gets locally transposed within each grid cell (`f(x, y) -> f(y, x)` locally!), introducing sawtooth discontinuities across every cell boundary whenever $\partial_1 f \neq \partial_2 f$.
- **`L2Dinterp`:** Potential index mismatch when `y` is out of bounds and `ty` is non-monotonic/asymmetric relative to clamped `yy`.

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
