# FEM-006: `LIVE DEFAULT` `grid_polar_bezier` Spurious `* drm` in $\partial\psi/\partial r$, `grid_flux_surface` Inverted `RTT/STT` Curvature & Missing `dpsi_dss` Term, `grid_bezier_square[_polar]` OOB/Tangent Flips, `meshac2`, & `define_boundary`

| Field | Value |
|---|---|
| **Bug ID** | `FEM-006` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Zeroed/Scrambled Initial $\partial\psi/\partial r$ Modes, Inverted Polar Curvature & Zeroed `dpsi_dss` in `grid_flux_surface`, Negative OOB & Folded Elements in `grid_bezier_square_polar`, & Truncated Accumulated Square Grids)** |
| **Category** | Polar, Flux-Surface, Square, & Square-Polar Mesh Builders (`grids/grid_polar_bezier.f90`, `grids/grid_flux_surface.f90`, `grids/grid_bezier_square*.f90`, `grids/define_boundary.f90`, `grids/grid_utils/meshac2.f90`) |
| **Affected File(s)** | [grids/grid_polar_bezier.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_polar_bezier.f90#L122-L188); [grids/grid_flux_surface.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_flux_surface.f90#L125-L128), [L263-L279](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_flux_surface.f90#L263-L279), [L340-L341](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_flux_surface.f90#L340-L341), [L479-L497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_flux_surface.f90#L479-L497), [L555-L586](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_flux_surface.f90#L555-L586); [grids/grid_bezier_square.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_bezier_square.f90#L57-L89); [grids/grid_bezier_square_polar.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_bezier_square_polar.f90#L59-L72), [L163](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_bezier_square_polar.f90#L163), [L178](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_bezier_square_polar.f90#L178), [L254-L269](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_bezier_square_polar.f90#L254-L269), [L310-L312](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_bezier_square_polar.f90#L310-L312), [L343-L358](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_bezier_square_polar.f90#L343-L358); [grids/grid_utils/meshac2.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/meshac2.f90#L27-L57), [L89-L119](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/meshac2.f90#L89-L119); [grids/define_boundary.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/define_boundary.f90#L52-L85) |
| **Affected Models** | **All JOREK models** using polar initial grids (`grid_polar_bezier`), flux-surface grids (`grid_flux_surface`), square/square-polar grids (`grid_bezier_square[_polar]`), or `manipulate_psi_map` |
| **Trigger Conditions** | **Live Default (Bug 1a):** Polar initial grids (`core/mod_initial_grid.f90:64`) whenever `mf >= 4` and $m \ge 2$ flux modes `fpsi(3:) /= 0`; **Live Unconditional (`grid_flux_surface`):** Element OOB write at `L583-585` (`i == nrnew`), plus `n_order >= 5` / `refinement` (Bug 2). **Live Opt-In:** `acentre > 0` (`grid_bezier_square_polar`, Bugs 1b & 4); `grid_bezier_square` with `grid_accumulation` / non-zero `SG(1)` in `meshac2` (Bug 3); `manipulate_psi_map` with `amin /= 1` (Bug 5) |
| **Git Provenance** | [`96b95aa93`](https://github.com/iterorganization/JOREK/commit/96b95aa935f62ca9e0fa09c1cb49f31ec02b83f2) (2024-03-26, `grid_polar_bezier.f90`), [`6ff733062`](https://github.com/iterorganization/JOREK/commit/6ff7330621b68ccf949ce831f77812ad65999359) (2026-03-13, `grid_flux_surface.f90`), [`30cfd36aa`](https://github.com/iterorganization/JOREK/commit/30cfd36aaa9b720bc91f069c7f9815fcfd82bcaf) (2024-04-28, `grid_bezier_square_polar.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT` `grid_polar_bezier.f90`: Spurious `* drm` in $\partial\psi/\partial r$ & Wrong `dr_ds` Chain Rule for `acentre > 0` (`L122-L188`)
1. **Spurious geometry derivative `* drm` (`L171-179`):**
   ```fortran
   PSI(1,node) = PSI(1,node) + radius**8              * ( fpsi(2*m-1)*cos((m-1)*thtj) + fpsi(2*m)*sin((m-1)*thtj) )
   PSI(2,node) = PSI(2,node) + 8.d0 * radius**7 * drm * ( fpsi(2*m-1)*cos((m-1)*thtj) + fpsi(2*m)*sin((m-1)*thtj) )
   PSI(4,node) = PSI(4,node) + 8.d0 * radius**7 * drm * (-fpsi(2*m-1)*float(m-1)*sin(...) + fpsi(2*m)*float(m-1)*cos(...))
   ```
   Differentiating `radius**8` w.r.t. `radius` gives `8.d0 * radius**7` — **not** `* drm` (`drm` is the unrelated boundary-shape radial derivative from `fbnd`!). On a circular boundary (`fbnd(3:) = 0`), `drm == 0`, **identically zeroing all $m \ge 2$ modes of `PSI(2)` and `PSI(4)`**; on shaped boundaries, it multiplies `fpsi` by an oscillating geometry factor!
2. **Wrong `(1 - acentre2)` factor on $m \ge 2$ geometry (`L122-124, L151-187`):** `m >= 2` shaping terms use `radius2 = si` (not `radius = acentre2 + (1 - acentre2)*si`), yet `L182-187` multiply the summed `RR(2,4), ZZ(2,4)` by `dr_ds = (1 - acentre2) * abltg(1)`, attenuating all $m \ge 2$ radial/cross geometry derivatives by $(1 - a_{\text{centre2}})$ (50% error when `acentre2 = 0.5`).

### 1.2 `grid_flux_surface.f90`: Missing `dpsi_dss` Term, Inverted `RTT/STT` Curvature Sign, Wrong Quintic Scaling, & Element OOB (`L125-L128, L263-L279, L479-L497, L555-L586`)
1. **Missing $+2(s')^2(\psi_{\text{bnd}}-\psi_{\text{axis}})$ in `dpsi_dss` (`L100, L126-127`):** For $\psi(\rho) = \psi_{\text{axis}} + s(\rho)^2(\psi_{\text{bnd}} - \psi_{\text{axis}})$, $\frac{d^2\psi}{d\rho^2} = 2[(s')^2 + s s''](\psi_{\text{bnd}} - \psi_{\text{axis}})$. `L127` computes only `2 * s * s'' * (psi_bnd - psi_axis)`, which is **identically `0.0`** on any uniform radial grid ($s(\rho) = \rho \implies s'=1, s''=0$; 100% error)!
2. **Exact opposite sign on `RTT`/`STT` in `DR_dtt`/`DZ_dtt` (`L263-278`):** `L263-264` compute `RTT = +r_{\theta\theta}` and `STT = +s_{\theta\theta}`, so the chain rule requires **`+ dRRg1_dr * RTT + dRRg1_ds * STT`**, NOT `-`! For a unit circle $\psi = r^2 + s^2 = 1$ at $\theta = 0$ ($r=1, s=0, R=r, Z=s$), exact curvature is $R_{\theta\theta}(0) = \mathbf{-1}$, whereas `L274` evaluates **`+1`** (curving outward!).
3. **20% quintic scaling error (`L479-497`):** JOREK's quintic basis has $H_{ss}(1,3)(0) = n(n-1) = 20$ (not $n^2 = 25$), so `4/n_order**2 = 0.16` under-scales `X(1,5:6)` and `values(1,5:6)` by 20% (exact `4/20 = 0.20`; similarly `8/125` vs `8/100` and `16/625` vs `16/400` for DOFs `7..9`).
4. **Element OOB write (`L555-586`):** Inside `do i = 1, nrnew`, writes `element_list%element(Index)%...` up to `nrnew * npnew` (`npnew` entries past `n_elements = (nrnew - 1)*npnew`)! *(Also `L340-341` divides by `ES%psi_bnd` instead of local `psi_bnd` — latent until called with `xpoint=.true.`.)*

### 1.3 `grid_bezier_square.f90` & `meshac2.f90`: Truncated Accumulated Domain & Overwritten `SG(1)`
- **`grid_bezier_square.f90:L57-L89`:** Calls `meshac2(nR+1, s_tmp, ...)` and indexes `s_tmp(i+1)` for `i = 1..nR`, skipping `s_tmp(1) = 0.d0` and truncating $1/n_R$ of the domain on both `R_begin` and `Z_begin` edges (9.1% lost for `nR = 11`)!
- **`meshac2.f90:L27-L57, L89-L119`:** Both `MESHAC2` and `MESHAC3` build the mesh on `[SG(1), 1.0]` when $0 < \text{SG}(1) < 1$, then unconditionally overwrite `SG(1) = 0.d0` at `L57, L119`, creating a discontinuous jump!

### 1.4 `grid_bezier_square_polar.f90`: Negative OOB Index, Wrong East-Edge Tangents, Missing `size(:,4)` Flip, & North `element(0)` OOB
1. **West glue `i*(nZ-1)` bug (`L343, L358`):** Square elements have row stride `nR - 1`, NOT `nZ - 1`. At `L358`, `(nR-1)*(nZ-1) - i*(nZ-1) + 1` produces **negative OOB indices** (`element(-5)`, `element(-11)`) whenever `nZ > nR` (e.g., `nR=5, nZ=7`), and reads the wrong row at the SW corner when `nR > nZ` (folding the corner element)!
2. **East glue reads horizontal $\Delta R$ from south row (`L254, L269`):** Copies `element(i)%size(:, 2)` instead of east-column `element(i*(nR-1))%size(:, 3)` — breaking $C^1$ continuity whenever $\Delta R \ne \Delta Z$ and flipping sign (`-hR < 0`) whenever `nZ > nR`!
3. **Broken mixed-DOF continuity (`L59-72`):** Negates `size(:,3)` on the south row and `size(:,2)` on the west column without updating `size(:,4) = size(:,2) * size(:,3)`.
4. **North glue `element(0)` OOB (`L310`) when `nZ == 2`**, missing `abs(...)` on center check (`L163`), and `n_order >= 5` crash calling `grid_polar_bezier` (`L178`) while glue elements still have `vertex(:) = 0`!

### 1.5 `define_boundary.f90:L85`: Missing `* amin` Scaling in `manipulate_psi_map`
In the `n_boundary == 0` branch, `RP` and `ZP` are dimensionless (unit minor radius), yet `L85` evaluates `exp(-((Rp+R_geo)-Rm)**2/dRm**2 - ((Zp+Z_geo)-Zm)**2/dZm**2)` against physical meter coordinates `(Rm, Zm)`, misplacing the perturbation whenever `amin /= 1.0`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_006`).

---

## 3. Fix Proposals

1. In `grid_polar_bezier.f90`: remove `* drm` at `L173, 177`; apply `(1.d0 - acentre2)` to `m=1` terms only and scale `RR/ZZ(2,4)` by `abltg(1)`.
2. In `grid_flux_surface.f90`: add `+ abltg(1)**2` to `dpsi_dss` (`L127`), change `- dRRg1_dr*RTT - dRRg1_ds*STT` / `dZZg1_*` to `+` (`L275, 278`), use `4/(n*(n-1))` scaling (`L480-496`), and guard `L555-586` with `if (i < nrnew)`.
3. In `grid_bezier_square.f90`: pass `nR`/`nZ` to `meshac2` and index `s_tmp(i)`/`t_tmp(j)`; remove `SG(1) = 0.d0` at `meshac2.f90:57, 119`.
4. In `grid_bezier_square_polar.f90`: fix west stride `(nR-1)` at `L358`, east column `i*(nR-1)` `%size(2/3, 3)` at `L254, 269`, recompute `size(:,4)` after `L72`, fix north element `(nR-1)*(nZ-1)-i+1` at `L310`, wrap `abs(...)` at `L163`, and defer quintic derivative approximation until glue elements exist. Add `amin*` at `define_boundary.f90:85`.
