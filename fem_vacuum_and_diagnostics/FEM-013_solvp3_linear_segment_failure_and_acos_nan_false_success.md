# FEM-013: `LIVE DEFAULT` Cubic Root-Finder `SOLVP3` Fails (`IFAIL=1`) on Every Straight-Line Segment & Returns `X1 = NaN` With `IFAIL = 0` Near Repeated Cubic Roots

| Field | Value |
|---|---|
| **Bug ID** | `FEM-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) & empirically reproduced against compiled `.obj/solvP3.o` + `.obj/root.o`) |
| **Severity** | **High — Tier 1 (`LIVE DEFAULT` Across 6 Grid & Flux-Surface Builders: 100% Failure on Degenerate Linear Cubic Segments + Silent `X1 = NaN` With False-Success `IFAIL = 0` Near Double Roots)** |
| **Category** | 1D Cubic Polynomial Root-Finding & Flux-Surface Tracing (`solvers/solvP3.f90`, `solvers/root.f90`, `grids/grid_utils/`, `diagnostics/`) |
| **Affected File(s)** | [solvers/solvP3.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solvP3.f90#L24-L36), [L53-L58](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solvP3.f90#L53-L58), [L75](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solvP3.f90#L75); [solvers/root.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/root.f90#L9-L12) |
| **Affected Models** | **All JOREK models** via 6 live callers (`grids/grid_flux_surface.f90`, `grids/grid_utils/find_theta_surface.f90`, `find_R_surface.f90`, `find_Z_surface.f90`, `find_theta_psi.f90`, `diagnostics/find_flux_surfaces.f90`) |
| **Trigger Conditions** | **Live Default:** Any straight-line 1D Bézier segment ($|C_3|/(|C_1|+|C_2|+|C_3|) < 10^{-9}$ and $C_2 = 0$, Bug 1); any cubic segment near a tangency/double root where cubing `SQRT(ABS(P)/3.d0)**3` pushes `(Q/2.d0)/SQRT(ABS(P)/3.d0)**3 = ±(1 + O(10^{-16}))` while `DET < 0` (Bug 2) |
| **Git Provenance** | [`3473c4040`](https://github.com/iterorganization/JOREK/commit/3473c4040a7fca2c23b1c9dd5ed5d9f8676244dc) (2021-11-12, `solvP3.f90`) & [`9716283f5`](https://github.com/iterorganization/JOREK/commit/9716283f56ad852086c3ea5fa0891e4d852f7d25) (2010-12-08, `root.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

`SOLVP3(C0, C1, C2, C3, X1, X2, X3, IFAIL)` solves $C_3 x^3 + C_2 x^2 + C_1 x + C_0 = 0$ for $x \in [-1, 1]$. Both branches contain critical mathematical and IEEE-754 defects:

### 1.1 100% Failure on Every Straight-Line Segment ($C_3 = 0, C_2 = 0, C_1 \neq 0$)
At [solvers/solvP3.f90:L24-L36](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solvP3.f90#L24-L36) and [solvers/root.f90:L9-L12](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/root.f90#L9-L12):
```fortran
! solvers/solvP3.f90:24-33
IF (ABS(C3)/(ABS(C1)+ABS(C2)+ABS(C3)) .LT. 1.d-9) THEN
  AA = C2; BB = C1; CC = C0; DET = BB**2 - 4.d0*AA*CC
  IF (DET.GE.0.d0) THEN
    X1 = ROOT(AA,BB,CC,DET,1.d0)
    IF (ABS(X1).GT. 1.d0 + TOL) X1 = ROOT(AA,BB,CC,DET,-1.d0)
  ...
! solvers/root.f90:9-12
if(((B .EQ. 0.D0) .and. (D .EQ. 0.D0)) .or. (A .eq. 0.D0)) then
 root = 1.d20 ! ill defined  <-- BUG: rejects every linear equation C1*x + C0 = 0!
 return
endif
```
On **every** straight-line 1D Bézier element edge (uniform radial chords, rectangular grid edges, straight wall/target segments, or linear $\psi(s)$ profiles), $C_3 = C_2 = 0$ while $C_1 \neq 0$, giving unique exact root $x = -C_0 / C_1$. Instead of solving the linear equation, `ROOT` sees `A .eq. 0.D0`, returns `1.d20` for both signs, leaves `X2 = 999.d0, X3 = 9999.d0`, and `L75` sets **`IFAIL = 1`**!

### 1.2 Unclamped `ACOS((Q/2.d0)/SQRT(ABS(P)/3.d0)**3)` Returns `X1 = NaN` With `IFAIL = 0` (False Success)
In Viète's trigonometric branch (`DET = (P/3.d0)**3 + (Q/2.d0)**2 < 0.d0`) at [solvers/solvP3.f90:L46, L52-L58, L75](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solvP3.f90#L54):
```fortran
DET = (P/3.d0)**3 + (Q/2.d0)**2
IF (DET .GE. 0.d0) THEN
  ...
ELSE
  P = -P
  ANGLE = SIGN(1.d0,P)*ACOS((Q/2.d0)/SQRT(ABS(P)/3.d0)**3)   ! L54: cubes rounded SQRT -> |arg| > 1 -> NaN!
  X1 = -2.d0*SQRT(ABS(P)/3.d0)*COS(ANGLE/3.d0) - A2/3.d0
  ...
ENDIF
...
IF (ABS(X1) .GT. (1.d0 + TOL)) IFAIL=1                       ! L75: IEEE-754 ABS(NaN) > 1.0 is .FALSE. -> IFAIL stays 0!
```
**Exact IEEE-754 Proof & Empirical Binary Reproduction:**
Near a repeated cubic root $(x - r_1)^2(x - r_2) = 0$, $(P/3)^3 + (Q/2)^2 = 0$ analytically. Because `DET` (`L46`) computes `(P/3.d0)**3` directly whereas `L54` cubes the rounded square root **`SQRT(ABS(P)/3.d0)**3`**, whenever `SQRT(ABS(P)/3.d0)` rounds down by $\tfrac{1}{2}\,\text{ULP}$, `SQRT(ABS(P)/3.d0)**3 < (ABS(P)/3.d0)**1.5`! On $(x - 0.250851)^2(x + 0.599563) = 0$:
1. `DET = -3.469446951953614d-18 < 0.d0` enters the `ELSE` branch, while `(Q/2.d0) / SQRT(ABS(P)/3.d0)**3 = +1.0000000000000002d0 > 1.0d0`!
2. `ACOS(1.0000000000000002d0)` evaluates to IEEE **`NaN`**, making `X1 = X2 = X3 = NaN`.
3. All three sorting comparisons (`L59, 64, 69`) and the final range check `IF (ABS(X1) .GT. (1.d0 + TOL)) IFAIL = 1` (`L75`) evaluate unordered `NaN > ...` to **`.FALSE.`**!
4. `SOLVP3` returns **`X1 = NaN` with `IFAIL = 0`**, silently poisoning downstream flux-surface tracing and coordinate inversion!

---

## 2. Minimal Reproduction

1. **Automated Python Proof:** Run `python3 verification/verify_all_derivations.py` (test `verify_fem_013`).
2. **Direct Binary Link Against JOREK `.obj/solvP3.o` & `.obj/root.o`:**
   - Calling `solvp3(-0.125d0, 0.5d0, 0.d0, 0.d0, x1, x2, x3, ifail)` returns `x1 = 1.0d20, ifail = 1` (exact root `x = 0.25d0`).
   - Calling `solvp3` on $(x - 0.250851d0)^2(x + 0.599563d0)$ returns `x1 = NaN, ifail = 0`.

---

## 3. Fix Proposals

1. In `solvers/root.f90` & `solvers/solvP3.f90:L24-L36`: when `abs(AA) <= 1.d-12 * max(abs(BB), abs(CC))`, solve the linear equation `BB * x + CC = 0` (`if (abs(BB) > 0.d0) X1 = -CC / BB`); when `AA /= 0`, populate `X2` with the second quadratic root instead of leaving sentinel `999.d0`.
2. In `solvers/solvP3.f90:L54, L75`: clamp `arg = max(-1.d0, min(1.d0, (Q/2.d0) / sqrt((abs(P)/3.d0)**3)))` before `acos(arg)`, and explicitly set `if (.not. (abs(X1) <= 1.d0 + TOL)) IFAIL = 1` so `NaN` always flags `IFAIL = 1`.
