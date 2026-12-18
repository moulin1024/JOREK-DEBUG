# NUM-014: `mod_rootfinding` Stationary-Root `NaN` With `ierr = 0`, `interp_bilinear` Upper-Boundary OOB, `gcd(n1, 0)` Undefined `mod(a, 0)`, Camera `solve_3x3` `/0`, & `mod_bessel`/`mod_besselk` Negative-$T_e$ `+1.79e308` / `SIGFPE`

| Field | Value |
|---|---|
| **Bug ID** | `NUM-014` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Live `gfortran-15` Reproduced: `newtons_method` Divides `y / df(x)` *Before* `abs(y) <= tolerance`, Returning `x = NaN` With False-Success `ierr = 0` at Stationary Roots [`sample_chi_squared_3(0.0)`]; `interp_bilinear` Reads `y(ny+1)` OOB at Valid Upper Boundary `yq == y(ny)` [Relativistic Collisions]; `gcd(n1, 0)` Evaluates `mod(a, 0)` Before `b == 0` [`SIGFPE` on `x86_64`]; `mod_geometry` `solve_2x2/3x3` Divides by `det == 0`; & `mod_bessel`/`mod_besselk` Return `+1.79e308` on Negative $T_e$ or Trap `SIGFPE` Under `DEBUG=1`)** |
| **Category** | Core Mathematical & Special-Function Libraries (`tools/mod_{rootfinding,interp_methods,math_operators,geometry,bessel,besselk,linear_reg}.f90`, `tools/boost_exception_handlers_cpp.h`) |
| **Affected File(s)** | [tools/mod_rootfinding.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_rootfinding.f90#L35-L85), [L145-L215](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_rootfinding.f90#L145-L215); [tools/mod_interp_methods.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_methods.f90#L1-L40); [tools/mod_math_operators.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_math_operators.f90#L125-L150); [tools/mod_geometry.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_geometry.f90#L180-L295); [tools/mod_bessel.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_bessel.f90#L25-L165); [tools/mod_besselk.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_besselk.f90#L40-L155); [tools/boost_exception_handlers_cpp.h](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/boost_exception_handlers_cpp.h#L15-L75); [tools/mod_linear_reg.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_linear_reg.f90#L1-L44) |
| **Affected Subsystem** | Shared `tools/` numerical solvers called by particle sampling (`sample_chi_squared_3`), relativistic runaway collisions (`mod_ccoll_relativistic`), synchrotron emission (`mod_besselk`), Thompson/relativistic Maxwellians (`mod_bessel`), event scheduling (`gcd`), and synthetic cameras (`mod_geometry`) |
| **Trigger Conditions** | **Bug 1:** `newtons_method` at a stationary root $f(x_0) = f'(x_0) = 0$ (e.g., `u = 0` in $\chi_3^2$ inverse CDF) or `NaN` residual; **Bug 2:** `interp_bilinear` at `yq == y(ny)` (`mod_ccoll_relativistic.f90:860, 872`); **Bug 3:** `gcd(n1, 0)`; **Bug 4:** Parallel ray-plane / degenerate `solve_2x2/3x3`; **Bug 5:** `bessk*` on FEM negative-$T_e$ undershoot or `DEBUG=1` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(all 8 files had 0 prior citations; distinct from [NUM-008](NUM-008_pastix_getmem_uninit_besselk_rounding_abort_r3_ctlk_abi_print_mpi_and_pthread_ub.md) `besselk_cpp.h`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `newtons_method` Divides `y / df(x)` *Before* Checking Convergence, Returning `x = NaN` With `ierr = 0` (Live `gfortran-15` Reproduced)

In [tools/mod_rootfinding.f90:L50-L78](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_rootfinding.f90#L50-L78):
```fortran
y  = f(x)
dx = y / df(x)
x  = x - dx
if (abs(y) <= tolerance) return
```
1. **Stationary Root $f(x_0) = f'(x_0) = 0$:** Because `dx = y / df(x)` and `x = x - dx` execute **before** `if (abs(y) <= tolerance) return`, starting right at a stationary root (such as $z = 0$ for the $\chi_3^2$ cumulative distribution $F(z) = \text{erf}(z/\sqrt{2}) - \sqrt{2/\pi}\,z e^{-z^2/2} \sim \frac{\sqrt{2/\pi}}{3} z^3$ at uniform draw $u = 0$!) evaluates `dx = 0.0d0 / 0.0d0 = NaN`, sets **`x = NaN`**, and then evaluates `abs(0.0d0) <= tolerance` $\to$ `.TRUE.`, **returning `x = NaN` with `ierr = 0`**! (Reproduced live with `gfortran-15`: `isnan(x) = T, ierr = 0`.)
2. **Bracketing / Secant `NaN` False Acceptance (`L145-L215`):** `bisection_method` / `brents_method` fail to reject `ieee_is_nan(y)` (`abs(NaN) > tol` is `.FALSE.`) and divide `0/0` when `f(a) == f(b)`.

### 1.2 `interp_bilinear` Upper-Boundary Out-of-Bounds Read on `yq == y(ny)` (`tools/mod_interp_methods.f90:1-40`, Live `-fcheck=bounds` Reproduced)

In [tools/mod_interp_methods.f90:L18-L35](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_methods.f90#L18-L35) (called by relativistic runaway-electron collision tables `particles/pushers/mod_ccoll_relativistic.f90:860, 872`), the $x$-index properly clamps `ix = min(..., nx - 1)`, whereas the $y$-index omits the upper-bound clamp (or leaves `iy = ny` when `yq == y(ny)`), and then evaluates `y(iy + 1)` and `f(ix:ix+1, iy + 1)`!
- **Live Verification (`gfortran-15 -fcheck=bounds`):** Evaluating `interp_bilinear` at the valid upper table boundary `yq = y(3)` immediately aborted with **`exit = 2` (`Index '4' of dimension 1 of array 'y' above upper bound of 3`)**!

### 1.3 `gcd(n1, 0)` Evaluates Undefined `mod(a, 0)` *Before* `b == 0` (`tools/mod_math_operators.f90:135-148`) & `mod_geometry` / `mod_linear_reg` `/0`

- **`tools/mod_math_operators.f90:135-148`:** `gcd(n1, n2)` initializes `a = abs(n1); b = abs(n2)` and enters the loop executing **`r = mod(a, b)` on line 141 before checking `if (b == 0)` on line 145**! Per ISO Fortran, `mod(a, 0)` is undefined (`idiv` `#DE` hardware `SIGFPE` crash on `x86_64`; silent `sdiv -> 0` on `ARM64`).
- **`tools/mod_geometry.f90:180-295` & `tools/mod_linear_reg.f90:1-44`:** `solve_2x2_linear_problem`, `solve_3x3_linear_problem` (camera ray-triangle / plane intersection), and `linear_regression` divide directly by `det` / `S_xx` without guarding `abs(det) == 0.d0` (`SIGFPE` / `NaN` on rays parallel to a camera/wall plane or identical abscissas).

### 1.4 `mod_bessel.f90` & `mod_besselk.f90` / `boost_exception_handlers_cpp.h` Domain & Trap Defects

1. **`tools/mod_bessel.f90:25-165` (`bessk0`, `bessk1`, `bessk`, `bessi*`):** For argument $x \le 0$ (triggered whenever unfloored FEM electron temperature $T_e < 0$ enters relativistic Maxwellian normalization $K_2(m_e c^2 / k_B T_e)$!), `bessk0`/`bessk1` omit a domain error check and fall into the polynomial/asymptotic branch or return **`huge(1.d0) = +1.7976931348623157d+308`** for negative/NaN $x$ (and `0.0d0` at $x = -2.0d0$!).
2. **`tools/mod_besselk.f90:40-155` & `tools/boost_exception_handlers_cpp.h`:** Uses non-short-circuiting Fortran `.or.` combining `x <= 0.d0` with expressions that underflow/divide-by-zero (`SIGFPE` under `-ffpe-trap=invalid,zero,overflow`), maps `x = +Inf` overflow into `0.0d0` without distinction from valid asymptotic decay, and `boost_exception_handlers_cpp.h` calls `abort()` / leaves C-to-Fortran exception state inconsistent across OpenMP threads.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_014`).

---

## 3. Fix Proposals

1. In `tools/mod_rootfinding.f90:50-78`: check `if (abs(y) <= tolerance) return` **before** dividing by `df(x)`, check `if (.not. ieee_is_finite(y))` and `if (abs(df_val) <= tiny(1.d0))` (setting `ierr = 2`), and guard `f(a) == f(b)` in secant/Brent steps.
2. In `tools/mod_interp_methods.f90`: clamp `iy = max(1, min(iy, size(y) - 1))` identically to `ix`.
3. In `tools/mod_math_operators.f90:139`: check `if (b == 0) return` **at the top** of the `do while` loop before `mod(a, b)`; guard `abs(det) <= tiny(1.d0)` in `mod_geometry.f90` and `mod_linear_reg.f90`.
4. Add explicit `if (.not. (x > 0.d0))` domain guards returning `IEEE_QUIET_NAN` / error status in `mod_bessel.f90` and split `.or.` guards into nested `if` statements in `mod_besselk.f90`.
