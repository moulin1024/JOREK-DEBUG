# CORE-011: OpenADAS Unallocated `ubound` Abort, `L2D2interp_grad` Transverse Extrapolation Divergence & `SL2Dinterp` Upper-Knot Bug, `mod_coronal` `present(p_Ne_out)` & Bypassed `Z_flag` Clamping, `radiation_function_diagno`, & Latent Tool Bugs

| Field | Value |
|---|---|
| **Bug ID** | `CORE-011` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — Tier 1 (Runtime Abort Under `DEBUG=1`, Divergent/Sign-Flipped ADAS Derivatives at High $n_e$, Unclamped `Z_flag` / Unzeroed Clipped Spline Derivatives in `mod_coronal`, & Uninitialized `z_Ne_out`)** |
| **Category** | Atomic Physics Tables, Splinear Interpolation, & Geometry Tools (`tools/`, `diagnostics/radiation_function_diagno.f90`) |
| **Affected File(s)** | [tools/mod_openadas.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_openadas.f90#L239), [L262](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_openadas.f90#L262); [tools/mod_interp_splinear.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_splinear.f90#L155-L183), [L211-L220](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_splinear.f90#L211-L220); [tools/mod_coronal.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coronal.f90#L290-L397); [diagnostics/radiation_function_diagno.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/radiation_function_diagno.f90#L16), [L46-L128](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/radiation_function_diagno.f90#L46-L128); [tools/mod_coordinate_transforms.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coordinate_transforms.f90#L411-L419); [tools/mod_radiation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_radiation.f90#L33-L40); [tools/besselk_cpp.cpp](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/besselk_cpp.cpp#L17-L26) |
| **Affected Models** | Impurity/coronal/OpenADAS models (`model500/501/502/600/750`, `pellet_module.f90` Ar/Ne SPI ablation), `radiation_function_diagno`, & synchrotron postprocessors *(distinct from [CORE-001](CORE-001_adas_radiation_clamped_density_cancellation.md), [FEM-001](../fem_vacuum_and_diagnostics/FEM-001_interp_derivatives_and_stellarator_open_bc.md), [NUM-003](../tools_and_numerics/NUM-003_2d_bilinear_interpolation_soft_and_l2dinterp.md), & [PART-008](../particles_and_rng/PART-008_coupled_projection_filter_and_rep_epf_overcounting.md))* |
| **Trigger Conditions** | **Live Default (Impurity/OpenADAS):** Missing `PRC`/`CCD` tables under `DEBUG=1` (Bug 1); high-density ($n_e > 10^{21}\,\text{m}^{-3}$) SPI/MGI lookups in `L2D2interp_grad` (Bug 2); `pellet_module.f90:447,468,513,533` calling `cor%interp(..., z_out=Z_imp)` without `p_out` (Bug 3). **Postproc:** `radiation_function_diagno` (Bug 4). **Latent:** `cartesian_velocity_to_cylindrical`, `tools/mod_radiation.f90`, `besselk_cpp` without Boost/C++17 (Bug 5) |
| **Git Provenance** | [`e9a61209c`](https://github.com/iterorganization/JOREK/commit/e9a61209ccb5ddd7795419c48574515d3a4dd3ee) (2024-02-26, `mod_openadas.f90`), [`d7527c89a`](https://github.com/iterorganization/JOREK/commit/d7527c89aec3bec00ae153edf83b97d266085e8f) (2022-11-29, `mod_interp_splinear.f90`), [`23ea9d5c1`](https://github.com/iterorganization/JOREK/commit/23ea9d5c1179de2e583f40476ddc560ec682bcee) (2021-10-25, `mod_coronal.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `tools/mod_openadas.f90`: Illegal `ubound`/`lbound` on Unallocated `a%GRC` (`L239, L262`)
```fortran
if (allocated(a%GRC) .and. z .le. ubound(a%GRC,3) .and. z .ge. lbound(a%GRC,3)) then
```
Fortran does **not** guarantee short-circuit evaluation of `.and.`. Evaluating `ubound(a%GRC, 3)` or `lbound(a%GRC, 3)` when `a%GRC` is unallocated (standard whenever an ADAS species omits optional `PRC` or `CCD` tables) violates the Fortran standard and immediately aborts under `-fcheck=all` / `DEBUG=1`!

### 1.2 `tools/mod_interp_splinear.f90`: Unclamped Transverse Extrapolation in `L2D2interp_grad` & Upper-Knot Bug in `SL2Dinterp` (`L155-L183, L211-L220`)
*(Distinct from [FEM-001 §1.4](../fem_vacuum_and_diagnostics/FEM-001_interp_derivatives_and_stellarator_open_bc.md), which covers the `f(ix1,iy2,:)` typo on `L182`.)*
1. **Unbounded transverse linear extrapolation (`L155-183`):** When `dim == 1` ($\partial f / \partial y$), `L160` returns `0` if `y` is out of range, **but never clamps `x`** (`tx`)! Whenever $x > x_{\max}$ (e.g., $n_e > 10^{21}\,\text{m}^{-3}$ in SPI/MGI plasmoids in `models/mod_impurity.f90:207-208`), `L168` sets `ix1 = n_x, ix2 = n_x - 1`, and `L177-178` linearly extrapolate `fx1, fx2` in $x$ as $(x - x_{\max})$, causing $\partial f / \partial y$ to **diverge linearly and even flip sign** (in contrast to `L2Dinterp`, which clamps both `xx` and `yy`!). Identically, `dim == 2` never clamps `y`.
2. **Exact upper knot misclassified as extrapolated (`SL2Dinterp:L211-220`):** When $x = \text{xspline}(n_x)$, `L212` (`x .ge. f%xspline(ix1)`) sets `ix2 = n_x + 1 > size(f%xspline)`, triggering `flag_extra = .true.` and replacing the cubic spline derivative `spwert` with the coarse secant slope `(f(n_x) - f(n_x-1)) / (x(n_x) - x(n_x-1))` and `d2f/dx2 = 0` at a valid table boundary knot!

### 1.3 `tools/mod_coronal.f90`: `present(p_Ne_out)` Typo, Bypassed `Z_flag` Clamping, & Unzeroed Clipped Spline Derivatives (`L290-L397`)
1. **Wrong `present(...)` guard (`L375`):**
   ```fortran
   if (present(z_out) .or. present(z_Te_out) .or. present(z_TeTe_out) .or. present(p_Ne_out)) then
   ```
   Checks `present(p_Ne_out)` instead of **`present(z_Ne_out)`**! Calling `cor%interp(..., z_Ne_out=...)` without other `z_*` arguments skips the entire block and returns **uninitialized garbage** in `z_Ne_out`!
2. **Bypassed `Z_flag` out-of-range clamping (`L349-376`):** `Z_flag = .true.` (`L371`, protecting out-of-table $T_e < 1\,\text{eV}$ and $T_e > 40\,\text{keV}$) is computed **only inside `if (present(p_out) .or. present(p_Te_out) .or. present(p_Ne_out))`**. Any caller invoking `cor%interp(..., z_out=Z_imp)` **without `p_*`** (`models/pellet_module.f90:447, 468, 513, 533` does so, though `pellet_module` guards $T_e \ge 1\,\text{eV}$ externally, leaving $T_e > 40\,\text{keV}$ and general callers unprotected) leaves `Z_flag = .false.`, allowing `SL2Dinterp(cor%ZFspline, ...)` to linearly extrapolate past `[0, n_Z]`.
3. **Unzeroed derivatives on `p(iz) < 0` clip & missing quotient-rule renormalization (`L294-308, L354-383`):** Because all `PFspline(iz)` share identical knots and natural BCs with $\sum_{iz} p(iz) = 1$, unclipped spline derivatives satisfy $\sum_{iz} p_{Te}(iz) \equiv 0$. However, `L294` (`interp_linear`) and `L354` (`interp_coronal`) clip `if (p(iz) < 0.d0) p(iz) = 0.d0` **without zeroing `p_Te(iz)`, `p_Ne(iz)`, or `p_TeTe(iz)`**, leaving nonzero derivatives on clipped $p_i = 0$ states (and once clipped-state derivatives are properly zeroed so $S' = \sum_j p'_j \neq 0$, normalizing $\tilde{p}_i = p_i / S$ also requires the quotient-rule term $-\frac{p_i S'}{S^2}$ at `L307-308, L368-369, L381-383`).

### 1.4 `diagnostics/radiation_function_diagno.f90`: Illegal Real Subscript, Index Passed as $\log_{10} n_e$, & OOB Loop (`L16, L46-L128`)
- `L16, 46, 54, 63, 81, 97, 114`: Declares `real*8 :: maxdensity = ubound(cor%Prad, 1)` and uses it as an array index `cor%Prad(maxdensity, :)` (non-integer subscript — compile error in standard Fortran).
- `L68, 86, 102, 119`: Passes `maxdensity` (e.g., `10.0`, an integer index!) directly as `density` ($\log_{10} n_e = 10 \to 10^{10}\,\text{m}^{-3}$) instead of `cor%density(maxdensity)`!
- `L80, 96, 113`: Hardcodes `do j = 1, 30` (OOB when ADAS temperature grid has $< 30$ points); `L128` passes single-precision `density=20.` to a `real*8` dummy argument.

### 1.5 Latent Tool Bugs (`mod_coordinate_transforms.f90`, `tools/mod_radiation.f90`, `besselk_cpp.cpp`)
- **`tools/mod_coordinate_transforms.f90:L411-L419` (0 callers):** `cartesian_velocity_to_cylindrical` uses $(v_x\cos\phi + v_y\sin\phi,\, v_z,\, -v_x\sin\phi + v_y\cos\phi)$, **flipping the sign of $v_y$ in both $v_R$ and $v_\phi$** relative to JOREK's `(R, Z, phi)` convention ($x = R\cos\phi, y = -R\sin\phi, z = Z$, correctly implemented 30 lines above in `vector_cartesian_to_cylindrical:L380-382`)!
- **`tools/mod_radiation.f90:L33-L34, L40` (superseded by `particles/projection_functions/mod_radiation.f90`):** Passes natural `log(T_e)` and `log(n_e)` instead of `log10` to OpenADAS (at $n_e = 10^{20}\,\text{m}^{-3}$, $\ln n_e = 46.05 \to 10^{46}\,\text{m}^{-3}$!), and uses unscaled `n_n = P(1)` (missing `* central_density` $\sim 10^{20}\times$).
- **`tools/besselk_cpp.cpp:L17-L26`:** Silently returns `0.e0` if neither `USE_BOOST` nor `USE_STD_BESSELK` is defined (zeroing synchrotron radiation diagnostics instead of failing at compile time), and under `USE_STD_BESSELK` allows `std::cyl_bessel_k` to throw `std::domain_error` across `extern "C"` (`std::terminate`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_011`).

---

## 3. Fix Proposals

1. In `tools/mod_openadas.f90:239, 262`: nest `if (allocated(a%GRC)) then` before checking `lbound`/`ubound`.
2. In `tools/mod_interp_splinear.f90`: clamp `xx = min(max(x, tx(1)), tx(size(tx)))` and `yy = min(max(y, ty(1)), ty(size(ty)))` in `L2D2interp_grad`; in `SL2Dinterp:214`, set `flag_extra = .true.` only when `x > f%xspline(size(f%xspline))` (or `x < f%xspline(1)`).
3. In `tools/mod_coronal.f90`: replace `present(p_Ne_out)` with `present(z_Ne_out)` at `L375`; compute `Z_flag` unconditionally (or clamp `z_out` to `[0, n_Z]` with zeroed derivatives out of range); zero `p_Te(iz), p_Ne(iz), p_TeTe(iz)` whenever `p(iz) < 0.d0` at `L294` and `L354`, and then apply the quotient-rule renormalization `(p_Te * S - p * sum(p_Te)) / S**2` (`S = sum(p)`).
4. Fix `maxdensity` (`integer`) and `cor%density(maxdensity)` in `radiation_function_diagno.f90`; match `vector_cartesian_to_cylindrical` signs in `mod_coordinate_transforms.f90:416-418`; use `log10` in `tools/mod_radiation.f90`; emit `#error` (or trap exceptions) in `tools/besselk_cpp.cpp`.
