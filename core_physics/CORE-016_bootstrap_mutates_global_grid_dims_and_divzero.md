# CORE-016: `mod_bootstrap_functions.f90` Permanently Overwrites Global `phys_module` Grid Dimensions & Integer Divide-by-Zero (`n_psi = 0`) on Polar/RZ Grids

| Field | Value |
|---|---|
| **Bug ID** | `CORE-016` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`LIVE` Global `phys_module` State Corruption Mutating `n_flux`, `n_open`, `n_outer`, `n_inner`, `n_private`, `n_leg`, `n_up_priv`, `n_up_leg` on Every `bootstrap = .true.` Run + Deterministic Integer Divide-by-Zero `SIGFPE` on x86_64 Polar/RZ Grids)** |
| **Category** | Shared Core Physics & Bootstrap Current (`models/mod_bootstrap_functions.f90`) |
| **Affected File(s)** | [models/mod_bootstrap_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L417-L435), [L636-L654](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L636-L654) |
| **Affected Models** | **All JOREK models** with `bootstrap = .true.` (`model303`, `401`, `500`–`502`, `600`, `710`–`750`) |
| **Trigger Conditions** | **Bug 1 (Global Mutation):** Every single run with `bootstrap = .true.` on X-point or double-null grids. **Bug 2 (`SIGFPE` Crash):** Any run with `bootstrap = .true.` on a polar or RZ grid (`n_flux = n_open = n_outer = 0`). |
| **Git Provenance** | Bootstrap spline knot construction (`models/mod_bootstrap_functions.f90`, [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Analysis & Proof

Both `export_bootstrap_vtk` (`L417-L434`) and `define_bootstrap_splines` (`L636-L653`) import `n_flux, n_open, n_outer, n_inner, n_up_priv, n_up_leg, n_private, n_leg` directly from global `phys_module` and **overwrite those global module variables in-place without saving or restoring them**:

```fortran
! models/mod_bootstrap_functions.f90:636-653 (and identically L417-434 with n_spline_vtk)
  636:   ! --- Reset the grid parameters so we can use the grid_xpoint function directly
  637:   n_psi  = n_flux + n_open + n_outer ! includes the axis
  638:   n_flux = n_flux * n_spline / n_psi
  639:   if (xcase .eq. DOUBLE_NULL) then
  640:     n_open  = n_open  * n_spline / n_psi
  641:     n_outer = n_outer * n_spline / n_psi
  642:   else
  643:     n_open  = n_open  * n_spline / n_psi
  644:     n_outer = 0
  645:   endif
  646:   n_psi = n_flux + n_open + n_outer
  647:   if (n_psi .ne. n_spline) n_flux = n_flux + (n_spline - n_psi)
  648:   n_psi = n_flux + n_open + n_outer
  649:   n_inner   = 0
  650:   n_up_priv = 0
  651:   n_up_leg  = 0
  652:   n_private = 0
  653:   n_leg     = 0
```

### Failure Mode 1: Permanent Global State Corruption on Every `bootstrap = .true.` Run
- Before the first bootstrap call on a typical X-point grid (e.g. `inxflow_600`: `n_flux = 20, n_open = 8, n_private = 5, n_leg = 8`), `phys_module` holds the true mesh topology parameters.
- Immediately after `define_bootstrap_splines` executes (with e.g. `n_spline = 100`), global `phys_module` is permanently mutated to `n_flux = 72, n_open = 28, n_private = 0, n_leg = 0, n_inner = 0, n_up_priv = 0, n_up_leg = 0`.
- Every subsequent call to `export_bootstrap_vtk`, regridding (`regrid`), diagnostics, or log/output routines reading `n_flux`, `n_open`, `n_private`, or `n_leg` from `phys_module` receives completely corrupted values (and repeated calls accumulate integer-truncation drift between `n_spline` and `n_spline_vtk`!).

### Failure Mode 2: Deterministic Integer Divide-by-Zero (`SIGFPE`) on Polar / RZ Grids
- On circular/polar or rectangular RZ grids (where the user sets `n_radial`/`n_pol` or `n_R`/`n_Z` and leaves X-point counts `n_flux = n_open = n_outer = 0`), `L637` evaluates `n_psi = 0`.
- `L638` (`n_flux * n_spline / n_psi`) and `L640-643` divide by integer `0`:
  - On **x86_64 HPC clusters**, hardware `idiv` immediately raises **`SIGFPE` (Arithmetic exception / crash)**.
  - On **ARM64 (Apple Silicon)**, hardware `sdiv` silently returns `0` without trapping, causing `L647` to silently collapse the entire spline knot vector into `n_flux = n_spline, n_open = 0`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_016`), which reproduces both the permanent mutation of `(n_flux, n_open, n_private, n_leg)` across consecutive bootstrap calls and the `n_psi == 0` division-by-zero on polar/RZ grids.

---

## 3. Fix Proposals

1. **Never mutate `phys_module` globals:** Pass local integer copies `(n_flux_loc, n_open_loc, n_outer_loc, 0, 0, 0, 0, 0)` into `define_flux_values` (or save and restore all 8 `phys_module` variables around the call if `define_flux_values` reads them via `use phys_module`).
2. **Guard `n_psi == 0`:** When `n_flux + n_open + n_outer <= 0` (polar/RZ/limiter grid), set `n_flux_loc = n_spline`, `n_open_loc = 0`, `n_outer_loc = 0` directly without dividing by `n_psi`.
