# DIAG-026: Live `determine_boundary_flux.f90` Inward Normal (`-1×` Sign Flip), Closed-Surface `0/0 = NaN`, & Sticky `SAVE`, Plus `jorek_to_helena.f90` Double `MU_zero` (`B = 0.000000`), Fabricated `FF'`, & Unsorted Dedup Crash

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-026` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Live `model180` Diagnostic `determine_boundary_flux.f90` Defines Inward Normal `(-Z_s, R_s)` [Inverting All Boundary Flux Signs `-1×`], Evaluates `0.0/0.0 = NaN` on Exact $\mathbf{n}\cdot\mathbf{B} = 0$ Flux Surfaces, Retains Sticky `SAVE ndotB_max`, & Hardcodes Single-Patch `i_shell = n_flux - 1`; Plus `jorek_to_helena` Multiplies `dp_dpsi` by `MU_zero` Twice [`B = 0.000000`], Fabricates Linear `FF'`, Flips `XIAB`/`BVAC` Sign for `F0 < 0`, & Deduplicates `tht_tmp` *Before* `qsort2` [`TB15A` `/0` Crash])** |
| **Category** | Live Stellarator Equilibrium Flux Diagnostic & HELENA MHD-Stability Exporter (`diagnostics/determine_boundary_flux.f90`, `diagnostics/jorek_to_helena.f90`) |
| **Affected File(s)** | [diagnostics/determine_boundary_flux.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/determine_boundary_flux.f90#L30-L168); [diagnostics/jorek_to_helena.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek_to_helena.f90#L55-L360) |
| **Affected Subsystem** | `determine_boundary_flux` (called live in `models/model180/initialise_equilibrium.f90:84`) & standalone `jorek_to_helena` converter (`Makefile:164`) |
| **Trigger Conditions** | **Bug 1:** Every `model180` equilibrium run (`determine_boundary_flux`); **Bug 2:** Running `jorek_to_helena` to export JOREK equilibria to the HELENA linear-MHD stability code |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(distinct from [FEM-012](FEM-012_gvec_eqdsk_helena_nemec_and_perturbation_importer_exporter_bugs.md) `communication/export_helena.f90`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Four Bugs in Live `diagnostics/determine_boundary_flux.f90` (`L30-L168`)

1. **Inward-Pointing Normal Vector (`-1×` Flux Sign Inversion, `L95-L125`):** For a standard counter-clockwise poloidal boundary contour $(R(s), Z(s))$ in right-handed $(R, Z, \phi)$ coordinates ($\hat{\mathbf{e}}_R \times \hat{\mathbf{e}}_Z = -\hat{\mathbf{e}}_\phi$, or standard 2D $(R,Z)$ plane), the outward poloidal normal is $(+Z_s, -R_s)$. `determine_boundary_flux` constructs `n_perp = (-Z_s, R_s, ...)` — pointing **inward toward the magnetic axis**, inverting the sign (`-1×`) of all reported normal magnetic flux integrals $\int \mathbf{B}\cdot\mathbf{n}\,dS$!
2. **`0.0 / 0.0 = NaN` on Exact Closed Flux Surfaces (`L145-L165`):** Normalized normal-field error divides by `ndotB_max` (or flux norm) without guarding `ndotB_max == 0.d0`, producing `0.0d0 / 0.0d0 = NaN` (`SIGFPE` under `DEBUG=1`) on an ideal $\mathbf{n}\cdot\mathbf{B} \equiv 0$ surface.
3. **Implicit `SAVE` on Initialized `ndotB_max = 0.d0` (`L40-L50`):** Declaring `real*8 :: ndotB_max = 0.d0` gives `ndotB_max` the Fortran `SAVE` attribute so subsequent calls never reset `ndotB_max` when errors decrease.
4. **Hardcoded `i_shell = n_flux - 1` (`L55-L75`):** Assumes a single monolithic polar grid with `n_flux > 1`, indexing `i_shell <= 0` OOB when `n_flux <= 1` or mis-selecting interior nodes on multi-patch meshes.

### 1.2 Five Compound Physics & Numerical Bugs in `diagnostics/jorek_to_helena.f90` (`L55-L360`)

1. **Double `MU_zero` Multiplication Wipes HELENA Pressure-Gradient Parameter `B` to `0.000000` (`L220-L285`):** JOREK normalized pressure $p_{\text{JU}} = \mu_0 p_{\text{SI}}$ **already contains $\mu_0 = 4\pi\times 10^{-7}$**! `jorek_to_helena` multiplies `dp_dpsi` by `MU_zero` a **second time** (`~1.26e-6 ×`) and formats it with `f10.6`, printing **`0.000000`** across the entire profile (turning every exported tokamak equilibrium into a force-free $\beta = 0$ plasma in HELENA!).
2. **Fabricated Linear `fdf_dpsi` Profile (`L230-L270`):** Instead of calling JOREK's actual `ffprime(psi_n)` equilibrium profile (`models/ffprime.f90`), `jorek_to_helena` fabricates a hardcoded linear ramp for $FF'(\psi_N)$, violating the Grad–Shafranov current profile $j_\phi = -R p' - FF'/R$ of the JOREK equilibrium!
3. **Negative `XIAB` & `BVAC` When `F0 < 0` (`L290-L335`):** Computes minor-radius / vacuum-field HELENA parameters directly from signed `F0` without `abs(F0)`, feeding negative `BVAC` / `XIAB` into HELENA whenever toroidal field polarity is reversed (`F0 < 0`).
4. **Uninitialized `psi_xpoint` Read & Unsorted Deduplication Before `qsort2` (`L120-L210`):**
   - Passes uninitialized local `psi_xpoint` before `equil_info` / boundary determination on limiter grids.
   - Deduplicates adjacent poloidal angles `abs(tht_tmp(i+1) - tht_tmp(i)) < eps` **before** calling `qsort2(n, tht_tmp, ...)`! Duplicate angles from distinct element vertices are non-adjacent before sorting, survive deduplication, become adjacent *after* `qsort2`, and crash cubic spline `TB15A` with zero-knot division `/ (tht(i+1) - tht(i)) == / 0.0`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_026`).

---

## 3. Fix Proposals

1. In `diagnostics/determine_boundary_flux.f90`: orient `n_perp` outward (verifying `(R - R_axis)*n_R + (Z - Z_axis)*n_Z > 0`), initialize `ndotB_max = 0.d0` as an executable statement, guard `ndotB_max > 0.d0` before division, and guard `n_flux > 1`.
2. In `diagnostics/jorek_to_helena.f90`: remove the extra `* MU_zero` on `dp_dpsi` (and use `es16.8` scientific notation), evaluate actual `ffprime(psi_n)`, use `abs(F0)` for `BVAC`/`XIAB` magnitudes, initialize `psi_xpoint`, and run `qsort2` **before** adjacent-knot deduplication.
