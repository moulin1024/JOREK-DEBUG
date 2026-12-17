# RMHD-030: `model333` Singular 3D Harmonic Preconditioner (`n_tor > 3`) & Unconditional `NEO` + `model306`/`model333` Open-BC `0/0 = NaN` & Inverted Sheath Flux Sign

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-030` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE DEFAULT` in Every 3D `model333` Run With `n_tor > 3`: 50% Rank-Deficient Singular Harmonic Preconditioner + Guaranteed `0/0 = NaN` & Wrong Sheath Flux Sign in `model306`/`model333` Open BCs)** |
| **Category** | Specialized Reduced-MHD Preconditioner Assembly & Open Boundary Matrices (`models/model333/`, `models/model306/`) |
| **Affected File(s)** | [models/model333/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_elt_matrix_fft.f90#L111-L126), [L160-L211](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_elt_matrix_fft.f90#L160-L211); [models/model333/construct_variables.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/construct_variables.f90#L772-L788); [models/model333/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_boundary_matrix_open.f90#L191-L194), [L217-L267](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_boundary_matrix_open.f90#L217-L267); [models/model333/equations.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/equations.f90#L921-L950); [models/model306/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_boundary_matrix_open.f90#L109-L186) |
| **Affected Models** | `model333`, `model306` *(distinct from [RMHD-015](RMHD-015_open_bc_and_mach1_bugs_model500_501_502_307_333.md), [RMHD-016](RMHD-016_fft_toroidal_deriv_model500_307_333_and_btheta2_metric.md), [RMHD-019](RMHD-019_model305_306_mach1_var_jec_nan_build_breaks_and_vt0.md), [RMHD-028](RMHD-028_model305_306_fft_missing_eccd_equations_and_model501_502_rotation_decay.md))* |
| **Trigger Conditions** | **Bug 1:** **Every 3D `model333` run with `n_tor > 3`** ($n_{\text{harm}} \ge 2$). **Bug 2:** `model333` with `bc_natural_open=.true.` on flux-surface walls (`boundary == 2`) or any run hitting `Btheta2 == 0` in unguarded `NEO` LHS. **Bug 3:** Every `model306` run with `bc_natural_open=.true.` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT` `model333` (`n_tor > 3`): Identically Singular (50% Rank-Deficient) Harmonic Preconditioner Blocks
When assembling GMRES harmonic preconditioner blocks (`i_tor_min /= 1 .or. i_tor_max /= n_tor`), [models/model333/mod_elt_matrix_fft.f90:L111-L126](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_elt_matrix_fft.f90#L111-L126) sets `use_fft = .false.` and skips `ELM_apply_fft`. Yet `ELM_build_basis_functions` ([models/model333/construct_variables.f90:L772-L781](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/construct_variables.f90#L772-L781)) does **not** take `use_fft` and instead checks `if (n_tor .gt. 3)`:
```fortran
if (n_tor .gt. 3) then
  HHZ(i_tor,i_plane) = 1.d0; HHZ_p(i_tor,i_plane) = 1.d0; HHZ_pp(i_tor,i_plane) = 1.d0
```
- For every non-axisymmetric harmonic block `(2k, 2k+1)` when `n_tor > 3`, the $\cos(n\phi)$ and $\sin(n\phi)$ basis functions and derivatives are **identically `1.d0`**: every $2\times 2$ harmonic sub-block has identical rows and columns ($E_{2k,2k} = E_{2k,2k+1} = E_{2k+1,2k} = E_{2k+1,2k+1}$, $\det = 0$), making the **entire $n \ge 1$ preconditioner identically singular (50% rank-deficient)**!
- On the $n = 0$ preconditioner block `(1, 1)`, `HHZ_p = HHZ_pp = 1.d0` injects bogus $\partial_\phi, \partial_\phi^2$ operators into the axisymmetric matrix. Hardcoding `n_tor > 3` also ignores `n_tor_fft_thresh`.

### 1.2 `model333` Open BC `0/0 = NaN` on Flux-Surface Walls & Unguarded `NEO` LHS
1. [models/model333/mod_boundary_matrix_open.f90:L191-L194](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_boundary_matrix_open.f90#L191-L194) computes `normal_sign = bdotn / abs(bdotn)` and `normal_sign3 = ps0_s / abs(ps0_s) * normal_sign`. On any flux-surface-aligned outer wall (`boundary == 2`), `bdotn = 0.d0` and `ps0_s = 0.d0`, producing **`0.d0 / 0.d0 = NaN`** and poisoning `RHS`/`ELM` via `0.d0 * NaN = NaN` (unlike `model303`, which uses `sign(1.d0, ...)`).
2. [models/model333/equations.f90:L921-L950](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/equations.f90#L921-L950) runs `NEO` LHS assembly **without an `if (NEO)` guard** (allowing `0.d0 / Btheta2**2 = NaN` even when `NEO = .false.`) and omits `* Btheta2 / (Btheta2 + epsil)` in `amat(7,7)` (`L949`), overestimating parallel neoclassical damping near the axis/X-point by $\epsilon / B_\theta^2 \to \infty$.

### 1.3 `model306` Open BC `0/0 = NaN` on `Vpar0 = 0` / `ps0_s = 0`, Wrong Sheath Sign, & Missing `mach_one_bnd_integral`
At [models/model306/mod_boundary_matrix_open.f90:L126-L133, L149-L186](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_boundary_matrix_open.f90#L126-L133):
1. `normal = (Vpar0 * ps0_s) / abs(Vpar0 * ps0_s)` evaluates **`0.d0 / 0.d0 = NaN`** at $t = 0$ (`Vpar0 = 0`) and on all `boundary == 2` walls (`ps0_s = 0`), poisoning `RHS` and `ELM` (`NaN + zbig = NaN`).
2. Even when nonzero, `vpar0 * ps0_s * normal = +|vpar0 * ps0_s| > 0` unconditionally, **inverting the sign** of density-reflection and sheath heat-transmission fluxes (and their Jacobians) whenever parallel flow is inward ($V_\parallel (\mathbf{B}\cdot\mathbf{n}) < 0$)!
3. `model306/mod_boundary_conditions.f90:368` skips pointwise Mach-1 when `mach_one_bnd_integral = .true.`, but `mod_boundary_matrix_open.f90` never assembles `rhs_ij_7`/`amat_76`/`amat_77`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_030`).

---

## 3. Patch Proposals

```diff
--- a/models/model333/mod_elt_matrix_fft.f90
+++ b/models/model333/mod_elt_matrix_fft.f90
@@ -110,7 +110,7 @@
     if ( (i_tor_min == 1) .and. (i_tor_max == n_tor) ) then
-      use_fft = n_tor > 3
+      use_fft = n_tor > n_tor_fft_thresh
     else
       use_fft = .false.
     end if
--- a/models/model333/construct_variables.f90
+++ b/models/model333/construct_variables.f90
@@ -749,7 +749,7 @@
-subroutine ELM_build_basis_functions(element, nodes, ms, mt, i_plane, i_vertex, i_order, i_tor, &
+subroutine ELM_build_basis_functions(use_fft, element, nodes, ms, mt, i_plane, i_vertex, i_order, i_tor, &
@@ -772,7 +772,7 @@
-  if (n_tor .gt. 3) then
+  if (use_fft) then
--- a/models/model333/mod_boundary_matrix_open.f90
+++ b/models/model333/mod_boundary_matrix_open.f90
@@ -191,4 +191,4 @@
-    bdotn = (+ ps0_y * normal(1) - ps0_x * normal(2)) / sqrt(ps0_x**2 + ps0_y**2)
-    normal_sign  = bdotn / abs(bdotn)
-    normal_sign3 = ps0_s / abs(ps0_s) * normal_sign
+    bdotn        = (+ ps0_y * normal(1) - ps0_x * normal(2)) / (x_g(ms) * Btot)
+    normal_sign  = sign(1.d0, bdotn)
+    normal_sign3 = sign(1.d0, ps0_s) * normal_sign
```
And in `models/model333/equations.f90:921-950`, wrap in `if (NEO)` and multiply `amat(7,7)` by `Btheta2 / (Btheta2 + epsil)`; in `models/model306/mod_boundary_matrix_open.f90`, port `model303`'s geometric `sign(1.d0, bdotn) * sign(1.d0, ps0_s)` outward normal and add the `if (mach_one_bnd_integral)` `rhs_ij_7`/`amat_76`/`amat_77` block.
