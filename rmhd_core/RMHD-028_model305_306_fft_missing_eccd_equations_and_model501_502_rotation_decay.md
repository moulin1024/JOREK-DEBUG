# RMHD-028: `model305` & `model306` `mod_elt_matrix_fft.f90` Completely Omit ECCD Variables `var_jec`/`var_jec2` (Singular Global Matrix) & `model501`/`502` Omit Maintaining Toroidal Rotation Source

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-028` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Identically Zero Rows/Columns for `var_jec` & `var_jec2` $\to$ Singular Matrix & Zero ECCD Drive in 3D FFT `model305`/`306`; Unmaintained Viscous Decay of Initialized Equilibrium Rotation in `model501`/`502`)** |
| **Category** | Reduced-MHD ECCD Models & Neutral/Impurity Momentum Balance (`models/model305/`, `models/model306/`, `models/model501/`, `models/model502/`) |
| **Affected File(s)** | [models/model305/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix_fft.f90#L720-L755); [models/model306/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix_fft.f90#L720-L756); [models/model501/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/initial_conditions.f90#L64-L69); [models/model501/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L1325-L1336); [models/model502/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/initial_conditions.f90#L64-L69); [models/model502/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1395-L1410) |
| **Affected Models** | `model305`, `model306` (Bug 1, distinct from [RMHD-019](RMHD-019_model305_306_mach1_var_jec_nan_build_breaks_and_vt0.md)); `model501`, `model502` (Bug 2) |
| **Trigger Conditions** | **Bug 1:** Any 3D `model305` or `model306` run with `n_tor > n_tor_fft_thresh` (e.g. lowering `n_tor_fft_thresh` from `100` to standard `2`, or running `n_tor > 100`). **Bug 2:** Any `model501` or `model502` run with equilibrium parallel/toroidal rotation (`V_0 /= 0` or `num_rot = .true.`) and `visco_par > 0` |
| **Git Provenance** | [`80eba13d2`](https://github.com/iterorganization/JOREK/commit/80eba13d26dbcd77d7eea674693b01348913b8b7) (2022-10-25) & [`4e18ca76f`](https://github.com/iterorganization/JOREK/commit/4e18ca76f8c83ffb91448c508199e243b39493c7) (2026-08-18) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `model305` & `model306` `mod_elt_matrix_fft.f90` Are Unupdated 7-Variable Copies of `model303`
`model305` (`n_var = 8`, adding ECCD current density `var_jec = 8`) and `model306` (`n_var = 9`, adding two ECCD beams `var_jec = 8, var_jec2 = 9`) assemble equations 8 and 9 plus Ohm's-law current-drive couplings `amat_18` (`-v * eta_T * jec / BigR`) and `amat_19` in their non-FFT routines (`model305/mod_elt_matrix.f90`, `model306/mod_elt_matrix.f90`).

However, [models/model305/mod_elt_matrix_fft.f90:L729-L748](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix_fft.f90#L729-L748) and [models/model306/mod_elt_matrix_fft.f90:L730-L749](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix_fft.f90#L730-L749) stop at `ij7` / `kl7` (`n_var = 7` from `model303`):
- **Zero interior rows and columns for `var_jec` (`k = 8`) and `var_jec2` (`k = 9`):** Every interior DOF of `var_jec` (and `var_jec2` in `model306`) has **identically zero** diagonal and off-diagonal entries across all elements and toroidal harmonics ($4 N_{\text{int}} n_{\text{tor}}$ zero rows/columns on bi-cubic meshes $\implies$ **100% singular global matrix**, crashing MUMPS/STRUMPACK/PaStiX LU factorization!).
- **Complete disappearance of ECCD current drive from Ohm's law (`var_psi`):** Neither `rhs_ij_1` nor `amat_18`/`amat_19` contains `jec0`, silently disabling ECCD NTM stabilization in 3D FFT mode! *(Masked only when `n_tor <= n_tor_fft_thresh = 100`, where JOREK falls back to $O(n_{\text{tor}}^2)$ `mod_elt_matrix.f90`; triggers immediately whenever a user sets standard `n_tor_fft_thresh = 2` for 3D performance.)*

### 1.2 `model501` & `model502` Initialize Equilibrium Rotation via `velocity()` But Omit `-Vt0_x`/`-Vt0_y` From All 4 Element Matrix Files
Both [models/model501/initial_conditions.f90:L64-L69](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/initial_conditions.f90#L64-L69) and [models/model502/initial_conditions.f90:L64-L69](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/initial_conditions.f90#L64-L69) call `velocity(...)` to initialize $v_\parallel(R,Z,0) = V_{t0}(\psi)$. In `model303:1000`, `model500`, and `model600:1753`, equilibrium rotation is maintained against parallel viscosity via `- visco_par * (v_x * (vpar0_x - Vt0_x) + v_y * (vpar0_y - Vt0_y))`.

By contrast, **all four** element-matrix routines in `model501` and `model502` (`model501/mod_elt_matrix_fft.f90:L1330`, `model501/mod_elt_matrix.f90`, `model502/mod_elt_matrix_fft.f90:L1403`, `model502/mod_elt_matrix.f90`) never call `velocity()` and assemble unsubtracted `- visco_par * (v_x * vpar0_x + v_y * vpar0_y)`, causing any initialized equilibrium rotation profile to decay exponentially at rate $\sim \mu_\parallel / a^2$ instead of remaining in force balance.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_028`).

---

## 3. Fix Proposals

1. Port the `var_jec` (and `var_jec2` in `model306`) equations, `rhs_ij_8`/`rhs_ij_9`, Ohm's-law `-v * eta_T * (jec0 [+ jec2_0]) / BigR` coupling, and `amat_18`/`amat_19`/`amat_8*`/`amat_9*` blocks from `model305/mod_elt_matrix.f90` and `model306/mod_elt_matrix.f90` into their `mod_elt_matrix_fft.f90` counterparts.
2. Evaluate `velocity(...)` (`psi_axisym` per [RMHD-023](RMHD-023_3d_sources_psi_phi0_symmetry_breaking_and_rotation_overflow.md)) in `model501` and `model502` (`mod_elt_matrix.f90` and `mod_elt_matrix_fft.f90`) and subtract `Vt0_x`, `Vt0_y` inside the `visco_par` diffusion operator (matching `model500`/`model600`).
