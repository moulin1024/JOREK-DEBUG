# STEL-004: Stellarator Bi-Quintic `ELM` Stride Scramble (`n_order+1` vs `n_degrees`), `model183`/`180` Open-BC Side-2 `get_chi` & Inverted `n_perp`, `+50%` Ohmic Jacobian, & Latent `mod_semianalytical` `Psi0` Injection

| Field | Value |
|---|---|
| **Bug ID** | `STEL-004` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Complete Column-Major `ELM` Scramble Under `n_order >= 5`, Hardcoded Side-2 `(1.0, xgauss)` Vacuum $\chi$ & Sign-Inverted Normal $\nabla\chi$ on Open Boundaries, $+50\%$ Ohmic Jacobian Error, & OpenMP Races)** |
| **Category** | 3D Stellarator MHD Models & Semi-Analytical Code Generator (`models/model180/`, `models/model183/`, `models/element_matrix_poisson3d.f90`, `models/mod_semianalytical.f90`) |
| **Affected File(s)** | [models/model183/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_elt_matrix_fft.f90#L33), [L354-L419](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_elt_matrix_fft.f90#L354-L419); [models/model183/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L32-L36), [L54](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L54), [L237](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L237); [models/model183/mod_equations.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_equations.f90#L458-L465); [models/model180/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_matrix_open.f90#L211), [L229-L253](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_matrix_open.f90#L229-L253); [models/element_matrix_poisson3d.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_poisson3d.f90#L18); [models/mod_semianalytical.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_semianalytical.f90#L473-L509) |
| **Affected Models** | `model180`, `model183` *(strictly distinct from [STEL-001](STEL-001_semianalytical_gencode_precedence_drops_Bv2.md), [STEL-002](STEL-002_model180_open_bc_curlB_missing_Bp_over_R.md), [STEL-003](STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md), and [FEM-001](../fem_vacuum_and_diagnostics/FEM-001_interp_derivatives_and_stellarator_open_bc.md))* |
| **Trigger Conditions** | **Bug 1:** `n_order >= 5` in stellarator models / `element_matrix_poisson3d`; **Bug 2:** `bc_natural_open = .true.` on any non-side-2 boundary in `model183` or side 3/4 in `model180`; **Bug 3:** `eta_ohmic > 0` in `model183`; **Bug 4:** OpenMP + `bc_natural_open` or `maintain_profiles` in `model183`; **Bug 5 (Latent):** `1.0 / expr` in `mod_semianalytical` |
| **Git Provenance** | [`e55ff600b`](https://github.com/iterorganization/JOREK/commit/e55ff600ba743854525e0303b6a801951c063c40) (2024-07-03), [`c0a0cc1bf`](https://github.com/iterorganization/JOREK/commit/c0a0cc1bfc2aca85b1e99a9acdcd9e1e566a1ca6) (2025-03-29), & [`7fca1c19d`](https://github.com/iterorganization/JOREK/commit/7fca1c19d1fc816242d9af1d9de9caaf155f1e77) (2026-12-03) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Explicit-Shape `ELM(DIM0, DIM0)` Uses `n_order + 1` Instead of `n_degrees` Across 6 Stellarator/3D-Poisson Files (`24M` vs `36M` Stride Scramble)
In `construct_matrix_mod.f90`, `thread_struct(tid)%ELM` is allocated with leading dimension `DIM0_caller = n_vertex_max * n_degrees * n_var * n_tor` (where `n_degrees = ((n_order+1)/2)**2`: `4` for bi-cubic `n_order = 3`, **`9` for bi-quintic `n_order = 5`**, `16` for `n_order = 7`).

Yet `models/model183/mod_elt_matrix_fft.f90:33`, `models/model183/mod_boundary_matrix_open.f90:54`, `models/element_matrix_poisson3d.f90:18` (and their `model180` / non-FFT twins) declare explicit-shape dummy `ELM(DIM0, DIM0)` with:
```fortran
integer, parameter :: DIM0 = n_vertex_max * (n_order + 1) * n_var * n_tor   ! BUG: 6 instead of 9 at n_order = 5!
```
Because Fortran passes explicit-shape arrays by raw base pointer without descriptor stride, for `n_order = 5` (`n_order + 1 = 6` vs `n_degrees = 9`, ratio $2/3$), writing `ELM(r, c)` inside the callee writes linear offset `(c - 1) * 24 M + r` instead of `(c - 1) * 36 M + r` ($M \equiv n_{\text{var}} n_{\text{tor}}$), **scrambling every column $c \ge 2$ across wrong rows and leaving the last $1/3$ of `ELM` untouched**!

### 1.2 Open-Boundary Vacuum Field `get_chi` Hardcodes Side-2 `(1.d0, xgauss(ms))` in `model183` & Inverts `n_perp` on Sides 3–4 in `model180`
1. **`model183/mod_boundary_matrix_open.f90:L237`:** Unconditionally calls `get_chi(nodes, 1.d0, xgauss(ms), phi, ...)` — hardcoding element side 2 ($s = 1, t = u$) regardless of which side (`1, 2, 3, 4`) the boundary edge actually lies on! On sides 1 ($t = 0$), 3 ($t = 1$), and 4 ($s = 0$), the vacuum stellarator field $\nabla\chi$ is evaluated on the **wrong side of the element**.
2. **`model180/mod_boundary_matrix_open.f90:L211, L229-L253`:** Reverses $(s, t)$ parametrization on sides 3 and 4 (`1.d0 - xgauss(ms)`) without negating the outward normal tangent sign `n_perp`, **inverting the sign of $\mathbf{n}\cdot\nabla\chi_{\text{domm}}$** on every side-3 and side-4 boundary segment!

### 1.3 `model183/mod_equations.f90:L458-L465`: Missing `(gamma - 1.d0)` in 1T & 2T Ohmic-Heating Temperature Jacobians (`+50%` Error)
In `model183/mod_equations.f90`, the Ohmic-heating RHS multiplies `(gamma - 1.d0) * eta_ohm * J_par**2`, whereas both the 2T (`L458`, `Qjac(var_Te, var_Te)`) and 1T (`L465`, `Qjac(var_T, var_T)`) temperature derivatives `deta_ohm_dT * J_par**2` **omit `(gamma - 1.d0)`** — making the Ohmic-heating temperature Jacobian **$1/(\gamma - 1) = 1.5\times$ ($+50\%$) too large** for $\gamma = 5/3$.

### 1.4 OpenMP Races on `save :: printed` & Incomplete FFT `maintain_profiles` (`model183`)
- `models/model183/mod_boundary_matrix_open.f90:L32-L36` mutates shared `logical, save :: printed, orient_printed` inside the OpenMP boundary assembly loop (data race).
- `models/model183/mod_elt_matrix_fft.f90:L354-L419` (`maintain_profiles`) populates 2nd derivatives only into toroidal plane slot `1` instead of all `1:n_plane` quadrature planes before FFT projection.

### 1.5 Latent Code-Generator Bug in `mod_semianalytical.f90:L473-L509`: `divnexpr`/`divcexpr` (`1.0 / expr`) Injects `eq(1,0,0,0,:) = Psi0` Into Numerator
In `mod_semianalytical.f90:473-509`, dividing a real/integer scalar constant `c` by a symbolic expression `c / expr` initializes the numerator buffer from slot `1` (`eq(1,0,0,0,:)` = $\Psi_0$) instead of `0.0`, emitting `(eq(1,0,0,0,:) + c) / expr`! *(Currently latent in the generated `model180`/`183` equations because existing expressions use `expr ** (-1)` or `expr1 / expr2`, but corrupts any future `c / expr` equation immediately.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_004`).

---

## 3. Fix Proposals

1. Replace `(n_order + 1)` with `n_degrees` in `DIM0` across `model183/mod_elt_matrix_fft.f90`, `model183/mod_boundary_matrix_open.f90`, `element_matrix_poisson3d.f90`, and their `model180` / non-FFT counterparts.
2. Pass the true side-mapped `(s_bnd, t_bnd)` coordinates to `get_chi` in `model183/mod_boundary_matrix_open.f90:237`, and preserve consistent counter-clockwise outward normal orientation `n_perp` on sides 3 & 4 in `model180/mod_boundary_matrix_open.f90:229-253`.
3. Multiply `L458` and `L465` in `model183/mod_equations.f90` by `(gamma - 1.d0)`; guard `printed`/`orient_printed` with `!$omp critical` (or `$omp single`); populate `1:n_plane` in `maintain_profiles`; and zero-initialize the scalar numerator accumulator in `mod_semianalytical.f90:473-509`.
