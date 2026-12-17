# RMHD-029: `LIVE DEFAULT` Slab/2D Models (`model001`–`model004`) — `model004` Doubly-Periodic Singular Global Matrix ($1{,}080$ Zero Rows), `model002–004` Zeroed Radial Hermite Slopes (`0%` Node Gradient), & `model001` Empty `mod_elt_matrix_fft` Stub

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-029` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT`: 100% Singular Global Matrix in `model004` Doubly-Periodic BC & `model001` Default `n_tor=3` Empty FFT Stub; $-100\%$ Radial Background Node Slopes & $+50\%$ Overshoot in `model002–004` + `0/0` NaN & `values(:,:,0)` OOB)** |
| **Category** | Reduced-MHD Slab, Interchange/Blob, & Vortex Models (`models/model001/`–`models/model004/`) |
| **Affected File(s)** | [models/model004/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/initial_conditions.f90#L51-L68), [L124](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/initial_conditions.f90#L124), [L162-L200](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/initial_conditions.f90#L162-L200); [models/model004/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/mod_boundary_conditions.f90#L183); [models/model002/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initial_conditions.f90#L47-L63), [L119](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initial_conditions.f90#L119); [models/model003/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/initial_conditions.f90#L48-L77), [L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model003/initial_conditions.f90#L168); [models/model001/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model001/mod_elt_matrix_fft.f90#L52); [models/model001/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model001/mod_elt_matrix.f90#L218); [models/model001/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model001/initial_conditions.f90#L71) |
| **Affected Models** | `model001`, `model002`, `model003`, `model004` |
| **Trigger Conditions** | **Live Default:** Every `model004` run (Bugs 1–2), every `model002` & `model003` run with non-flat background profiles (Bug 2), and every `model001` run with default `n_tor = 3 >= n_tor_fft_thresh = 2` or non-harmonic initial vorticity (Bug 3) |
| **Git Provenance** | [`28306a6ba`](https://github.com/iterorganization/JOREK/commit/28306a6ba1c345ec3b2bebe0b8d2b4e379c6be25) (2022-07-30, `model002–004/initial_conditions.f90`), [`51c068921`](https://github.com/iterorganization/JOREK/commit/51c0689213016f83cf2fc8e9a035f47e7a5db586) (2023-04-02, `model004/mod_boundary_conditions.f90`), [`1cf85f3af`](https://github.com/iterorganization/JOREK/commit/1cf85f3af9181da6c71f14976865ccda26d9d118) (2021-01-12, `model001`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT` `model004`: Doubly-Periodic Index Aliasing Leaves $4(n_R + n_Z - 3)\,n_{\text{var}}\,n_{\text{tor}}$ Identically Zero Matrix Rows & Columns
In [models/model004/initial_conditions.f90:L162-L173](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/initial_conditions.f90#L162-L173), doubly-periodic boundary conditions overwrite right-edge (`boundary == 1`) and top-edge (`boundary == 2, 3`) `node%index(1:4)` with their periodic left/bottom twin indices **after** `index_total = 4 * n_nodes` has already been assigned, without compacting orphaned DOF indices or placing `1`s on their diagonals. Then [models/model004/mod_boundary_conditions.f90:L183](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model004/mod_boundary_conditions.f90#L183) `cycle`s past `boundary == 1, 2, 3` (penalizing only `boundary == 1` when singly periodic, leaving $4(n_Z - 2)\,n_{\text{var}}\,n_{\text{tor}}$ top/bottom orphaned indices untouched — e.g. **$1{,}080$ identically zero rows and columns** on a $32\times 32$, `n_var = 3`, `n_tor = 3` grid, or **$2{,}196$ zero rows/cols** when `boundary == 1` is also skipped)! In addition, `Poisson(..., var_u, var_w)` at `L200` solves $\nabla^2 w = \dots$ on a doubly-periodic torus without pinning the constant nullspace mode ($1\in\ker\nabla^2$).

### 1.2 `LIVE DEFAULT` `model002`, `model003`, `model004`: Zeroed Radial Background Hermite Slopes (`values(1,2:4,1) == 0` Instead of `x(1,2:4,1)`), `0/0 = NaN` at Blob Center, & `values(1,j,0)` OOB
In slab interchange/blob models `model002` (`n_var = 3: u, w, rho`), `model003` (`n_var = 4: u, w, rho, T`), and `model004` (`n_var = 3`), **variable `1` is electrostatic potential `var_u = 1` (initialized to `0.d0`) — NOT $\psi$**! Background radial profiles `density(..., R, ...)` and `temperature(..., R, ...)` are functions of major radius $R = \texttt{node\%x}(1,1,1)$, so `dn_dpsi` is physically $\frac{dn}{dR}$.

Yet [models/model002/initial_conditions.f90:L47-L63](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model002/initial_conditions.f90#L47-L63) (and `model003:L48-L77`, `model004:L51-L68`), copy-pasted from tokamak RMHD (`var_psi = 1`), multiplies `dn_dpsi` and `dT_dpsi` by **`node%values(1, 2:4, 1)`** (which is **`0.d0`**!) instead of **`node%x(1, 2:4, 1)`** ($R_s, R_t, R_{st}$):
```fortran
node_list%node(i)%values(1,2,3) = dn_dpsi * node_list%node(i)%values(1,2,1)   ! BUG: values(1,2,1) == u_s == 0.d0!
```
**Mathematical Proof on Cubic Hermite Basis:**
For a linear background profile $n(R) = n_0 + g\,(R - R_0)$ across element $[R_k, R_{k+1}]$ of width $\Delta R$, setting nodal slopes $n_s = 0$ instead of $g\,\Delta R/3$ gives the staircase cubic Hermite interpolant $\tilde{n}(s) = n(R_k) + g\,\Delta R\,(3 s^2 - 2 s^3)$:
- Nodal radial gradient $\partial_R \tilde{n}(R_k) = \mathbf{0}$ (**$-100\%$ error** at every mesh node!).
- Midpoint radial gradient $\partial_R \tilde{n}(R_{k+1/2}) = \mathbf{1.5\,g}$ (**$+50\%$ overshoot**), exciting grid-scale curvature-drive oscillations $\propto \partial_Z n / \partial_R n$ at $t = 0$!
- **Two further bugs in the same routine:** (a) When a seeded Gaussian blob center `(R_blob, Z_blob)` coincides with a grid node (`r = sqrt((R-R0)**2 + (Z-Z0)**2) == 0`), `dr_dR = (R - R0)/r` (`model002:L119`, `model003:L168`, `model004:L124`) evaluates **`0.d0 / 0.d0 = NaN`**; (b) for `n_order >= 5`, calling `Poisson(..., 0, ..., var_psi, var_rho, ...)` passes **`var_psi == 0`**, reading `values(1, j, 0)` **out of bounds**!

### 1.3 `LIVE DEFAULT` `model001`: Default `n_tor = 3` Calls Empty `return` Stub `mod_elt_matrix_fft.f90` & `rhs_ij_2 = 0` Freezes Initial Vorticity Residual
1. **Empty FFT stub (`models/model001/mod_elt_matrix_fft.f90:L52`):** `preset_parameters.f90` defaults to `n_tor = 3` and `n_tor_fft_thresh = 2`. In `construct_matrix_mod.f90:497`, `n_tor > n_tor_fft_thresh` (`3 > 2`) routes assembly to `model001/mod_elt_matrix_fft.f90`, whose body is literally an **empty `return` statement** (`L52`), leaving the entire interior matrix and RHS **identically zero**! *(For the duplicate `aux_nodes` declaration at `model001/mod_elt_matrix.f90:L19, L24` that also breaks upstream compilation, see [NUM-006](../tools_and_numerics/NUM-006_config_sh_posix_sed_drops_with_macros_and_defaults_mk_ifx_build_breaks.md).)*
2. **Missing vorticity-definition RHS (`models/model001/mod_elt_matrix.f90:L218` + `initial_conditions.f90:L71`):** Because JOREK solves for $\delta u, \delta w$, enforcing $w^{n+1} = \nabla^2 u^{n+1}$ (`amat_21 + amat_22 = 0`) requires `rhs_ij_2 = -(v_x*u0_x + v_y*u0_y + v*w0)*xjac`. Hardcoding `rhs_ij_2 = 0.d0` evolves only $\delta w = \nabla^2 \delta u$, permanently freezing any initial residual $w^0 - \nabla^2 u^0 \neq 0$ (which is guaranteed nonzero because `initial_conditions.f90:71` zeroes all Hermite vorticity slopes `values(1, 2:4, 2) = 0.d0`!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_029`).

---

## 3. Fix Proposals

1. In `model004`: either compact `node%index` after periodic aliasing (recomputing `index_total`) or place `zbig` identity penalties (`a_mat = zbig, rhs = 0`) on all orphaned periodic DOF indices, and pin one `var_w` DOF in the doubly-periodic `Poisson` solve (`L200`).
2. In `model002`, `model003`, and `model004/initial_conditions.f90`: replace `node%values(1, 2:4, 1)` with `node%x(1, 2:4, 1)` (`R_s, R_t, R_st`) in all radial background Hermite derivatives (`d2n_dpsi2 * R_s * R_t + dn_dpsi * R_st` for DOF 4), compute Gaussian blob derivatives directly from `-2*(R - R0)/w**2 * exp(-r**2/w**2)` (avoiding `/ r` at $r = 0$), and guard `n_order >= 5` without `var_psi = 0`.
3. In `model001`: implement `mod_elt_matrix_fft.f90` (or force `use_fft = .false.` / `n_tor_fft_thresh = huge(1)` in `model001`), set `rhs_ij_2 = -(v_x*u0_x + v_y*u0_y + v*w0)*xjac` at `mod_elt_matrix.f90:218`, and project initial `var_w` via `Poisson` in `model001/initial_conditions.f90`.
