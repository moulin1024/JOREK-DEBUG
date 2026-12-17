# DIAG-006: `LIVE` Mirror-Inverted `(s, t)` on Sides 3 & 4 (`find_limiter`, `boundary_check`, `mod_boundary::get_st_on_bnd`, & `mod_vacuum_fields`), `reverse_elem` Field Wipe, & `find_strike` 3-vs-2 ABI Mismatch / OOB

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-006` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE` Mirror-Inverted Limiter Coordinates & `is_private`, Wrong STARWALL Boundary Check & Biot–Savart Surface Fields, Boundary Element Wipe, & `find_strike` ABI Mismatch / OOB)** |
| **Category** | Live Equilibrium, Limiter, & Boundary-Element Infrastructure (`diagnostics/find_limiter.f90`, `diagnostics/boundary_check.f90`, `diagnostics/find_strike.f90`, `grids/mod_boundary.f90`, `vacuum/mod_vacuum_fields.f90`, `models/equil_info.f90`) |
| **Affected File(s)** | [diagnostics/find_limiter.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_limiter.f90#L95-L160); [diagnostics/boundary_check.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/boundary_check.f90#L52), [L83-L98](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/boundary_check.f90#L83-L98), [L113](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/boundary_check.f90#L113), [L190-L202](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/boundary_check.f90#L190-L202), [L248-L253](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/boundary_check.f90#L248-L253); [grids/mod_boundary.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_boundary.f90#L53-L72), [L451-L479](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_boundary.f90#L451-L479), [L509-L529](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_boundary.f90#L509-L529); [vacuum/mod_vacuum_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/mod_vacuum_fields.f90#L697-L722); [models/equil_info.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L324); [diagnostics/find_strike.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_strike.f90#L4-L44) |
| **Affected Models** | **All tokamak JOREK models** (`equilibrium.f90:417, 763`, `equil_info.f90:202, 324`, `vacuum_response.f90:1981`, `mod_boundary.f90`, & `mod_vacuum_fields.f90`) |
| **Trigger Conditions** | **Live Default (Bugs 1, 2, 4):** Every tokamak run with boundary elements on element sides 3 or 4 (`find_limiter`, `equil_info`), or `sort_bnd_elements` reversing an edge (`reverse_elem`), or every `equil_info` call (`find_strike`). **Live Opt-In (Bugs 1, 3):** Free-boundary STARWALL runs (`boundary_check`, `mod_vacuum_fields`) |
| **Git Provenance** | [`f753c1fa5`](https://github.com/iterorganization/JOREK/commit/f753c1fa51d78abfa45b4d8c7e1f8b259a064c9e) (2024-05-17, `find_limiter.f90`), [`e54ef2aed`](https://github.com/iterorganization/JOREK/commit/e54ef2aedc0944cef96b3f3731f42acd0da14acc) (2022-04-05, `boundary_check.f90`), [`1cf85f3af`](https://github.com/iterorganization/JOREK/commit/1cf85f3af9181da6c71f14976865ccda26d9d118) (2021-01-12, `find_strike.f90`), [`5a3950758`](https://github.com/iterorganization/JOREK/commit/5a3950758598c32395c7f0e2018384f6f25ef6e9) (2026-01-29, `mod_boundary.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE` Mirror-Inverted `(s, t)` Parameterization on Element Sides 3 & 4 (`find_limiter.f90:L95-L160`, `boundary_check.f90:L83-L98`, `mod_boundary.f90:L509-L529`, `mod_vacuum_fields.f90:L697-L722`)
In `grids/mod_boundary.f90:53-62`, every 1D boundary element is constructed counter-clockwise from 2D element vertices `(iv1, iv2) = (iside, mod(iside, 4) + 1)`:
- **Side 1 (`t = 0`):** `vertex(1) = (s=0, t=0)` $\to$ `vertex(2) = (s=1, t=0)` ($s = u$)
- **Side 2 (`s = 1`):** `vertex(1) = (s=1, t=0)` $\to$ `vertex(2) = (s=1, t=1)` ($t = u$)
- **Side 3 (`t = 1`):** `vertex(1) = (s=1, t=1)` $\to$ `vertex(2) = (s=0, t=1)` (**$s = 1 - u$**, NOT $u$!)
- **Side 4 (`s = 0`):** `vertex(1) = (s=0, t=1)` $\to$ `vertex(2) = (s=0, t=0)` (**$t = 1 - u$**, NOT $u$!)

Exact algebraic check of `elements/mod_basisfunctions.f90:149-157` confirms that along side 3 ($t = 1$) with $s = 1 - u$:
$$H_{\text{2D}}(3, 1)(1-u, 1) = (1-u)^2(1+2u) = H_{\text{1D}}(1, 1)(u), \qquad H_{\text{2D}}(4, 1)(1-u, 1) = u^2(3-2u) = H_{\text{1D}}(2, 1)(u),$$
and identically along side 4 ($s = 0$) with $t = 1 - u$. Thus the 1D boundary coordinate $u = \texttt{s\_or\_t} \in [0, 1]$ (used by both `basisfunctions1(u, H1)` and `CUB1D(PSIM, ..., R)` with $u = (R+1)/2$) **always runs from `vertex(1)` ($u=0$) to `vertex(2)` ($u=1$)**.

Yet **all three** mapping sites in JOREK omit `1.d0 - s_or_t` on sides 3 and 4:
```fortran
! diagnostics/find_limiter.f90:137-146, diagnostics/boundary_check.f90:89-98, grids/mod_boundary.f90:518-527 (BUGGY!)
select case (mv1)
case (1); s_pt = s_or_t; t_pt = 0.d0
case (2); s_pt = 1.d0;   t_pt = s_or_t
case (3); s_pt = s_or_t; t_pt = 1.d0   ! BUG: should be s_pt = 1.d0 - s_or_t !
case (4); s_pt = 0.d0;   t_pt = s_or_t ! BUG: should be t_pt = 1.d0 - s_or_t !
end select
```
- **`find_limiter.f90` (`LIVE DEFAULT` in `equilibrium.f90:417` & `equil_info.f90:202`):** Evaluates `(RR, Z)` and `(P_R, P_Z)` (used to classify `is_private` and report `R_lim, Z_lim`) at the **mirror-reflected position `1 - s_or_t`** on every side-3 and side-4 wall element! Furthermore, `find_limiter.f90:121-126` inherits the same missed-2nd-root and `A == 0` quadratic drop as `RZ_minmax` (`FEM-004`) and never checks the edge endpoints $R = \pm 1$.
- **`boundary_check.f90` (`LIVE` in `equilibrium.f90:763` & `vacuum_response.f90:1981`):** Evaluates STARWALL vacuum `B_par_v` via `H1(s_or_t)` at $u$, while evaluating JOREK plasma `B_par` via `interp(..., s_pt, t_pt)` at **$1 - u$** on every side-3 and side-4 element, corrupting the plasma-vacuum boundary residual check!
- **`grids/mod_boundary.f90:518-527` (`get_st_on_bnd`) + `vacuum/mod_vacuum_fields.f90:697-722`:** `mod_vacuum_fields.f90:712, 1144` passes `s_tria(2)` / `s_bnd` (defined along `vertex(1) -> vertex(2)` via `basisfunctions1`) into `get_st_on_bnd`, evaluating `Psi_pol, Psi_R_pol, Psi_Z_pol` at the **mirror-inverted point `1 - s_tria(2)`** on sides 3 & 4! In addition, `mod_vacuum_fields.f90:706-707` indexes `node_list%node(iv)%x(1, i_bas, 1:2)` with raw `i_bas = 1..2` instead of `bnd_element(i_bnd)%direction(i_vertex, i_bas)` (`1, 3` on sides 2 & 4), substituting $\partial_s R, \partial_s Z$ for $\partial_t R, \partial_t Z$ on every `s=const` boundary segment!

### 1.2 `grids/mod_boundary.f90:L451-L479`: `reverse_elem` Wipes Out `%element` and `%side`
```fortran
subroutine reverse_elem( bnd_elem )
  type(type_bnd_element) :: reversed_elem
  reversed_elem%vertex(1) = bnd_elem%vertex(2)
  ...
  reversed_elem%size(2,:) = bnd_elem%size(1,:)
  bnd_elem = reversed_elem
```
`reversed_elem` is an uninitialized local derived type whose `%element` and `%side` components are **never copied** before `bnd_elem = reversed_elem`! Whenever `sort_bnd_elements` (`L394`) reverses a boundary element (`bnd_elem%vertex(2) == current_vertex`), its parent element index and side ID are overwritten with uninitialized garbage/0!

### 1.3 `diagnostics/boundary_check.f90`: Ideal-Wall Wrong Matrix Bounds & Memory Leak (`L52, L113, L190-L202, L248-L253`)
When `resistive_wall = .false.` (ideal wall), `L113` reads `step = sr%a_ye%step` and `L190, 198` check `if (i_resp >= sr%a_ey%ind_start .and. i_resp <= sr%a_ey%ind_end)` instead of `sr%a_id%step` / `sr%a_id%ind_start..ind_end` (indexing `sr%a_id%loc_mat` using uninitialized/mismatched `a_ey`/`a_ye` bounds!). In addition, `L52` allocates `psibnd_coils` (mislabeled `"psibnd_vec"`) and `L248-253` never deallocates it (memory leak on every timestep when `boundary_check` runs).

### 1.4 `LIVE DEFAULT` `find_strike` 3-vs-2 Argument ABI Mismatch & Unbounded `R_strike(99)` OOB (`models/equil_info.f90:L324`, `diagnostics/find_strike.f90:L4-L44`)
- **Implicit-interface ABI mismatch:** `models/equil_info.f90:324` calls `call find_strike(node_list, bnd_elm_list, ES)` (**3 actual arguments**), whereas `diagnostics/find_strike.f90:4` defines `subroutine find_strike(node_list, bnd_elm_list)` (**2 dummy arguments**, accessing `ES` via `use equil_info`)! Under strict Fortran / LTO / `-Wall -Wextra` or stack-cleanup ABIs, passing a mismatched extra argument is undefined behavior.
- **Unbounded OOB write (`L38-42`):** `ES%R_strike`, `ES%Z_strike`, and `ES%i_bndelm_strike` are fixed-size arrays of length `99` (`models/equil_info.f90:57-59`), yet `L38-42` unconditionally increment `ES%num_strike = ES%num_strike + 1` and write `ES%R_strike(ES%num_strike)` with **no bounds check**, overflowing `ES` on any perturbed / stochastic boundary with $> 99$ flux-level crossings!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_006`).

---

## 3. Fix Proposals

1. In `find_limiter.f90:142-146`, `boundary_check.f90:94-98`, and `grids/mod_boundary.f90:523-527` (`get_st_on_bnd`): set `case (3): s = 1.d0 - s_or_t; t = 1.d0` and `case (4): s = 0.d0; t = 1.d0 - s_or_t` (respecting any reversed orientation if `reverse_elem` is used). In `mod_vacuum_fields.f90:706-707`, use `idir = bnd_elm_list%bnd_element(i_bnd)%direction(i_vertex, i_bas)`.
2. In `grids/mod_boundary.f90:459`: initialize `reversed_elem = bnd_elem` (preserving `%element` and `%side`) and record a `reversed` orientation flag before swapping `vertex`, `bnd_vertex`, `direction`, and `size` (**do not** negate `size(:, 2)`: JOREK's 1D Bézier basis `mod_basisfunctions.f90:46, 49` satisfies $H_{12}(1-u) \equiv +H_{22}(u)$ with no sign flip).
3. In `diagnostics/boundary_check.f90`: use `sr%a_id%step` / `sr%a_id%ind_start..ind_end` when `.not. resistive_wall`, and call `tr_deallocate(psibnd_coils, ...)` at exit.
4. Change `models/equil_info.f90:324` to `call find_strike(node_list, bnd_elm_list)` (or put `find_strike` in a module with an explicit interface) and guard `if (ES%num_strike < size(ES%R_strike))` in `find_strike.f90:38`.
