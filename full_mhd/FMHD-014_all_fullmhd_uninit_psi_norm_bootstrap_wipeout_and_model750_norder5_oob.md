# FMHD-014: All 4 Full-MHD Models Pass Uninitialized `psi_norm` to `bootstrap_current` (Silent `Jb ≈ 0` Wipeout / `psi_knots(0)` OOB) & `model750` `n_order >= 5` `values(1,k,0)` Heap OOB Write

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-014` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. Bug 1 is a genuine use of an undefined value that silently corrupts the bootstrap source in release builds, but it needs the opt-in `bootstrap = .true.` (default `.false.`; no full-MHD regression input sets it) in the specialised full-MHD models. The record's specific outcomes depend on what the uninitialised memory holds: release builds do not zero-initialise, so the "100% wipeout" case is not the default outcome, and `DEBUG=1` traps on the first comparison with the sNaN before the `psi_knots(0)` read. With `NEO = .true.` the value is only one Gauss point stale. Bug 2 needs the compile-time combination `model750`, `n_order >= 5`, and 1T or no neutrals; the 1T case leaves `T = 0` (immediately visible) and `-fcheck=all` catches the index-0 writes, so on its own it would be `T2`. |
| **Category** | Full-MHD Bootstrap Current & High-Order Initialization (`models/model7{10,11,12,50}/mod_elt_matrix_fft.f90`, `models/model750/initial_conditions.f90`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L259), [L760-L815](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L760-L815); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L240), [L594-L641](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L594-L641); [models/model711/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L233), [L560-L607](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L560-L607); [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L234), [L652-L697](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L652-L697); [models/model750/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initial_conditions.f90#L170-L179) |
| **Affected Models** | **ALL 4 Full-MHD models (`model710`, `model711`, `model712`, `model750`)** |
| **Trigger Conditions** | **Bug 1:** Every Full-MHD run with `bootstrap = .true.` (all 4 models). **Bug 2:** Every `model750` `n_order >= 5` run with `with_neutrals = .false.` (required for `with_impurities = .true.`) or `with_TiTe = .false.` (1T) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 Uninitialized `psi_norm` Passed to `bootstrap_current` Across ALL 4 Full-MHD Models (`750:L762, L794`; `712:L596, L620`; `711:L562, L586`; `710:L654, L676`)
```fortran
! models/model750/mod_elt_matrix_fft.f90:259, 760-767, 792-799, 815 (identical in 710/711/712)
real*8     :: ZKi_prof, ZKe_prof, ZK_prof, D_prof, psi_norm, D_prof_imp
...
call bootstrap_current(R, Z, R_axis, Z_axis, psi_axis, &
                       R_xpoint, Z_xpoint, psi_bnd, psi_norm, &
                       psi_axisym(ms,mt), psi_axisym_R(ms,mt), psi_axisym_Z(ms,mt), ...)
...
if ( NEO ) then
  psi_norm = get_psi_n(psi_axisym(ms,mt), Z)   ! FIRST assignment occurs AFTER if (bootstrap)!
```
- `psi_norm` is an uninitialized automatic local passed as `intent(in)` to `bootstrap_current` at every Gauss point `(ms, mt)` of every element!
- Under zero stack init (`-finit-real=zero` / OS zero pages): `mod_bootstrap_functions.f90:127` clamps `psi_n = 1.d-10`, where `ft_knots(1) = 0.0` (`L935`) $\implies L_{31}, L_{32}, L_{34} \approx 0 \implies$ **`Jb ≈ 0` everywhere (silent 100% wipeout of bootstrap current!)**.
- Under `> bootstrap_psin_cutoff` (`0.9995`): `L213` sets `Jb = 0.0`.
- Under `NaN` (`DEBUG=1` `-finit-real=snan`): `bootstrap_spline3_eval_all` (`L1106-L1110`) exits `do i = n-1, 1, -1` with **`i = 0`**, reading **`psi_knots(0)`, `q_knots(0)`, `ft_knots(0)`, `B_knots(0)` OOB** and injecting `NaN` into `current_source_Jp`!
- With `NEO = .true.`, `psi_norm` carries the *stale* flux value from the previous `(ms, mt)` Gauss point (and remains uninitialized on `(1, 1)`).

### 1.2 `model750` `n_order >= 5` Unconditional `Poisson(..., var_Ti/var_Te/var_rhon)` Heap OOB Write (`models/model750/initial_conditions.f90:L170-L179`)
When `with_neutrals = .false.` (explicitly recommended for `with_impurities = .true.` at `initialise_parameters.f90:348-349`) or `with_TiTe = .false.` (1T mode), `mod_model_settings.f90:69-78` sets `var_rhon = 0` or `var_Ti = var_Te = 0` (`var_T = 8`, `var_zj = 0`). Lines `170-179` unconditionally pass `ivar_out = 0` to `Poisson`:
- `element_matrix_projection.f90:81-83` reads OOB `nodes(i)%values(1, j, 0)` and spuriously matches `ivar_out == var_zj == 0`.
- `mod_poiss.f90:796` performs an **out-of-bounds heap write `node_list%node(i)%values(1, k, 0)` across every mesh node `i = 1..n_nodes`**!
- In 1T mode, `var_T` is never projected and remains **`0.d0`** across the entire mesh!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_014`).

---

## 3. Fix Proposals

1. Compute `psi_norm = get_psi_n(psi_axisym(ms,mt), Z)` **before** `if (bootstrap)` in all 4 Full-MHD models (`model750:759`, `model712:593`, `model711:559`, `model710:651`).
2. In `models/model750/initial_conditions.f90:170-179`: guard `var_Ti`/`var_Te` with `if (with_TiTe)` (and add `else; call Poisson(..., var_T)` for 1T), guard `var_rhon` with `if (with_neutrals)`, and guard `var_rhoimp` with `if (with_impurities)`.
