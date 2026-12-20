# FMHD-012: `model750` Single-Temperature (`with_TiTe = .false.`) Strong-Form Mach-1 BC Completely Omits `var_T` LHS Jacobian Coupling

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-012` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2** *(confirmed on 2026-12-19)*. In 1T `model750` with the strong-form Mach-1 boundary condition, the six temperature entries of the boundary matrix use `var_Ti`/`var_Te`, which are 0 in 1T, so `mod_assembly` silently drops them. For $n = 0$ the residual is correct, so only the Jacobian is wrong (the boundary velocity lags $T$ by one step; the steady state is right). For $n \ge 1$ the right-hand side is 0, so these entries *are* the boundary condition, and the solved Mach-1 condition loses its $\delta T_n$ term. It needs two non-default choices (a 1T build and `Mach1_openBC = .false.`), only target nodes are affected, and no 1T test covers it; the default open boundary condition handles 1T correctly. |
| **Category** | Full-MHD Strong-Form Boundary Conditions (`models/model750/mod_boundary_conditions.f90`) |
| **Affected File(s)** | [models/model750/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L465-L477), [L809-L823](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L809-L823), [L894-L924](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L894-L924) |
| **Affected Models** | `model750` (`with_TiTe = .false.`, distinct from [FMHD-008](FMHD-008_fullmhd_centrifugal_ohmic_hall_eta_araz_and_bc_bugs.md)) |
| **Trigger Conditions** | **Opt-in:** `model750` built with `with_TiTe = .false.` (a compile-time setting; default `.true.`, `mod_model_settings.f90` L8), giving `var_T = 8`, `var_Ti = var_Te = 0`, together with the strong-form Mach-1 condition (`Mach1_openBC = .false.`, default `.true.`, `preset_parameters.f90` L712; `mach_one_bnd_integral = .false.`, `no_mach1_bc = .false.`). Only target nodes with boundary types 1/4/5/11/15 (L270–L278); the $n \ge 1$ effect needs `n_tor > 1`. The 2T strong form is tested (`inxflow_750_TiTe_rhon`: `Mach1_openBC = .f.`, `n_tor = 3`); no `model750` test uses 1T. |
| **Git Provenance** | The `var_Ti`/`var_Te` matrix lines come from [`c495d59fb`](https://github.com/iterorganization/JOREK/commit/c495d59fb3daad7095af5c1161ff6ec196f864c7) (2022-10-23) in `model711`/`712`, which were 2T-only and correct then. [`35cfab764`](https://github.com/iterorganization/JOREK/commit/35cfab7641ad21e0536228873c979e996cf8b348) (2022-12-28) added the `with_TiTe` switch to `model712`, making index 0 possible, and [`21cd31e6d`](https://github.com/iterorganization/JOREK/commit/21cd31e6d10fe32e56ccf8fd528a314692387177) (2023-01-10, "removing few bugs") added the 1T right-hand-side branch without updating the matrix entries: that is the real origin. Copied into `model750` at its creation, [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09); the current `var_T` expression dates from [`247824e05`](https://github.com/iterorganization/JOREK/commit/247824e05a857ffd3267cec57be1f2e4495c25e4) (2023-02-14). The record previously cited only the baseline `963d5790a`. |

---

## 1. Detailed Bug Description & Proof

At [models/model750/mod_boundary_conditions.f90:L465-L477](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L465-L477), the strong-form Mach-1 RHS properly branches on `if (with_TiTe)` and reads `var_T` when `with_TiTe = .false.`. Yet all 6 temperature Jacobian insertions in the value LHS (`L809-L823`) and derivative LHS (`L894-L924`) hardcode **`var_Ti`** and **`var_Te`** only:
```fortran
call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Ti, in, zbig * BC_tmp, ...)
call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Te, in, zbig * BC_tmp, ...)
```
In `models/model750/mod_model_settings.f90` (L69 for `var_T`, L71–L72 for `var_Ti`/`var_Te`; `with_TiTe` at L8), `with_TiTe = .false.` sets `var_T = 8` and **`var_Ti = 0, var_Te = 0`**. Inside `models/mod_assembly.f90:44`, `if ((k == 0) .or. (k2 == 0)) return` silently drops every call passing `var_Ti` or `var_Te`! Consequently, for $n = 0$ (`in == 1`, L793–L798, L878–L883) the RHS enforces $\mathbf{u} - \text{factor}\,\beta(T)\,\mathbf{B} = 0$ and its boundary derivative via `var_T`, while the implicit matrix has **zero** $\partial/\partial T$ and $\partial/\partial T_b$ entries. That is a Jacobian-only error: the boundary velocity lags $T$ by one step, but the steady state is correct. For $n \ge 1$ (L799–L801, L884–L886) the RHS is 0, so the matrix entries are the boundary condition itself, and the solved perturbed Mach-1 relation silently drops $\delta T_n$. Its effect on a solution has not been quantified. With `zbig = 1e12` (L190) the leftover $\mathcal{O}(1)$ element-matrix entries are negligible.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_012`; it only checks the variable indices, not the physics).

---

## 3. Patch Proposal

```diff
--- a/models/model750/mod_boundary_conditions.f90
+++ b/models/model750/mod_boundary_conditions.f90
@@ -807,18 +807,26 @@
-          ! --- LHS for variable value d/dTi
           if (var_VVV(k) == var_uR) BC_tmp = - factor * beta_T * BR
           if (var_VVV(k) == var_uZ) BC_tmp = - factor * beta_T * BZ
           if (var_VVV(k) == var_up) BC_tmp = - factor * beta_T * Bp
-          call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Ti, in, &
-                                                 zbig * BC_tmp, index_min, index_max, a_mat)
-          call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Te, in, &
-                                                 zbig * BC_tmp, index_min, index_max, a_mat)
+          if (with_TiTe) then
+            call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Ti, in, &
+                                                   zbig * BC_tmp, index_min, index_max, a_mat)
+            call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Te, in, &
+                                                   zbig * BC_tmp, index_min, index_max, a_mat)
+          else
+            call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_T,  in, &
+                                                   zbig * BC_tmp, index_min, index_max, a_mat)
+          end if
```
Apply the identical `if (with_TiTe) ... else ... var_T` branch to the `d/dT_b` and `d/dT` derivative LHS entries at `L894-L924`. *(At HEAD each call is preceded by its own `BC_tmp` block, L810–L812 and L818–L820, so the hunk above will not apply verbatim; the 1T `model710` boundary conditions, L795–L801 and L872–L888, are the template.)*
