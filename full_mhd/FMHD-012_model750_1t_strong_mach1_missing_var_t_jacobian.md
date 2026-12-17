# FMHD-012: `model750` Single-Temperature (`with_TiTe = .false.`) Strong-Form Mach-1 BC Completely Omits `var_T` LHS Jacobian Coupling

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-012` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`LIVE OPT-IN` `model750` 1T Strong-Form Mach-1: 0% Temperature Coupling in Value & Derivative LHS Jacobians Across All Toroidal Harmonics)** |
| **Category** | Full-MHD Strong-Form Boundary Conditions (`models/model750/mod_boundary_conditions.f90`) |
| **Affected File(s)** | [models/model750/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L465-L477), [L809-L823](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L809-L823), [L894-L924](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L894-L924) |
| **Affected Models** | `model750` (`with_TiTe = .false.`, distinct from [FMHD-008](FMHD-008_fullmhd_centrifugal_ohmic_hall_eta_araz_and_bc_bugs.md)) |
| **Trigger Conditions** | **Live Opt-In:** `model750` compiled/configured with `with_TiTe = .false.` (`var_T = 8`, `var_Ti = 0`, `var_Te = 0`) and strong-form Mach-1 (`Mach1_openBC = .false.`, `mach_one_bnd_integral = .false.`, `no_mach1_bc = .false.`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Description & Proof

At [models/model750/mod_boundary_conditions.f90:L465-L477](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L465-L477), the strong-form Mach-1 RHS properly branches on `if (with_TiTe)` and reads `var_T` when `with_TiTe = .false.`. Yet all 6 temperature Jacobian insertions in the value LHS (`L809-L823`) and derivative LHS (`L894-L924`) hardcode **`var_Ti`** and **`var_Te`** only:
```fortran
call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Ti, in, zbig * BC_tmp, ...)
call boundary_conditions_add_one_entry(index_node, var_VVV(k), in, index_node, var_Te, in, zbig * BC_tmp, ...)
```
In `models/model750/mod_model_settings.f90:493-496`, `with_TiTe = .false.` sets `var_T = 8` and **`var_Ti = 0, var_Te = 0`**. Inside `models/mod_assembly.f90:44`, `if ((k == 0) .or. (k2 == 0)) return` silently drops every call passing `var_Ti` or `var_Te`! Consequently, the RHS enforces $\mathbf{u} - \text{factor}\,\beta(T)\,\mathbf{B} = 0$ and its boundary derivative via `var_T`, while the implicit matrix has **zero** $\partial/\partial T$ and $\partial/\partial T_b$ entries (including on all $n \ge 1$ harmonics, where the perturbed Mach-1 relation completely drops $\delta T$!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_012`).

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
Apply the identical `if (with_TiTe) ... else ... var_T` branch to the `d/dT_b` and `d/dT` derivative LHS entries at `L894-L924`.
