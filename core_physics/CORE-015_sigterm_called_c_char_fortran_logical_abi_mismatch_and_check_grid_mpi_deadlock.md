# CORE-015: `sigterm_called()` C `char` vs Fortran 4-Byte `LOGICAL` ABI Mismatch (Spurious `SIGTERM` Aborts), `check_grid` Rank-0 `stop` MPI Deadlock, & `create_polar_lines_5` Backward Fold

| Field | Value |
|---|---|
| **Bug ID** | `CORE-015` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE DEFAULT` Every Timestep of Every JOREK Run: 1-Byte C `char` Bound to 4-Byte Fortran `LOGICAL` Passed to `MPI_ALLReduce` Causes Spurious `SIGTERM RECEIVED` Aborts via Uninitialized Upper Register Bits; Rank-0 `stop` in `check_grid` Causes Multi-Rank MPI Deadlock & Misses `xjac == 0` Singular Elements; Latent `create_polar_lines_5` Backward Bézier Fold)** |
| **Category** | Core Main Loop Signal Handling & Grid Validation (`tools/set_trap_sigterm.c`, `jorek2_main.f90`, `grids/grid_utils/check_grid.f90`, `grids/grid_utils/create_polar_lines.f90`) |
| **Affected File(s)** | [tools/set_trap_sigterm.c](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/set_trap_sigterm.c#L19-L22); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L119-L120), [L957](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L957); [grids/grid_utils/check_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/check_grid.f90#L30), [L67](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/check_grid.f90#L67), [L75-L77](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/check_grid.f90#L75-L77); [grids/grid_utils/create_polar_lines.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/create_polar_lines.f90#L208-L225) |
| **Affected Models** | **All JOREK physics models** (`sigterm_called` runs on every timestep of `jorek2_main`; `check_grid` runs on every fresh grid build) |
| **Trigger Conditions** | **Bug 1:** Every timestep on x86_64 SysV ABI HPC clusters (or non-gfortran `LOGICAL` representations) when residual bits `8..31` of `%eax` are non-zero before `sigterm_called()` returns. **Bug 2:** Multi-rank (`n_mpi > 1`) grid build hitting an inverted element (`check_grid` hangs in MPI deadlock) or any grid containing a singular `xjac == 0.d0` sample point. **Bug 3:** Latent 0-caller `create_polar_lines_5` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical / ABI Proofs

### 1.1 `LIVE DEFAULT` Every Timestep: C `char` vs Fortran 4-Byte `LOGICAL` ABI Mismatch in `sigterm_called()` (`set_trap_sigterm.c:L19-L22`, `jorek2_main.f90:L119-L120, L957`)
- `tools/set_trap_sigterm.c:L19-L22` defines `char sigterm_called() { return (sigtermed == 1); }`, returning a **1-byte `char`**.
- `jorek2_main.f90:L119-L120` binds it with a non-interoperable default **4-byte Fortran `logical`**:
  ```fortran
  logical function sigterm_called() bind(C)
  end function sigterm_called
  ```
  (rejected with `-Wc-binding-type` by gfortran) and passes the 4-byte return value straight to `MPI_ALLReduce(sigterm_called(), to_quit, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)` at `L957` on **every timestep**.
- Under the **x86_64 SysV ABI** (all Linux HPC clusters), a `char`-returning C function is only required to populate `%al` (`cmpl $1, sigtermed(%rip); sete %al; ret`), leaving **bits `8..31` of `%eax` untouched with residual register garbage**. The Fortran caller stores the full 32-bit `%eax` (`movl %eax, ...`) without zero-extending from 8 bits. Whenever any upper bit of `%eax` is non-zero (e.g., `0x00000100` while `%al = 0`), `MPI_LOR` evaluates `*(int*)sendbuf != 0` as **`.TRUE.`** and **spuriously aborts the production simulation with `>>>>> SIGTERM RECEIVED: EXITING THE CODE <<<<<`** even though no `SIGTERM` was ever received! (Additionally, Intel Fortran's `logical(c_bool)` vs default `-fpscomp logicals` representation differs from C `0/1`.)

### 1.2 `LIVE DEFAULT` `check_grid.f90`: Rank-0-Only `stop` Causes MPI Deadlock & Strict `< 0` Misses `xjac == 0` (`L30, L67, L75-L77`)
1. **Multi-rank MPI deadlock (`L30, L75-L77`)**: `check_grid` is called collectively from `jorek2_main.f90:417` (before collective `equilibrium`) and `core/mod_flux_grid.f90:99` (immediately before collective `broadcast_boundary` $\to$ `MPI_Bcast`). Line `30` returns immediately on `my_id /= 0`, while on `my_id == 0`, lines `75-77` write `jorek_stopped` and execute bare **`stop`** without `MPI_Abort` or `MPI_Finalize` (`check_grid` does not even `use mpi_mod`). On multi-rank runs (`n_mpi > 1`), worker ranks hang indefinitely waiting in `MPI_Bcast` / `equilibrium` until job walltime expires.
2. **Singular `xjac == 0.d0` elements bypass check (`L67`)**: `if (xjac_min * xjac_max < 0.d0)` evaluates `0.d0 * xjac < 0.d0` $\to$ `.false.`, silently passing degenerate elements with a zero Jacobian (`1 / xjac` division by zero in `mod_elt_matrix*.f90`).

### 1.3 Latent `create_polar_lines_5`: Wrong Endpoint & Copy-Pasted Control-Point Indices Fold Bézier Curve Backward (`create_polar_lines.f90:L208-L225`)
*(0 callers in `963d5790a`; sibling `create_polar_lines`, `create_polar_lines_4`, `create_polar_lines_simple` are clean.)*
- `L208, L213`: Segment 4 (corner around $P_3$) sets `R_polar(4,4,i) = R_polar(5,4,i)` and `Z_polar(4,4,i) = Z_polar(5,4,i)` ($A_3$ near $P_4$) instead of `polar(5,1,i)` ($B_2$ near $P_3$), breaking $C^0$ continuity and overlapping all of Segment 5.
- `L219-L220, L224-L225`: Segment 6 (corner around $P_4$) copy-pastes `polar(4,1,i)` / `polar(4,4,i)` instead of `polar(6,1,i)` / `polar(6,4,i)`. On a straight polyline $P_k = (k, 0)$ ($k = 1..5$) with $\delta = (0.1, 0.1, 0.1)$, Segment 6 gets $P_0 = 3.9$, $P_1 = (2.9 + 2\cdot 4.0)/3 = 3.6333 < P_0$, **folding backward** to $R \approx 3.74 < 3.9$ before reversing to $4.1$!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_015`).

---

## 3. Patch Proposals

```diff
--- a/tools/set_trap_sigterm.c
+++ b/tools/set_trap_sigterm.c
@@ -19,4 +19,4 @@
-char sigterm_called()
+int sigterm_called(void)
 {
-  return (sigtermed == 1);
+  return (sigtermed == 1) ? 1 : 0;
 }
--- a/jorek2_main.f90
+++ b/jorek2_main.f90
@@ -117,5 +117,6 @@
     subroutine set_trap_sigterm() bind(C)
     end subroutine set_trap_sigterm
-    logical function sigterm_called() bind(C)
+    integer(c_int) function sigterm_called() bind(C)
+      use iso_c_binding, only: c_int
     end function sigterm_called
@@ -956,2 +957,3 @@
-    call MPI_ALLReduce(sigterm_called(), to_quit, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
+    local_quit = (sigterm_called() /= 0)
+    call MPI_ALLReduce(local_quit, to_quit, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
```

```diff
--- a/grids/grid_utils/check_grid.f90
+++ b/grids/grid_utils/check_grid.f90
@@ -67,1 +67,1 @@
-  if ( xjac_min * xjac_max < 0.d0 ) then
+  if ( xjac_min * xjac_max <= 0.d0 ) then
@@ -75,3 +75,4 @@
 if ( problem_found ) then
   call export_restart(node_list, element_list, 'jorek_stopped')
-  stop
+  call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
```

```diff
--- a/grids/grid_utils/create_polar_lines.f90
+++ b/grids/grid_utils/create_polar_lines.f90
@@ -208,6 +208,6 @@
-    R_polar(4,4,i) = R_polar(5,4,i)
+    R_polar(4,4,i) = R_polar(5,1,i)
@@ -213,1 +213,1 @@
-    Z_polar(4,4,i) = Z_polar(5,4,i)
+    Z_polar(4,4,i) = Z_polar(5,1,i)
@@ -219,7 +219,7 @@
-    R_polar(6,2,i) = ( R_polar(4,1,i) +  2.d0 * R_mid(i,4) ) / 3.d0
-    R_polar(6,3,i) = ( R_polar(4,4,i) +  2.d0 * R_mid(i,4) ) / 3.d0
+    R_polar(6,2,i) = ( R_polar(6,1,i) +  2.d0 * R_mid(i,4) ) / 3.d0
+    R_polar(6,3,i) = ( R_polar(6,4,i) +  2.d0 * R_mid(i,4) ) / 3.d0
     Z_polar(6,1,i) = Z_polar(5,4,i)
     Z_polar(6,4,i) = Z_polar(7,4,i)
-    Z_polar(6,2,i) = ( Z_polar(4,1,i) +  2.d0 * Z_mid(i,4) ) / 3.d0
-    Z_polar(6,3,i) = ( Z_polar(4,4,i) +  2.d0 * Z_mid(i,4) ) / 3.d0
+    Z_polar(6,2,i) = ( Z_polar(6,1,i) +  2.d0 * Z_mid(i,4) ) / 3.d0
+    Z_polar(6,3,i) = ( Z_polar(6,4,i) +  2.d0 * Z_mid(i,4) ) / 3.d0
```
