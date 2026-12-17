# SOLV-012: `mnewtax` Corrupted Fallback & Singular-Hessian False Convergence, `global_matrix_structure` Unchecked `n_max=8192` & Empty-Row OOB, PaStiX Use-After-Free, & Sparse Utility OOB Bugs

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-012` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE DEFAULT` Every Run & Equilibrium + PaStiX Solver: Corrupted Axis/X-Point Fallback & Singular-Hessian False `ifail=0` in `mnewtax.f90`, Unchecked `n_max=8192` Heap Overflow & Empty-Row OOB in `mod_global_matrix_structure.f90`, Dangling PaStiX Matrix Pointers Across `pastix_solve`, Skipped `stop` on Empty Row in `mod_locate_irn_jcn.f90`, & `nnz==0` OOB in `mod_coicsr.f90`)** |
| **Category** | Linear/Nonlinear Solvers & Sparse Matrix Infrastructure (`solvers/mnewtax.f90`, `matrix/mod_global_matrix_structure.f90`, `solvers/solve_pastix_all.f90`, `matrix/mod_locate_irn_jcn.f90`, `matrix/mod_coicsr.f90`, `solvers/solve_*_all.f90`, `matrix/mod_reduce.f90`) |
| **Affected File(s)** | [solvers/mnewtax.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mnewtax.f90#L42-L81); [matrix/mod_global_matrix_structure.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_global_matrix_structure.f90#L62), [L124-L156](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_global_matrix_structure.f90#L124-L156), [L210-L242](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_global_matrix_structure.f90#L210-L242), [L285](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_global_matrix_structure.f90#L285); [solvers/solve_pastix_all.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solve_pastix_all.f90#L80-L92); [matrix/mod_locate_irn_jcn.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_locate_irn_jcn.f90#L35-L45); [matrix/mod_coicsr.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_coicsr.f90#L21), [L85-L88](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_coicsr.f90#L85-L88), [L115-L118](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_coicsr.f90#L115-L118); [solvers/solve_strumpack_all.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solve_strumpack_all.f90#L24-L38); [solvers/solve_mumps_all.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/solve_mumps_all.f90#L24-L38); [matrix/mod_reduce.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_reduce.f90#L74-L109) |
| **Affected Models** | **All JOREK physics models** (`mnewtax` & `global_matrix_structure` run by default on every simulation; PaStiX wrapper affects all `-DUSE_PASTIX` / `-DUSE_PASTIX6` builds) |
| **Trigger Conditions** | **Bug 1:** Magnetic-axis / X-point search (`find_axis.f90:163`, `equil_info.f90:599,647`) encountering non-convergence, singular Hessian (`dis == 0`), or immediate `errf <= tolf`. **Bug 2:** Free-boundary dense boundary mesh with $> 4096$ boundary elements (or $> 8192$ coupled DOFs/row), OR any MPI rank whose last local row is empty (`ijA_size(n_local) == 0`). **Bug 3:** Any `solve_pastix_all` solve with `USE_PASTIX` or `USE_PASTIX6` (iterative refinement / residual check accesses freed matrix buffers). **Bug 4:** Missing entry lookup on an empty row in `locate_irn_jcn` or empty submatrix (`nnz == 0`) in `mod_coicsr` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `solvers/mnewtax.f90`: Mismatched Best-Iterate Fallback, Singular-Hessian False Convergence, & Uninitialized `errx` (`L42-L81`)
`mnewtax` finds critical points ($\nabla \psi(r,s) = 0$) for magnetic-axis and X-point tracking on **every equilibrium and timestep** (`find_axis.f90:163`, `equil_info.f90:599, 647`):
1. **Saves post-step unevaluated `x_{k+1}` paired with pre-step `errf(x_k)` (`L65-L81`)**: `errf` is evaluated at `x_k` (`L42`), then `x` is updated and clamped to `[0, 1]` as `x_{k+1}` (`L65-L68`), and only **after** updating `x` does `L77-L81` record:
   ```fortran
   if (errf .lt. errf_min) then
     r = x(1); s = x(2); errf_min = errf
   endif
   ```
   Thus, whenever a Newton step overshoots away from the best point $x_k$ (e.g., jumping to the element boundary `0` or `1` with huge residual), `mnewtax` records the **overshot point $x_{k+1}$** as the minimum-residual solution while storing the small `errf(x_k)`!
2. **Singular Hessian (`dis == 0`) false convergence (`L51-L75`)**: When the Hessian determinant `dis = fjac(2,2)*fjac(1,1) - fjac(1,2)*fjac(2,1)` vanishes (e.g., flat $\psi$ / degenerate inflection point), `L55-L58` skips the Newton solve, leaving `p = -fvec` (`errx = errf`). If `errf <= tolx` (`1e-8`, even when `tolf` is tighter or gradient is not yet stationary in scaled units), `L70-L74` falsely returns `ifail = 0` without a valid Newton step.
3. **Uninitialized `errx` on early `errf <= tolf` return (`L44-L49`)**: `errx` is an output argument never assigned prior to `L60`; if the initial guess satisfies `errf <= tolf`, `mnewtax` returns with `errx` uninitialized.

### 1.2 `matrix/mod_global_matrix_structure.f90`: Unchecked `n_max = 8192` Heap Overflow & Empty-Row OOB Read (`L62, L124-L156, L210-L242, L285`)
1. **Unchecked `n_max = 8192` heap overflow (`L62, L124-L156, L210-L242`)**: Allocates `a_mat%irn_jcn(n_local, n_max)` with fixed `n_max = 8192`. On the append-at-end branch (`L126`, `L212`) there is **zero bounds check** before writing `irn_jcn(index1_local, ijA_size + 1)`. On the middle-insert branch (`L144-L155`, `L230-L241`), the bounds check `if (ijA_size > n_max)` executes **after** `irn_jcn(index1_local, j+1)` has already overwritten memory past `n_max`, and prints `' FATAL error : irn_jcn too small '` **without aborting** (`L154, L240`) — continuing straight into `tmp(:, 1:maxsize) = a_mat%irn_jcn(:, 1:maxsize)` (`L266`) where `maxsize > n_max`! In dense free-boundary runs (`freeboundary .and. sr%n_tor /= 0`), every boundary row couples to all $2\,n_{\text{bnd\_nodes}}$ boundary DOFs, overflowing `8192` whenever $n_{\text{bnd\_nodes}} > 4096$ (or for high-order/3D stencils).
2. **Zero-index OOB read when last local row is empty (`L272-L285`)**: Loops `L272-L283` already compute the exact total nonzero count in `ibase`, yet `L285` ignores `ibase` and recomputes:
   ```fortran
   a_mat%nnz = a_mat%ijA_index(n_local, a_mat%ijA_size(n_local)) + a_mat%block_size**2 - 1
   ```
   If the last local row has `ijA_size(n_local) == 0` (e.g., an empty/constrained row or `n_local == 0` on an over-decomposed MPI rank), `L285` performs a **0-index OOB read** `ijA_index(n_local, 0)` and corrupts `a_mat%nnz`. Replacing `L285` with `a_mat%nnz = ibase` is exact in all cases.

### 1.3 `solvers/solve_pastix_all.f90`: Dangling Matrix Pointers / Use-After-Free Across `pastix_solve` (`L80-L92`)
Immediately after `pastix_factorize(ptss)` (`L75`), lines `81-86` deallocate `ac_mat%irn`, `ac_mat%jcn`, `ac_mat%val`, `ad_mat%irn`, `ad_mat%jcn`, and `ad_mat%val` **before** calling `pastix_solve(ptss, rhs_vec)` (`L92`):
- Under `USE_PASTIX` (`pastix_mod.f90`), `ptss%irn/jcn/val` alias `ac_mat` / `ad_mat` via pointer association (`=>`), so freeing `ac_mat`/`ad_mat` leaves **dangling Fortran pointers** whenever PaStiX performs iterative refinement (`IPARM_ITERMAX` / GMRES refinement) during `pastix_solve`.
- Under `USE_PASTIX6` (`pastix6_mod.f90`), `spm->rowptr`, `spm->colptr`, and `spm->values` hold raw C `c_loc(...)` pointers into those exact freed Fortran buffers — a **heap use-after-free** inside `pastix_task_solve` / `pastix_task_refine`!

### 1.4 `mod_locate_irn_jcn.f90` Skipped `stop`, `mod_coicsr.f90` `nnz == 0` OOB, Sticky `verbose`, & `mod_reduce.f90` Empty-Row Bug
1. **`matrix/mod_locate_irn_jcn.f90:L35-L45`**: In the `if (.not. found_index)` fatal error block, `stop` (`L42`) is mistakenly indented **inside** `do i = 1, a_mat%ijA_size(index1_local)`. Whenever `ijA_size(index1_local) == 0` (empty row), the loop executes 0 iterations, **skips `stop`**, and returns with `ijA_position` **uninitialized/stale**, causing silent corruption in downstream matrix assembly!
2. **`matrix/mod_coicsr.f90:L21, L85-L88, L115-L118`** *(complementing `SOLV-005`)*: All four routines (`coicsr`, `csrcoo`, `coocsr`, `csrmsr` / `bsrcsr`) unconditionally index `a(1)`, `ia(1)`, `ja(1)` when `nnz == 0` (OOB read/write on zero-sized local submatrices), and `coicsr` declares `ia(nnz)` while writing `ia(1:nrow+1)` (OOB whenever `nrow + 1 > nnz`).
3. **`solvers/solve_{strumpack,pastix,mumps}_all.f90:L24-L38`** *(extending `SOLV-011`)*: `logical :: verbose = .false.` carries implicit Fortran `SAVE`, making verbosity sticky across calls if set once.
4. **`matrix/mod_reduce.f90:L74-L109`** *(currently dead utility)*: Fails to populate `ihwb(i+1)` on empty rows, leaving garbage row pointers in the reduced CSR matrix.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_012`).

---

## 3. Patch Proposals

```diff
--- a/solvers/mnewtax.f90
+++ b/solvers/mnewtax.f90
@@ -42,15 +42,23 @@
   errf=abs(fvec(1))+abs(fvec(2))
+  if (errf .lt. errf_min) then
+    r = x(1)
+    s = x(2)
+    errf_min = errf
+  endif
 
   if (errf .le. tolf) then
     r = x(1)
     s = x(2)
+    errx = 0.d0
     ifail = 0
     return
   endif
 
   p = -fvec
 
   temp = p(1)
   dis  = fjac(2,2)*fjac(1,1)-fjac(1,2)*fjac(2,1)
   if (dis .ne. 0.d0) then
     p(1) = (fjac(2,2)*p(1)-fjac(1,2)*p(2))/dis
     p(2) = (fjac(1,1)*p(2)-fjac(2,1)*temp)/dis
+  else
+    ifail = 2
+    return
   endif
@@ -70,13 +78,7 @@
   if (errx .le. tolx) then
     r = x(1)
     s = x(2)
     ifail = 0
     return
   endif
-
-  if (errf .lt. errf_min) then
-    r = x(1)
-    s = x(2)
-    errf_min = errf
-  endif
```

```diff
--- a/matrix/mod_global_matrix_structure.f90
+++ b/matrix/mod_global_matrix_structure.f90
@@ -124,6 +124,10 @@
                        elseif (index2 .gt. a_mat%irn_jcn(index1_local,a_mat%ijA_size(index1_local))) then
+                          if (a_mat%ijA_size(index1_local) + 1 .gt. n_max) then
+                             write(*,*) ' FATAL error : irn_jcn too small ', a_mat%ijA_size(index1_local) + 1
+                             stop 1
+                          endif
                           a_mat%irn_jcn(index1_local,a_mat%ijA_size(index1_local)+1) = index2
@@ -143,6 +147,10 @@
                           if (index2 .ne. a_mat%irn_jcn(index1_local,j_larger) ) then
+                             if (a_mat%ijA_size(index1_local) + 1 .gt. n_max) then
+                                write(*,*) ' FATAL error : irn_jcn too small ', a_mat%ijA_size(index1_local) + 1
+                                stop 1
+                             endif
                              do j=a_mat%ijA_size(index1_local), j_larger, -1
@@ -282,4 +290,4 @@
      enddo
   enddo
-  a_mat%nnz = a_mat%ijA_index(a_mat%my_ind_max-a_mat%my_ind_min + 1, a_mat%ijA_size(a_mat%my_ind_max-a_mat%my_ind_min+1)) + a_mat%block_size**2 - 1
+  a_mat%nnz = ibase
```
*(Apply the identical pre-write `n_max` check & `stop 1`—or dynamic doubling reallocation—to the free-boundary block `L210-L242` as well.)*

```diff
--- a/matrix/mod_locate_irn_jcn.f90
+++ b/matrix/mod_locate_irn_jcn.f90
@@ -39,6 +39,6 @@
   do i=1,a_mat%ijA_size(index1_local)           ! replace by binary search?
     write(*,*) i, a_mat%irn_jcn(index1_local,i)
- stop
   enddo
+  stop 1
 endif
```

```diff
--- a/solvers/solve_pastix_all.f90
+++ b/solvers/solve_pastix_all.f90
@@ -80,12 +80,6 @@
-! matrix isn't needed after factorization
-    if (associated(ac_mat%irn)) call tr_deallocatep(ac_mat%irn,"irn",CAT_DMATRIX)
-    if (associated(ac_mat%jcn)) call tr_deallocatep(ac_mat%jcn,"jcn",CAT_DMATRIX)
-    if (associated(ac_mat%val)) call tr_deallocatep(ac_mat%val,"val",CAT_DMATRIX)
-    if (associated(ad_mat%irn)) call tr_deallocatep(ad_mat%irn,"irn",CAT_DMATRIX)
-    if (associated(ad_mat%jcn)) call tr_deallocatep(ad_mat%jcn,"jcn",CAT_DMATRIX)
-    if (associated(ad_mat%val)) call tr_deallocatep(ad_mat%val,"val",CAT_DMATRIX)
   endif
   call clck_time(t0)
   call pastix_solve(ptss,rhs_vec)
```
*(Retain `ac_mat`/`ad_mat` until PaStiX cleanup or copy the matrix before freeing if iterative refinement is disabled; guard `nnz == 0` early returns in `mod_coicsr.f90` and remove declaration-level `= .false.` on `verbose` in `solve_{strumpack,pastix,mumps}_all.f90`.)*
