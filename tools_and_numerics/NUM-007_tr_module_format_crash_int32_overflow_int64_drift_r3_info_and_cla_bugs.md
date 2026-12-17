# NUM-007: `tr_module.f90` `1f10.3` Integer Format Crash, 32-Bit Element-Count Overflow & `int64` Accounting Drift, `r3_info` Unconditional `close(11)` & OMP Race, & `cla`/`mod_tiles`/`mod_gnu_rng` OOB Bugs

| Field | Value |
|---|---|
| **Bug ID** | `NUM-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE DEFAULT` Memory Tracer & Timing Infrastructure Every Run: Fatal Runtime `1f10.3` Format Crash on `integer*8 lcount`, `n_mpi >= 10000` `trace****.out` File Collision Crash, 32-Bit Signed Overflow in 13 Multi-D Allocators, Cumulative `-4*nnz` `int64` Accounting Drift, Unconditional `close(11)` on Every Timestep in `r3_info.f90`, Missing `!$OMP BARRIER` Data Race Under `USE_R3_INFO_OMP`, & `cla.f90` / `mod_tiles.f90` / `mod_gnu_rng.f90` OOB Bugs)** |
| **Category** | Core Tools, Memory Accounting, Profiling, CLI & RNG (`tools/tr_module.f90`, `tools/r3_info.f90`, `tools/cla.f90`, `tools/mod_tiles.f90`, `tools/mod_gnu_rng.f90`) |
| **Affected File(s)** | [tools/tr_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tr_module.f90#L78-L79), [L202-L241](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tr_module.f90#L202-L241), [L367-L390](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tr_module.f90#L367-L390), [L556-L1679](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tr_module.f90#L556-L1679), [L2178-L2220](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tr_module.f90#L2178-L2220); [tools/r3_info.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/r3_info.f90#L305-L310), [L351-L359](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/r3_info.f90#L351-L359), [L435-L439](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/r3_info.f90#L435-L439), [L602-L688](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/r3_info.f90#L602-L688); [tools/cla.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/cla.f90#L32-L35), [L255-L272](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/cla.f90#L255-L272), [L518-L560](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/cla.f90#L518-L560), [L627-L646](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/cla.f90#L627-L646); [tools/mod_tiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_tiles.f90#L327-L503); [tools/mod_gnu_rng.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_gnu_rng.f90#L56-L108), [L165-L420](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_gnu_rng.f90#L165-L420) |
| **Affected Models** | **All JOREK executables & models** (`tr_module.f90` and `r3_info.f90` are linked and called on every timestep by default) |
| **Trigger Conditions** | **Bug 1:** `tr_print_memsize` when `0 <= lcount <= 1024` (e.g., macOS/BSD where `VmRSS` returns `0` and `nb_allocate == 0`, or when library overhead is $\le 1$ KB); any run with `n_mpi >= 10000`; any 2D–4D allocation $> 2^{31}-1$ elements; any `-DINTSIZE64` build (`int64` allocators); `-DNORMTRACE`. **Bug 2:** Every timestep (unconditional `close(11)`) or any `-DUSE_R3_INFO_OMP` build. **Bug 3:** Calling `cla_show` with positional args, `resize_*_tile_*` when `N_rows < N_data <= N_rows_new`, or `mod_gnu_rng` uniform integer draws near `1.0` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `tools/tr_module.f90`: Six Concrete Production Defects (`L78-L79, L202-L241, L367-L390, L556-L1679, L2178-L2220`)
1. **Fatal `1f10.3` format crash on `integer*8 :: lcount` (`L2217-L2219`)**:
   ```fortran
   write(uout_mem,'(A20,A50,1f10.3,A)') label, &
        'memsize occupied by libraries/others = ', &
        lcount, ' Bytes'
   ```
   Every other branch casts `lcount` to `dfloat(...)`, but the `else` branch (`0 <= lcount <= 1024`) passes **`integer*8 :: lcount`** directly to a floating-point edit descriptor `1f10.3`. Under gfortran/ifx/nvfortran this triggers an **immediate fatal runtime I/O error** (`Expected REAL for item 3 in formatted transfer, got INTEGER`) — crashing deterministically on macOS/BSD (where `get_memory_inkb("VmRSS")` returns `0`) or whenever `rcount - SUM(nb_allocate) <= 1024`!
2. **`trace****.out` filename overflow & concurrent `status='NEW'` crash at `n_mpi >= 10,000` (`L78-L79, L233-L241`)**: `trace_file` has fixed `LEN=13` (`"trace    .out"`) and formats rank with `write(trace_file(6:9), '(I4.4)') gmy_id`. On any leadership-class run with `n_mpi >= 10,000`, every rank `>= 10,000` formats to **`"trace****.out"`** and races concurrently on `open(..., status='NEW')`, causing a fatal I/O crash on startup!
3. **32-bit signed integer product overflow in all 13 multi-dimensional allocators (`L705-L1679`)**: Every 2D/3D/4D `tr_allocate*` computes element count via left-associative 32-bit signed multiplication `(i2-i1+1)*(j2-j1+1)*(k2-k1+1)*(l2-l1+1)*sizeof(...)` before promoting to `integer*8`. Any allocation exceeding $2^{31}-1$ elements (e.g., `16 GB` `real*8` array) wraps negative (or triggers `SIGABRT` under `-ftrapv`).
4. **Systematic `-4 * nnz` negative accounting drift on all 6 `integer*8` allocators (`L556, L632, L794, L1197, L1274, L1481`)**: All six `tr_allocate*d_i8` / `tr_allocatep*d_i8` routines multiply by `sizeof(myint)` (`integer` = **4 bytes**) instead of `8_8`, whereas the matching deallocators subtract `sizeof(array(1))` (**8 bytes**). Under `-DINTSIZE64`, every allocate/deallocate cycle of sparse index arrays leaks `-4 * nnz` bytes into `nb_allocate`, driving reported memory strongly negative! *(Similarly, `tr_allocate1d_ch` at `L1051` uses `sizeof(myint) = 4` instead of `len(tab)` bytes per character element.)*
5. **`get_memory_inkb` missing `return` on `/proc/self/status` failure (`L367-L390`)**: When `open(15, file='/proc/self/status', iostat=ios)` fails (`ios /= 0`, always on macOS/BSD), the routine fails to `return`, falls straight into `read(15, ...)` — creating a stray `fort.15` file and indexing `buffer(0:)` unchecked!
6. **`-DNORMTRACE` compile failure & 32-bit loop overflow (`L114-L218`)**: `tr_locvnorms_cmplx` compares `complex` values with `if (absv .gt. linf)` (`L215`, illegal Fortran!) and formats 3 `double complex` values (6 reals) with `3E22.13`; meanwhile `tr_vdump`, `tr_vnorms`, `tr_locvnorms` use 32-bit `integer :: i` to iterate to `integer(kind=int_all) :: nnz` (infinite loop / crash when `nnz > 2^31-1` under `-DINTSIZE64`).

### 1.2 `tools/r3_info.f90`: Unconditional `close(11)` Every Timestep & Missing `!$OMP BARRIER` Data Race (`L305-L310, L351-L359, L435-L439, L602-L688`)
1. **Unconditional `close(uout_r3)` (`unit 11`) outside `#if defined(USE_R3_INFO)` (`L307-L310`)**: In `r3_info_print_x`, `#endif` closes the `USE_R3_INFO` guard at `L305`, leaving `if (r3_mype .eq. r3_root) close(uout_r3)` (`uout_r3 = 11`, `r3_mype = r3_root = 0` by default) **executing unconditionally on every timestep in default builds**! Any other subsystem holding Fortran unit `11` open (e.g., `tr_vdump` or diagnostic output files) gets its file silently closed mid-run.
2. **Missing `!$OMP BARRIER` data race under `-DUSE_R3_INFO_OMP` (`L602-L664`)**: Master thread reads `omp_num(i)`, `omp_sncds(:,:,i)`, `omp_flops(:,:,i)`, `omp_cnts(:,i)`, `omp_chars(:,:,i)` without an `!$OMP BARRIER` synchronizing worker threads' writes, causing nondeterministic data races / corrupted timings.
3. **Uninitialized `flops` & error-handler OOB (`L354, L358, L439, L688`)**: In the default `#else` branch (`L664-L669`), `flops(:,:)` is never assigned before `flp_tot(:,k) = flp_tot(:,k) + flops(:,j)` (`L688`); error handlers at `L354, L358, L439` index `r3_info_name(ind)` when `ind` is already out of bounds (`ind < 1` or `ind > max_sub`).

### 1.3 `tools/cla.f90`, `tools/mod_tiles.f90`, & `tools/mod_gnu_rng.f90` Defects
1. **`tools/cla.f90:L32-L35, L255-L272, L518-L560, L627, L646`**: `cla_show` iterates `do i = 1, pcla_num` (`L255`) but indexes `cla_registry(i)` instead of `pcla_registry(i)` on `L262-L265` (**OOB read** whenever `pcla_num > cla_num` and wrong option lookup otherwise); `cla_get_char` leaves `value` / `shortkey` uninitialized on missing keys; `-Df2003` renames `command_argument_count`/`get_command_argument` in reverse; `cla_get_logical` uses substring match causing false positives.
2. **`tools/mod_tiles.f90:L327-L503`** *(latent utility)*: All four `resize_*_tile_*` routines copy `1:N_data` from `tile` whose first dimension is `N_rows`, reading **out of bounds** whenever `N_rows < N_data <= N_rows_new`.
3. **`tools/mod_gnu_rng.f90:L56, L81, L108, L165-L420`** *(latent utility)*: `set_seed_sys_time_*` computes `seed * time` in 32-bit signed arithmetic (deterministic overflow with `system_clock` ticks); all `gnu_rng_interval*` routines compute `floor(interval(1) + (interval(2) - interval(1) + 1) * r)` where IEEE-754 rounding can evaluate to **`interval(2) + 1` (OOB!)** — e.g., for `interval = [10, 11]` and `r = nextafter(1.0d0, 0.0d0)` (`1 - 2^{-53}`), `10.0d0 + 2.0d0 * r` rounds to exact `12.0d0`, so `floor(...) = 12 > 11`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_007`).

---

## 3. Patch Proposals

```diff
--- a/tools/tr_module.f90
+++ b/tools/tr_module.f90
@@ -78,2 +78,2 @@
-  character(LEN=13), private :: &
-       trace_file = "trace    .out"
+  character(LEN=17), private :: &
+       trace_file = "trace        .out"
@@ -233,1 +233,1 @@
-    write(trace_file(6:9),'(I4.4)') gmy_id
+    write(trace_file(6:13),'(I8.8)') gmy_id
@@ -370,6 +370,7 @@
     open(15, file='/proc/self/status', action='read', iostat=ios)
+    if (ios /= 0) then; get_memory_inkb = 0_8; return; end if
@@ -556,1 +557,1 @@
-    call tr_memadd( (i2-i1+1)*sizeof(myint), name, cat)
+    call tr_memadd( int(i2-i1+1, 8)*8_8, name, cat)
@@ -2217,3 +2218,3 @@
        write(uout_mem,'(A20,A50,1f10.3,A)') label, &
             'memsize occupied by libraries/others = ', &
-            lcount, ' Bytes'
+            dfloat(lcount), ' Bytes'
```
*(Apply `int(d1, 8) * int(d2, 8) * ...` to all 13 2D/3D/4D `tr_allocate*` routines and `* 8_8` to all 6 `*_i8` allocators; fix `absv = abs(mat(i))` as `real*8` in `tr_locvnorms_cmplx` and promote `integer(kind=int_all) :: i` in `-DNORMTRACE` routines.)*

```diff
--- a/tools/r3_info.f90
+++ b/tools/r3_info.f90
@@ -305,6 +305,6 @@
-#endif
   !-> file closing
   if (r3_mype.eq.r3_root) then
      close(uout_r3)
   end if
+#endif
@@ -664,6 +664,7 @@
 #else
         num = r3_info_n
         sncds(:,:) = r3_info_sncds(:,:,ipart)
+        flops(:,:) = 0.0d0
         cnts(:)    = r3_info_count(:,ipart)
```
*(Add `!$OMP BARRIER` before the master reduction in `USE_R3_INFO_OMP`, guard `ind` bounds in `r3_info_begin`/`r3_info_end`, replace `cla_registry(i)` with `pcla_registry(i)` in `cla.f90:L262-L265`, copy `1:min(N_rows, N_data)` in `mod_tiles.f90`, and clamp `min(interval(2), ...)` + use 64-bit `system_clock` in `mod_gnu_rng.f90`.)*
