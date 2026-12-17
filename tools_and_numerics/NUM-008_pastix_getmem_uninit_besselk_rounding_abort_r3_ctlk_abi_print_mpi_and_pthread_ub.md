# NUM-008: `pastix_getmem` Uninitialized Output, `besselk_cpp.h` Uncaught `rounding_error`, `r3_ctlk.c` `USE_R3_INFO_MIX` & `size_t` ABI Mismatch, `print_GRC`/`print_Prad` Missing `MPI_Finalize`, & `fortran_pthread.c` Pointer UB

| Field | Value |
|---|---|
| **Bug ID** | `NUM-008` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3 (`LIVE OPT-IN` C/C++/Fortran Interop & Standalone Utilities + Latent/Dead C Wrappers: Uninitialized `pcount` in `pastix_getmem.c`, Uncaught Boost `rounding_error` Across `extern "C"` in `besselk_cpp.h`, Missing `USE_R3_INFO_MIX` & 32-Bit `int` vs 64-Bit `size_t` Hidden String Length in `r3_ctlk.c`, Missing `MPI_Finalize` & Embedded-Space Filenames in `print_GRC`/`print_Prad`, & 4 Memory-Corruption Bugs in Dead `fortran_pthread.c`)** |
| **Category** | C/C++/Fortran Interop Tools & Standalone Utilities (`tools/pastix_getmem.c`, `tools/besselk_cpp.h`, `tools/r3_ctlk.c`, `tools/print_GRC.f90`, `tools/print_Prad.f90`, `tools/fortran_pthread.c`) |
| **Affected File(s)** | [tools/pastix_getmem.c](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/pastix_getmem.c#L12-L16); [tools/besselk_cpp.h](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/besselk_cpp.h#L20-L28); [tools/r3_ctlk.c](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/r3_ctlk.c#L15-L35), [L107-L143](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/r3_ctlk.c#L107-L143); [tools/print_GRC.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/print_GRC.f90#L19-L40); [tools/print_Prad.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/print_Prad.f90#L12-L22); [tools/fortran_pthread.c](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/fortran_pthread.c#L29-L33), [L92-L108](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/fortran_pthread.c#L92-L108) |
| **Affected Models** | All builds with `USE_PASTIX=1 PASTIX_MEMORY_USAGE=0`, `USE_BOOST=1`, `-DUSE_R3_INFO_MIX`, or standalone `print_GRC`/`print_Prad` *(strictly distinct from [CORE-011](../core_physics/CORE-011_openadas_coronal_splinear_and_tools_bugs.md) and [NUM-007](NUM-007_tr_module_format_crash_int32_overflow_int64_drift_r3_info_and_cla_bugs.md))* |
| **Trigger Conditions** | `USE_PASTIX=1` + `PASTIX_MEMORY_USAGE=0`; `mod_besselk` called with `nu = NaN` or non-integer `|nu| >= 2^31`; `-DUSE_R3_INFO_MIX`; running `print_GRC` or `print_Prad`; calling dead `fortran_pthread.c` wrappers |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`tools/pastix_getmem.c:L12-L16` (`LIVE OPT-IN` Uninitialized `*mem`):** When `MEMORY_USAGE` is undefined (`PASTIX_MEMORY_USAGE=0` in `defaults.mk:251-254`), `pastix_getmem` is an empty no-op, leaving `tr_module.f90:2178,2222` `integer*8 :: pcount` as uninitialized stack garbage before comparison/formatting (`-check uninit` trap).
2. **`tools/besselk_cpp.h:L20-L28` (`LIVE OPT-IN` Uncaught C++ Exception Across `extern "C"`):** `no_sigabrt_policy` sets 5 Boost.Math error policies to `user_error` but **omits `rounding_error`** (defaulting to `throw_on_error`). Inside Boost's `bessel_ik`, `iround(v, pol)` throws `boost::math::rounding_error` for `nu = NaN` or non-integer `|nu| >= 2^31`, unwinding across `extern "C"` into Fortran $\implies$ `std::terminate()` / `SIGABRT`.
3. **`tools/r3_ctlk.c:L15, L28, L107-L143` (Missing `USE_R3_INFO_MIX` + `int` vs `size_t` ABI Mismatch):**
   - `r3_secondr_` (`L15, L28`) omits `|| defined(USE_R3_INFO_MIX)`, falling back to non-monotonic `CLOCK_REALTIME` (can jump backward under NTP and loses ~9 digits of precision to the `1.77e9` s Unix epoch in `double`).
   - `r3_info_print_`, `r3_info_begin_`, `r3_barrier_` (`L107-L143`, `LATENT`, 0 C callers) pass 32-bit `int len` as Fortran hidden string length instead of 64-bit `size_t` required by gfortran $\ge 8$ / LP64 ABIs.
4. **`tools/print_GRC.f90:L19-L40` & `tools/print_Prad.f90:L12-L22` (`LIVE OPT-IN` Standalone Utilities):** Both call `MPI_Init_thread` and exit **without `MPI_Finalize`** (fatal abort under OpenMPI/MPICH); `print_GRC` uses `write(s,'(i2)') i` + `trim(s)` without `adjustl`, generating embedded-space filenames `'ne_PLT_ 0.dat'`..`'ne_PLT_ 9.dat'` for 10 of 11 charge states.
5. **`tools/fortran_pthread.c:L29-L33, L92-L108` (`DEAD`, 0 callers):** `FORTRAN_PTHREAD_COND_BROADCAST`, `COND_WAIT`, and `COND_DESTROY` cast `long *cond_ptr` (and `mutex`) directly without dereferencing `*cond_ptr` (corrupting 48–64 bytes of caller stack instead of operating on the heap handle!), and `FORTRAN_PTHREAD_JOIN` casts 4-byte `int *value_ptr` to 8-byte `void **` (4-byte buffer overflow on 64-bit platforms).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_008`).

---

## 3. Patch Proposals

```diff
--- a/tools/pastix_getmem.c
+++ b/tools/pastix_getmem.c
@@ -12,5 +12,7 @@
 void FORTRAN_CALL(pastix_getmem)(int64_t * mem) {
 #ifdef MEMORY_USAGE
   *mem = memAllocGetCurrent();
+#else
+  *mem = 0;
 #endif
 }
--- a/tools/besselk_cpp.h
+++ b/tools/besselk_cpp.h
@@ -25,3 +25,4 @@
   boost::math::policies::underflow_error<boost::math::policies::user_error>,
-  boost::math::policies::evaluation_error<boost::math::policies::user_error>
+  boost::math::policies::evaluation_error<boost::math::policies::user_error>,
+  boost::math::policies::rounding_error<boost::math::policies::ignore_error>
 > no_sigabrt_policy;
--- a/tools/r3_ctlk.c
+++ b/tools/r3_ctlk.c
@@ -15,1 +15,1 @@
-#elif defined (USE_R3_INFO_MPI) || defined (USE_R3_INFO_SMA)
+#elif defined (USE_R3_INFO_MPI) || defined (USE_R3_INFO_SMA) || defined (USE_R3_INFO_MIX)
@@ -28,1 +28,1 @@
-#elif defined (USE_R3_INFO_MPI) || defined (USE_R3_INFO_SMA)
+#elif defined (USE_R3_INFO_MPI) || defined (USE_R3_INFO_SMA) || defined (USE_R3_INFO_MIX)
--- a/tools/print_GRC.f90
+++ b/tools/print_GRC.f90
@@ -24,2 +24,2 @@
-    open(unit=10, file='ne_PLT_'//trim(s)//'.dat', status='replace', action='write')
-    open(unit=11, file='ne_PLT_'//trim(s)//'_spline.dat', status='replace', action='write')
+    open(unit=10, file='ne_PLT_'//trim(adjustl(s))//'.dat', status='replace', action='write')
+    open(unit=11, file='ne_PLT_'//trim(adjustl(s))//'_spline.dat', status='replace', action='write')
@@ -39,2 +39,3 @@
+  call MPI_Finalize(ierr)
 end program print_GRC
```
*(Add `call MPI_Finalize(ierr)` to `tools/print_Prad.f90:22`, use `size_t len` in `tools/r3_ctlk.c:107-143`, and either delete dead `tools/fortran_pthread.c` or dereference `*cond_ptr` / `*mutex_ptr` and pass `long *value_ptr`.)*
