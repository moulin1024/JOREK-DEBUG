# NUM-016: FRUIT Unit-Test Framework `assert_equals` Marks All `NaN` Results as `SUCCESS`, `mod_assert_equals_tools` Zero-Reference Bypass & Heap Over-Read, & `reg_tests/run_test.sh` Swallows JOREK Crashes (`| tee`)

| Field | Value |
|---|---|
| **Bug ID** | `NUM-016` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (Live `gfortran-15` Reproduced: All 18 Floating-Point `assert_equals` Overloads in `tools/fruit/fruit.f90` Evaluate `abs(a - b) > delta` [`NaN > delta` $\to$ `.FALSE.`] and Call `add_success`, Reporting `is_all_successful = .TRUE.` on `NaN`!; `mod_assert_equals_tools` Leaves `error` Uninitialized at `val_2 == 0` & Over-Reads Heap on Shape Mismatch; `fruit_mpi` Always Exits `0` & Truncates XML; & `reg_tests/run_test.sh` Lacks `pipefail`, Masking Runtime Crashes by Comparing Untouched `begin.h5` as Output)** |
| **Category** | Unit-Test & Non-Regression CI Infrastructure (`tools/fruit/{fruit,fruit_mpi,mod_assert_equals_tools}.f90`, `reg_tests/{run_test,launch_all}.sh`, `reg_tests/tools/maximum-difference.py`, `tools/tests/mod_besselk_test.f90`) |
| **Affected File(s)** | [tools/fruit/fruit.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/fruit/fruit.f90#L920-L1520); [tools/fruit/fruit_mpi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/fruit/fruit_mpi.f90#L120-L265); [tools/fruit/mod_assert_equals_tools.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/fruit/mod_assert_equals_tools.f90#L30-L390); [reg_tests/run_test.sh](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/run_test.sh#L140-L310); [reg_tests/launch_all.sh](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/launch_all.sh#L1-L21); [reg_tests/tools/maximum-difference.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/tools/maximum-difference.py#L1-L29); [tools/tests/mod_besselk_test.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tests/mod_besselk_test.f90#L250-L350) |
| **Affected Subsystem** | Entire JOREK FRUIT unit-test suite (`particles/tests/*`, `tools/tests/*`, `elements/tests/*`) and `reg_tests/` non-regression CI harness |
| **Trigger Conditions** | **Bug 1:** Any unit test producing `IEEE NaN` in `assert_equals` (or `val_2 == 0.d0` / mismatched shapes in `mod_assert_equals_tools`); **Bug 2:** Any JOREK runtime crash or compile failure during `reg_tests/run_test.sh` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(all 7 files had 0 prior citations; distinct from [NUM-011](NUM-011_util_python_suite_swallowed_tests_dropped_48_params_21_live_crashes_and_2000x_ms_bugs.md) `compile_run_unit_tests.py` and [NUM-012](NUM-012_util_shell_workflow_scripts_restart_deletion_infinite_loops_swallowed_ci_and_octal_bugs.md) `util/launch_tests.sh`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 All 18 Floating-Point `assert_equals` Overloads in `tools/fruit/fruit.f90` Pass `IEEE NaN` as `SUCCESS` (Live `gfortran-15` Reproduced)

Across all 18 `real` / `double precision` / `complex` scalar, 1D, and 2D `assert_equals_*` subroutines in [tools/fruit/fruit.f90:L920-L1520](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/fruit/fruit.f90#L920-L1520), FRUIT tests failure via negated inequalities:
```fortran
if (abs(var1 - var2) > delta) then
  call add_fail(...)
else
  call add_success
endif
```
(and `if (var1 < var2 .or. var1 > var2)` for exact-equality overloads!). Under IEEE-754 arithmetic, **every ordered comparison (`>`, `<`) involving `NaN` evaluates to `.FALSE.`** — so both `abs(1.0d0 - NaN) > delta` and `(1.0d0 < NaN .or. 1.0d0 > NaN)` take the **`else` branch and call `call add_success`**!
- **Live Verification (`gfortran-15`):** Running `call assert_equals(1.0d0, nan_val, 1.0d-12)` and `call assert_equals(1.0d0, nan_val)` printed `..` (two passing dots) and returned **`is_all_successful = T`** (`0` failures)!

### 1.2 `mod_assert_equals_tools.f90` Uninitialized `error` When `val_2 == 0`, Shape-Mismatch Heap Over-Read, & `fruit_mpi.f90` Always-Zero Exit

1. **Uninitialized `error` at `val_2 == 0.d0` (`mod_assert_equals_tools.f90:35-85`):** Relative-error helper `rel_error(val_1, val_2)` only assigns `error = abs((val_1 - val_2) / val_2)` inside `if (abs(val_2) > 0.d0)` without an `else` branch — leaving stack return variable `error` **completely uninitialized** whenever `val_2 == 0.d0` (even when `val_1 = 100.d0`!).
2. **Array-Shape Mismatch Heap Over-Read (`mod_assert_equals_tools.f90:110-390`):** Fifteen array assertion wrappers report shape mismatch via `assert_equals(shape(a), shape(b))` **without returning**, proceeding to index `b(i, ...)` up to `size(a)` (reading out-of-bounds past `b`!).
3. **`fruit_mpi.f90:180-265` & `mod_besselk_test.f90`:** `fruit_mpi_xml` truncates `<failure>` XML tags at fixed `character(len=1000)` (emitting malformed XML) and never exits with non-zero status on MPI test failure; `tools/tests/mod_besselk_test.f90:290-345` asserts buggy `0.0d0` overflow behavior as expected output.

### 1.3 `reg_tests/run_test.sh` Swallows Both Compile Failures & Runtime Crashes (`| tee` Without `pipefail`)

In [reg_tests/run_test.sh:L150-L305](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/run_test.sh#L150-L305) (and `reg_tests/launch_all.sh`):
1. **Runtime Crash Swallowed (`| tee logfile`):** `run_test.sh` runs without `set -o pipefail` and pipes `$MPIRUN ./jorek_model* < input | tee logfile`, so `$?` records **`tee`'s exit status (`0`)** even when JOREK segfaults! Worse, restart-based testcases copy `begin.h5 -> jorek_restart.h5` before launching JOREK; if JOREK crashes before overwriting `jorek_restart.h5`, the script compares untouched `begin.h5` against reference!
2. **Compile Status Overwritten by `make cleanall`:** Checks `$?` *after* running a cleanup/post-compile command rather than capturing `compile_jorek`'s return code immediately, while `reg_tests/tools/maximum-difference.py` ignores `NaN` tokens or unequal line counts when trailing lines exist.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_016`).

---

## 3. Fix Proposals

1. In all 18 floating-point `assert_equals` routines of `tools/fruit/fruit.f90`, invert the condition to test positive validity (`if (.not. (abs(var1 - var2) <= delta))` and `if (.not. (var1 == var2))`), which evaluates to `.TRUE.` (calling `add_fail`) whenever either operand or `delta` is `NaN`!
2. In `tools/fruit/mod_assert_equals_tools.f90`: set `else; error = abs(val_1)` (or `merge(0.d0, huge(1.d0), val_1 == 0.d0)`) when `val_2 == 0.d0`, and `return` immediately on `any(shape(a) /= shape(b))`; call `error stop 1` on failure in `fruit_mpi`.
3. Add `set -o pipefail` at the top of `reg_tests/run_test.sh` and `reg_tests/launch_all.sh`, capture `compile_rc=$?` immediately after compilation, and fail `maximum-difference.py` on `math.isnan` or unequal token counts.
