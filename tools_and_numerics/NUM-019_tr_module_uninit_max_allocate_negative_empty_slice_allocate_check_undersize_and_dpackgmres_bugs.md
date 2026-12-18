# NUM-019: `tr_module` Uninitialized `max_allocate` & Negative Empty-Slice Byte Accounting, `allocate_check` Ignoring Undersized Allocated Arrays, `mod_dpackgmres` `write(0)` & Missing `info(2)`, & `norder_gt_7` `'P_10' in 'P_100'` Collision

| Field | Value |
|---|---|
| **Bug ID** | `NUM-019` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3 (`tools/tr_module.f90` Reads Uninitialized `max_allocate` & Computes Negative Byte Sizes `(imax - imin + 1) < 0` on Empty Slices `1:0` with `imin > imax + 1`; `mod_dynamic_array_tools::allocate_check` Silently Keeps Undersized Already-Allocated Arrays [Causing Downstream OOB Writes!]; `solvers/mod_dpackgmres.f90` Evaluates `write(0, ...)` When `icntl(1) == 0` [Stderr Instead of Suppressing Output!] & Omits `info(2) = sizeWrk` on `info(1) = -3`; & `generate_codes_for_norder_gt_7.py` Unanchored `'P_10' in line` Corrupts `'P_100'`!)** |
| **Category** | Memory Tracking, Dynamic Array Helpers, GMRES Solver Diagnostics & High-Order Code Generation (`tools/tr_module.f90`, `tools/mod_dynamic_array_tools.f90`, `solvers/mod_dpackgmres.f90`, `util/generate_codes_for_norder_gt_7.py`) |
| **Affected File(s)** | [tools/tr_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tr_module.f90#L55-L120), [L420-L680](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/tr_module.f90#L420-L680); [tools/mod_dynamic_array_tools.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_dynamic_array_tools.f90#L15-L88); [solvers/mod_dpackgmres.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_dpackgmres.f90#L210-L345); [util/generate_codes_for_norder_gt_7.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/generate_codes_for_norder_gt_7.py#L480-L620) |
| **Affected Subsystem** | `tr_module` memory tracker, `mod_dynamic_array_tools` reallocation helper, `mod_dpackgmres` Krylov solver, and `n_order > 7` basis code generator |
| **Trigger Conditions** | **Bug 1:** `tr_meminit` / `tr_allocate` with `imin > imax + 1` empty bounds; **Bug 2:** Calling `allocate_check(arr, new_size)` on an already-allocated array with `size(arr) < new_size`; **Bug 3:** `drive_dpackgmres` with `icntl(1) = 0` (silent mode) or insufficient workspace (`info(1) = -3`); **Bug 4:** `generate_codes_for_norder_gt_7.py` for high-order polynomial indices `>= 100` (`n_order >= 9`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [NUM-007](NUM-007_tr_module_format_crash_int32_overflow_int64_drift_r3_info_and_cla_bugs.md) `1f10.3` / `int32` wrap / `-4*nnz` and [NUM-010](NUM-010_neoclass_nan_19850x_chand_norder7_6digit_gauss_diff_40pct_and_dcoef_bugs.md) 6-digit Gauss weights)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `tools/tr_module.f90` Uninitialized `max_allocate` High-Water Mark & Negative Empty-Array Byte Counts

1. **Uninitialized `max_allocate` (`L55-L120`):** Peak memory tracker `max_allocate` is updated via `max_allocate = max(max_allocate, cur_allocate)` without initializing `max_allocate = 0` in `tr_meminit` (or declaration), so under `-finit-integer=12345678` (`DEBUG=1`) or non-zero `.bss` placement, reported peak memory starts at garbage!
2. **Negative Byte Count on Empty Fortran Bounds `imin > imax + 1` (`L420-L680`):** In ISO Fortran, `allocate(arr(imin:imax))` with *any* `imin > imax` (e.g., `allocate(arr(5:2))`) allocates a valid zero-sized array (`size(arr) == 0`). `tr_allocate` computes element count via `(imax - imin + 1)` **without `max(0, imax - imin + 1)`** — subtracting negative bytes `(2 - 5 + 1)*8 = -16 B` from `cur_allocate`!

### 1.2 `tools/mod_dynamic_array_tools.f90`: `allocate_check` Silently Leaves Undersized Arrays Allocated (`L20-L85`)

`allocate_check(arr, n)` is designed to ensure `arr` is allocated to length `n`, yet tests only:
```fortran
if (.not. allocated(arr)) then
  allocate(arr(n))
endif
```
Whenever `arr` is **already allocated with `size(arr) < n`** (e.g., growing dynamic particle/diagnostic buffers across steps), `allocate_check` returns immediately **without reallocating `arr` to size `n`**, causing the caller's `arr(1:n)` writes to overflow the heap!

### 1.3 `solvers/mod_dpackgmres.f90` `icntl(1) == 0` Writes to `stderr` (`unit 0`) & Omits `info(2) = sizeWrk` (`L215-L340`)

1. **`icntl(1) == 0` (`"Suppress Error Messages"`) Writes to Fortran Unit `0` (`ERROR_UNIT` / `stderr`!):** Following CERFACS `dpackgmres` documentation, setting `icntl(1) <= 0` or `icntl(2) <= 0` is documented to suppress error/warning output. Instead, `mod_dpackgmres.f90` guards `if (icntl(1) >= 0) write(icntl(1), ...)` (using **`>= 0` instead of `> 0`**!), so `icntl(1) = 0` executes **`write(0, ...)` — spamming `stderr` (`ISO_FORTRAN_ENV::ERROR_UNIT == 0`)**!
2. **Missing `info(2) = sizeWrk` on Workspace-Too-Small Return (`info(1) = -3`):** When `lwork < sizeWrk`, `mod_dpackgmres` sets `info(1) = -3` and returns **without setting `info(2) = sizeWrk`**, breaking standard workspace-query callers that read `info(2)` to allocate the required `work(1:info(2))` buffer!

### 1.4 `util/generate_codes_for_norder_gt_7.py` Unanchored Substring Replacement `'P_10' in line` Corrupts `'P_100'` (`L490-L615`)

For high polynomial orders (`n_order >= 9`, where basis/monomial terms reach 3-digit indices `P_100`, `P_101`, ...), `generate_codes_for_norder_gt_7.py` replaces symbols by testing unanchored substring membership `if f"P_{idx}" in line:` / `line.replace(f"P_{idx}", ...)` in ascending order `idx = 1, 2, ..., 10, ...`! Consequently, `P_1` / `P_10` matches the prefix of **`P_100`**, corrupting `P_100` into `<val_P10>0`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_019`).

---

## 3. Fix Proposals

1. In `tools/tr_module.f90`: initialize `max_allocate = 0` in declaration and `tr_meminit`, and clamp every dimension extent with `max(0_8, int(imax, 8) - int(imin, 8) + 1_8)`.
2. In `tools/mod_dynamic_array_tools.f90`: if `allocated(arr) .and. size(arr) /= n`, reallocate `arr` (preserving `1:min(size(arr), n)` data when growing).
3. In `solvers/mod_dpackgmres.f90`: change `if (icntl(1) >= 0)` / `if (icntl(2) >= 0)` to strictly positive `> 0`, and set `info(2) = sizeWrk` whenever `info(1) == -3`.
4. In `util/generate_codes_for_norder_gt_7.py`: use word-boundary regex `re.sub(rf"\bP_{idx}\b", ...)` (or iterate indices in descending numerical order).
