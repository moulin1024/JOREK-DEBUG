# NUM-002: Off-by-One Guard in `mod_quicksort` Silently Skips Sorting All 2-Element Arrays

| Field | Value |
|---|---|
| **Bug ID** | `NUM-002` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/quicksort-two-element-array`, [`3f382f341`](https://github.com/moulin1024/JOREK/commit/3f382f341b7a3a14a3e4fd42cf509ad200f97470)); still open in `upstream/develop` (`963d5790a`) |
| **Severity** | **Low — T4 (Diagnostic-Only: Only Caller Is 2-Rank MPI Timing Summary `mpi_minmeanmedmax`)** |
| **Category** | Core Sorting Utility (`tools/mod_quicksort.f90`) |
| **Affected File(s)** | [tools/mod_quicksort.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_quicksort.f90#L7-L15) |
| **Affected Models** | Only caller in-tree is `mpi_minmeanmedmax` ([particles/mod_event.f90:L571](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_event.f90#L571)) |
| **Trigger Conditions** | Calling `quicksort(a)` with `size(a) == 2` and `a(1) > a(2)` (in-tree: running with exactly 2 MPI ranks) |
| **Git Provenance** | [`390fd57e20`](https://github.com/iterorganization/JOREK/commit/390fd57e202066673958858323d1a5f8f577b2aa) (2018-04-17) |

---

## 1. Detailed Bug Description

In [tools/mod_quicksort.f90:L7-L15](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_quicksort.f90#L7-L15), the top-level entry point checks whether the array has at least two elements before calling `quicksort_sub`:

```fortran
! tools/mod_quicksort.f90:9-16 (BUGGY on L12!)
pure subroutine quicksort(a)
  real*8, intent(inout) :: a(:)
  integer :: i, j
  i = lbound(a,1)
  j = ubound(a,1)
  if (j - i .gt. 1) then ! BUG: skips 2-element arrays where j - i == 1 !!
    call quicksort_sub(a, i, j)
  end if
end subroutine quicksort
```

---

## 2. Mathematical Derivation & Proof

For any 1D array `a` of length $N = \text{size}(a)$ with lower bound $i = \text{lbound}(a, 1)$ and upper bound $j = \text{ubound}(a, 1)$:
$$j - i = N - 1.$$

Therefore:
- $N = 0$ (empty): $j - i = -1$ (no sort needed).
- $N = 1$ (singleton): $j - i = 0$ (no sort needed).
- **$N = 2$ (pair):** $j - i = 1 \implies \texttt{(j - i .gt. 1)}$ evaluates to **`.false.`**!
- Sorting is required whenever $N \ge 2 \Longleftrightarrow j - i \ge 1 \Longleftrightarrow \mathbf{j > i}$.

Because the buggy guard checks `j - i > 1` ($N \ge 3$), every 2-element input `[b, a]` with $b > a$ is returned **unsorted** (`[b, a]`), violating the post-condition $a(1) \le a(2)$!

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_num_002`).
2. **JOREK FRUIT Unit Test (added on branch `bugfix/quicksort-two-element-array`):** [tools/tests/mod_quicksort_test.f90](https://github.com/moulin1024/JOREK/blob/3f382f341b7a3a14a3e4fd42cf509ad200f97470/tools/tests/mod_quicksort_test.f90) tests 0-, 1-, and 2-element arrays (`[2.d0, 1.d0]` stays unsorted before the fix).

---

## 4. Impact Analysis

- **Current production impact:** Negligible (diagnostic-only). The **only** caller in JOREK is `mpi_minmeanmedmax` (`particles/mod_event.f90:571`), which prints MPI timing min/mean/median/max — wrong only when running on exactly 2 MPI ranks.
- Arrays with $N \ge 3$ are unaffected (internal recursion in `quicksort_sub` uses correct index bounds). Fixing the guard is still clean hardening for any future callers.

---

## 5. Fix Proposal (Branch `bugfix/quicksort-two-element-array`, `3f382f341`)

```diff
--- a/tools/mod_quicksort.f90
+++ b/tools/mod_quicksort.f90
@@ -9,7 +9,7 @@ pure subroutine quicksort(a)
   integer :: i, j
   i = lbound(a,1)
   j = ubound(a,1)
-  if (j - i .gt. 1) then ! we don't need to sort a 1 or 0-element array
+  if (j .gt. i) then ! we don't need to sort a 1 or 0-element array
     call quicksort_sub(a, i, j)
   end if
 end subroutine quicksort
```
