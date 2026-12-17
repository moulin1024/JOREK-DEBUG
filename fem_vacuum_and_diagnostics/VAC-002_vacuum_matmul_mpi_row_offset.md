# VAC-002: Wrong MPI Row Offset (`my_id*mat2%step`) in Vacuum `matrix_multiplication`

| Field | Value |
|---|---|
| **Bug ID** | `VAC-002` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/vacuum-matmul-row-offset`, [`0c40b14c9`](https://github.com/moulin1024/JOREK/commit/0c40b14c945f764e3f4ac41d632b7ceb815a20e1)); still open in `upstream/develop` (`e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Out-of-Bounds Memory Write & Corrupted Vacuum Response Matrices on $>1$ MPI Rank)** |
| **Category** | Free-Boundary STARWALL / CARIDDI Vacuum Matrix Assembly (`vacuum/vacuum_response.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L1022-L1030) (cf. correct `my_id*mat1%step` at [L1068](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L1068)) |
| **Affected Models** | All free-boundary (`freeboundary = .true.`) JOREK models |
| **Trigger Conditions** | Multi-MPI (`ntasks > 1`) call to `matrix_multiplication` in the `(mat1 distributed row-wise) × (mat2 distributed col-wise) → (non-distributed result)` branch whenever `mat1%dim(1) /= mat2%dim(2)` |
| **Git Provenance** | `b81bfc10b3` (2017-11-28, Serhiy Mochalskyy) |

---

## 1. Detailed Bug Description

In [vacuum/vacuum_response.f90:L1022-L1030](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L1022-L1030), the distributed × distributed → non-distributed matrix multiplication branch computes $C = A \cdot B$ (`mat1` $\times$ `mat2`), where `mat1` ($M \times K$) is distributed **row-wise** (`mat1%step = M / ntasks`) and `mat2` ($K \times N$) is distributed **column-wise** (`mat2%step = N / ntasks`):

```fortran
! vacuum/vacuum_response.f90:1022-1029 (BUGGY on L1025!)
glob_index_j = (i-1)*mat2%step
glob_index_i = my_id*mat2%step   ! BUG: uses mat2%step (N/P) instead of mat1%step (M/P)!!
do z = 1, size(mat1%loc_mat,1)
  do k = 1, size(tmp,2)
    mat_out(glob_index_i + z, glob_index_j + k) = ...
```

Compare with the adjacent branch at [L1068](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L1068), which correctly sets `glob_index_i = my_id*mat1%step`.

---

## 2. Mathematical Derivation & Proof

Let $A \in \mathbb{R}^{M \times K}$ be row-partitioned across $P$ MPI ranks so rank $r \in \{0, \dots, P-1\}$ owns global rows:
$$I_{\text{true}}(r) = \left[\, r\, s_1 + 1, \;\; r\, s_1 + m_r \,\right], \qquad s_1 = \texttt{mat1\%step} = \lfloor M / P \rfloor,$$
and let $B \in \mathbb{R}^{K \times N}$ be column-partitioned with block width $s_2 = \texttt{mat2\%step} = \lfloor N / P \rfloor$.

The product $C = A B \in \mathbb{R}^{M \times N}$ has $M$ rows. With `glob_index_i = r * s_2`, rank $r$ instead writes its $m_r \approx s_1$ rows into:
$$I_{\text{bug}}(r) = \left[\, r\, s_2 + 1, \;\; r\, s_2 + m_r \,\right].$$

Two failure modes occur whenever $M \neq N$ ($s_1 \neq s_2$) and $P > 1$:
1. **$N > M$ ($s_2 > s_1$):** On rank $r = P - 1$, the maximum row index written is $(P - 1) s_2 + m_{P-1} > M$ — **out-of-bounds memory corruption / SIGSEGV** past the end of `mat_out(1:M, 1:N)`, while leaving unpopulated zero-gap rows inside `mat_out`!
2. **$N < M$ ($s_2 < s_1$):** Adjacent ranks' row ranges **overlap** ($r s_2 + s_1 > (r+1) s_2$), so the subsequent `MPI_Allreduce(..., MPI_SUM)` **sums wrong rows together** and leaves rows $(P-1) s_2 + m_{P-1} + 1 \dots M$ identically **zero**!

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_vac_002`).
2. Take $M = 100, N = 40, P = 4$ ($s_1 = 25, s_2 = 10$): rank 3 writes rows `31..55` instead of `76..100` (colliding with ranks 1–2 and leaving rows `56..100` identically zero!). Reverse to $M = 40, N = 100, P = 4$: rank 3 writes rows `76..85` into a 40-row array (**out-of-bounds write by +45 rows**!).

---

## 4. Impact Analysis

- Affects any multi-MPI free-boundary STARWALL / CARIDDI simulation invoking this branch of `matrix_multiplication` on non-square response matrices (e.g., coupling boundary modes $M$ to wall/coil DOFs $N$ where $M \neq N$). Square matrices ($M = N \Rightarrow s_1 = s_2$) mask the bug.

---

## 5. Fix Proposal (Branch `bugfix/vacuum-matmul-row-offset`, `0c40b14c9`)

```diff
--- a/vacuum/vacuum_response.f90
+++ b/vacuum/vacuum_response.f90
@@ -1022,7 +1022,7 @@ module vacuum_response
           glob_index_j = (i-1)*mat2%step
-          glob_index_i = my_id*mat2%step
+          glob_index_i = my_id*mat1%step
           do z = 1, size(mat1%loc_mat,1)
```
