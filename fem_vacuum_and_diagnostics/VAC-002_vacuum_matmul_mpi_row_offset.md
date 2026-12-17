# VAC-002: Wrong MPI Row Offset (`my_id*mat2%step`) in Vacuum `matrix_multiplication`

| Field | Value |
|---|---|
| **Bug ID** | `VAC-002` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/vacuum-matmul-row-offset`, [`0c40b14c9`](https://github.com/moulin1024/JOREK/commit/0c40b14c945f764e3f4ac41d632b7ceb815a20e1)); still open in `upstream/develop` (`963d5790a`) |
| **Severity** | **Low — Latent Code Defect (Wrong Row-Offset Expression, But All Current Callers Have $M = N$)** |
| **Category** | Free-Boundary STARWALL / CARIDDI Vacuum Matrix Assembly (`vacuum/vacuum_response.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1022-L1030) (cf. correct `my_id*mat1%step` at [L1068](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1068)) |
| **Affected Models** | Latent in `vacuum_response.f90` (no current production call path triggers it) |
| **Trigger Conditions** | **Latent in-tree:** Multi-MPI (`ntasks > 1`) call to the `(distributed × distributed → non-distributed)` branch with `mat1%dim(1) /= mat2%dim(2)`. Both current callers (`L2965`, `L2977`) multiply `sr%a_ey` (`nd_bez × n_w`) by `(n_w × n_dof_starwall)` with `n_dof_starwall == sr%nd_bez` (`L1151`), so `M = N` and `mat1%step == mat2%step` today |
| **Git Provenance** | [`b81bfc10b3`](https://github.com/iterorganization/JOREK/commit/b81bfc10b3b98f7e6ff49829c7be0342c78016e5) (2017-11-28) |

---

## 1. Detailed Bug Description

In [vacuum/vacuum_response.f90:L1022-L1030](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1022-L1030), the distributed × distributed → non-distributed matrix multiplication branch computes $C = A \cdot B$ (`mat1` $\times$ `mat2`), where `mat1` ($M \times K$) is distributed **row-wise** (`mat1%step = M / ntasks`) and `mat2` ($K \times N$) is distributed **column-wise** (`mat2%step = N / ntasks`):

```fortran
! vacuum/vacuum_response.f90:1022-1029 (BUGGY on L1025!)
glob_index_j = (i-1)*mat2%step
glob_index_i = my_id*mat2%step   ! BUG: uses mat2%step (N/P) instead of mat1%step (M/P)!!
do z = 1, size(mat1%loc_mat,1)
  do k = 1, size(tmp,2)
    mat_out(glob_index_i + z, glob_index_j + k) = ...
```

Compare with the adjacent branch at [L1068](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1068), which correctly sets `glob_index_i = my_id*mat1%step`.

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

- **Current production impact:** **None today (latent).** The only two callers of this branch (`L2965` and `L2977`) always have `M = N` (`sr%nd_bez == n_dof_starwall`, set at `L1151`), so `mat1%step == mat2%step`; the third caller (`L742`) uses the distributed-result branch, which is unaffected.
- **Hardening value:** Keeping the branched fix (`0c40b14c9`) prevents silent OOB corruption if any future caller multiplies non-square matrices in this branch.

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
