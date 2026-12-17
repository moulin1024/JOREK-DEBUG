# SOLV-006: `LIVE DEFAULT` `mod_gmres2` False Abort on `totit=0`/Restarts, Relative Residual Scaling & Happy-Breakdown `NaN`, Missing MPI Consensus Deadlock, `INTSIZE64` Overflow, & `USE_PASTIX6` Unpreconditioned Solve

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-006` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` False Timestep Aborts, `0/0` NaN, MPI Deadlock Risk, `INTSIZE64` Type/Overflow Failure, & Silent Unpreconditioned PaStiX 6 Solves)** |
| **Category** | Iterative Krylov Linear Solver (`solvers/mod_gmres2.f90`, `solvers/mod_sparse.f90`) |
| **Affected File(s)** | [solvers/mod_gmres2.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L14-L21), [L51](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L51), [L67-L81](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L67-L81), [L95-L153](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L95-L153), [L175](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L175), [L207](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L207); [solvers/mod_sparse.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_sparse.f90#L193-L211) |
| **Affected Models** | **All 3D (`n_tor > 1`) JOREK models** (`mod_gmres2` is the default iterative solver in `solve_sparse_system`) |
| **Trigger Conditions** | **Live Default (Bugs 1–4):** Every 3D nonlinear/linear iterative solve (`solver%iterative = .true.`); **Live Opt-In (Bug 5):** Building with `USE_PASTIX6` without `USE_PASTIX` |
| **Git Provenance** | [`496598bc9`](https://github.com/iterorganization/JOREK/commit/496598bc9e1f87cd6c4af3462029accea15cdb57) (2026-06-01, `mod_gmres2.f90`), [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 False Convergence Rejection (`step_success = .false.`) & `0.0/0.0 = NaN` (`mod_gmres2.f90:L76-L81, L148-L153`; `mod_sparse.f90:L194, L210`)
Before calling `gmres2_driver`, `solve_sparse_system` sets `solver%iter_gmres = solver%iter_max` (`mod_sparse.f90:194`), and afterward checks:
```fortran
solver%step_success = (solver%iter_gmres .lt. solver%iter_max)
```
Inside `gmres2_driver`:
```fortran
rho = dnrm2(n, V(1:n), 1)
if (totit .eq. 0) rho0 = rho
if ((rho/rho0 < rtol) .or. (rho < atol)) then
  no_conv = .false.
  exit
endif
```
1. **Unset `solver%iter_gmres` on outer-loop exit (`L78-81`):** If the initial guess $x_0 = M^{-1}b$ already satisfies $\|r_0\|_2 < \text{atol}$ (at `totit = 0`, e.g., $M = A$ in axisymmetric/single-mode steps or zero RHS) **or** if the recomputed residual at any restart boundary (`totit = k \cdot \text{restart}`) satisfies the convergence criterion, `gmres2_driver` exits **without setting `solver%iter_gmres = totit`**. Consequently `solver%iter_gmres` remains `solver%iter_max` and `mod_sparse.f90:210` sets `solver%step_success = .false.`, **falsely aborting or cutting the timestep on a converged solve**!
2. **Exact-`maxit` convergence rejection (`L148-153` + `mod_sparse.f90:210`):** If GMRES satisfies `rho/rho0 < rtol` on exact iteration `totit == maxit`, `solver%iter_gmres = maxit` still fails `iter_gmres .lt. iter_max`, falsely reporting failure.
3. **Zero-residual `0.0 / 0.0 = NaN` (`L78`):** When `totit == 0` and `rho == 0.0`, `rho0 = 0.0`, so `rho / rho0` evaluates `0.0 / 0.0 = NaN` (triggering `SIGFPE` under `-ffpe-trap=invalid`!).

### 1.2 Wrong Relative Tolerance Normalization (`||r_0||` vs `||M^{-1}b||`), Residual Cancellation, & Happy-Breakdown `1/0` (`mod_gmres2.f90:L67-L77, L131-L143`)
1. **Initial-residual normalization (`L77`):** `mod_sparse.f90:190` initializes $x_0 = M^{-1}b$. `gmres2_driver` sets `rho0 = ||M^{-1}(b - A x_0)||_2` instead of `||M^{-1}b||_2`.
   - When the preconditioner is very accurate ($\|I - M^{-1}A\| = \epsilon \ll 1$, e.g., linear/quasi-axisymmetric phases with $\epsilon \sim 10^{-11}$), GMRES demands $\|M^{-1}(b - Ax)\| < \text{rtol} \cdot \epsilon \|M^{-1}b\| \sim 10^{-16}\|M^{-1}b\|$ — **below IEEE-754 double-precision machine epsilon**, causing stalling and false step failure!
   - Conversely, when the reused preconditioner is stale ($\|M^{-1}(b - Ax_0)\| \gg \|M^{-1}b\|$), `rho/rho0 < rtol` **terminates prematurely** with a large true residual!
2. **Catastrophic cancellation (`L67-73`):** Evaluates $M^{-1}b - M^{-1}(Ax)$ via two separate preconditioner applies instead of $M^{-1}(b - Ax)$, amplifying roundoff by $\kappa(M)$ when $Ax \approx b$.
3. **Unguarded happy-breakdown division by zero (`L131-142`):** When an exact invariant Krylov subspace is reached ($h_{j+1,j} = \|v_{j+1}\|_2 = 0$), `L133` executes `call dscal(n, 1./0.d0, V(it*n+1), 1)`, computing `0.0 * (+Inf) = NaN` into the Krylov basis (and if $h_{j,j} = 0$ as well, `delta = 0` at `L140` yields `givens_c/s = NaN`).

### 1.3 Replicated-Vector MPI Deadlock Risk (`mod_gmres2.f90:L78, L116, L127, L148`)
All ranks hold replicated global vectors `V`, `hess`, `b_` and independently evaluate floating-point exit predicates (`rho/rho0 < rtol`, `2*dnrm2(...) > norm_p` inside iterative Gram–Schmidt) using local multithreaded BLAS (`dnrm2`/`dgemv`/`ddot`). Because non-associative OpenMP/SIMD reductions differ by $\mathcal{O}(1\text{–}10)$ ULPs across ranks, one rank can exit the `do while` loop while another enters the next `bcsr_matv`/`prec` collective (`MPI_Allgatherv`/`MPI_Allreduce`) — causing an **unrecoverable MPI deadlock**!

### 1.4 `INTSIZE64` Kind Mismatch & 32-Bit Krylov Workspace Overflow (`mod_gmres2.f90:L14, L21, L51, L95-L133`; `mod_sparse.f90:L201`)
- `datatypes/data_structure.f90:171` declares `sol_vec%n` as `integer(kind=int_all)` (`int64` when `USE_INTSIZE64=1`), while `gmres2_driver` (`L21`) declares `integer :: n` (32-bit default) — a **compile-time interface mismatch error** at `mod_sparse.f90:201` under `USE_INTSIZE64=1`!
- Even with 32-bit `n` (`USE_INTSIZE64=0`), `V(n*(restart+1))` (`L51`) and offsets `it*n + 1` (`L95-133`) compute signed 32-bit products, overflowing `2,147,483,647` whenever `n > 2147483647 / (restart + 1)` ($\approx 1.02 \times 10^8$ DOFs for `restart = 20`)!

### 1.5 `USE_PASTIX6` Silently Disables Preconditioning in `prec()` (`mod_gmres2.f90:L175, L207`)
Unlike `mod_sparse.f90:101, 183` and `mod_sparse_data.f90:6, 35, 106, 125` (all of which check `#if (defined USE_PASTIX) || (defined USE_PASTIX6)`), `mod_gmres2.f90:175, 207` check ONLY `#ifdef USE_PASTIX`! When JOREK is compiled with PaStiX 6 (`-DUSE_PASTIX6`), `prec()` copies `x` into `solver%pc%rhs%val`, **skips `pastix_solve` completely**, and multiplies the unsolved input `x` by `solver%pc%row_factor`, silently replacing $M^{-1}$ with $\text{row\_factor}\cdot I$ on every single GMRES iteration!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_006`).

---

## 3. Fix Proposals

1. Set `solver%iter_gmres = totit` before `exit` at `L78-81`, guard `rho0 > 0.d0` before `rho/rho0`, and track an explicit `solver%step_success = converged` flag (rather than `iter_gmres < iter_max`) so `totit == maxit` convergence is accepted.
2. Normalize relative residual by `bnorm = dnrm2(n, b_prec, 1)` (computed once after `L60`), form $r = b - Ax$ before applying `prec` (`M^{-1}(b - Ax)`), and guard `h_next > atol` before `dscal(n, 1.d0/h_next, ...)` on happy breakdown.
3. Broadcast loop-exit booleans (`no_conv`, iterative-GS exit) from rank 0 via `MPI_Bcast` on `MPI_GLOB`.
4. Declare dummy `n` in `gmres2_driver` as `integer(kind=int_all)`, validate `n <= int(huge(0_4), int_all)`, pass `n32 = int(n, 4)` to 32-bit LP64 BLAS (`dnrm2`, `dgemv`, `ddot`, `dscal`, `daxpy`) and `prec(..., n32, ...)` (`integer :: n_glob` feeding 32-bit `MPI_AllReduce` at `L225`), and promote Krylov workspace allocation and offsets (`int(it, int_all) * int(n, 8) + 1_8`) to 64-bit integers.
5. Change `#ifdef USE_PASTIX` at `L175, 207` to `#if (defined USE_PASTIX) || (defined USE_PASTIX6)`.
