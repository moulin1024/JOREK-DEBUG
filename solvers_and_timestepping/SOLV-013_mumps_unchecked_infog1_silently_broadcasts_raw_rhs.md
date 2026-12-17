# SOLV-013: `solvers/mod_mumps.f90` Unchecked `DMUMPS(JOB=1/2/3)` `INFOG(1) < 0` Silently Broadcasts Unmodified Raw RHS `b` as Linear Solution `x = A^{-1} b`

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Silent Catastrophic Solution Corruption in Opt-In MUMPS Direct Solver & Preconditioner Backend: `mumps_analyze`, `mumps_factorize`, `mumps_solve`, and `mumps_solve_multiple` Never Check `mmss%mumps_par%INFOG(1) < 0` — On Any Workspace Exhaustion [`INFOG(1) = -8/-9`] or Singular Matrix [`-10`], `mumps_factorize` Silently Marks `analyzed = .true.` and `mumps_solve` Broadcasts Unmodified Raw RHS `b` as `x = A^{-1} b` Into `update_values`; Plus Sticky `nrhs` Mutation & `icntl(4) = 0` Error Suppression in `mumps_solve_multiple`)** |
| **Category** | Direct Sparse Linear Solver (`solvers/mod_mumps.f90`) |
| **Affected File(s)** | [solvers/mod_mumps.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_mumps.f90#L102-L193) |
| **Affected Models** | All JOREK models compiled/run with MUMPS (`USE_MUMPS`, `use_mumps = .true.`, or MUMPS projection/preconditioner solves; strictly distinct from `SOLV-003` uninitialized ordering/BLR fields) |
| **Trigger Conditions** | Any MUMPS analysis/factorization/solve error (`INFOG(1) < 0`, most commonly `-8`/`-9` real/integer workspace exhaustion with fixed `icntl(14) = 80` on 3D/high-resolution meshes, or `-10` structurally singular matrix); or calling `mumps_solve` after `mumps_solve_multiple` with `nrhs > 1` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Analysis & Proof

```fortran
! solvers/mod_mumps.f90:102-193
      mmss%mumps_par%icntl(14) = 80 ! memory relaxation parameter
    ...
    call DMUMPS(mmss%mumps_par)        ! L106: JOB=1 (analyze) — INFOG(1) NEVER checked!
    mmss%analyzed = .true.             ! L108
...
    mmss%mumps_par%JOB = 2             ! L130: factorisation
    call DMUMPS(mmss%mumps_par)        ! L131: INFOG(1) NEVER checked!
    mmss%analyzed = .true.             ! L133
...
    mmss%mumps_par%JOB = 3             ! L153: Solve
    call DMUMPS(mmss%mumps_par)        ! L155: INFOG(1) NEVER checked!
    call MPI_Bcast(mmss%mumps_par%rhs, mmss%mumps_par%n, MPI_DOUBLE_PRECISION, 0, mmss%mumps_par%comm, ierr)
```

1. **Silent broadcast of raw RHS `b` as `x = A^{-1} b` (`L106, L131, L155, L191`):**
   - None of the four `DMUMPS` calls ever inspect `mmss%mumps_par%INFOG(1) < 0`!
   - When `mumps_factorize` (`JOB=2`) runs out of estimated workspace (`INFOG(1) = -8` or `-9` with fixed `icntl(14) = 80`) or detects a numerically/structurally singular matrix (`INFOG(1) = -10`), MUMPS aborts factorization without producing factors and returns `INFOG(1) < 0` synchronously on all ranks.
   - `mumps_factorize` ignores `INFOG(1)`, sets `mmss%analyzed = .true.`, and returns cleanly to the caller.
   - `mumps_solve` (`L155`) then calls `DMUMPS(JOB=3)` on the unfactorized instance. MUMPS immediately rejects the call (`INFOG(1) = -3`: JOB=3 called without valid prior JOB=2) **without modifying `mmss%mumps_par%rhs`**.
   - Line `157` executes `MPI_Bcast` on the **unmodified RHS vector `b`**, silently returning `deltas = b` instead of `deltas = A^{-1} b`! For an axisymmetric direct solve (`n_tor = 1`), `update_values` adds the raw residual `b` directly to the MHD state with zero abort and zero error flag; inside 3D GMRES preconditioning, it silently corrupts the preconditioner action with `P^{-1} v = v` (identity) on failed harmonic blocks.
2. **Error suppression & sticky `nrhs` in `mumps_solve_multiple` (`L178-L192`):**
   - `L184` sets `icntl(4) = 0`, which suppresses **all** MUMPS error/warning output (even on `INFOG(1) < 0`), while `L178` sets `mmss%mumps_par%nrhs = rhs_vec%nrhs` (`> 1`) and `mumps_solve` (`L151-L155`) never resets `nrhs = 1`.
3. **Critical Multi-Rank Retry Pitfall (`INFOG(1)` vs `INFO(1)`):**
   - When adding an automatic workspace-relaxation retry loop (`icntl(14)`) around `DMUMPS(JOB=2)`, callers **MUST** test the globally synchronized **`INFOG(1)`** — **NEVER** rank-local `INFO(1)`! In MUMPS, a workspace failure sets `INFO(1) = -8/-9` only on the failing rank(s) while non-failing ranks receive `INFO(1) = -1` (error on another processor). Testing `INFO(1) == -8 .or. INFO(1) == -9` in a `do while` loop causes failing ranks to re-enter collective `DMUMPS(JOB=2)` while non-failing ranks exit the loop and enter `DMUMPS(JOB=3)` $\implies$ **immediate permanent MPI collective deadlock**!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_013`).

---

## 3. Fix Proposal

```fortran
! In mumps_factorize (solvers/mod_mumps.f90:130-135):
integer :: max_retries, retry, mpi_ierr
max_retries = 5
do retry = 0, max_retries
  mmss%mumps_par%JOB = 2
  call DMUMPS(mmss%mumps_par)
  ! MUST check globally synchronized INFOG(1), NEVER rank-local INFO(1)!
  if (mmss%mumps_par%INFOG(1) == -8 .or. mmss%mumps_par%INFOG(1) == -9) then
    if (retry == max_retries) exit
    mmss%mumps_par%icntl(14) = mmss%mumps_par%icntl(14) * 2
  else
    exit
  endif
enddo
if (mmss%mumps_par%INFOG(1) < 0) then
  if (mmss%mumps_par%myid == 0) write(*,*) 'ERROR: MUMPS JOB=2 failed, INFOG(1:2)=', mmss%mumps_par%INFOG(1:2)
  call MPI_ABORT(mmss%mumps_par%comm, mmss%mumps_par%INFOG(1), mpi_ierr)
endif
```
Apply the same `INFOG(1) < 0` check + `MPI_ABORT` after `DMUMPS` in `mumps_analyze` (`L106`), `mumps_solve` (`L155`, also setting `mmss%mumps_par%nrhs = 1`), and `mumps_solve_multiple` (`L191`, setting `icntl(4) = 1` so fatal errors are printed).
