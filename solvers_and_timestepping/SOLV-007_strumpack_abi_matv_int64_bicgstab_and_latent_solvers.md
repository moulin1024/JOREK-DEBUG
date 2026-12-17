# SOLV-007: `spk.cpp` `INTSIZE64` C++ ABI Corruption & Dead Fallback, `mod_matv` 32-Bit Offset Overflow, `mod_bicgstab` `0/0` NaN / Silent Breakdown Acceptance / `USE_PASTIX6`, `mod_newton_methods` OOB, & Latent Solvers

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (C++ ABI / Heap Corruption Under `STRUMPACK + INTSIZE64`, Negative-Index Memory Corruption in `mod_matv`, BiCGStab `NaN` & Silent Failure Acceptance, & `mod_newton_methods` OOB)** |
| **Category** | Direct/Iterative Solver Interfaces, Sparse Matvec, & Root-Finding (`solvers/`, `numerics/mod_matv.f90`) |
| **Affected File(s)** | [solvers/spk.cpp](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/spk.cpp#L55-L70), [L289-L302](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/spk.cpp#L289-L302); [numerics/mod_matv.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/numerics/mod_matv.f90#L16-L65), [L95-L147](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/numerics/mod_matv.f90#L95-L147), [L176-L222](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/numerics/mod_matv.f90#L176-L222); [solvers/mod_bicgstab.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_bicgstab.f90#L86-L156), [L180-L202](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_bicgstab.f90#L180-L202), [L225-L253](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_bicgstab.f90#L225-L253); [solvers/mod_newton_methods.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_newton_methods.f90#L220-L247), [L332-L366](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_newton_methods.f90#L332-L366); [solvers/real2complex_mod.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/real2complex_mod.f90#L18-L62), [L98-L106](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/real2complex_mod.f90#L98-L106); [solvers/wsmp_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/wsmp_module.f90#L185-L190); [solvers/mod_dpackgmres.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_dpackgmres.f90#L360-L374), [L873](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_dpackgmres.f90#L873), [L992](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_dpackgmres.f90#L992), [L1159](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_dpackgmres.f90#L1159), [L1550](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_dpackgmres.f90#L1550) |
| **Affected Models** | **All JOREK models** using `USE_STRUMPACK`, `USE_INTSIZE64`, `USE_BICGSTAB`, or `find_flux_surfaces` (plus latent complex/WSMP/dpackgmres solvers) |
| **Trigger Conditions** | **Live Default (with build options):** `USE_STRUMPACK + INTSIZE64` preconditioner refactorization (Bug 1a); `INTSIZE64` with local `nnz > 2^31-1` in `bcsr_matv` (Bug 2). **Live Opt-In:** `USE_BICGSTAB` (Bug 3); `find_flux_surfaces` on constant edges (Bug 4). **Latent:** `real2complex_mod`, `wsmp_module`, `mod_dpackgmres` (Bug 5) |
| **Git Provenance** | [`66fba8d95`](https://github.com/iterorganization/JOREK/commit/66fba8d9562abe6f8e12e70a98d1905b069d6445) (2026-01-28, `spk.cpp`), [`6cc45f9cb`](https://github.com/iterorganization/JOREK/commit/6cc45f9cb4f89f7708800b4e6eb459646bd69dad) (2026-06-01, `mod_matv.f90`), [`8553e90db`](https://github.com/iterorganization/JOREK/commit/8553e90dbced3b3e5db2cf892192d3e41c41546a) (2025-01-22, `mod_bicgstab.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `solvers/spk.cpp`: `INTSIZE64` C++ Template ABI Corruption, Dead STRUMPACK `< 7` Fallback, & Mid-Run `Cblacs_exit(1)` (`L55-L70, L289-L302`)
1. **`spk_delete_factors` template-type mismatch (`L289-295`):**
   ```cpp
   extern "C" void spk_delete_factors(StrumpackSparseSolverMPIDist<double,int>** spss_) {
     StrumpackSparseSolverMPIDist<double,int>* spss= *spss_;
     spss->delete_factors();
   }
   ```
   Every other function in `spk.cpp` allocates and operates on `StrumpackSparseSolverMPIDist<double, int_all>` (where `int_all = int64_t` under `-DINTSIZE64`, `L19-23`). Called on **every preconditioner re-factorization** (`mod_sparse.f90:156`), `spk_delete_factors` reinterprets a `<double, int64_t>*` object as `<double, int>*` — whose member layout and templated `EliminationTreeMPIDist<double, int_t>`/`CSRMatrixMPI<double, int_t>` offsets differ — triggering immediate C++ ABI / heap corruption or `SIGSEGV`!
2. **STRUMPACK `< 7` dead store (`L55-64`):** `L63` sets `if (STRUMPACK_VERSION_MAJOR<7) {iparm[1] = 1; iparm[2] = 1;}` **after** `L55-61` have already consumed `iparm[1]` to set `ReorderingStrategy` — making the METIS fallback a dead store for older STRUMPACK builds!
3. **Process-global `Cblacs_exit(1)` in per-instance destructor (`L297-302`):** `spk_finalize` tears down the global BLACS/ScaLAPACK grid even when another STRUMPACK instance (e.g., MHD solver after equilibrium finalize) remains active.

### 1.2 `numerics/mod_matv.f90`: 32-Bit `nnz` Truncation & Signed 32-Bit `iA_start` Overflow (`L16-L65, L95-L147, L176-L222`)
In `matv`, `bcsr_matv` (called on every GMRES iteration!), and `bcsr_matvT`, `nnz`, `blocksize2`, `j`, and `iA_start` are all default 32-bit `integer`, even though `a_mat%nnz` is 64-bit `integer(kind=int_all)` under `USE_INTSIZE64=1`.
- `nnz = a_mat%nnz` silently truncates `nnz > 2,147,483,647`.
- Even when `n_local_block` fits in 32 bits, `iA_start = (j - 1) * blocksize2 + 1` (`L141, 217`) overflows signed `int32` to a **negative array subscript** once `(j - 1) * blocksize^2 >= 2^31` (e.g., for `blocksize = 200`, `blocksize2 = 40000`, `j = 53689` yields `iA_start = -2,147,447,295` $\to$ out-of-bounds read / `SIGSEGV`!).

### 1.3 `solvers/mod_bicgstab.f90`: `0/0` NaN on Exact Half-Step, Silent Breakdown Acceptance, `USE_PASTIX6` Bug, & 32-Bit Overflow (`L86-L156, L180-L202, L225-L253`)
1. **Commented-out half-step convergence check (`L116-122, L131-132`):** When `s = r - alpha*v == 0` (exact solution reached on the half-step, e.g., $M = A$), `s_hat = 0`, `t = 0`, so `L131` evaluates `omega = ddot(t,s)/ddot(t,t) = 0.0 / 0.0 = NaN`, and `L132` overwrites `sol_vec%val` with `NaN`!
2. **Breakdown silently accepted as `step_success = .true.` (`L98, L139, L144` + `mod_sparse.f90:210`):** On Lanczos/stabilizer breakdown (`rho == 0.0` at `L98` or `omega == 0.0` at `L139`), `exit` leaves `iter < solver%iter_max` and `L144` stores `solver%iter_gmres = iter`. `mod_sparse.f90:210` (`iter_gmres .lt. iter_max`) then marks **`solver%step_success = .true.`** despite `flag = -1 / -2`, advancing the simulation with a broken linear solve!
3. **`USE_PASTIX6` omitted (`L225, 251`):** Same `#ifdef USE_PASTIX` omission as `mod_gmres2` (`SOLV-006`), silently turning PaStiX 6 preconditioning into `row_factor * I`.
4. **32-bit `iA_start` overflow (`L23, 180, 202`) & missing MPI consensus (`L86, 98, 138-139`):** Same 32-bit overflow and per-rank ULP deadlock hazard.

### 1.4 `solvers/mod_newton_methods.f90`: Out-of-Bounds Write on `st_found(3)` (`L220-L247, L332-L366`)
Reachable from `diagnostics/find_flux_surfaces.f90:122`: on a constant edge ($f'(s) \equiv 0$, `n_order = 3`), `newton_1D_inflexions` finds `n_found = 3` distinct "inflexion" seeds (`0.0`, `0.5`, `1.0`) and returns `n_inflex = 3`. `newton_1D_find_value_on_element_side` then loops `do i = 1, n_inflex + 1` (`4` intervals!), writing `st_found(4)` past the declared `real*8 :: st_found(n_order)` (`st_found(3)`).

### 1.5 Latent Solvers (`real2complex_mod.f90`, `wsmp_module.f90`, `mod_dpackgmres.f90`)
- **`real2complex_mod.f90:L18, L44, L60, L100, L104`:** Calls 1- and 2-argument `CMPLX(...)` **without `kind=8`**, truncating every `double complex` matrix and RHS entry to 32-bit `float32` (7 digits of precision lost!), plus 32-bit `i, j, k, m` overflow.
- **`wsmp_module.f90:L185-L190`:** Sets `PWGSMP__matrix%ldb = PWGSMP__matrix%n` **one line before** `PWGSMP__matrix%n = PWGSMP__matrix%rank` (leaving `ldb` uninitialized/stale!).
- **`mod_dpackgmres.f90:L360-L374, L873, L992, L1159, L1550`:** Unguarded `write(ihist, ...)` when `ihist = 0` (`L873, 992`), unguarded `ONE/dnormw` and `ONE/beta` division by zero on happy breakdown (`L1159, 1550`), and `newRestart` quadratic formula (`L362, 374`) omitting the `+1` constant term for `icntl(5) in {0, 1}` (off-by-one workspace check).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_007`).

---

## 3. Fix Proposals

1. In `solvers/spk.cpp`: change `spk_delete_factors` parameter to `StrumpackSparseSolverMPIDist<double, int_all>**`; move `if (STRUMPACK_VERSION_MAJOR < 7)` *before* `L55`; remove `scalapack::Cblacs_exit(1)` from per-instance `spk_finalize`.
2. In `numerics/mod_matv.f90`: `use mod_integer_types` and declare `nnz`, `n_blocks`, `j`, `iA_start`, `blocksize2` as `integer(kind=int_all)`.
3. In `solvers/mod_bicgstab.f90`: restore the half-step `snrm2 <= solver%iter_tol * bnrm2` early exit, propagate `flag == 0` into `solver%step_success` (or set `iter_gmres = iter_max` on breakdown), add `|| defined(USE_PASTIX6)` at `L225, 251`, broadcast exit booleans from rank 0, and use `int_all` for `iA_start`.
4. In `solvers/mod_newton_methods.f90`: return `n_found = 0` when $f'$ is identically zero (or guard `n_found < n_order` before writing `st_found`). Use `CMPLX(..., kind=8)` in `real2complex_mod.f90` and swap `L186-187` in `wsmp_module.f90`.
