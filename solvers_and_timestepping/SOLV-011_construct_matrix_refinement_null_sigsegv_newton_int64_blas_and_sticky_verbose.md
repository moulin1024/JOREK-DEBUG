# SOLV-011: Guaranteed Null-Pointer `SIGSEGV` Under Namelist `refinement = .true.`, `-DINTSIZE64` LP64 BLAS `dnrm2` Mismatch & `0/0` NaN in `mod_newton_solver`, & Sticky Implicit-`SAVE` `verbose`/`tag` Across 5 Solver Wrappers

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-011` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (100% Deterministic Null-Pointer `SIGSEGV` on Element 1 When `refinement = .true.`; `-DINTSIZE64` 64-Bit/32-Bit LP64 BLAS Stack/Register Corruption & Exact-Equilibrium `0/0 = NaN` in `mod_newton_solver`; Sticky `SAVE` `verbose`/`tag` State)** |
| **Category** | Matrix Assembly, Newton Nonlinear Solver, & Sparse Solver Wrappers (`matrix/construct_matrix_mod.f90`, `solvers/`) |
| **Affected File(s)** | [matrix/construct_matrix_mod.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L540-L563); [solvers/mod_newton_solver.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_newton_solver.f90#L55-L68); [solvers/mod_sparse.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_sparse.f90#L49-L50); [solvers/mod_solve_sparse_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_solve_sparse_projection.f90#L25-L38) |
| **Affected Models** | **All JOREK models** (`construct_matrix_mod`, `mod_newton_solver`, `mod_sparse`) *(strictly distinct from [SOLV-001](SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md), [SOLV-004](SOLV-004_construct_matrix_keep_n0_treat_axis_and_direct_const.md), and [SOLV-006](SOLV-006_gmres2_false_abort_scaling_deadlock_int64_and_pastix6.md))* |
| **Trigger Conditions** | **Bug 1:** Setting namelist `refinement = .true.`; **Bug 2:** `use_newton = .true.` compiled with `USE_INTSIZE64=1` or starting from an exact equilibrium (`||rhs||_2 == 0`); **Bug 3:** Mixed verbose/tagged sparse solves across a run |
| **Git Provenance** | [`90cf074d5`](https://github.com/iterorganization/JOREK/commit/90cf074d53327468a10df5aae24a65bee0cb2e40) (2026-12-08, `construct_matrix_mod.f90`), [`4e18ca76f`](https://github.com/iterorganization/JOREK/commit/4e18ca76f8c83ffb91448c508199e243b39493c7) (2026-08-18, `mod_newton_solver.f90`), & [`8e8649517`](https://github.com/iterorganization/JOREK/commit/8e8649517915a4ab3e8e4f3f86ac64e18e9f9427) (2026-12-09, `mod_sparse.f90`) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 100% Guaranteed Null-Pointer `SIGSEGV` When Namelist `refinement = .true.` (`matrix/construct_matrix_mod.f90:L540-L563`)
Compare `models/mod_poiss.f90:279-297` (which copies `nodes(1:4)` **before** `if (refinement)`) with [matrix/construct_matrix_mod.f90:L540-L563](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L540-L563):
```fortran
! matrix/construct_matrix_mod.f90:540-563 (BUGGY!)
if ( refinement .and. (.not. harmonic_matrix) ) then
  ...
  ! Populates only nodes_ref, NEVER copies node_list%node(inode) into nodes(iv) or aux_nodes(iv)!
else
  do iv=1,n_vertex_max
    inode = element_list%element(ife)%vertex(iv)
    call make_deep_copy_node(node_list%node(inode), nodes(iv))
    if (present(aux_node_list)) call make_deep_copy_node(aux_node_list%node(inode), aux_nodes(iv))
  enddo
endif
call elementary_matrix_build(..., nodes, ..., aux_nodes, ...)   ! SIGSEGV: nodes(1:4)%x / %values UNALLOCATED!
```
Because `make_deep_copy_node` was accidentally placed inside the `else` branch, setting `refinement = .true.` leaves thread-local `nodes(1:4)%x`, `nodes(1:4)%values`, and `aux_nodes(1:4)%values` **completely unallocated** when `elementary_matrix_build` dereferences them on element `ife = 1` — causing an instant, 100% deterministic `SIGSEGV` across every model in JOREK!

### 1.2 `-DINTSIZE64` LP64 BLAS `dnrm2` ABI Mismatch & `0.0 / 0.0 = NaN` in `solvers/mod_newton_solver.f90` (`L55-L68`)
1. **LP64 BLAS `int64*` vs `int32*` ABI bug (`L55, L65`):** `rhs_vec%n` is `integer(kind=int_all)` (`int64` under `-DINTSIZE64`), yet `mod_newton_solver.f90` calls `dnrm2(rhs_vec%n, rhs_vec%val, 1)` directly via an implicit external interface against standard LP64 32-bit BLAS! On big-endian systems `dnrm2` reads the high 32 zero bits (`n = 0`, returning `0.0` immediately so Newton exits after 0 updates!), while for `rhs_vec%n > 2^31 - 1` on little-endian x86_64/ARM64 `dnrm2` reads a negative 32-bit length and returns `0.0`!
2. **Exact-equilibrium `0.0 / 0.0 = NaN` (`L65-L68`):** When `newton_norm0 == 0.d0` (exact discrete equilibrium or zero RHS), `newton_norm / newton_norm0` evaluates **`0.0d0 / 0.0d0 = NaN`**, failing convergence checks and trapping under `-ffpe-trap=invalid`.

### 1.3 Implicit-`SAVE` Sticky `verbose` and `tag` Across 5 Sparse Solver Wrappers (`solvers/mod_sparse.f90:L49-L50`, `mod_solve_sparse_projection.f90`, `solve_{mumps,pastix,strumpack}_all`)
`mod_sparse.f90:49-50` declares `logical :: verbose = .false.` and `integer :: tag = -1` (and identically in `mod_solve_sparse_projection.f90` and `solve_{mumps,pastix,strumpack}_all`). Because inline initialization in Fortran confers the **`SAVE` attribute**, any single call passing optional `verbose_in = .true.` or `tag_in = k` **permanently mutates the static default** for every subsequent call that omits `verbose_in` or `tag_in`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_011`).

---

## 3. Fix Proposals

1. In `matrix/construct_matrix_mod.f90:540-563`: move the `do iv = 1, n_vertex_max; call make_deep_copy_node(...); enddo` loop **before** `if (refinement .and. (.not. harmonic_matrix))` (matching `models/mod_poiss.f90:279-297`).
2. In `solvers/mod_newton_solver.f90`: validate `rhs_vec%n <= int(huge(0_4), int_all)` and pass `int(rhs_vec%n, 4)` to LP64 `dnrm2` (or compute `sqrt(sum(rhs_vec%val(1:rhs_vec%n)**2))`), and exit cleanly when `newton_norm0 == 0.d0` (or `newton_norm <= atol`) before dividing `newton_norm / newton_norm0`.
3. Separate declaration and assignment (`logical :: verbose` followed by `verbose = .false.`) across `mod_sparse.f90`, `mod_solve_sparse_projection.f90`, and `solve_{mumps,pastix,strumpack}_all`.
