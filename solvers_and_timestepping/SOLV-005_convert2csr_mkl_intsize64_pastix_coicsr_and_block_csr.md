# SOLV-005: PaStiX 6 `coicsr` Heap Overflow & `USEMKL+INTSIZE64` Equilibrium Corruption, `convert2csr` OOB/ABI, 5-File 32-Bit `INTSIZE64` Truncation, Block-CSR Off-by-One, & `type_SP_MATRIX` Leaks/Aliasing

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-005` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **Critical — Tier 1 (PaStiX Heap Overflow & Silent Equilibrium CSC Corruption, 5-File `INTSIZE64` Negative-Index Truncation, Block-CSR OOB, & `type_SP_MATRIX` Leak/Null-Deref)** |
| **Category** | Sparse Matrix Conversion, 64-Bit Indexing, & Solver Containers (`matrix/`, `solvers/`, `datatypes/mod_sparse_matrix.f90`) |
| **Affected File(s)** | [solvers/mod_pastix.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/solvers/mod_pastix.f90#L244-L258); [matrix/convert2csr.cpp](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/convert2csr.cpp#L73-L98); [matrix/global_distributed_matrix.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/global_distributed_matrix.f90#L73-L89), [L156-L192](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/global_distributed_matrix.f90#L156-L192); [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L1923), [L2130-L2136](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L2130-L2136); [grids/mod_axis_treatment.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/grids/mod_axis_treatment.f90#L353-L380); [grids/mod_fix_axis_nodes.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/grids/mod_fix_axis_nodes.f90#L24-L66); [matrix/sorting_module.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/sorting_module.f90#L29), [L365-L370](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/sorting_module.f90#L365-L370); [datatypes/mod_sparse_matrix.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/datatypes/mod_sparse_matrix.f90#L58-L206) |
| **Affected Models** | **All JOREK models** (shared sparse solver & matrix container layer) |
| **Trigger Conditions** | **Live Opt-In:** PaStiX 6 with `local nnz < ng + 1` or `-DUSEMKL -DINTSIZE64` equilibrium (Bugs 1–2); `-DINTSIZE64` with `nnz > 2^31 - 1` (Bug 3); `block_size == 1` in BCSR (Bug 4); `use_newton = .true.` (Bug 5 leak) |
| **Git Provenance** | Sparse CSC/CSR solver interfaces & `type_SP_MATRIX` container ([`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

*(Complementing [SOLV-001](SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md) for STRUMPACK/`ptx.cpp` and [SOLV-002](SOLV-002_mpi_broadcast_bss_overflow_restart_xpoint_and_intsize64.md) for `matrix_split_*`.)*

1. **PaStiX 6 `coicsr` Heap Buffer Overflow (`solvers/mod_pastix.f90:224, 252, 256`):**
   After local column shifting into `1..n_d`, `mod_pastix.f90` allocates `sparskit_work(ac_mat%ng + 1)` and passes global dimension `ac_mat%ng` instead of local `n_d` to `coicsr`, writing `ia(2 : ac_mat%ng + 1)` into `ac_mat%jcn(1 : ac_mat%nnz)` — overflowing the heap whenever `ac_mat%nnz < ac_mat%ng + 1` on distributed MPI ranks!
2. **PaStiX Equilibrium `-DUSEMKL -DINTSIZE64` Silent CSC Corruption + `convert2csr.cpp` OOB/ABI Bugs (`mod_pastix.f90:244-249`, `convert2csr.cpp:73-95`, `sorting_module.f90:29`):**
   Under `-DUSEMKL -DINTSIZE64`, `mod_pastix.f90:245` skips `remove_duplicates` while `convert2csr.cpp:17` takes the `#else` branch that never sums duplicate COO entries or reorders `irn`/`val` by column, silently corrupting the Grad–Shafranov CSC matrix! Additionally, `convert2csr.cpp:83` checks `if (nr > nnz + 1)` before writing `(*irn)[nr]` into `irn[0..nnz-1]` (off-by-two OOB write when `nr == nnz` or `nr == nnz + 1`), and `sorting_module.f90:29` passes 64-bit `C_INT_ALL` for `indx` to 32-bit `int *indx_`.
3. **5-File 32-Bit `integer` Truncation of 64-Bit `INTSIZE64` Sparse Offsets:**
   `global_distributed_matrix.f90:73` (`ij_sparse_block`), `L156` (`sparsepos`), `vacuum_response.f90:1923` (`sparsepos_jp/pp`), `mod_axis_treatment.f90:353` (`ilarge2`), and `mod_fix_axis_nodes.f90:24` (`ilarge2`) all assign 64-bit `int_all` sparse offsets into 32-bit `integer` variables. Whenever an offset exceeds $2^{31} - 1$, signed 32-bit wraparound produces a **negative array index** into `a_mat%irn`/`jcn`/`val` (heap corruption / SIGSEGV).
4. **Block-CSR Off-by-One When `block_size == 1` (`matrix/sorting_module.f90:365-370`):**
   Writes `j = ((a_mat%irn(i_glob) - index_offset) / block_size) + 1` and `jcn_block(i) = (a_mat%jcn(i_glob) / block_size) + 1` on 1-based indices. Missing `- 1` is masked for $B \ge 2$ since $\lfloor 1/B \rfloor = 0$, but for $B = 1$ shifts every block row/column by $+1$ and writes **OOB at `iblockptr(nblockloc + 2)`**!
5. **`type_SP_MATRIX` Memory Leak, Stale `bcsr_mapped`, & Aliased Pointers (`datatypes/mod_sparse_matrix.f90:58-206`):**
   `reset()` deallocates `jcn_block` and `iptr` but leaks `self%iblockptr` on every converged Newton step (`mod_newton_solver.f90:82`) and leaves `self%bcsr_mapped = .true.` (skipping `set_block_csr_permutations` and crashing on null `jcn_block` on reuse); `move_to(..., with_data=.true.)` aliases 6 pointers (`ijA_size`, `ijA_index`, `irn_jcn`, `column_scaling`, `index_min`, `index_max`) without nullifying them on `self` (double-free hazard), and omits `iblockptr`/`bcsr_mapped`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_005`).

---

## 3. Fix Proposals

1. Pass `n_d` instead of `ac_mat%ng` to `sparskit_work` and `coicsr` at `mod_pastix.f90:252, 256`; guard `mod_pastix.f90:245` with `defined(USEMKL) && !defined(INTSIZE64)`; fix `if (nr >= nnz)` at `convert2csr.cpp:83` and `integer(kind=c_int)` for `indx`.
2. Declare `ij_sparse_block`, `sparsepos*`, and `ilarge2` as `integer(kind=int_all)` across all 5 files; subtract `1` before `/ block_size` in `sorting_module.f90:367-368`.
3. Deallocate/nullify/copy `iblockptr`, `bcsr_mapped`, and all 6 pointers cleanly in `datatypes/mod_sparse_matrix.f90`.
