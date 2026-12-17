# SOLV-008: `LIVE DEFAULT` Preconditioner `n_mpi < n_mode_families` Crash, `-DDIRECT_CONSTRUCTION` Global-Rank Inversion, Wrong `n_per_rank` Stride, `matrix_split_bcast` `-DINTSIZE64` Build Break, & MPI Utility Bugs

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-008` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` `MPI_GROUP_INCL` Fatal Abort When `n_mpi < (n_tor+1)/2`, Inverted Row Ownership Aborting STRUMPACK Under `-DDIRECT_CONSTRUCTION`, Overlapping/Gapped STRUMPACK & PaStiX6 Partitions + `/0` SIGFPE, `-DINTSIZE64` Compile Failure, & Non-Root `0/0 = NaN` Crash)** |
| **Category** | Preconditioner Distribution, Matrix Partitioning, & MPI Utilities (`solvers/`, `communication/`, `tools/`) |
| **Affected File(s)** | [solvers/mod_preconditioner.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_preconditioner.f90#L92-L103), [L190-L217](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_preconditioner.f90#L190-L217), [L290-L350](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_preconditioner.f90#L290-L350); [communication/mod_distribute_preconditioner.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_distribute_preconditioner.f90#L104-L112), [L193-L209](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_distribute_preconditioner.f90#L193-L209), [L247-L251](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_distribute_preconditioner.f90#L247-L251), [L397-L405](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_distribute_preconditioner.f90#L397-L405); [communication/distribute_nodes_elements.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/distribute_nodes_elements.f90#L60-L86); [communication/matrix_split_bcast.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_split_bcast.f90#L13), [L55-L59](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_split_bcast.f90#L55-L59); [communication/matrix_vector.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_vector.f90#L20), [L55](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/matrix_vector.f90#L55); [communication/mpi_mod.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mpi_mod.f90#L33-L45); [tools/mod_mpi_tools.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_mpi_tools.f90#L27-L55); [tools/mod_mpi_stats.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_mpi_stats.f90#L31-L46) |
| **Affected Models** | **All 3D JOREK models (`n_tor > 1`)** *(strictly distinct from [SOLV-002](SOLV-002_mpi_broadcast_bss_overflow_restart_xpoint_and_intsize64.md), [SOLV-003](SOLV-003_mumps_uninit_precond_row_factor_and_num_rhon_crash.md), and [SOLV-004](SOLV-004_construct_matrix_keep_n0_treat_axis_and_direct_const.md))* |
| **Trigger Conditions** | **Live Default:** Any 3D run with `n_mpi < (n_tor+1)/2` (e.g. default `n_tor=3` on `n_mpi=1`) or `n_mpi * index_total > 2^31-1`. **Live Opt-In:** `-DDIRECT_CONSTRUCTION` when `mod(n_mpi, n_mode_families) /= 0` and later family has `n_mpi_n >= 2` (e.g. `n_tor=3, n_mpi=5`); `autodistribute_modes=.false.` with non-ascending `mode_families_modes`; `USE_PASTIX=1 + USE_INTSIZE64=1`; `init_mpi_threads` / `mpi_stats_list` |
| **Git Provenance** | [`8553e90db`](https://github.com/iterorganization/JOREK/commit/8553e90dbced3b3e5db2cf892192d3e41c41546a) (2025-01-22, `mod_preconditioner`, `mod_distribute_preconditioner`, `distribute_nodes_elements`, `matrix_split_bcast`, `mod_mpi_stats`), [`79c664fa9`](https://github.com/iterorganization/JOREK/commit/79c664fa92b36d2ab453cd624be9126f54de27c0) (2023-10-24, `mod_mpi_tools`), [`912ecbdff`](https://github.com/iterorganization/JOREK/commit/912ecbdff40386ef7f2cd1164c39f563b95146ae) (2018-10-03, `mpi_mod`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT`: `n_mpi < pc%n_mode_families` (or `ranks_per_family(j) == 0`) Passes Consistency Check & Crashes `MPI_GROUP_INCL` (`mod_preconditioner.f90:92-103, 190-217`, `mod_distribute_preconditioner.f90:247-251`)
When `n_mpi < pc%n_mode_families` (for example, repository default `n_tor = 3`, `gmres = .true.` run on `n_mpi = 1`, or `n_tor = 5` on `n_mpi = 2`):
- `m_mpi = n_mpi / pc%n_mode_families = 0`, assigning `pc%ranks_per_family = [1, 0]` (for `n_tor=3, n_mpi=1`) and `pc%rank_range = [1, 2, 2]`.
- The telescoping sum check (`L210-214`) verifies only $\sum (r_{i} - r_{i-1}) = (2-1) + (2-2) = 1 = n_{\text{mpi}}$ and **silently passes** without checking `all(pc%ranks_per_family >= 1)`!
- `create_communicators` (`L92-99`) then sets `pc%n_masters = 2`, `ranks_tmp = [0, 0]`, and calls `MPI_GROUP_INCL(group_size_1, 2, [0, 0], ...)` — violating BOTH MPI rules (`n <= group_size` and distinct ranks) $\implies$ **fatal MPI abort**.
- Even if reached, `mod_distribute_preconditioner.f90:249-250` divides by `nr = pc%ranks_per_family(j) = 0` (`SIGFPE`), and `L397/104` index OOB at `pc%rank_range(j) = n_mpi + 1`! (Also `L216` calls `exit(0)` on error instead of non-zero `MPI_Abort`.)

### 1.2 `LIVE OPT-IN` (`-DDIRECT_CONSTRUCTION`): `distribute_nodes_elements.f90:72-86` Uses Global Rank `mod(my_id, m_mpi)` Instead of Family-Local `pc%my_id_n`
```fortran
if (mod(my_id,m_mpi) .eq. 0) index_min(my_id+1) = 1
do i=1,index_size
  index_max(i) = ((mod(i-1,m_mpi)+1) * index_total)/m_mpi
enddo
do i=2,index_size
  if (mod(i-1,m_mpi) .ne. 0) index_min(i) = index_max(i-1) + 1
enddo
if (mod(my_id+1,m_mpi) .eq. 0) index_max(my_id+1) = index_total
```
**Counterexample (`n_tor = 3`, `n_mpi = 5`, `index_total = 100`):**
- Family 1 (`n=0`) gets global ranks `{0, 1, 2}` (`m_mpi = 3`); Family 2 (`n=1`) gets global ranks `{3, 4}` (`m_mpi = 2`, so `pc%my_id_n = 0` on global rank 3 and `pc%my_id_n = 1` on global rank 4).
- On **global rank 3 (`pc%my_id_n = 0`)**: `mod(3, 2) = 1 /= 0` $\implies$ owns rows **`51..100`**.
- On **global rank 4 (`pc%my_id_n = 1`)**: `mod(4, 2) = 0` $\implies$ owns rows **`1..50`**.
- Default solver **STRUMPACK** (`solvers/mod_strumpack.f90:279-297`) sees inverted `distr = [50*bs + 1, 1, 50*bs + 1]` and immediately aborts (`call exit(2)`).
- Furthermore, `index_min(i)` is set to `1` only for `my_id + 1` (`L74`) and skipped whenever `mod(i-1, m_mpi) == 0` (`L79`), leaving stale `index_min(i) == 0` for every other family's starting rank.

### 1.3 `mod_distribute_preconditioner.f90:247-251`: Wrong `pc%n_per_rank(j)` Stride & `- block_size` Causes Overlapping STRUMPACK/PaStiX6 Partitions, `/0` SIGFPE, & Negative OOB
```fortran
block_size = n_var*pc%modes_per_family(j)
nr = pc%ranks_per_family(j)
pc%n_per_rank(j) = block_size*((a_mat%ng/block_size)/nr) - block_size
```
1. **Overlapping/gapped row partitions corrupting STRUMPACK & PaStiX6:** Global row indices `a_mat%irn` have toroidal stride `n_tor`, **not** `block_size = n_var * modes_per_family(j)`. For `n_tor = 5, n_var = 7, index_total = 100` (`ng = 3500`), `autodistribute_modes = .false.`, `mode_families_modes(1, 1:3) = [2, 3, 1]`, `nr = 2`: `block_size = 21`, `pc%n_per_rank(1) = 1722 = 344*5 + 2`, splitting node group `ind = 344`:
   - Mode 1 (`irn = 1721`) $\to$ Rank 0 $\to$ remapped local row `1035` (`L197`);
   - Mode 2 (`irn = 1722`) $\to$ Rank 0 $\to$ local row `1033`;
   - Mode 3 (`irn = 1723`) $\to$ Rank 1 $\to$ local row `1034`.
   Rank 0 owns `{1..1033, 1035}` and Rank 1 owns `{1034, 1036..2100}`! STRUMPACK passes `1 < 1034 < 2101` (`n_d = 1033`) while building CSR for `1035` rows (silent corruption/OOB), and PaStiX6 (`mod_pastix.f90:214-240`) sums `glob2loc(1034:1035) = -1 + (-2) = -3` (invalid rank `2` in a 2-rank comm)!
2. **Division by zero & negative OOB:** Whenever `(a_mat%ng / block_size) / nr == 1`, `pc%n_per_rank(j) = 0` (`SIGFPE` at `L107/110/136/139/400/403/426/429`); when `== 0`, `pc%n_per_rank(j) = -block_size < 0` $\implies$ negative OOB into `long_send_counts`/`indx`!

### 1.4 `LIVE OPT-IN` (`USE_PASTIX=1 + USE_INTSIZE64=1`): `matrix_split_bcast.f90:56-58` Fails to Compile Under `-DINTSIZE64`
*(Distinct from [SOLV-002](SOLV-002_mpi_broadcast_bss_overflow_restart_xpoint_and_intsize64.md)'s 32-bit offset overflow in `L41-49`.)*
At `L13`, `nnz` is `integer(kind=int_all)` (`int64` under `-DINTSIZE64`), yet `L56-58` pass `nnz` directly as the 32-bit MPI `count` argument to `MPI_BCAST` via `use mpi_mod` $\to$ `use mpi`:
```fortran
call MPI_BCAST(ac_mat%irn(1:nnz),nnz,MPI_INTEGER_ALL,0,comm,ierr)
```
Fails to compile under `mpif90 -DINTSIZE64` (`Error: There is no specific subroutine for the generic 'mpi_bcast'`) and violates the MPI C ABI under `-DINCLUDE_MPIFH`.

### 1.5 `LIVE DEFAULT`: 32-Bit Overflow & Zero-Row Crash in `distribute_nodes_elements.f90:60-70`
`index_max(i) = (i * index_total) / index_size` (`L64`) computes `i * index_total` in 32-bit signed integer. For 50,000 nodes (`< n_nodes_max = 60001`), `n_order = 5` gives `index_total = 450,000`, overflowing $2^{31}-1$ at `n_mpi >= 4,773` (`n_order = 7`: `n_mpi >= 2,685`). Worse, `L69` clamps `index_max(index_size) = index_total` **only on rank `index_size - 1`**, leaving all other ranks with negative `index_max(index_size)`. Also, `n_mpi > index_total` yields `index_max(1) = 0` (`my_ind_size = 0`), crashing `global_matrix_structure`.

### 1.6 `mod_mpi_tools.f90:27-55`, `mod_mpi_stats.f90:31-46`, & Additional Opt-In/Latent Bugs
1. **`tools/mod_mpi_tools.f90:52-55`:** Reads `intent(out) :: my_id` **before** `MPI_Comm_rank` initializes it (`L55`), and skips `MPI_Query_thread` when MPI is already initialized, reading uninitialized `provided` (`ifort -check uninit` crash / suppressed warning).
2. **`tools/mod_mpi_stats.f90:34, 40-45`:** `MPI_Reduce(size(list,1), num_values, ..., root=0)` leaves `num_values` **uninitialized on all non-root ranks (`rank > 0`)**, then divides `stats(5)/real(num_values,8)` and `stats(4)/real(num_values,8)` unconditionally on **all ranks** $\implies$ `0.d0/0.d0 = NaN` / `SIGFPE` crash on every multi-rank call!
3. **`solvers/mod_preconditioner.f90:290-350` (`reset_preconditioner`, latent):** Unconditionally deallocates `pc%mat%val/irn/jcn` (already nullified by STRUMPACK/PaStiX) and `pc%send_counts/...` (never allocated under `-DDIRECT_CONSTRUCTION`), while leaking all 5 MPI handles.
4. **`communication/matrix_vector.f90:20, 55`:** Passes `integer(kind=int_all)` `n_blocksize`/`Int1` to 32-bit LP64 BLAS `dgemv` under `-DINTSIZE64`.
5. **`communication/mpi_mod.f90:33-45` (`get_tasks_per_node`, latent):** Under `#ifdef MPI_F08`, declares `integer :: comm` instead of `type(MPI_Comm)` (compile error).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_008`), which verifies:
1. `n_tor=3, n_mpi=1` passes `r == n_mpi` with `ranks_per_family = [1, 0]` and `ranks_tmp = [0, 0]` (invalid `MPI_GROUP_INCL`).
2. `-DDIRECT_CONSTRUCTION` with `n_tor=3, n_mpi=5, index_total=100` gives Family-2 rank 0 (`my_id=3`) rows `51..100` and rank 1 (`my_id=4`) rows `1..50` (inverted!).
3. `n_tor=5, n_var=7, index_total=100, modes=[2,3,1], nr=2` gives `n_per_rank=1722` splitting `ind=344` into overlapping Rank 0 `{1..1033, 1035}` and Rank 1 `{1034, 1036..2100}`.
4. `distribute_nodes_elements` 32-bit overflow for `index_total = 450,000, n_mpi = 4,800` wraps negative (`-2,134,967,296`).

---

## 3. Fix Proposals

1. In `solvers/mod_preconditioner.f90`: abort cleanly with `MPI_Abort(..., 1, ierr)` if `any(pc%ranks_per_family < 1)` (or cap `pc%n_mode_families <= n_mpi`); guard all `deallocate`s with `allocated`/`associated` and free MPI handles in `reset_preconditioner`.
2. In `communication/distribute_nodes_elements.f90`: pass `pc%my_id_n` and family rank offsets (`pc%rank_range`) for `direct_construction = .true.`, and cast `(int(i, int64) * int(index_total, int64)) / int(index_size, int64)` using `int64` arithmetic.
3. In `communication/mod_distribute_preconditioner.f90`: partition by node-DOF blocks (`stride = n_var * n_tor`, i.e. `n_per_rank = stride * max(1, (a_mat%ng / stride) / nr)`) without subtracting `block_size`.
4. In `communication/matrix_split_bcast.f90`: cast `int(nnz)` (32-bit) for the `MPI_BCAST` count in the `else` branch (where `nnz <= buff_max`).
5. In `tools/mod_mpi_tools.f90`: call `MPI_Comm_rank` and `MPI_Query_thread` (when already initialized) **before** checking `(my_id == 0) .and. (provided /= required)`. In `tools/mod_mpi_stats.f90`: declare `integer :: rank`, query `call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)`, and guard lines 42 and 45 with `if (rank == 0 .and. num_values > 0)`.
