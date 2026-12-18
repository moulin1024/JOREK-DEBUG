# SOLV-016: `update_deltas` `index_node <= 0` Heap Buffer Underflow & Missing `treat_axis` Inverse Basis Transform, Plus `type_SP_SOLVER%finalize` Preconditioner MPI Leak & `scale_by_cols` `INTSIZE64` Bugs

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-016` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`update_deltas.f90` Writes `8 * n_tor * n_var` Bytes Before `deltas%val(1)` Into `malloc` Chunk Metadata Whenever Any Unconstrained DOF Has `index(j) == 0` and Attenuates/Rotates Global `treat_axis` Axis Increments by `~99.3%`; `type_SP_SOLVER%finalize` Leaks All Preconditioner MPI Sub-Communicators; & `scale_by_cols` Truncates 64-Bit `a_mat%ng` Into 32-Bit `counts` and Underflows `lcs%val(0)`)** |
| **Category** | Solution-Increment Reconstruction, Solver Lifecycle, & Matrix Column Scaling (`communication/update_deltas.f90`, `solvers/mod_sparse_data.f90`, `matrix/scale_by_cols.f90`) |
| **Affected File(s)** | [communication/update_deltas.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/update_deltas.f90#L15-L41); [solvers/mod_sparse_data.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_sparse_data.f90#L94-L155); [matrix/scale_by_cols.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/scale_by_cols.f90#L12-L35) |
| **Affected Models** | **All JOREK models** (`kinetic_main` every step at `mod_jorek_timestepping.f90:241, 426`; `use_newton = .true.` every Newton step at `mod_newton_solver.f90:90`; all solvers calling `finalize` or `scale_by_cols`) |
| **Trigger Conditions** | **Bug 1:** Any `update_deltas` call with an unindexed DOF `index(j) == 0` (e.g. `n_order >= 5` GVEC or orphan mesh nodes) or `treat_axis = .true.`. **Bug 2:** Calling `solver%finalize()`. **Bug 3:** `scale_by_cols` under `-DINTSIZE64` (`ng > 2^{31}-1`) or 0-padded/0-based `jcn(k) <= 0` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

*(Strictly distinct from [SOLV-001](SOLV-001_newton_strumpack_pastix_and_gears_timestepping.md) [`mod_newton_solver.f90:89` `update_values` overwriting `node%deltas`], [SOLV-004](SOLV-004_construct_matrix_keep_n0_treat_axis_and_direct_const.md) [`update_values.f90`], and [SOLV-006](SOLV-006_gmres2_false_abort_scaling_deadlock_int64_and_pastix6.md) [`USE_PASTIX6`].)*

1. **`update_deltas.f90` Heap Buffer Underflow (`index_node <= 0`) & Missing `treat_axis` Inverse Basis Transform (`L15-L41`):**
   ```fortran
   do i = 1, node_list%n_nodes
    if ((.not. node_list%node(i)%constrained)) then
     do j=1,n_degrees
       index_node = node_list%node(i)%index(j)
       do k=1,n_var
         do in=1,n_tor
           index = n_tor*n_var * (index_node - 1) + n_tor*(k-1) + in
           deltas%val(index) = node_list%node(i)%deltas(in,j,var_index(k))
   ```
   - **Heap underflow:** Unlike `communication/update_values.f90:72, 83, 94` (`if (index .gt. 0)`), `update_deltas.f90` never checks `index_node > 0`. Any unconstrained node DOF with `index(j) == 0` computes `index` in `[-(n_tor*n_var - 1), 0]`, writing `8 * n_tor * n_var` bytes (`168 B` at `n_tor=3, n_var=7`) **before `deltas%val(1)` into allocator chunk metadata** (and `L15-L19` never reallocates `deltas%val` if `node_list%n_dof` grows).
   - **Missing `treat_axis` inverse transform $(P^{(i)})^{-1}$:** Under `treat_axis = .true.`, all $N_\theta$ axis wedge nodes share global Cartesian DOFs `index(1:3)` representing $(1, \partial_R, \partial_Z)$ while `node(i)%deltas` stores local Hermite derivatives $\delta\mathbf{x}_{\text{old}}^{(i)} = P^{(i)}\delta\mathbf{x}_{\text{new}}$. Omitting `old_to_new_dofs_on_the_axis` overwrites the global Cartesian axis slots $N_\theta$ times with raw local $(\partial_s, \partial_t, \partial_{st})$ of the final wedge node — attenuated by $|R_s| \sim \Delta r / 3 \approx 6.7\times 10^{-3}$ (**`~99.3%` amplitude loss** for $\Delta r = 0.02\,\text{m}$) and polluting the penalized 4th axis DOF with $\partial_{st}$.
2. **`type_SP_SOLVER%finalize` Leaks Preconditioner MPI Communicators & State (`solvers/mod_sparse_data.f90:L125-L155`):**
   `finalize(self)` cleans up `ptss`, `mmss`, `spss`, and `newton`, but **never calls `reset_preconditioner(self%pc)`**, leaking `MPI_COMM_N`, `MPI_COMM_MASTER`, `MPI_COMM_TRANS`, `MPI_GROUP_WORLD`, `MPI_GROUP_MASTER`, `pc%mat`, `pc%rhs`, and `pc%row_index` while leaving `pc%initialized = .true.` dirty across re-setups; `newton_setup` (`L147-L155`) also omits `self%it = 1`.
3. **`scale_by_cols.f90` 32-Bit `counts` Truncation Under `INTSIZE64` & Unchecked `jcn(k) <= 0` Underflow (`L12, L23-L35`):**
   Truncates 64-bit `integer(kind=int_all) :: a_mat%ng` into 32-bit `integer :: counts` (`L12, L28`) for `MPI_AllReduce` and indexes `lcs%val(j)` / `a_mat%column_scaling(j)` with unchecked `j = a_mat%jcn(k)` (underflowing on 0-based `a_mat%indexing == 0` or zero-padded COO slots).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_016`).

---

## 3. Fix Proposals

1. In `communication/update_deltas.f90`, reallocate `deltas%val` when `deltas%n /= node_list%n_dof`, guard `if (index_node <= 0) cycle`, and invert the $2\times 2$ Jacobian block of `Pmat` once for `treat_axis .and. node%axis_node` (setting DOF 4 to `0.d0`).
2. Call `if (self%pc%initialized) call reset_preconditioner(self%pc)` in `mod_sparse_data.f90:finalize` and set `self%it = 1` in `newton_setup`.
3. In `matrix/scale_by_cols.f90`, offset by `1 - a_mat%indexing`, guard `1 <= j <= a_mat%ng`, and chunk `MPI_AllReduce` when `a_mat%ng > huge(0_4)`.
