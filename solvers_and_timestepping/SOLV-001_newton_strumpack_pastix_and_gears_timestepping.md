# SOLV-001: Broken Inexact Newton Solver, STRUMPACK / PaStiX 6 Sparse Matrix Corruption, & Gears Variable-$\Delta t$ Restart / Startup Bugs

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Broken Newton Residual, Shifted/Scrambled STRUMPACK Matrices, $4\text{–}34\times$ Gears Restart Jumps)** |
| **Category** | Nonlinear Solver, Direct Sparse Solvers, & Time-Stepping (`solvers/`, `matrix/`, `core/`, `communication/`) |
| **Affected File(s)** | [solvers/mod_newton_solver.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_newton_solver.f90#L52-L113); [solvers/mod_strumpack.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_strumpack.f90#L264-L340); [matrix/sorting_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/sorting_module.f90#L153-L294); [matrix/convert2csr.cpp](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/convert2csr.cpp#L17-L106); [solvers/ptx.cpp](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/ptx.cpp#L154-L164); [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L253-L255); [core/mod_jorek_timestepping.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_jorek_timestepping.f90#L325-L330); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L298-L303), [L685](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L685) |
| **Affected Models** | All JOREK models using `use_newton = .true.`, `use_strumpack = .true.`, `USE_PASTIX6`, or `time_evol_scheme = 'Gears'` |
| **Trigger Conditions** | `use_newton = .true.` (opt-in, default `.false.`, active in 3 regtests); STRUMPACK (`!USEMKL`, `spss%projection`/centralized preconditioner with `n_mpi > 1`, or `USEMKL + INTSIZE64`); PaStiX 6 `spmCheckAndCorrect /= 0`; Gears restart with changed `tstep` or fresh Gears step 1 |
| **Git Provenance** | [`af66d20fb4`](https://github.com/iterorganization/JOREK/commit/af66d20fb43b130e3737dfdb1ade9cc492a3c55e) (2023-03-05, `mod_newton_solver`), [`8359dc5155`](https://github.com/iterorganization/JOREK/commit/8359dc51554f15ec958531e5ed9772da15c53a97) (2026-06-01, `mod_strumpack`) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 Inexact Newton Solver Evaluates Frozen LINEAR Residual & Corrupts State ([solvers/mod_newton_solver.f90:L60-L113](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_newton_solver.f90#L60-L113))
1. **Zero nonlinear residual reduction:** `L62, 64` evaluate $r_k = b_0 - A_0 \Delta u^{(k)}$ using the **frozen initial** matrix `a_mat` ($A_0 = J(u^n)$) and initial RHS `rhs_vec` ($b_0$), while `L93` **discards** the updated RHS `dum_vec`! Thus Newton converges to the linearized equation $A_0 \Delta u = b_0$ (using mismatched Jacobian $J(u^{(k)}) \neq A_0$) without ever reducing nonlinear residuals!
2. **Corrupted `node_list%deltas`:** `L89` (`update_values`, NOT `L90` `update_deltas`) overwrites `node%deltas` ($u^n - u^{n-1}$) with the Newton sub-increment $\delta^{(k-1)}$, corrupting BDF2/Gears lagged terms in the rebuilt RHS (`dum_vec`) and STARWALL `dpsibnd_vec` inside `evolve_wall_currents` (`L93`) (note: `node%deltas` does not enter the Jacobian `a_matk` itself).
3. **Corrupted restart, `n_deg=4` hardcoding, & STARWALL double-stepping:** Failure returns (`L101, L109`) never call `node_list_restore` (exporting half-updated `node_list` into `jorek_restart` at `jorek2_main.f90:1014`); `node_list_save`/`node_list_restore` (`L128, 157`) also hardcode `n_deg = 4`, breaking `n_order > 3`; and `L93` invokes `vacuum_boundary_integral` on every Newton iteration, advancing STARWALL wall/coil states multiple times per step!

### 1.2 STRUMPACK & PaStiX 6 Sparse Matrix Corruption
- **STRUMPACK `!defined(USEMKL)` (`mod_strumpack.f90:317-325` + `sorting_module.f90:232, 294`):** Shifts `irn, jcn, distr` to 0-based (`a_mat%indexing = 0`), then calls `convert_sorting` which unconditionally writes **1-based** `row_ptr = [1, ..., nnz_d+1]` into 0-based STRUMPACK — dropping entry `0`, shifting every row by `+1`, and reading OOB at `val[nnz_d]`!
- **STRUMPACK `a_mat%ng = n_d` overwrite (`mod_strumpack.f90:268, 311-315, 331`):** `L268` overwrites global matrix dimension `a_mat%ng` with local row count `n_d` ($\approx N/P$) while `jcn` still holds global columns $1..N$. For `eql = .true.` (`L311-315`), `remove_duplicates(a_mat%ng, ...)` is currently **latent/unreachable with `n_mpi > 1`** because equilibrium solves (`solver%equilibrium = .true.`) run on `MPI_COMM_SELF` (`mod_poiss.f90:209, 728`, so `n_mpi == 1`). However, `L268` **is live** under `USEMKL` for centralized preconditioner / `spss%projection` solves with `n_mpi > 1`, where `L331` passes corrupted `mc = a_mat%ng = n_d < max(jcn)` directly into MKL `convert2csr`!
- **STRUMPACK `USEMKL + INTSIZE64` (`mod_strumpack.f90:324, 331` + `convert2csr.cpp:17, 75-95`):** Skips `convert_sorting` and hits the non-sorting `#else` branch of `convert2csr`, assigning BCOO entries to wrong rows.
- **PaStiX 6 (`solvers/ptx.cpp:154-164`):** When `spmCheckAndCorrect != 0`, calls `spmExit(spm)` directly on Fortran `c_loc`-owned buffers (`mod_pastix.f90:242, 248, 260`) — risking heap corruption — and points local variable `spm = &spm2` to a stack variable that goes out of scope (dangling/destroyed `*spm_p` for factorize/solve!).

### 1.3 Gears (BDF2) Restart & Step-1 Accuracy Bugs
- **Restart `tstep_prev = tstep` overwrite (`mod_import_restart.f90:253-255`, `jorek2_main.f90:298-303`, `mod_jorek_timestepping.f90:325-330`):** Binary restart never sets `index_now = index_start` (stays `0`), HDF5 restart at `index_start = 1` hits `index_now <= 1`, and `mod_jorek_timestepping` unconditionally sets `tstep_prev = tstep` on step 1 of every restart! For $u' = v$, failing to scale $\delta u^{n-1} = h_{n-1} v$ by $h_n / h_{n-1}$ gives:
  $$\delta u^n = \left(\frac{2}{3} + \frac{1}{3}\frac{h_{n-1}}{h_n}\right) h_n v \implies \mathbf{4\times}\text{ jump on }10\times\text{ }\Delta t\text{ cut (}\mathbf{34\times}\text{ on }100\times\text{ cut!)}.$$
- **Gears step-1 startup (`jorek2_main.f90:685`):** On fresh step 1 (`index_now == 1`, `deltas == 0`), keeping $\zeta = 0.5$ instead of $0$ solves $\frac{3}{2}\delta u^1 = h F(u^1)$ ($33.3\%$ local error!). For $u' = 1$, $\delta u_n = h(1 - 3^{-n}) \implies u_N - Nh = -\frac{1}{2}(1 - 3^{-N})h \to -\frac{1}{2}h = \mathcal{O}(h)$, permanently degrading Gears from $\mathcal{O}(h^2)$ to $\mathcal{O}(h)$!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_001`).

---

## 3. Fix Proposals

1. **Newton:** Keep `node%deltas = store_delta` fixed across Newton iterations, evaluate the true nonlinear residual $G(u^n + \Delta u^{(k)})$ without re-evolving STARWALL, and restore `node_list` + `iter_tol` on all failure paths.
2. **STRUMPACK / PaStiX 6:** Convert `row_ptr` to 0-based *after* `convert_sorting`; preserve global `n_glob = a_mat%ng` (never overwrite `a_mat%ng = n_d`) and drop redundant `L311-315` `remove_duplicates`; guard `L324, 330` with `defined(USEMKL) && !defined(INTSIZE64)`; in `ptx.cpp:154-164`, **NULL out Fortran-owned `spm->colptr/rowptr/values/loc2glob/glob2loc/dofs` (exactly as `ptx_finalize` does at `L234-239`) BEFORE calling `spmExit(spm)`** (otherwise `spmExit` calls C `free()` on Fortran `c_loc` memory!), then copy `spm2` into `*(*spm_p)` (and track ownership so `ptx_finalize` frees C-allocated `spm2` buffers properly).
3. **Gears:** Set `index_now = index_start` in `import_binary_restart`, use `tstep_rst` on restarts (`index_start >= 1`) in both `jorek2_main` and `mod_jorek_timestepping`, and enforce effective `zeta = 0.d0` on `index_now == 1`.
