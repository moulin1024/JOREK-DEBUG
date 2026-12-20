# SOLV-006: GMRES can reject a converged step and skip PaStiX 6 inside the iteration

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-006` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Iterative Krylov Linear Solver (`solvers/mod_gmres2.f90`, `solvers/mod_sparse.f90`) |
| **Affected File(s)** | [solvers/mod_gmres2.f90:14-26](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L14-L26), [solvers/mod_gmres2.f90:44-81](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L44-L81), [solvers/mod_gmres2.f90:92-161](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L92-L161), [solvers/mod_gmres2.f90:170-225](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L170-L225), [solvers/mod_sparse.f90:182-210](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_sparse.f90#L182-L210) |
| **Affected Models** | MHD models using GMRES (default with `n_tor>1`), including optional PaStiX 6 |
| **Trigger Conditions** | GMRES exits on the initial or recomputed residual, converges exactly at the iteration cap, encounters breakdown or uses a PaStiX 6-only build. |
| **Git Provenance** | [`6cc45f9cb4`](https://github.com/iterorganization/JOREK/commit/6cc45f9cb4f89f7708800b4e6eb459646bd69dad) (2026-06-01), [`cf168295cf`](https://github.com/iterorganization/JOREK/commit/cf168295cfbfec5ea727ded258143fd6674ed514) (2022-07-04) |

---

## 1. Findings and reach

[Defaults](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L633-L644) enable iteration for `n_tor>1` with tolerance 1e−8, restart 20 and limit 200. [Solver setup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_sparse_data.f90#L84-L99) uses the configured values. Direct solves and the [BiCGSTAB alternative](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_sparse.f90#L190-L210) bypass this driver.

1. The caller initializes the count to the limit and requires a strictly smaller result. [Outer convergence](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L65-L81) leaves the sentinel unchanged, including on a successful recomputation after restart. [Inner convergence](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L146-L159) records the count but cannot signal success exactly at the cap. [Main](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L772-L789) backs out the step index and exits the loop. An exact initial solution also permits evaluation of 0/0 before the absolute test.

2. [The specified denominator](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/numerics/solver.md#L55-L67) is the initial residual norm. A good initial guess tightens the target relative to the right-hand side, while a poor guess loosens it. [Subtracting separately preconditioned vectors](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L58-L77) can lose precision near cancellation. Neither a fixed amplification nor inevitable stagnation follows. [Zero Arnoldi norm](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L131-L145) causes division before convergence testing. A zero rotation norm also makes the Givens coefficients undefined.

3. Rank-local tests precede further [collective matrix products](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/numerics/mod_matv.f90#L153-L160) and preconditioner reductions. Divergent convergence decisions could desynchronize ranks. Extra local orthogonalization passes alone skip no collective. No deadlock was reproduced.

4. [INTSIZE64](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/mod_integer_types.f90#L7-L16) widens [the actual length](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/data_structure.f90#L170-L172), while the dummy remains default integer. A gfortran interface probe rejected INTEGER(8) against INTEGER(4). Even with 32-bit lengths, 105 million unknowns require 2,205,000,000 basis entries at restart 20, beyond signed 32-bit products.

5. With only `USE_PASTIX6` and PaStiX selected, [the initial solve runs](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_sparse.f90#L174-L190) but [prec omits pastix_solve](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_gmres2.f90#L197-L225). Disjoint unit-weight families then reproduce the input. Overlap adds contributions. The [303 regression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inxflow_303_fft_pastix/input#L1-L4) selects PaStiX without establishing the library version.

## 2. Verification and repair

A gfortran/OpenBLAS harness ran the pinned driver with scalar A=2, identity preconditioning and stub MPI. Zero RHS with zero guess left count 200 and flagged invalid. For b=x₀=1 a single iteration yielded zero residual and flagged division by zero. The caller predicate rejected cap 1 and accepted cap 200. Return convergence explicitly, guard zero norms first, coordinate exits, widen offsets with checked library counts and align both PaStiX guards.

## 3. Git history

[`cf168295cf`](https://github.com/iterorganization/JOREK/commit/cf168295cfbfec5ea727ded258143fd6674ed514) added the strict caller test on 2022-07-04. [`6cc45f9cb4`](https://github.com/iterorganization/JOREK/commit/6cc45f9cb4f89f7708800b4e6eb459646bd69dad) switched dispatch and introduced the driver on 2026-06-01. [`68b775b672`](https://github.com/iterorganization/JOREK/commit/68b775b672399302856b69da3d47818f25d3fbad) supplied its restart field that day. [`496598bc9e`](https://github.com/iterorganization/JOREK/commit/496598bc9e1f87cd6c4af3462029accea15cdb57) changed logging. The 2026-07-27 develop snapshot [`67ef3ffeb9`](https://github.com/iterorganization/JOREK/commit/67ef3ffeb9d1257ac1aa3e7d40f054dcde4c3cbb) still dispatched legacy GMRES with both PaStiX guards.
