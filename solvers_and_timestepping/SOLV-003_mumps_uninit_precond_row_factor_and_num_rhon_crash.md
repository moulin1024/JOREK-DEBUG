# SOLV-003: Uninitialized `mod_mumps` Ordering & BLR Fields, `mod_preconditioner` `row_factor` Overwrite, & Guaranteed Crash on `rhon_file /= 'none'`

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`LIVE DEBUG=1` PROVED on Default `model600`: Uninitialized Stack `solver%mmss` Randomly Enables MUMPS BLR Compression With `epsilon_BLR = 0.5544` & Garbage Ordering `1159137471`, Blowing Default Grad–Shafranov Solves to `PSI_AXIS = 1.38e+93` $\to$ `SIGILL`; Dead `icntl(13) = -1` Before `DMUMPS(JOB=-1)`; Wrong Preconditioner Weights; & Guaranteed Startup Crash on `rhon_file /= 'none'`)** |
| **Category** | Direct/Preconditioned Solvers & Numerical Profile Broadcast (`solvers/`, `models/`, `communication/`) |
| **Affected File(s)** | [solvers/mod_mumps.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_mumps.f90#L17-L87); [solvers/mod_preconditioner.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_preconditioner.f90#L55-L58), [L132-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_preconditioner.f90#L132-L135); [models/derive_num_profiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/derive_num_profiles.f90#L13-L62); [communication/broadcast_num_profiles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_num_profiles.f90#L48-L62) |
| **Affected Models** | All JOREK models using `use_mumps = .true.`, `autodistribute_modes = .false.`, or `rhon_file /= 'none'` |
| **Trigger Conditions** | **Live Opt-In:** `use_mumps = .true.` (Bug 1); `autodistribute_modes = .false.` with non-uniform `weights_per_family` (Bug 2); `rhon_file /= 'none'` (Bug 3, guaranteed crash on both 1 rank and $N_{\text{MPI}} > 1$!) |
| **Git Provenance** | `mod_mumps`, `mod_preconditioner`, & `num_rhon` profile pipeline ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Descriptions & Proofs

### 1.1 `mod_mumps.f90`: `mumps_ordering`, `use_BLR_compression`, & `epsilon_BLR` Never Initialized in `mmss` ([L17-L87](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_mumps.f90#L17-L87)) + Dead `icntl(13) = -1` Before `JOB = -1` ([L42-L44](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_mumps.f90#L42-L44))
`mumps_initialize` (`L29`) imports `use phys_module, only: mumps_ordering, epsilon_BLR, use_BLR_compression` and **never assigns them** to `mmss%mumps_ordering`, `mmss%use_BLR_compression`, or `mmss%epsilon_BLR` (repo-wide search confirms zero writes anywhere!). `mumps_analyze` (`L79, 84-87`) then passes uninitialized stack memory from `models/mod_poiss.f90:100` (`type(type_sparse_solver) :: solver`) into MUMPS `icntl(7)` and branches on uninitialized `mmss%use_BLR_compression`.
- **Live `DEBUG=1` + MUMPS 5.7.3 Reproduction on Default `jorek_model600` (`use_BLR_compression = .false., epsilon_BLR = 0.d0, mumps_ordering = 7`):**
  Instrumenting `mumps_analyze` printed the live uninitialized stack fields on the very first Grad–Shafranov `Poisson` call:
  ```text
  DBG_MUMPS: 1159137471  T  0.55439996008224823
  ```
  Garbage stack bits turned ON MUMPS Block Low-Rank compression (`use_BLR_compression = .true.`) with **55.4% drop tolerance** (`cntl(7) = 0.5544`) and garbage ordering `icntl(7) = 1159137471`, blowing `PSI_AXIS` to `1.38e+93` and crashing the default Grad–Shafranov equilibrium with **`SIGILL`**! Assigning the 3 fields in `mumps_initialize` immediately restored machine-precision solves (`||Ax-b||/||b|| = 7.44e-14`) and `exit = 0`.
- **Companion Dead Configuration (`L42-L44`):** `mmss%mumps_par%icntl(13) = -1` is set on `L42` **before** `call DMUMPS(mmss%mumps_par)` with `JOB = -1` on `L44`, which unconditionally resets all `icntl(:)` entries back to MUMPS defaults — silently ignoring the intended root-node ScaLAPACK disabling (`icntl(13) = -1`)!

### 1.2 `mod_preconditioner.f90`: Loop Overwrites `pc%row_factor` With Last Family's Weight ([L55-L58, L132-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/solvers/mod_preconditioner.f90#L127-L136))
```fortran
do i = 1, pc%n_mode_families
  pc%row_factor = weights_per_family(i)
  pc%modes_per_family(i) = modes_per_family(i)
enddo
```
`pc%row_factor` is a rank-local scalar for `pc%family_id` (used in `gather_solution` at `mod_preconditioner:280`, `mod_gmres2:221`, `mod_bicgstab:265`). Overwriting it on every loop iteration forces EVERY MPI rank in EVERY mode family to use `weights_per_family(pc%n_mode_families)` instead of `weights_per_family(pc%family_id)`.

### 1.3 Guaranteed Crash When Using Numerical Neutral Profile `rhon_file /= 'none'` ([derive_num_profiles.f90:L13-L62](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/derive_num_profiles.f90#L13-L62); [broadcast_num_profiles.f90:L48-L62](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_num_profiles.f90#L48-L62))
1. `read_num_profiles.f90:22-29` allocates only `num_rhon_x` and `num_rhon_y0` on rank 0, while `derive_num_profiles.f90` **completely omits `num_rhon`** — leaving `num_rhon_y1/y2/y3` **unallocated on rank 0** (guaranteed segfault in `neutral_density.f90:89-91` even on 1 rank!).
2. `broadcast_num_profiles.f90:49` broadcasts **`num_rho_len`** instead of **`num_rhon_len`**: worker ranks leave `num_rhon_len = 0`, allocate 0-length arrays, and crash immediately with `MPI_ERR_TRUNCATE` (and rank 0 passes unallocated `num_rhon_y1/y2/y3` to `MPI_BCAST` at `L59-61`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_003`).

---

## 3. Fix Proposals

1. In `solvers/mod_mumps.f90` (`mumps_initialize`): assign `mmss%mumps_ordering = mumps_ordering`, `mmss%use_BLR_compression = use_BLR_compression`, `mmss%epsilon_BLR = epsilon_BLR`, and move `mmss%mumps_par%icntl(13) = -1` **after** `call DMUMPS(mmss%mumps_par)` (`JOB = -1`).
2. In `solvers/mod_preconditioner.f90`: set `pc%row_factor = weights_per_family(pc%family_id)` outside the loop (and log `weights_per_family(i)` at `L56`).
3. Add `if (num_rhon)` spline derivation in `models/derive_num_profiles.f90`, and change `num_rho_len` $\to$ `num_rhon_len` at `communication/broadcast_num_profiles.f90:49`.
