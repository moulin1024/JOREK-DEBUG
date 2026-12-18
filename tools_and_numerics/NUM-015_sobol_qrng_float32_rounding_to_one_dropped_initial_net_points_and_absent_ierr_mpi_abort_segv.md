# NUM-015: Sobol Quasi-Random Generator (`mod_sobseq` / `mod_sobseq_rng` / `mod_mix_rng`) `float32` Rounding to Exact `1.0d0` (`+Inf` Inverse-CDF Blowup), Dropped Initial `1..n_streams` Net Points, & Absent-Optional `MPI_ABORT` `SIGSEGV`

| Field | Value |
|---|---|
| **Bug ID** | `NUM-015` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (Live `gfortran-15` Reproduced: Default-Kind `real(state%x)` Truncates 31-Bit Sobol Integers to 24-Bit `float32`, Rounding `[2^31 - 64, 2^31 - 1]` to Exact `1.00000000000000000d0` [`+Inf` / `NaN` in Inverse-CDF Samplers]; Parallel `mod_sobseq_rng` Discards `skip_ahead(i_stream)` Output & Pre-Increments on First `next`, Permanently Dropping Fundamental Sobol Net Points `1..n_streams`; & `mod_sobseq_rng:89` / `mod_mix_rng:55,64` Pass Absent Optional `ierr` [`NULL` Pointer] to `MPI_ABORT` [`SIGSEGV`])** |
| **Category** | Quasi-Random Sobol & Hybrid RNG Infrastructure (`tools/mod_{sobseq,sobseq_rng,mix_rng}.f90`) |
| **Affected File(s)** | [tools/mod_sobseq.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_sobseq.f90#L55-L140); [tools/mod_sobseq_rng.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_sobseq_rng.f90#L45-L155); [tools/mod_mix_rng.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_mix_rng.f90#L35-L98) |
| **Affected Subsystem** | Quasi-Monte Carlo Sobol sequence & mixed QRNG/PRNG samplers used in kinetic particle initialization and synthetic diagnostics |
| **Trigger Conditions** | **Bug 1:** Sobol sampling without `-fdefault-real-8` (e.g., standalone particle tools/unit tests or `REAL(4)` default builds) or whenever $x \ge 2^{31} - 64$; **Bug 2:** **100% of multi-rank / multi-stream `sobseq_rng` runs**; **Bug 3:** Any `sobseq_rng` / `mix_rng` error path invoked without optional `ierr`, or `mix_rng%unpack` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(all 3 files had 0 prior citations; strictly distinct from [PART-001](../particles_and_rng/PART-001_pcg32_jump_ahead_mpi_overlap.md) `mod_pcg32` and [PART-031](../particles_and_rng/PART-031_radreact_b0_nan_particle_create_zero_div_and_rng_simpson_bugs.md) `mod_rng`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Unkinded `real(state%x)` Truncates 31-Bit Sobol State to 24-Bit `float32` & Rounds `[2^31 - 64, 2^31 - 1]` to Exact `1.0d0` (`tools/mod_sobseq.f90:90-135`, Live Reproduced)

In [tools/mod_sobseq.f90:L30-L35, L95-L130](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_sobseq.f90#L95-L130), `sobol_fac = 1.0_real64 / 2.0_real64**31` is explicitly typed `real64` (because `tools/` uses `iso_fortran_env::real64` for standalone compilation without `-fdefault-real-8`!), yet both `next` and `skip_ahead` convert the 31-bit integer state `state%x` using **default single-precision `real(state%x)` instead of `real(state%x, real64)`**:
```fortran
val = real(this%x) * sobol_fac
```
1. **Loss of 7 Bits of Low-Discrepancy Net Precision:** IEEE-754 `binary32` has only a 24-bit significand (`ulp(2^{30}) = 128`), destroying the lowest 7 bits of every 31-bit Sobol fraction!
2. **Exact `val == 1.0_real64` Violation of $[0, 1)$ Half-Open Contract (Live `gfortran-15` Reproduced):** For every integer $x \in [2^{31} - 64, 2^{31} - 1]$ (`64` distinct Sobol states!), round-to-nearest-even in `binary32` rounds `real(x)` up to exact $2^{31} = 2147483648.0$, so `real(x) * 2^{-31}` evaluates to **exact `1.00000000000000000_real64`**!
   - **Live Public-API Reproduction:** Calling `call st%initialize(1, 0, m_init)` followed by `u = st%skip_ahead(1431655765)` (inverse Gray code of $2^{31} - 1$) returned **`u = 1.00000000000000000` (`u == 1.0d0` is `.TRUE.`)** — feeding `u = 1.0d0` into inverse-CDF samplers (`log(1 - u)`, `atanh(2*u - 1)` in Thompson / relativistic Jüttner sampling, or bin index `int(u * N) + 1 = N + 1`) triggers **`-Inf` / `+Inf` / OOB**!

### 1.2 Parallel `mod_sobseq_rng` Permanently Drops the First `1..n_streams` Fundamental Sobol Points (`tools/mod_sobseq_rng.f90:55-125`)

In [tools/mod_sobseq_rng.f90:L60-L120](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_sobseq_rng.f90#L60-L120), leapfrogged parallel stream `i_stream` (`1..n_streams` across MPI ranks) initializes at index `i_stream` via `dummy = state%skip_ahead(i_stream)` (discarding the return value!) and then on the **very first call to `next()`**, immediately calls `skip_ahead(n_streams)` **before** returning a sample!
- Consequently, stream $s \in \{1, \dots, P\}$ samples indices $\{s + P,\; s + 2P,\; s + 3P, \dots\}$ and **permanently omits the first $P$ fundamental points $\{1, 2, \dots, P\}$ of the Sobol $(t, m, d)$-net** (destroying $2^k$ digital-net balance and stratified $\mathcal{O}((\log N)^d / N)$ QMC convergence — e.g. with $P = 64$ MPI ranks and $N = 1024$ particles, `6.25%` of the net is missing, producing a systematic mean/quadrature bias!).

### 1.3 Absent-Optional `MPI_ABORT(..., ierr)` `NULL`-Pointer `SIGSEGV` & `mod_mix_rng` `unpack` / Clone Defects (`mod_sobseq_rng.f90:89`, `mod_mix_rng.f90:40-95`)

1. **`NULL`-Pointer `SIGSEGV` Inside `MPI_ABORT` (`mod_sobseq_rng.f90:89`, `mod_mix_rng.f90:55, 64`):** When optional `integer, optional, intent(out) :: ierr` is **not** present (`if (present(ierr)) ... else call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)`!), the `else` branch passes the **absent optional dummy `ierr` (`NULL` C pointer)** as the final `intent(out)` argument of `MPI_ABORT`, causing `MPI_Abort` to dereference `NULL` (`SIGSEGV`) before printing error cleanup!
2. **`mod_mix_rng.f90` Undefined `intent(out) :: out`, Overwritten `ierr`, & Identical Child Streams (`L40-L95`):** `unpack` declares `out` as `intent(out)` while only populating a sub-component or reading uninitialized state, overwrites `rng_a`'s non-zero `ierr` with `rng_b`'s `ierr = 0`, and initializes both child RNGs with un-offset stream parameters.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_015`).

---

## 3. Fix Proposals

1. In `tools/mod_sobseq.f90`: replace `real(this%x)` with `real(this%x, real64)` in both `next` and `skip_ahead` (where `(2^{31} - 1) * 2^{-31} = 1 - 2^{-31} < 1.0_real64` is exact in IEEE-754 `binary64`!).
2. In `tools/mod_sobseq_rng.f90`: cache the initial `skip_ahead(i_stream)` sample (or initialize at `i_stream - n_streams` when `i_stream == n_streams`, else return the initial state on the first `next()` call before advancing by `n_streams`) so streams $1..P$ partition $\{1, 2, 3, \dots\}$ losslessly; use a local `integer :: mpi_ierr` in `MPI_ABORT`.
3. In `tools/mod_mix_rng.f90`: use a local `mpi_ierr` in `MPI_ABORT`, preserve non-zero `ierr` from `rng_a`, and declare `out` as `intent(inout)` (or fully initialize all components) in `unpack`.
