# PART-032: Kinetic Event-Timestepping Optimizer (`mod_event_timestep.f90`) Stalls `event_start` Unpack, Converts One-Shot `huge` Events Into Repeating Events, Drops Independent Constraints in `DGETRF`, & Aborts in `XERBLA`

| Field | Value |
|---|---|
| **Bug ID** | `PART-032` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) — **Live LAPACK Reproduced With `gfortran-15`**) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-19)*. The code defects are real and were reproduced with real LAPACK, but `kinetic_main` never calls `check_and_fix_timesteps`/`fix_event_timestep` (it fits particle steps into the fluid step with its own LCM-based scheme, `kinetic_main.f90` L319–L336). The callers are example programs under `particles/examples/` and one unit test. The items that set the grade: the stalled `j` index (1A) and the cross-indexed `event_step` (1B) silently misalign event times, in example programs only. |
| **Category** | Kinetic Particle Event Synchronization & Constrained Least-Squares Timestepping (`tools/mod_event_timestep.f90`, `particles/mod_event.f90`) |
| **Affected File(s)** | [tools/mod_event_timestep.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L83-L108), [L114-L136](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L114-L136), [L180-L198](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L180-L198); [particles/mod_event.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_event.f90#L321-L381) |
| **Affected Models** | Example programs under `particles/examples/` (`ex1`, `ex1_jorek`, `ex1_single_particle_jorek`, `ex2`, `ex4`, `ex5`, `ex6`, `ex6_jorek`, `ex7`–`ex9_jorek`, `example_wallload`, `phi_zero_write`) and the unit test `mod_event_timestep_spec_test`; not `kinetic_main`. `check_and_fix_timesteps` is defined at `particles/mod_event.f90:321` and calls `fix_event_timestep` at L355. |
| **Trigger Conditions** | Only when an example program is built and run. Within those, 1A and the discard-only variant of 1B fire on the default event fields (`start = 0`, `step = huge`, `mod_event.f90` L63–L64); the cross-write in 1B needs at least two periodic events after a `huge` one (no shipped caller has that); 1C needs `sync_groups` and 1D needs every event to have empty `sync_groups`, which no in-tree caller sets. |
| **Git Provenance** | Unpack loops (1A/1B): [`1d00ed5e0`](https://github.com/iterorganization/JOREK/commit/1d00ed5e0c16d3086da279e071ff236555841eef) (2016-12-21, "Update to fix_event_timestep working around a few issues"). Per-row diagonal test and `dgetrf(k,n,B_tmp,k,…)` (1C/1D): [`6c1b4d285`](https://github.com/iterorganization/JOREK/commit/6c1b4d28522894d4c8e194d3a4a68bc058e79700) (2016-08-30, in `particles/src/util/mod_event_timestep.f90`). Diagonal-based selection, `nint` rounding and the LDA: the file's creation, [`c94e14f20`](https://github.com/iterorganization/JOREK/commit/c94e14f2087f9a191c6925d5d2febbf1950ec179) (2016-08-29). Moved to `tools/` in [`c79771478`](https://github.com/iterorganization/JOREK/commit/c797714785676b700e74e37090168d7a5633362f) (2016-10-11). The record previously cited only the baseline `963d5790a`. |

**Audit corrections (2026-12-19):**
- 1B reproduces `[9.920625, 4.8, 10.2]` only with `pusher_timesteps = [1.0]` and zero starts; shipped examples hit only the discard variant (a later periodic step is never written), with a negligible effect.
- 1C is latent in-tree: no caller sets `sync_groups`.
- 1D: with reference LAPACK, `XERBLA` stops the run (fail-loud); MKL and OpenBLAS print and return, after which `p = 0` and `ierr = 0` (from library behaviour; not run). No in-tree caller can make `count(constraints) = 0`.
- The sub-step period rounds to `T_step = 0` only when another row supplies the pusher-column pivot; otherwise the row is dropped.
- The unit test `test_three_events_one_start` goes through the 1A path but passes either way (the correct shift is below `TICK`); nothing tests 1B–1D.

---

## 1. Detailed 4-Bug Cluster & Live LAPACK Reproduction

In [tools/mod_event_timestep.f90:L114-L136, L183-L196](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L180-L198):
```fortran
call dgetrf(k, n, B_tmp, k, ipiv, info)
...
do i=1,min(k,n)
  if (abs(B_tmp(i,i)) .gt. tolerance) then
    p = p+1
    B(p,i:n) = B_tmp(i,i:n)
  end if
end do
...
j=1
do i=1,num_event_start
  if (abs(event_start(j)-0.d0) .gt. TICK) then
    event_start(j) = x(i+num_pushers)
    j = j+1
  end if
end do
j=1
do i=1,num_event_step
  if (event_step(i) .lt. huge(event_step(i))*(1.d0-tolerance)) then
    event_step(j) = x(i+num_pushers+num_event_start)
    j = j+1
  end if
end do
```

1. **Bug 1A — Stalled `event_start` Unpack (`L183-L189`, Live LAPACK Verified):** `j` only increments inside `if (abs(event_start(j)) > TICK)`. Whenever any earlier event starts at `0.d0`, `j` freezes at that slot and **100% of solved `event_start` updates after it are silently discarded** (`ierr = 0`) while `pusher_timesteps` ARE shifted!
   - *Live `gfortran-15` + LAPACK reproduction:* `pusher_timesteps = [0.3]`, `event_start = [0.0, 1.0]` $\implies$ `ierr = 0`, `pt(1)` shifts to $57/181 = \mathbf{0.31491713}$, while `event_start(2)` stays **`1.00000000`** ($1.0 / 0.31491713 = \mathbf{3.17543860 \notin \mathbb{Z}}$).
2. **Bug 1B — Cross-Indexed `event_step(i)` vs `event_step(j)` Overwrites One-Shot Events (`L190-L196`, Live LAPACK Verified):** Loops `i = 1..num_event_step`, tests `event_step(i)`, and writes `event_step(j)`!
   - *Live `gfortran-15` + LAPACK reproduction:* `event_step = [huge(0.d0), 4.8, 10.2]` (`num_event_step = 2`) $\implies$ `ierr = 0`, **`event_step` becomes `[9.920625, 4.800000, 10.20000]`**, turning one-shot Event 1 into a repeating periodic event while leaving periodic Events 2 and 3 unadjusted!
3. **Bug 1C — Unpivoted `DGETRF` Diagonal Selection Drops Independent Constraints (`L114-L136`, Live LAPACK Verified):** `DGETRF` uses row pivoting without column pivoting, so whenever an earlier column $c < \min(k, n)$ lacks a pivot (e.g. partial `sync_groups` leaving Pusher 1 unconstrained), non-zero echelon rows have leading pivot column $> i$ and **$U(i, i) = 0$**, causing `abs(B_tmp(i,i)) > tolerance` to discard them!
   - *Live `gfortran-15` + LAPACK reproduction:* `pt = [0.30, 0.33]`, `estep = [1.05]`, `constraints = [[.false., .true.]]` $\implies$ `p = 0`, leaving `estep / pt(2) = 1.05 / 0.33 = 3.181818` completely unconstrained (`ierr = 0`).
4. **Bug 1D — `count(constraints) == 0` `XERBLA` Abort (`L83, L116`) & Zero-Period Rounding (`L96, L103, L115`):** When `k = 0`, `dgetrf(0, n, B_tmp, 0, ...)` passes illegal `LDA = 0 < 1` (`XERBLA('DGETRF', 4)`); when `event_step(i) < 0.5 * pusher_timesteps(j)`, `nint(B_real)` rounds to `0`, forcing $T_{\text{step},i} = 0$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_032`).

---

## 3. Fix Proposals

1. Return immediately when `k == 0`, and clamp positive step/start integer multiples to `max(1.d0, dble(nint(B_real)))`.
2. Extract full-rank constraint rows via column-pivoted QR (`DGEQP3`) or full row-echelon pivot-column tracking instead of testing `abs(B_tmp(i, i))`.
3. Loop `i = 1, size(event_start)` (testing `event_start(i)` and reading `x(num_pushers + j)`) and `i = 1, size(event_step)` (testing `event_step(i)` and reading `x(num_pushers + num_event_start + j)`).
