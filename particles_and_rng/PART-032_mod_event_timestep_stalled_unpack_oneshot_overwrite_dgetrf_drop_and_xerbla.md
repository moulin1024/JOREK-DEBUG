# PART-032: The example timestep solver can lose fitted starts, periods and synchronization constraints

| Field | Value |
|---|---|
| **Bug ID** | `PART-032` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. The event unpack loops can silently misalign times in example drivers. `kinetic_main` uses a separate LCM-based scheme at lines 319–336. The historical gfortran-15 and LAPACK cases below distinguish reachable examples from synthetic configurations. |
| **Category** | Kinetic Particle Event Synchronization & Constrained Least-Squares Timestepping (`tools/mod_event_timestep.f90`, `particles/mod_event.f90`) |
| **Affected File(s)** | [tools/mod_event_timestep.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L83-L108), [L114-L136](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L114-L136), [L180-L198](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L180-L198); [particles/mod_event.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_event.f90#L321-L381) |
| **Affected Models** | Example programs under `particles/examples/` (`ex1`, `ex1_jorek`, `ex1_single_particle_jorek`, `ex2`, `ex4`, `ex5`, `ex6`, `ex6_jorek`, `ex7`–`ex9_jorek`, `example_wallload`, `phi_zero_write`) and the unit test `mod_event_timestep_spec_test`; not `kinetic_main`. `check_and_fix_timesteps` is defined at `particles/mod_event.f90:321` and calls `fix_event_timestep` at L355. |
| **Trigger Conditions** | Only when an example program is built and run. Within those, 1A and the discard-only variant of 1B fire on the default event fields (`start = 0`, `step = huge`, `mod_event.f90` L63–L64); the cross-write in 1B needs at least two periodic events after a `huge` one (no shipped caller has that); 1C needs `sync_groups` and 1D needs every event to have empty `sync_groups`, which no in-tree caller sets. |
| **Git Provenance** | Unpack loops (1A/1B): [`1d00ed5e0`](https://github.com/iterorganization/JOREK/commit/1d00ed5e0c16d3086da279e071ff236555841eef) (2016-12-21, "Update to fix_event_timestep working around a few issues"). Per-row diagonal test and `dgetrf(k,n,B_tmp,k,…)` (1C/1D): [`6c1b4d285`](https://github.com/iterorganization/JOREK/commit/6c1b4d28522894d4c8e194d3a4a68bc058e79700) (2016-08-30, in `particles/src/util/mod_event_timestep.f90`). Diagonal-based selection, `nint` rounding and the LDA: the file's creation, [`c94e14f20`](https://github.com/iterorganization/JOREK/commit/c94e14f2087f9a191c6925d5d2febbf1950ec179) (2016-08-29). Moved to `tools/` in [`c79771478`](https://github.com/iterorganization/JOREK/commit/c797714785676b700e74e37090168d7a5633362f) (2016-10-11). |

---

## 1. Findings and scope

### 1A. Start updates stop at a zero start

The solver packs starts satisfying `abs(event_start) > TICK`. During [unpacking](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_event_timestep.f90#L180-L198) it tests `event_start(j)` and increments `j` only if that test succeeds. When the current slot is zero the index stays there. The pusher step changes while later nonzero starts retain their old values.

For `pusher_timesteps = [0.3]` and `event_start = [0,1]` the constraint is $T=3t$. Minimizing $(t/0.3-1)^2+(3t-1)^2$ gives $t=57/181$. The reported LAPACK run returned `ierr = 0` and `t = 0.31491713`, yet the second start remained 1. Its ratio to the fitted step is 3.175439. The unit test `test_three_events_one_start` encounters this path but its expected shift is below `TICK`.

### 1B. A packed period can overwrite a one-shot slot

The period loop tests original slot `i` while writing slot `j` and runs only over the number of packed periods. A leading `huge` can discard a later update. The shipped examples reach this variant with little numerical effect. The synthetic case with a pusher step of 1, all starts zero and periods `[huge,4.8,10.2]` has two packed periods. The second fitted value goes into slot one. The reported result was `[9.920625,4.8,10.2]` with `ierr = 0`, turning a one-shot event into a repeating one.

### 1C. A diagonal test can drop an independent row

`DGETRF` pivots rows. A leading unconstrained pusher column can leave a zero diagonal even if a later column carries an independent constraint. Lines 125–136 omit that row. With pusher steps `[0.30,0.33]`, period 1.05 and only the second pusher constrained, the reported solver returned `p = 0` and `ierr = 0`. The ratio remained 3.181818. No in-tree caller supplies this partial `sync_groups` configuration.

### 1D. Empty constraints and short periods

When `k = count(constraints) = 0`, line 116 supplies an invalid leading dimension of zero to `DGETRF`. Reference LAPACK stops via `XERBLA`. A returning error handler can leave `p = 0` and `ierr = 0` because the caller only prints the error. The review did not run vendor variants. No shipped caller provides the required empty groups.

A positive period shorter than half the pusher step rounds to zero multiples at line 115. The resulting row can force a zero period only if another row supplies the pusher-column pivot. Otherwise diagonal selection drops it. The in-tree test suite lacks coverage of 1B–1D.

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_032` computes the analytic least-squares optima and simulates the two unpack loops for 1A and 1B. The LAPACK observations above come from the earlier reproductions.

## 3. Fix Proposals

1. Iterate over all original starts and periods. For each eligible slot consume the next fitted value from its own packed block. Test leading and interleaved zero or one-shot entries.
2. Return before factorization on empty constraints and propagate LAPACK failures. Identify independent constraints using column-pivoted QR on the transpose of the constraint matrix.
3. Reject or resolve unrepresentable positive periods explicitly. Keep zero starts and one-shot sentinels intact.
