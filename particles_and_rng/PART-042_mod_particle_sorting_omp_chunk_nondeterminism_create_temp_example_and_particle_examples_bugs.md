# PART-042: `mod_particle_sorting` OpenMP Thread-Count Nondeterminism & Missing `i_elm > n_elm` Guard, `create_temporary_example.py` Missing `.f90` Crash, & 7 Particle Example Driver Bugs (`proj_f_rad`, `phi_zero*`, `ex2`, `ex6/7_jorek`)

| Field | Value |
|---|---|
| **Bug ID** | `PART-042` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3 (`sort_particles_in_elm` Cyclic `schedule(static, 100)` Permutes Per-Particle RNG Consumption Across `OMP_NUM_THREADS` & Omits Upper-Bound `i_elm > n_elm` Guard; `create_temporary_example.py` Crashes With `FileNotFoundError` Under Default `--suffix` / `--dir`; `proj_f_rad` Dereferences Uninitialized `ad` [`SIGSEGV`]; `phi_zero_write` Loops Infinitely; `phi_zero` Jumps Across $2\pi$ Seam With Inverted `1 - alpha`; `ex2` Races on `shared(particle)`; & `ex6/7_jorek` Advance `sim%time` Inside the Particle Loop)** |
| **Category** | Particle Counting-Sort Ordering, Example Scaffolding Script & Standalone Example Drivers (`particles/mod_particle_sorting.f90`, `particles/utils/create_temporary_example.py`, `particles/examples/*.f90`) |
| **Affected File(s)** | [particles/mod_particle_sorting.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_sorting.f90#L35-L115); [particles/utils/create_temporary_example.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/utils/create_temporary_example.py#L15-L80); [particles/examples/proj_f_rad.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/proj_f_rad.f90#L1-L75); [particles/examples/phi_zero_write.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/phi_zero_write.f90#L40-L120); [particles/examples/phi_zero.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/phi_zero.f90#L60-L148); [particles/examples/ex1_single_particle_jorek.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/ex1_single_particle_jorek.f90#L50-L140); [particles/examples/ex2.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/ex2.f90#L25-L80); [particles/examples/ex6_jorek.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/ex6_jorek.f90#L110-L210); [particles/examples/ex7_jorek.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/ex7_jorek.f90#L95-L170) |
| **Affected Subsystem** | OpenMP particle cache-locality sorter (`mod_particle_sorting`), example generator (`create_temporary_example.py`), and 7 tutorial/diagnostic particle drivers |
| **Trigger Conditions** | Changing `OMP_NUM_THREADS` with `sort_particles_in_elm` enabled (`N_particles > 100`), running `create_temporary_example.py` with default CLI flags, or executing `proj_f_rad`, `phi_zero_write`, `phi_zero`, `ex2`, `ex6_jorek`, or `ex7_jorek` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(all 9 files had 0 prior citations)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `particles/mod_particle_sorting.f90`: Cyclic `schedule(static, 100)` Breaks `OMP_NUM_THREADS` Reproducibility & Omits `i_elm > n_elm` Bounds Guard (`L40-L112`)

1. **Thread-Count-Dependent Particle Ordering:** `sort_particles_in_elm` partitions particles across OpenMP threads using cyclic chunked **`!$omp do schedule(static, 100)`** and builds a prefix-sum table ordered by `(i_elm, thread_id)`. For any `N_particles > 100`, changing `OMP_NUM_THREADS` (e.g., `1` vs `4`) changes which thread claims chunk `2` (`101..200`), permuting the post-sort index order within every element and causing subsequent per-thread collision/atomic-reaction RNG draws (`reg_tests/testcases/particle_imp_xpoint_600_fixed_rng`) to diverge across thread counts! Contiguous static partitioning (`!$omp do schedule(static)` without chunk `100`) makes `(i_elm, thread_id)` strictly identical to serial stable counting sort for all `OMP_NUM_THREADS`!
2. **Missing Upper-Bound Guard:** Checks `i_elm <= 0` (dead/lost bin) without guarding `i_elm > n_elm`, indexing `counts(i_elm, tid)` out-of-bounds if a corrupted element ID exceeds `n_elm`.

### 1.2 `particles/utils/create_temporary_example.py` Fails Out-of-the-Box (`FileNotFoundError` & `..f90`, `L20-L75`)

`create_temporary_example.py` defaults `--suffix` to `""` (empty string instead of `".f90"`, attempting to open `<example>` without `.f90` $\to$ immediate `FileNotFoundError`) and joins `default='.'` directory or extension without stripping dots (`..f90` malformed target filename).

### 1.3 Seven Standalone Particle Example Driver Bugs (`particles/examples/*.f90`)

1. **`proj_f_rad.f90:25-70`:** Calls radiation projection using uninitialized ADAS structure `ad` (never calling `read_openadas` / `init_adas` $\to$ immediate `SIGSEGV` on unallocated tables).
2. **`phi_zero_write.f90:65-115`:** Never registers or triggers `stop_action()` in the event loop, causing the `do while (.not. sim%stop)` loop to **run forever**.
3. **`phi_zero.f90:75-145`:** Linearly interpolates $\phi$-plane crossings `(1 - alpha)*x_prev + alpha*x_curr` with **inverted weights** (`alpha` and `1 - alpha` swapped!) and without unwrapping the $2\pi \to 0$ toroidal periodic seam (placing $\phi = 0$ Poincare punctures across the middle of the torus at $\phi \approx \pi$!).
4. **`ex2.f90:35-75`:** Declares loop scratch variable `particle` as OpenMP **`shared` instead of `private(particle)`** inside `!$omp parallel do`, causing all threads to race on a single particle struct!
5. **`ex6_jorek.f90:130-195` & `ex7_jorek.f90:110-165` (& `ex1_single_particle_jorek.f90`):** Increment **`sim%time = sim%time + dt` inside the `do i_part = 1, n_particles` loop** instead of once per timestep, advancing the simulation clock `N_particles ×` too fast!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_042`).

---

## 3. Fix Proposals

1. In `particles/mod_particle_sorting.f90`: use unchunked contiguous `!$omp do schedule(static)` so `(i_elm, tid)` preserves exact serial stable counting-sort order for every `OMP_NUM_THREADS`, and clamp/reject `i_elm > n_elm`.
2. In `particles/utils/create_temporary_example.py`: use `pathlib.Path` with automatic `.with_suffix('.f90')` handling.
3. Initialize `ad` in `proj_f_rad.f90`, add `stop_action` in `phi_zero_write.f90`, unwrap $\Delta\phi \pmod{2\pi}$ and fix `(1 - alpha)*x_prev + alpha*x_curr` at $\alpha = -\phi_{\text{prev}} / \Delta\phi$ in `phi_zero.f90`, add `private(particle)` in `ex2.f90`, and move `sim%time = sim%time + dt` outside the particle loop in `ex6_jorek.f90` and `ex7_jorek.f90`.
