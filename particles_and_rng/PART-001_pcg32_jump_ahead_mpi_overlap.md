# PART-001: PCG32 `jump_ahead` Sign Inversion, Missing `n_dims` Scaling, and Absent `ierr` Abort (PR #90)

| Field | Value |
|---|---|
| **Bug ID** | `PART-001` |
| **Status** | **Fixed on branch `bugfix/pcg32-jump-ahead` (`0facf48fb`, PR #90)**; still open in `upstream/develop` (`e0b2b812d`) |
| **Severity** | **High — Tier 1 (Collapses Multi-MPI Monte Carlo Marker Statistics)** |
| **Category** | RNG / Multi-MPI Kinetic Particle Initialization |
| **Affected File(s)** | [tools/mod_pcg32.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_pcg32.f90), [tools/mod_pcg32_rng.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_pcg32_rng.f90); callers [particles/initialisers/mod_particle_group_init.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/initialisers/mod_particle_group_init.f90#L132), [L149](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/initialisers/mod_particle_group_init.f90#L149), [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/initialisers/mod_initialiser_functions.f90#L713), [L1121](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/initialisers/mod_initialiser_functions.f90#L1121), [particles/initialisers/mod_import_experimental_dist.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/initialisers/mod_import_experimental_dist.f90#L222) |
| **Trigger Conditions** | Multi-MPI (`n_mpi > 1`) kinetic/hybrid particle initialization using `pcg32_rng()` (hardcoded for `'maxwell'` and `'experimental'` initializers) |
| **Git Provenance** | Introduced `11f59184c` (2018-04-17, D. van Vugt); `tae_loop` merged `88f871fd0` (2020-10-08); fixed `0facf48fb` (2026-12-15, PR #90) |

---

## 1. Detailed Bug Description

In `upstream/develop`, three bugs combined inside `mod_pcg32.f90` and `mod_pcg32_rng.f90`:
1. **Sign inversion (`delta = -n`):** `pcg32_jumpahead` passed `-n` to unsigned 64-bit `pcg32_advance_r(state, delta)`, which wrapped modulo $2^{64}$ and stepped **backward** by $n$ scalar draws instead of forward by $+n$.
2. **Missing `n_dims` scaling:** `initialize_pcg32_rng` ignored `n_dims`, so `rng%jump_ahead(delta)` jumped by `delta` scalar draws rather than `delta * n_dims` scalar draws (breaking the `type_rng` contract satisfied by `sobseq_rng`, where `jump_ahead(delta)` advances by `delta` vector draws of length `n_dims`).
3. **Absent optional `ierr` in `MPI_ABORT`:** Passed the absent optional argument `ierr` instead of local `ifail` to `MPI_ABORT`.

---

## 2. Mathematical Derivation & Proof

In the particle initializer superblock pattern (`mod_initialiser_functions.f90:713, 1121`, `mod_import_experimental_dist.f90:222`), each MPI rank $r \in \{0, \dots, P-1\}$ initializes from the **same** base seed $S_0$, executes `jump_ahead(r * B)` at the start of iteration $k$, draws $B$ random vectors of dimension $d = \texttt{n\_dims}$ (consuming $+dB$ scalar states), and then executes `jump_ahead((P - 1 - r) * B)` to align at the end of superblock $k$.

### Exact Scalar State Index Evolution on Rank $r$, Iteration $k$
- **Intended (`PR #90` fixed):**
  - Start of iteration $k$ on rank $r$: $I_{\text{start}}(r, k) = (kP + r)\, dB$.
  - End of iteration $k$ on rank $r$: $I_{\text{end}}(r, k) = (kP + r + 1)\, dB + (P - 1 - r)\, dB = (k+1) P dB$ (independent of $r$, strictly disjoint blocks!).
- **Buggy (`upstream/develop`, `jump_ahead(m)` shifts state by $-m$ instead of $+d\cdot m$):**
  - Before draw in iteration $k$: jump by $-rB$.
  - Draw $B$ vectors of dimension $d$: shift by $+dB$.
  - After draw in iteration $k$: jump by $-(P - 1 - r)B$.
  - Net shift per iteration $k$: $\Delta I = dB - (P - 1)B = (d - P + 1) B$!
  - Starting scalar index on rank $r$ in iteration $k$:
    $$I_{\text{start}}^{\text{bug}}(r, k) = k(d - P + 1)B - rB.$$
  - Scalar range consumed by rank $r$ in iteration $k$:
    $$\mathcal{S}(r, k) = \Big[ k(d - P + 1)B - rB, \;\; k(d - P + 1)B + (d - r)B \Big).$$

### Quantitative Overlap & Effective Sample Size Collapse
Compare adjacent ranks $r$ and $r+1$ within the **same** iteration $k$:
- Their intervals overlap on $(d - 1) B$ out of $d B$ scalar draws = **$\frac{d - 1}{d} = 87.5\%$** for $d = 8$!
- Across $P$ ranks in iteration $k=0$, all ranks draw from the union of length $(d + P - 1) B$ instead of $P d B$:
  $$\frac{N_{\text{unique scalars}}}{N_{\text{total scalars}}} = \frac{d + P - 1}{P d}.$$
  For $P = 4, d = 8$: unique scalar fraction $= \frac{11}{32} = 34.4\%$ (**65.6% duplicates** on $k=0$ alone!).
- Worse, when $P \ge d + 1$ (e.g., $P = 16, 32, 64$ MPI ranks with $d = 8$), the net iteration stride $(d - P + 1) B \le 0$ moves **backward**, so subsequent iterations $k = 1, 2, \dots$ collide heavily with other ranks' earlier iterations!
- In particular, whenever two ranks satisfy $r' - r = d$ (possible for all $P > d$, e.g. $P \ge 9$ for $d = 8$), rank $r'$ draws **shifted exact clones of entire $d$-dimensional vectors** — and when $(k' - k)(d - P + 1) - (r' - r) = 0$ (which happens for **every** $r$ when $P = d + 1$, or for $P - d$ rank pairs per iteration), entire **100% bit-for-bit identical particle-trial vectors** are created on different MPI ranks!
- For the PR #90 benchmark 4-rank × 3-iteration variable-size superblock (`blocksizes = [100, 64, 37]`, $d = 8$): **78.0% exact duplicate scalar draws** and **48.6% bit-for-bit duplicate 8D particle-trial vectors** (plus 19%–31% within-rank self-reuse across iterations)!
- For large $P$ (e.g. $P = 64, 128$ ranks) with $K$ rejection-sampling iterations, the effective independent sample size $N_{\text{eff}} / N$ drops severely, multiplying Monte Carlo noise variance by $\sim 2\times\text{–}10\times$ (exact clone multiplicity depends on $(P, d, K)$).

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_part_001`).
2. Or run the FRUIT unit test added in PR #90: [tools/tests/mod_pcg32_test.f90](https://github.com/moulin1024/JOREK/blob/0facf48fbdeeeea68489a1ee39aa705044e4245e/tools/tests/mod_pcg32_test.f90) (tests scalar `jumpahead`, 32/64-bit round-trip, multi-dimensional `pcg32_rng%jump_ahead`, and the 4-rank × 3-iteration MPI superblock pattern).

---

## 4. Impact Analysis

- **What it affects:** Multi-MPI kinetic/hybrid simulations initialized via `pcg32_rng()` (`'maxwell'` and `'experimental'` particle initializers in `mod_particle_group_init.f90:132, 149`, and legacy `tae_loop` / `full_coupling` examples).
- **Physical effect:** Does **not** bias the mean distribution (marginal distribution of each marker is unchanged), so deterministic linear growth rates may still agree if per-rank marker count is high enough, **but** exact cloned initial markers reduce $N_{\text{eff}}$, inflate Monte Carlo noise in projected moments ($\delta\mathbf{\Pi}, \delta\mathbf{j}$), and break MPI-rank-count invariance (results change systematically with $P$).
- **Note on initialization vs. evolution:** Only affects **initialization** (time-evolution collision/scattering RNGs use `setup_shared_rngs`, not `jump_ahead`), EXCEPT when markers have zero collisions (collisionless EP/TAE runs!), where exact duplicate markers initialized at identical $(\mathbf{x}, \mathbf{v})$ remain **permanently identical clones for the entire simulation**!
- **Potentially affected publications (`2020–2026`):** Multi-MPI hybrid kinetic-MHD / EP studies using `pcg32_rng()` (e.g., Bogaarts et al., *Phys. Plasmas* **29** (2022) ITPA TAE benchmarks; subsequent 2022–2026 multi-MPI EP studies). Unaffected: `sobseq_rng()` studies (e.g., van Vugt et al. 2019).

---

## 5. Fix Proposal

Already implemented and unit-tested in PR #90 (`0facf48fb`):
1. Pass `delta = int(n, kind=c_int64_t)` (positive!) to `pcg32_advance_r` and overload `pcg32_jumpahead` for 32-bit and 64-bit step counts in [tools/mod_pcg32.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_pcg32.f90).
2. Store `rng%n_dims` in `initialize_pcg32_rng` and scale `jump_ahead(delta)` by `int(delta, c_int64_t) * int(rng%n_dims, c_int64_t)` in [tools/mod_pcg32_rng.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_pcg32_rng.f90).
3. Pass local `ifail` (not absent optional `ierr`) to `MPI_ABORT`.
4. **Companion sibling bug to fix:** Check `tools/mod_sobseq_rng.f90:85-91, 136-145` (same absent `ierr` in `MPI_ABORT` + missing `* n_streams` stride in `jump_ahead_sobseq_rng`).
