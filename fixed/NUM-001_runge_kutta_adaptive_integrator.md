# ~~NUM-001: Four Bugs in Adaptive Cash-Karp RK4(5) Integrator (`tools/mod_runge_kutta.f90`)~~ [FIXED in PR #87]

| Field | Value |
|---|---|
| **Bug ID** | `NUM-001` |
| **Status** | **Fixed & Archived** — Merged into `iterorganization/JOREK` `develop` via [PR #87](https://github.com/iterorganization/JOREK/pull/87) (commit `b848aa6b6`, merge [`d6cc9d885`](https://github.com/iterorganization/JOREK/commit/d6cc9d88504a2f725843f5a8a33308f39f214153)) |
| **Severity** | ~~**Low — T4 (Latent Utility: All 4 Bugs Real & Fixed in PR #87; No Production Callers Outside `mod_runge_kutta` + Tests)**~~ |
| **Category** | Numerical ODE Integrator (`tools/mod_runge_kutta.f90`) |
| **Affected File(s)** | [tools/mod_runge_kutta.f90](https://github.com/iterorganization/JOREK/blob/638fdb26833e6369143ccdd49384cefa8d14027b/tools/mod_runge_kutta.f90#L232-L252), [L310](https://github.com/iterorganization/JOREK/blob/638fdb26833e6369143ccdd49384cefa8d14027b/tools/mod_runge_kutta.f90#L310), [L501](https://github.com/iterorganization/JOREK/blob/638fdb26833e6369143ccdd49384cefa8d14027b/tools/mod_runge_kutta.f90#L501), [L540](https://github.com/iterorganization/JOREK/blob/638fdb26833e6369143ccdd49384cefa8d14027b/tools/mod_runge_kutta.f90#L540) *(pre-fix `638fdb268`)* → Fixed in [tools/mod_runge_kutta.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_runge_kutta.f90#L232-L233), [L311](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_runge_kutta.f90#L311), [L502](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_runge_kutta.f90#L502), [L541](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_runge_kutta.f90#L541) |
| **Fix Branch / PR** | `bugfix/runge-kutta-adaptive-integrator` (`b848aa6b6`, PR #87, merged `d6cc9d885`) |
| **Trigger Conditions** | Any caller of `runge_kutta_order_error_control_dt`, `runge_kutta_adaptative_dt`, `compute_runge_kutta_solution_2`, or `compute_runge_kutta_solution_5` |
| **Git Provenance** | [`e5fb29256c`](https://github.com/iterorganization/JOREK/commit/e5fb29256ca8f42d701d4a2ee89e27ae9260051e) / [`3e8b8d98bf`](https://github.com/iterorganization/JOREK/commit/3e8b8d98bfc14e0cb3fea616cb94f3f43f602ca1) / [`820f8c2f2b`](https://github.com/iterorganization/JOREK/commit/820f8c2f2bf8b069ab55f9aa9ff609bffad27ce5) (2020-02-17 to 2020-02-21) |

---

## 1. Detailed Bug Description

Prior to PR #87 (`d6cc9d885`), `tools/mod_runge_kutta.f90` contained **four distinct bugs** that broke adaptive Cash-Karp RK4(5) integration:

1. **Stage-index typo in `compute_runge_kutta_solution_2` (`L540`, pre-fix):**
   ```fortran
   do i=1,n_stages
     solution_1 = solution_1 + C_vect(i)*differentials(n_variables*(i-1)+1:i*n_variables)
     solution_2 = solution_2 + C_vect(n_stages+1)*differentials(n_variables*(i-1)+1:i*n_variables) ! BUG: +1 instead of +i
   enddo
   ```
2. **Identical stage-index typo in `compute_runge_kutta_solution_5` (`L501`, pre-fix):**
   ```fortran
   solution_5 = solution_5 + C_vect(4*n_stages+1)*differentials(n_variables*(i-1)+1:i*n_variables) ! BUG: +1 instead of +i
   ```
3. **Un-incremented `iteration` counter in `runge_kutta_order_error_control_dt` (`L232`, pre-fix):**
   `do while(error.ge.1.d0 .and. iteration.le.maximum_iteration)` never incremented `iteration`, bypassing the 100-iteration safety cap (since `dt` shrinks via `compute_time_step_shampine` and the $\mathcal{O}(h)$ error scales with `h`, the loop eventually terminates at tiny `dt` rather than looping forever).
4. **Uninitialized `intent(out)` argument passed to `compute_dt` in `runge_kutta_adaptative_dt` (`L310`, pre-fix):**
   Passed `solution` (`intent(out)`, uninitialized on entry!) instead of `solution_old` to `compute_dt(...)`.

---

## 2. Mathematical Derivation & Proof

In Cash-Karp RK4(5) ($s = 6$ stages), the embedded 4th-order weights are:
$$b^* = \left(\frac{2825}{27648},\; 0,\; \frac{18575}{48384},\; \frac{13525}{55296},\; \frac{277}{14336},\; \frac{1}{4}\right), \qquad \sum_{i=1}^6 b_i^* = 1.$$

With `C_vect(n_stages+1)` hardcoded inside the loop over $i = 1, \dots, 6$, the code instead multiplied **every** stage $k_i$ by $b_1^* = \frac{2825}{27648} \approx 0.102177$:
$$y_{n+1}^{*(4),\text{bug}} = y_n + \sum_{i=1}^6 b_1^*\, k_i.$$

Even on the trivial constant-slope ODE $y'(t) = 1$ (where every stage $k_i = h$ identically):
- **Exact embedded 4th-order solution:** $y_{n+1}^{*(4)} = y_n + \left(\sum_{i=1}^6 b_i^*\right) h = y_n + 1.0000\,h$ (zero error!).
- **Buggy embedded solution:** $y_{n+1}^{*(4),\text{bug}} = y_n + 6 b_1^*\, h = y_n + \frac{2825}{4608}\,h \approx y_n + 0.61306\,h$ (**$-38.7\%$ $\mathcal{O}(h)$ error**, violating 0th-order consistency $\sum b_i^* = 1$!).
- Consequently, the embedded error estimate $|y^{(5)} - y^{*(4)}| \approx 0.387\,h$ is $\mathcal{O}(h)$ instead of $\mathcal{O}(h^5)$, forcing repeated step shrinkage to tiny `dt` while bypassing Bug 3's 100-iteration cap.

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_num_001`).
2. **JOREK FRUIT Unit Test (added in PR #87):** [tools/tests/mod_runge_kutta_test.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/tests/mod_runge_kutta_test.f90).

---

## 4. Impact Analysis

- Rendered adaptive error-controlled Cash-Karp RK4(5) integration unusable (corrupted error estimator + un-capped step shrinkage) and passed uninitialized memory (`SIGFPE`/NaN under `DEBUG=1`) in `runge_kutta_adaptative_dt`. Neither adaptive routine had production callers outside `mod_runge_kutta.f90` and its tests.
- **Resolution:** Fully resolved and unit-tested in `iterorganization/JOREK` `develop` since PR #87 (`d6cc9d885`).

---

## 5. Applied Fix (PR #87, `b848aa6b6`)

```diff
--- a/tools/mod_runge_kutta.f90
+++ b/tools/mod_runge_kutta.f90
@@ -229,7 +229,8 @@ contains
-    do while(error.ge.1.d0 .and. iteration.le.maximum_iteration)
+    do while(error.ge.1.d0 .and. iteration.lt.maximum_iteration)
+       iteration = iteration + 1
@@ -307,7 +308,7 @@ contains
     dt = compute_dt(fields,n_variables,n_int_parameters, &
-      n_real_parameters,t,dt,solution,int_parameters,    &
+      n_real_parameters,t,dt,solution_old,int_parameters, &
       real_parameters)
@@ -498,7 +499,7 @@ contains
-      solution_5 = solution_5 + C_vect(4*n_stages+1)*differentials(n_variables*(i-1)+1:i*n_variables)
+      solution_5 = solution_5 + C_vect(4*n_stages+i)*differentials(n_variables*(i-1)+1:i*n_variables)
@@ -537,7 +538,7 @@ contains
-      solution_2 = solution_2 + C_vect(n_stages+1)*differentials(n_variables*(i-1)+1:i*n_variables)
+      solution_2 = solution_2 + C_vect(n_stages+i)*differentials(n_variables*(i-1)+1:i*n_variables)
```
