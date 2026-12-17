# RMHD-015: Broken Open-Boundary & Mach-1 BCs Across `model500`/`501`/`502`/`307`/`333` — Wrong DOF Indexing, Missing `Te` in $c_s$ ($\sqrt{2}\times$), Missing $T$ in `amat_62/92` ($10^3\text{–}10^4\times$), & Integer `(GAMMA*T0)**(3/2)`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-015` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Corrupted Open-Boundary DOF Assembly, $\sqrt{2}\times$ Low Bohm Flux, $10^3\text{–}10^4\times$ Wrong Open-BC Jacobians, & `0/0 = NaN` in `U_sheath`)** |
| **Category** | Reduced-MHD Open & Mach-1 Boundary Conditions (`models/model{500,501,502,307,333}/mod_boundary_*.f90`) |
| **Affected File(s)** | [models/model501/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_matrix_open.f90#L63-L268); [models/model502/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_boundary_matrix_open.f90#L256-L406); [models/model500/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_boundary_matrix_open.f90#L329-L349); [models/model307/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_boundary_matrix_open.f90#L311); [models/model501/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L452), [L639](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L639); [models/model333/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_boundary_conditions.f90#L395-L398), [L749-L772](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_boundary_conditions.f90#L749-L772), [L916](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/mod_boundary_conditions.f90#L916) |
| **Affected Models** | `model500`, `model501`, `model502`, `model307`, `model333` *(none present in `model600`)* |
| **Trigger Conditions** | **Live Default** on open field lines (`mach_one_bnd_integral = .false.` default) for `model501`/`333` Mach-1 BCs; **Live Opt-In** `bc_natural_open = .true.` (standard for X-point divertor runs) or `U_sheath = .true.` |
| **Git Provenance** | [`fa32a4f65a`](https://github.com/iterorganization/JOREK/commit/fa32a4f65a451e6385e36eca2a66b912f1519d30) (`model501` open BC), [`2aff78e98d`](https://github.com/iterorganization/JOREK/commit/2aff78e98dced578db7d5ea8bada0f71b9df8891) (`model502`), [`57da210e4b`](https://github.com/iterorganization/JOREK/commit/57da210e4b49a0c0abbdb862160eeab81a56f5da) (`model500`), [`e3522420a0`](https://github.com/iterorganization/JOREK/commit/e3522420a02a6447dd8aca8de6b6884ff11f1dcc) (`model501` Mach-1), [`1f60c5e529`](https://github.com/iterorganization/JOREK/commit/1f60c5e5299e1c164ae073583af21db3d4188a00) (`model333`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **`model501/mod_boundary_matrix_open.f90` (4 Compound Assembly Bugs, `L63, 114-123, 220, 246, 268`):**
   - Uses loop index `j`/`l` instead of mapped `j2 = direction(j)` / `l2 = direction(l)`: on every $t$-aligned open boundary edge (`direction = [1, 3]`), reads $\partial/\partial s$ instead of $\partial/\partial t$ and scatters tangential boundary rows/columns into DOF `2` instead of DOF `3`!
   - `eq_t` is zeroed at `L70` and **never populated**, corrupting `ps0_x/y`, `vpar0_x/y`, and viscous heating flux `rhs_ij_6` (`L227`).
   - `element_size_perp` (`L246`) is never recomputed for `vertex(k)` (retains stale `i=2, j=2` value).
   - Hardcodes `theta = 0.5d0` (`L63`), ignoring `time_evol_theta` ($2\times$ wrong Jacobian under Gears/BDF2 or Backward Euler).
2. **`model502`, `model500`, `model307` Open-Boundary Sheath Matrix Bugs:**
   - **`model502:256`:** `cs0 = sqrt(gamma*Ti0_corr)` omits `+ Te0_corr`! In 2T JOREK units, $c_s = \sqrt{\gamma(T_i + T_e)}$, so omitting $T_e$ underestimates target Bohm speed, particle flux, and heat flux by **$\sqrt{2} = 1.414\times$** at $T_i = T_e$ (and drops all `cs_Te` Jacobian blocks).
   - **`model502:376, 406`, `model500:329`, `model307:311`:** `amat_62` (and `amat_92`) drop `Ti0_corr`/`Te0_corr`/`T0_corr`, inflating the $E\times B$ energy-flux Jacobian by **$1/T_{\text{JU}} \sim 10^3\text{–}10^4\times$** at divertor target temperatures!
   - **`model500:347, 349`:** `amat_85` and `amat_86` multiply by `* tstep` **twice** (`* dl * tstep * c_angle * theta * tstep`), distorting the neutral-reflection Jacobian by a factor of $\Delta t$.
3. **Broken Mach-1 Target BC Jacobians & `U_sheath` (`model501:452, 639` & `model333:395-398, 749, 772, 916`):**
   - Differentiating $\partial_s V_\parallel - \frac{\text{dir}}{2B}\gamma(\gamma T)^{-1/2}\partial_s T = 0$ w.r.t. $T$ requires $(\gamma T)^{-3/2}$. `model501:452, 639` writes `(GAMMA*T0)**(3/2)` where **Fortran integer division evaluates `3/2 = 1`**, underestimating the Jacobian by $\sqrt{\gamma T_0} \approx \mathbf{20\text{–}100\times}$; `model333:749, 772` writes `1 / sqrt(GAMMA*Ti0)`, underestimating by $\gamma T_i \approx \mathbf{1{,}000\times}$!
   - In `model333` with `U_sheath = .true.`, `L916` evaluates `tauIC / abs(tauIC)` $= \mathbf{0/0 = \text{NaN}}$ under default `tauIC = 0`, and `L397` calls `apply_U_sheath` inside the `k_var = 1..n_var` loop, adding the penalty **$6\times$**!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_015`).

---

## 3. Fix Proposals

1. In `model501/mod_boundary_matrix_open.f90`: use `theta = time_evol_theta`, index `j2`/`l2` in `values`, `deltas`, `index_ij`, `index_kl`, populate `eq_t` via `direction_perp`, and recompute `element_size_perp` inside the `k` loop.
2. In `model502/mod_boundary_matrix_open.f90`: set `cs0 = sqrt(gamma*(Ti0_corr + Te0_corr))`, add `cs_Te` Jacobians, and multiply `amat_62`/`amat_92` by `Ti0_corr`/`Te0_corr`. Multiply `amat_62` by `T0_corr` in `model500`/`307`, and drop the extra `* tstep` at `model500:347, 349`.
3. Replace `(GAMMA*T0)**(3/2)` (`model501:452, 639`) and `sqrt(GAMMA*Ti0)` (`model333:749, 772`) with `**1.5d0`; fix `model333:916` with `sign(1.d0, FF_0)*sign(1.d0, tauIC)` and move `apply_U_sheath` out of the `k_var` loop.
