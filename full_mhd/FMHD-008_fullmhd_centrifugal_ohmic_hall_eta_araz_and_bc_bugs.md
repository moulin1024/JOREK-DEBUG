# FMHD-008: Full-MHD (`model710/711/712/750`) Centrifugal Jacobian `Up0**2` Sign/Power Typo, `eta_ARAZ_const` Missing Toroidal Curl, `JZ0_AR__p` `/R**2`, Hall 3D Jacobian, & Open/Mach-1 BC Cluster

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-008` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Centrifugal Jacobian Sign Flip + Converged-Physics `eta_ARAZ_const` / Mach-1 Inflow Reversal + Wrong Open-BC DOF Columns)** |
| **Category** | Full-MHD Core Equations & BCs (`models/model{710,711,712,750}/`) |
| **Affected File(s)** | [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1419-L1437), [L1985](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1985), [L2145](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L2145), [L2426](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L2426), [L2865](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L2865); [models/model710/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_conditions.f90#L428-L509), [L568](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_conditions.f90#L568), [L740-L764](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_conditions.f90#L740-L764), [L980](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_conditions.f90#L980); [models/model710/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_matrix_open.f90#L322-L350) *(identical across `model711`, `model712`, `model750`)* |
| **Affected Models** | **All 4 Full-MHD tokamak models:** `model710`, `model711`, `model712`, `model750` |
| **Trigger Conditions** | **Live Default** for Bug 1 (any run with $U_{\phi 0} \neq 0$); **Live Opt-In** for Bugs 2–6 (`eta_ARAZ_const /= 0`, `eta_ohmic > 1e-12`, `tauIC /= 0` in 3D, `Mach1_openBC = .false.` / `vpar_smoothing = .true.`, `bc_natural_open = .true.`) |
| **Git Provenance** | Shared Full-MHD codebase across `model710/711/712/750` ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **`LIVE DEFAULT` Centrifugal Jacobian Typo `2.0*Up*Up0**2/R` (`710:1985`, `711:1783`, `712:1992`, `750:2511, 6022` — *Jacobian-only; converged Newton/steady-state RHS unaffected*):**
   RHS is `-v * rho0 * (UgradUR - Up0**2 / R)`. Exact linearization is $\partial(U_\phi^2)/\partial U_\phi = 2 U_{\phi 0}\,\delta U_\phi$, NOT `2.0*Up*Up0**2/R` — off by $|U_{\phi 0}|$ and **opposite sign whenever $U_{\phi 0} < 0$** (degrading single-step linearized implicit accuracy and Newton convergence).
2. **`eta_ARAZ_const` Omits Toroidal Curl in `Qvec_k(AR/AZ)` & `Qjac_k/kn` (`710:1420-1437, 2393-2472`; `711/712/750`):**
   Integration by parts of $-\eta_{\text{const}}(\nabla\times\mathbf{B})_{R,Z}$ requires `- eta_ARAZ_const * (+v_p * BZ0 / R)` in `Qvec_k(var_AR)` and `- eta_ARAZ_const * (-v_p * BR0 / R)` in `Qvec_k(var_AZ)`. Omitting them drops $-\eta_{\text{const}} R^{-2}\partial_{\phi\phi} A_{R,Z}$ for all $n > 0$ modes.
3. **Ohmic Heating Jacobian `JZ0_AR__p` Spurious `/ R**2` (`710:2145`, `711:1947`, `712:2155`, `750:2677, 5916`):**
   Writes `JZ0_AR__p = AR_RZ / R**2 + AR_Z / R` instead of `AR_RZ + AR_Z / R` (from $J_Z = (\partial_\phi B_R - R\partial_R B_\phi - B_\phi)/R$ with $B_\phi = A_{Z,R} - A_{R,Z} + F/R$), shrinking `AR_RZ` by $R^2$ (**$36\times$ in ITER** at $R=6\,\text{m}$).
4. **3D Diamagnetic/Hall Jacobians (`710:2426, 2865`; `711:2095, 2541`; `712:2303, 2793`; `750:2865, 3570`):**
   `Qjac_n(var_AR, var_rho)` has `-` instead of `+` (inverted sign vs. `Qvec_p(var_AR)`), and `Qjac_k(var_rho, var_rho)` omits `+ rho * VdiaGradVstar__k` (breaking exact $1/\rho$ cancellation for all $n > 0$).
5. **Strong-Form Mach-1 BC Cluster (`710:428-509, 568, 740-764, 980`; same in `711/712/750`):**
   - `vpar_smoothing`: (i) `bn = dot_product((/BR,BZ/), normal)/(R*Btot)` divides by `R` twice ($6\times$ error in ITER); (ii) `cs_direction = 1.d0` (`L761`) is assigned **after** `beta` was already computed with `sign(B_dot_n)` (`L684-733`), making `tanh(bn/c_1) * sign(bn)` **even** and **reversing Mach-1 into unphysical inflow** on the $b_n < 0$ side of grazing points!; (iii) `Hfact_b = factor*R_b/R + factor_b` adds a spurious RMHD relic `-factor*(R_b/R)*beta*B_i`.
   - `L_b^2` scaling mismatch (`L445-509`): `R_bb, Z_bb, A3_bb, AR_bb, AZ_bb` use element-local `H1_ss` while `*_s/*_t/*_st` are unscaled nodal derivatives when `vpar_smoothing = .false.` (suppressing `*_bb` by $L_b^2 \sim 10^{-4}\text{–}10^{-3}$).
   - `index_node` overwritten inside `do k = 1, 3` at `L980` for `n_order >= 5`, leaving `uZ` and `up` value DOFs unconstrained! Plus `Bp_AZc = +AZ_Z_AZc` typo (`L568`, should be `+AZ_R_AZc`).
6. **Open-BC `bf_t` Normal-Derivative Jacobian Dumped Into Tangential Columns (`710:322-350`; same in `711/712/750`):**
   Computes normal derivative `bf_t` inside `do l = 1, n_degrees_1d; l2 = direction(l)` (where $\partial_t H_{k,l2}|_{\text{bnd}} \equiv 0$), scattering all normal-derivative sensitivities into tangential columns `{1, 2}` while leaving normal columns `{3, 4}` identically zero! *(Plus `712:483-487` & `750:592-612` divide reflection Jacobians by `sqrt(BB2)**1.5` instead of `BB2**1.5`, and `750:575` omits `0.5` in 1T `Qjac(var_rho, var_T)`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_008`).

---

## 3. Fix Proposals

1. Fix `2.0*Up*Up0**2/R` $\to$ `2.0*Up*Up0/R`, `JZ0_AR__p = AR_RZ + AR_Z/R`, `eta_ARAZ_const` in `Qvec_k`/`Qjac_k/kn`, `+` in `Qjac_n(AR,rho)`, and `+ rho*VdiaGradVstar__k` in `Qjac_k(rho,rho)` across `710/711/712/750`.
2. In `mod_boundary_conditions.f90`: drop extra `R` in `bn`, set `cs_direction = 1.d0` before `beta` (or rescale `beta`/`beta_*`), set `Hfact_b = factor_b`, fix `Bp_AZc = +AZ_R_AZc`, use a separate `index_node_hi` at `L980`, and unify element-local derivative scaling.
3. In `mod_boundary_matrix_open.f90`: separate tangential (`bf_t = 0`) and normal (`bf = bf_s = bf_p = 0`, `bf_t = ±3*d_perp*H1*HZ`) column assembly across all 4 vertex DOFs.
