# VAC-008: `mod_plasma_response.f90` `pf_coils` Array-Conformability Crash & Missing `n_turns`, Hardcoded `values(:,:,3)` Reading `var_AZ` as $j_\phi$ in Full-MHD (`710`–`750`), Integer JET `alpha` Truncation (`-6.2%`), & `Greens_functions` `0/0 = NaN`

| Field | Value |
|---|---|
| **Bug ID** | `VAC-008` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Hardcoded `values(in, j, 3)` Integrates Magnetic Potential `var_AZ = 3` as Toroidal Current $j_\phi$ Across All Full-MHD Models [`710`–`750`, `exit = 0`] & Crashes OOB in `model001`; `find_Icoils_JET` Crashes on Non-Conformable `(20)` vs `(100)` Array Product & Drops `n_turns`; `integer :: alpha` Truncates JET Matrix Entries [`15.99 -> 15`, `-6.19%`]; & `Greens_functions` Evaluates `0/0 = NaN` at Self-Points and $R = 0$)** |
| **Category** | Vacuum / Biot–Savart Plasma Response & PF-Coil Fitting (`models/mod_plasma_response.f90`) |
| **Affected File(s)** | [models/mod_plasma_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L43), [L80-L95](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L80-L95), [L172](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L172), [L287-L305](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L287-L305), [L341](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L341), [L399](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L399), [L714](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L714), [L910](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L910), [L952](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L952), [L1039-L1057](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L1039-L1057), [L1199](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L1199), [L1263](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L1263), [L1320-L1330](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L1320-L1330), [L1383](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L1383), [L1401-L1408](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L1401-L1408) |
| **Affected Subsystem** | `models/mod_plasma_response.f90` (invoked by `vacuum/mod_vacuum_fields.f90` [`total_wall_forces`, `mag_field_including_vacuum`], `models/equilibrium.f90`, `jorek2_fields_xyz`, `jorek2_psi_at_RZ`, `jorek2_find_Icoils`, `jorek2_IDS`) |
| **Trigger Conditions** | **Bug 1:** Calling `plasma_fields_at_xyz`, `psi_at_RZ`, or `total_wall_forces` / `mag_field_including_vacuum` on any Full-MHD (`model710`–`750`) or `model001` run; **Bug 2:** Calling `find_Icoils_JET` (`jorek2_find_Icoils`); **Bug 3:** Querying `Greens_functions` at $(R,Z) = (R',Z')$ or $R = 0$; **Bug 4:** Multi-thread OpenMP calls to `plasma_fields_at_xyz` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(distinct from [VAC-003](VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) `jz = 0` / `n_period`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Hardcoded Variable Index `3` Integrates `var_AZ` as Toroidal Current Density $j_\phi$ in Full-MHD (`L341, L1383`)

Both `plasma_fields_at_xyz` ([models/mod_plasma_response.f90:L341](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L341)) and `psi_plasma_at_RZ` ([L1383](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_response.f90#L1383)) hardcode variable slot `3` for toroidal plasma current $j_\phi = -R j_{\text{JU}}$:
```fortran
call interp_1var(nodes, 3, H, jz0)
```
In all four Full-MHD models (`model710`, `711`, `712`, `750`), `var_zj = 0` and **slot `3` is `var_AZ = 3` (the vertical component $A_Z$ of the magnetic vector potential!)**, while actual toroidal current density must be evaluated from $(\nabla \times \mathbf{B})_\phi = \partial_Z B_R - \partial_R B_Z$. Consequently, `total_wall_forces`, `mag_field_including_vacuum` (IMAS vacuum extension), `jorek2_fields_xyz`, and `jorek2_psi_at_RZ` silently Biot–Savart integrate $A_Z$ as $j_\phi$ (`exit = 0`, 100% unphysical vacuum $\mathbf{B}$, $\psi$, and 3D electromagnetic wall forces!). In 2-variable `model001`, slot `3 > n_var = 2` reads out-of-bounds.

### 1.2 `find_Icoils_JET` Non-Conformable `(20)` vs `(100)` Array Crash, Missing `n_turns`, & `integer :: alpha` Truncation (`L714, L910, L952, L1199, L1263`)

1. **Conformability Crash & Missing `n_turns` (`L1263`):** `find_Icoils_JET` evaluates
   ```fortran
   sum(coeff(i, 1:numb_coils) * pf_coils(:)%current)
   ```
   where `numb_coils = 20` (for JET PF circuits), whereas `pf_coils` is declared with fixed size `100` (`phys_module`)! Multiplying a length-20 slice by a length-100 array violates ISO Fortran conformability (crashing immediately under `-fcheck=bounds` or reading `pf_coils(1:20)` without `pf_coils(1:numb_coils)%n_turns`, underestimating multi-turn coil flux by `n_turns`!).
2. **`integer, allocatable :: alpha(:,:)` Truncates Floating-Point JET Circuit Couplings (`L714, L910, L952, L1199`):** `alpha` is declared `integer` instead of `real*8`, silently truncating fractional JET circuit-turn ratios assigned into `alpha` — e.g. `15.99d0` is truncated to `15` (**`-6.19%` turn-ratio error** on JET P1/FX circuits!).

### 1.3 `Greens_functions` `0/0 = NaN` at Self-Points & $R = 0$, Plus OpenMP `make_deep_copy_node` Heap Leak (`L43, L80-L95, L287-L305, L399, L1320-L1330`)

- **Singular Elliptic-Integral `0/0 = NaN` (`L80-L95`):** `Greens_functions(R, Z, Rp, Zp, ...)` computes `k2 = 4*R*Rp / ((R + Rp)**2 + (Z - Zp)**2)`. At $(R, Z) = (R', Z')$ (`k2 = 1.0d0`), the complete elliptic integral approximation $K(k^2) \sim -\frac{1}{2}\ln(1 - k^2) = +\infty$ and $(1 - k^2)^{-1}$ divide by `1.0d0 - k2 == 0.0d0` (`Inf` / `0/0 = NaN`); at $R = 0$ (`k2 = 0`), `/ R` divides by `0.0d0` (`SIGFPE` / `NaN`).
- **Per-Call OpenMP Heap Leak (`L287-L305, L399, L1039-L1057`):** Inside `!$omp parallel do`, `plasma_fields_at_xyz` calls `make_deep_copy_node(node_list%node(inode), nodes(j))` on **every element** `i = 1, n_elements` without ever calling `dealloc_node(nodes(j))`, leaking `4 * n_elements` deep-copied node allocations on every call!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_vac_008`).

---

## 3. Fix Proposals

1. In `plasma_fields_at_xyz` and `psi_plasma_at_RZ`, check `var_zj > 0` before calling `interp_1var(nodes, var_zj, H, jz0)`; for Full-MHD (`var_zj == 0`), compute $j_\phi$ from $\partial_Z B_R - \partial_R B_Z$ via `mod_Calculate_B` / vector-potential derivatives.
2. In `find_Icoils_JET`, change `integer, allocatable :: alpha(:,:)` to `real*8, allocatable :: alpha(:,:)` and slice `pf_coils(1:numb_coils)%current * pf_coils(1:numb_coils)%n_turns`.
3. Guard `1.d0 - k2 < 1.d-14` and `R < 1.d-14` in `Greens_functions`, and call `dealloc_node(nodes(1:4))` at the end of the `!$omp parallel` region in `plasma_fields_at_xyz`.
