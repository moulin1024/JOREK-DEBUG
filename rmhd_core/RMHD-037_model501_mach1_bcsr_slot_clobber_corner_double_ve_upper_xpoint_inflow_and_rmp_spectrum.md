# RMHD-037: `model501/mod_boundary_conditions.f90` `ilarge_vn` BCSR `(7,8)` vs COO `(8,8)` Clobber, Corner `9/19` Double-$\delta\mathbf{v}_E$, `UPPER_XPOINT` `t`-Target Inflow Reversal, & Multi-Harmonic RMP Drop

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-037` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Live `jorek_model501` Reproduced `exit = 0`: `ilarge_vn` Writes `+zbig` Into BCSR Slot `(row = var_Vpar[7], col = var_rhoimp[8])` While Rewriting COO `(irn, jcn)` to `(8, 8)`, Desynchronizing `bcsr_matv` From MUMPS/CSR; Corner `9/19` Leaves Both `s`- and `t`-Target $E\times B$ Penalties Active; `t`-Targets Flip `UPPER_XPOINT` Bohm Outflow Into Supersonic Inflow; & Multi-Harmonic RMP Leaves Boundary $\psi$ Unconstrained)** |
| **Category** | Reduced-MHD Impurity Boundary Conditions & BCSR/COO Matrix Assembly (`models/model501/mod_boundary_conditions.f90`, `numerics/mod_matv.f90`, `matrix/convert2csr.cpp`) |
| **Affected File(s)** | [models/model501/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L70), [L87-L116](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L87-L116), [L155-L161](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L155-L161), [L177-L191](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L177-L191), [L333-L361](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L333-L361), [L393-L418](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L393-L418), [L470-L474](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L470-L474), [L547-L609](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L547-L609), [L662-L673](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L662-L673), [L794-L804](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L794-L804); [numerics/mod_matv.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/numerics/mod_matv.f90#L57-L64); [matrix/convert2csr.cpp](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/convert2csr.cpp#L88-L94) |
| **Affected Models** | `model501` (1T reduced MHD with non-coronal/coronal fluid impurities, e.g., `reg_tests/testcases/SPI_501`) |
| **Trigger Conditions** | **Live Default** on any `model501` run with open-field-line Mach-1 target boundaries (`no_mach1_bc = .false.` default); corner nodes `boundary == 3, 9, 19`; `UPPER_XPOINT` / `DOUBLE_NULL` `t`-targets (`boundary == 5, 15`); `RMP_on = .true.` with `Number_RMP_harmonics > 1` or non-$n=1$ RMP; `-DINTSIZE64` |
| **Git Provenance** | [`80cbff1ccf`](https://github.com/iterorganization/JOREK/commit/80cbff1ccf460e3a65b6725a259cdd82a7e3d117) (2019-05-10; refactored in [`e3522420a0`](https://github.com/iterorganization/JOREK/commit/e3522420a02a6447dd8aca8de6b6884ff11f1dcc), 2022-10-20), confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [RMHD-015](RMHD-015_open_bc_and_mach1_bugs_model500_501_502_307_333.md), which covers only `(GAMMA*T0)**(3/2)` at `L452, L639` and `mod_boundary_matrix_open.f90`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `ilarge_vn` Overwrites BCSR Slot `(row = var_Vpar[7], col = var_rhoimp[8])` With `+zbig` While Rewriting COO `(irn, jcn)` to `(8, 8)` (`L393-L394, L409-L411`)

Inside the `s`-target Mach-1 block (`k == 7`, `kv = 7`, `kn = 8`) of [models/model501/mod_boundary_conditions.f90:L393-L411](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_boundary_conditions.f90#L393-L411):
```fortran
ilarge_vn = ijA_position - 1 + ((kv-1)*n_tor_local + in-a_mat%i_tor_min) * n_var*n_tor_local + &
  (kn-1)*n_tor_local + in - a_mat%i_tor_min + 1
...
a_mat%irn(ilarge_vn) = n_tor_local * n_var * (index_node-1) + (kn-1)*n_tor_local + in - a_mat%i_tor_min + 1
a_mat%jcn(ilarge_vn) = n_tor_local * n_var * (index_node-1) + (kn-1)*n_tor_local + in - a_mat%i_tor_min + 1
a_mat%val(ilarge_vn) = zbig
```
`ilarge_vn` points to the dense $(n_{\text{var}} n_{\text{tor}}) \times (n_{\text{var}} n_{\text{tor}})$ BCSR block position for **row `kv = 7` (`var_Vpar`), column `kn = 8` (`var_rhoimp`)**, yet writes `a_mat%val(ilarge_vn) = zbig` (`10^{12}`) while mutating `a_mat%irn` and `a_mat%jcn` at that slot to **row `8`, column `8`** (which was already populated with `zbig` during the `k = 8` pass at `L276-L282`!):
1. **GMRES `bcsr_matv` vs MUMPS Preconditioner Split (Live `jorek_model501` Verified):** [numerics/mod_matv.f90:L57-L64](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/numerics/mod_matv.f90#L57-L64) multiplies each dense BCSR block via `dgemv('T', blocksize, blocksize, ..., a_mat%val(iA_start + 1), ...)` using **positional block offsets** (ignoring interior `irn`/`jcn`). Hence `bcsr_matv` evaluates the spurious row-7 coupling
   $$z_{\text{big}}\,\delta V_\parallel + z_{\text{big}}\,\delta\rho_{\text{imp}} + \dots = \text{RHS}_7, \qquad z_{\text{big}}\,\delta\rho_{\text{imp}} = R_8 \implies \delta V_\parallel^{\text{GMRES}} \text{ is shifted by } -\delta\rho_{\text{imp}} = -R_8 / z_{\text{big}},$$
   whereas MUMPS sums duplicate COO triplets `(8, 8)` to $2\,z_{\text{big}}$ (`delta_rhoimp = R_8 / (2*zbig)`) with **zero** at `(7, 8)`! In our live `jorek_model501` reproduction (`n_tor = 1`, double-precision MUMPS preconditioner `gmres_4 = 0.d0`), this operator mismatch inflated the Step-1 initial preconditioned residual by **`4.14×`** (`5.612e11` vs `1.356e11`) and caused GMRES to stall at 200 iterations instead of converging in 1 step (`exit = 0`).
2. **Non-MKL CSR Row-Pointer Desynchronization (`matrix/convert2csr.cpp:88-94`):** Non-MKL `coo2csr` builds `rptr` from `irn` counts (shifting one nonzero from row `7` to row `8`, creating a duplicate column `8` in row `8` for PaStiX/STRUMPACK).
3. **`-DINTSIZE64` ABI Mismatch (`L70`):** `integer :: ijA_position, ijA_position2` is 32-bit `integer` instead of `integer(int_matrix)`, breaking compilation or truncating `nnz > 2^{31}-1` offsets in `locate_irn_jcn`.

### 1.2 Corner Nodes `boundary == 9, 19` (& `boundary == 3`) Execute Sequential Conflicting Target/Wall Blocks (`L179-L181, L472-L473, L664`)

- **Target–Target Corners (`boundary == 9, 19`):** Both the `s`-target block (`L179-L180`) and the `t`-target block (`L472-L473`) include `boundary == 9` and `19`. The `s`-target block writes `ilarge_vus = -zbig * R^2 / ps0_s` into off-diagonal block `(index(1), index(2))`; the `t`-target block then writes `ilarge_vut = -zbig * R^2 / ps0_t` into `(index(1), index(3))` and overwrites `RHS_loc(index(1), var_Vpar)` with only `U0_t / ps0_t` — leaving **both** $-z_{\text{big}} R^2 (\delta u_s/\psi_{0,s} + \delta u_t/\psi_{0,t})$ active in row `var_Vpar` (double-counting normal $\delta\mathbf{v}_{E\times B}$ or dividing by $\psi_{0,t} \approx 0$ along a flux-aligned edge).
- **Target–Wall Corner (`boundary == 3`):** `boundary == 3` enters both `L181` (`s`-target Mach-1, writing `10^{12}` off-diagonal `(var_Vpar, var_T)` and `(var_Vpar, var_u_s)` plus non-zero Mach-1 `RHS_loc`) and `L664` (closed flux-surface wall, overwriting only the diagonal `(var_Vpar, var_Vpar) = zbig` without clearing the Mach-1 off-diagonals or `RHS_loc`).

### 1.3 `t`-Target (`boundary == 5, 15, 9, 19`) Omits `UPPER_XPOINT` & `DOUBLE_NULL` `direction` Flips + Backwards `min/max` Clamp & `0/0` (`L333-L353, L547-L560`)

In the `s`-target block (`L347-L353`), `direction` is negated for `xcase2 == UPPER_XPOINT` and overridden for upper `DOUBLE_NULL` targets. The `t`-target block (`L547-L560`) **omits those lines completely**, setting $V_\parallel = -c_s / B_{\text{tot}}$ (**supersonic Mach-1 Bohm inflow from the divertor plate into the SOL**, `200%` sign reversal, `exit = 0`) on every `UPPER_XPOINT` and upper `DOUBLE_NULL` `t`-target! In addition, both blocks clamp `R_inside = min(max(R_inside, R_xpoint(1)), R_axis)` and `Z_inside = min(max(Z_inside, Z_xpoint(1)), Z_axis)` assuming `R_xpoint(1) <= R_axis` and `Z_xpoint(1) <= Z_axis` (backwards whenever `Z_xpoint(1) > Z_axis` in `UPPER_XPOINT` or `R_xpoint(1) > R_axis`), and evaluate `alpha = (Z_axis - Z_xpoint(1))/(R_axis - R_xpoint(1))` and `direction / abs(direction)` without guarding `R_axis == R_xpoint(1)` or `direction == 0` (`0/0 = NaN`).

### 1.4 Multi-Harmonic / Non-Contiguous RMP Leaves Boundary $\psi$ Unconstrained (`L88-L116, L155-L161, L191, L672, L803`)

`L156-L157` sets `apply_psi_BC = .false.` for every harmonic $i_n \in [\text{RMP\_har\_cos\_spectrum}(1), \text{RMP\_har\_sin\_spectrum}(N_{\text{RMP}})]$, yet `L88-L95, L191, L672, L803` only allocate `1:N_bnd` and apply inhomogeneous RMP BCs to the single scalar pair `(RMP_har_cos, RMP_har_sin)` (default `2, 3`). Whenever `Number_RMP_harmonics > 1` (or `RMP_har_cos_spectrum(1)` differs from `RMP_har_cos`), all other harmonics in the spectrum receive **neither RMP BCs nor homogeneous Dirichlet BCs** (`exit = 0`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_037`).

---

## 3. Fix Proposals

1. Declare `integer(int_matrix) :: ijA_position, ijA_position2` at `L70` and **delete `ilarge_vn` (`L393-L394, L409-L411`)** completely.
2. Refactor `models/model501/mod_boundary_conditions.f90` to iterate over boundary element edges (like `models/model303/mod_boundary_conditions.f90`) — or exclude `boundary == 3` from `L181` and `boundary == 9, 19` from the second Mach-1 block (`L517`) so each corner `var_Vpar` equation is constrained once along the edge with $|\psi_{0,b}| > 0$.
3. Replace the `R_inside`/`Z_inside` heuristic in both target blocks with the element-interior outward normal $\mathbf{n}$ (`sign(1.d0, dot_product([ps0_y, -ps0_x], normal))`), or add the `UPPER_XPOINT`/`DOUBLE_NULL` `direction` flips to `L560` and clamp with `min(a,b)` / `max(a,b)`.
4. Loop `n_rmp_harm = 1, Number_RMP_harmonics` over `RMP_har_cos_spectrum(n_rmp_harm)` / `RMP_har_sin_spectrum(n_rmp_harm)` with block offset `N_rmp_har_block_size*(n_rmp_harm-1)`, and set `apply_psi_BC = .true.` for all non-RMP harmonics `in >= 2`.
