# STEL-007: Flagship Stellarator `model183` Default CN `(-1)^n` DAE Instability (`theta` on Algebraic `var_zj`/`var_w`), Clamped Mach-1 `v_par` Slope, & Live `int3d_new` 2T `T0` `SIGFPE` + `15×` `R_c` Sign Inversion

| Field | Value |
|---|---|
| **Bug ID** | `STEL-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. `model183` is flagship, and while none of the three defects silently corrupts the evolved PDE at `T0` level, **Bug 3** directly hits flagship per-step live diagnostics (`write_live_data` / `int3d_new`) and triggers a `DEBUG=1` `SIGFPE` trap — both explicitly graded **`T1`** by the rubric: the unassigned 2T `T0` (`SIGFPE` in `DEBUG=1`) and `var_T = 0` read at `L1823` (`d4a777c88`, 2020-04-19) silently zero/corrupt sheath heat-flux energy balances in 2T `model600` (`p vn = 0.0 W`) and 2T `model183`, while the harmonic-1 `R_c` sum (`736a7d5e0`, 2022-10-10) scales `R_c` by $(n_{\text{coord\_tor}}+1)/2$ (`15×` at `n_coord_tor = 29`) and inverts `sign_out` on ~50% of the stellarator boundary. Bug 1 (`theta` on algebraic `zj`/`w` rows, `7af8a9fde`, 2020-12-11) makes a constraint residual alternate sign ($e^{n+1} = -e^n + 2\epsilon_n$) without exponential growth (`T3` on its own), and Bug 2 (type-2/3 `index(3)` tangential slope clamp on Mach-1 `Vpar`, `1686922f8`/`eec4ed5a6`, June 2026) is an $O(h)$ boundary interpolation error (`T2` on its own). |
| **Category** | Flagship Stellarator `model183` Time-Stepping, Mach-1 BC, & Live 3D Integrals (`models/model183/`, `diagnostics/mod_integrals3D.f90`) |
| **Affected File(s)** | [models/model183/mod_equations.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_equations.f90#L332-L345); [models/model183/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L381), [L472-L473](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L472-L473); [models/model183/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L129-L185); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L886-L888); [diagnostics/mod_integrals3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L495), [L752-L760](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L752-L760), [L1334](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1334), [L1595](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1595), [L1659](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1659), [L1729](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1729), [L1767-L1780](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1767-L1780), [L1823](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1823) |
| **Affected Models** | **Flagship Stellarator `model183`** (strictly distinct from `STEL-001`–`STEL-006` and `FEM-001`) |
| **Trigger Conditions** | **Bug 1:** **DEFAULT** Crank–Nicolson (`theta = 0.5`) in `model183` (incl. `w7a_ballooning_183`, `w7a_ballooning_2T_183`). **Bug 2:** Every flagship `model183` divertor/sheath-BC run (`bcs(2)%mach1 = .t.`). **Bug 3:** Every live `model183` run with `use_domm = .false.` or `use_ext_field = .true.` (incl. `w7a_interchange_2T_vpar_183`) |
| **Git Provenance** | Bug 1: [`7af8a9fde`](https://github.com/iterorganization/JOREK/commit/7af8a9fde89592156d7a18dae4ca667831a4390f) (2020-12-11). Bug 2: [`1686922f8`](https://github.com/iterorganization/JOREK/commit/1686922f8b0e5c7b64305683253609b4be643524) / [`eec4ed5a6`](https://github.com/iterorganization/JOREK/commit/eec4ed5a6c2374b24f58dfdf1a7a47209917ae74) (2026-06). Bug 3: [`d4a777c88`](https://github.com/iterorganization/JOREK/commit/d4a777c88b7e9820206e8609c353cfe6d1de3220) (2020-04-19) & [`736a7d5e0`](https://github.com/iterorganization/JOREK/commit/736a7d5e0ad234237a4fde92be22b000c7dc406e) (2022-10-10). |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 DEFAULT Crank–Nicolson Undamped `(-1)^n` DAE Instability (`model183/mod_equations.f90:L332-L345`, `mod_boundary_matrix_open.f90:L381, L472-L473`)
```fortran
! models/model183/mod_equations.f90:332-345 (compiled into amat_automatic.h)
rhs_semianalytic(var_zj) = -Bv2*inprod(v,Psi0) - v*Bv2*zj0
amat_semianalytic(var_zj, var_Psi) = theta*Bv2*inprod(v,Psi)   ! BUG: spurious theta!
amat_semianalytic(var_zj,  var_zj) = theta*v*Bv2*zj            ! BUG: spurious theta!
rhs_semianalytic(var_w)  = -inprod(v,Phi0) - v*w0
amat_semianalytic(var_w, var_Phi)  = theta*inprod(v,Phi)       ! BUG: spurious theta!
amat_semianalytic(var_w,   var_w)  = theta*v*w                 ! BUG: spurious theta!
```
Both `var_zj` and `var_w` are pure index-1 algebraic constraints $R^n = L u^n + M y^n = 0$ with **no** $\partial/\partial t$. Multiplying the LHS by `theta` solves $\theta(L\delta u^n + M\delta y^n) = -R^n + \epsilon_n$, yielding:
$$R^{n+1} = \left(1 - \frac{1}{\theta}\right) R^n + \frac{1}{\theta}\epsilon_n.$$
On JOREK's **DEFAULT** `Crank-Nicolson` (`theta = 0.5`), $1 - 1/\theta = \mathbf{-1}$:
$$R^{n+1} = -R^n + 2\epsilon_n.$$
Every initial mismatch ($e_j^0 \neq 0$) **overshoots by $2\times$** and oscillates forever as $(-1)^n e_j^0$, every GMRES residual $\epsilon_n$ is doubled and reflected undamped, and nonlinear Ohmic heating $\eta B_v^2(j^n)^2$ acquires a permanent positive bias $+\eta B_v^2(e_j^0)^2 > 0$! Zero other JOREK models multiply `var_zj`/`var_w` LHS by `theta`. *(Also `mod_boundary_matrix_open.f90:L472-L473` multiplies the algebraic `var_zj` open-BC Jacobian by `theta` while `L381` omits `theta` on the RHS.)*

### 1.2 Mach-1 Sheath BC Permanently Clamps Poloidal Tangential `v_par` Slope to Zero (`model183/mod_boundary_conditions.f90:L129-L185`)
When `bcs(2)%mach1 = .true.`, `L130-L149` drive nodal `index(1)` to the spatially varying 3D target $v_{\parallel,\text{tgt}}(\theta,\phi)$ (reversing sign across tangency lines), while `L172-L185` apply homogeneous `zbig * delta(index(3)) = 0` to `var_Vpar` without skipping `mach1`! Starting from $v_\parallel = 0$, `values(:, 3, var_Vpar)` is frozen at `0.0` forever — forcing staircase Hermite segments ($100\%$ nodal slope error, $+50\%$ midpoint overshoot, $O(1/h)$ curvature jumps at every wall node).

### 1.3 LIVE Per-Timestep `int3d_new`: Uninitialized OpenMP-Private `T0` (`SIGFPE`) & `15×` `R_c` Boundary Flux Sign Inversion (`jorek2_main.f90:L886-L888`, `diagnostics/mod_integrals3D.f90:L495, L752-L760, L1334, L1595, L1659, L1729, L1767-L1780, L1823`)
Executed **every timestep** in live `use_domm=.false.` / `use_ext_field=.true.` `model183` runs:
1. Under `WITH_TiTe` (e.g. `w7a_interchange_2T_vpar_183` AND flagship 2T `model600`), OpenMP-private `T0` (`L495`) is **never assigned** (`L752-L760` assign `Ti0, Te0`) yet unconditionally read in `VB_tot`/`VB_int`/`VB_ext` (`L1334, L1595, L1659`) $\implies$ immediate `DEBUG=1` `SIGFPE` crash on step 1 and corrupted `beta`! In the boundary loop (`L1823`), `eq_g_1D(mp, var_T, ms)` reads `var_T = 0`, zeroing `flux_Pvn_t` & `sheath_heatflux`.
   - **Live `DEBUG=1` + MUMPS Verification on Flagship 2T `model600` (both `n_order = 3` and quintic `n_order = 5`):** Across all timesteps in `macroscopic_vars.dat`, with active sheath outflow (`Vpar-flux = 3.29e22 particles/s`, `kinpar-flux = 68.4 kW`, `qn-par = 62.9 kW`), `"p vn"` (`sheath_heatflux`) is identically **`0.000000000E+00 W`**, driving a live energy-balance discrepancy (`-dEtotdt = -9.71 MW` vs `sum = -27.4 MW`).
2. `L1773-L1774` compute `R_c` and `Z_c` with hardcoded harmonic `1` (`node_k%x(1,j,1:2)`) inside `do in = 1, n_coord_tor`, scaling `R_c` by $(n_{\text{coord\_tor}}+1)/2 = \mathbf{15\times}$ (`~150 m` for `n_coord_tor = 29`!) so `vec_inside` points almost purely in $+R$ and **inverts `sign_out` across ~50% of the stellarator boundary**, corrupting all live boundary energy/particle fluxes! *(Also `L1729` uses `r_tor_eq(k_dof)` instead of `r_tor_eq(k_dir)`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_007`).

---

## 3. Fix Proposals

1. Remove `theta*` from `amat_semianalytic(var_zj, var_Psi/var_zj)` and `amat_semianalytic(var_w, var_Phi/var_w)` in `models/model183/mod_equations.f90:334-343` (and regenerate `amat_automatic.h`), and remove `theta*` from the algebraic `var_zj` open-BC Jacobian at `mod_boundary_matrix_open.f90:472-473`.
2. Skip `index(3)` clamping for `var_Vpar` when `bcs(ibnd)%mach1` is `.true.` in `models/model183/mod_boundary_conditions.f90:172-185` (or enforce the tangential derivative of $v_{\parallel,\text{tgt}}$).
3. In `diagnostics/mod_integrals3D.f90`: set `T0 = Ti0 + Te0` under `#ifdef WITH_TiTe` at `L758` and `L1823`; replace `node_k%x(1,j,1:2)` with `node_k%x(in,j,1:2)` at `L1773-L1774`; replace `r_tor_eq(k_dof)` with `r_tor_eq(k_dir)` at `L1729`.
