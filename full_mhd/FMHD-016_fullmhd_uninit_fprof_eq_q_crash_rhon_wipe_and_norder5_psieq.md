# FMHD-016: Universal Full-MHD Uninitialized `Fprof_eq` Read in `equilibrium.f90` (`q ≈ -2e-313` & Live `DEBUG=1` `SIGILL`), `model712`/`750` `var_rhon` Wipe, & `n_order >= 5` `psi_eq = 0`

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-016` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2** *(re-graded from T0 on 2026-12-18)*. None of the three defects changes the time evolution with default settings. Bug 1 reaches only the startup q diagnostic: `q_profile` runs only on the first `equilibrium` call (`nice_q = .true.`, `jorek2_main.f90:421`), the call after `flux_grid` passes `.false.`, the neoclassical part of `equilibrium.f90` (`L703-L740`) builds $T$ and $n$ profiles rather than $q$, and the bootstrap $q$ splines are rebuilt after `initial_conditions` sets `Fprof_eq` (`jorek2_main.f90:709-710`); the `DEBUG=1` `write_ps` crash is loud. Bug 2 silently discards a user-set initial neutral background, but `rhon_0 = rhon_1 = 0` by default. Bug 3 affects only `diagnostics/jorek2vtk.f90:880`, the sole full-MHD reader of `psi_eq`. |
| **Category** | Full-MHD Equilibrium, Safety Factor & Initialization (`models/`, `diagnostics/`, `models/model7{10,11,12,50}/`) |
| **Affected File(s)** | [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L695-L706); [diagnostics/determine_q_profile.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/determine_q_profile.f90#L86-L98); [diagnostics/q_profile.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/q_profile.f90#L30-L42); [models/model750/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initial_conditions.f90#L120-L175); [models/model712/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/initial_conditions.f90#L104-L152); [models/model710/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/initial_conditions.f90#L85-L122); [models/model711/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/initial_conditions.f90#L99-L136) |
| **Affected Models** | **All Full-MHD models** (`model710`, `model711`, `model712`, `model750`) |
| **Trigger Conditions** | **Bug 1:** First `equilibrium(..., .true.)` startup diagnostic (`qprofile.dat` and `write_ps = .true.` `DEBUG=1` `SIGILL`; bootstrap $q$-splines rebuild cleanly after `initial_conditions`). **Bug 2:** `model712`/`model750` (`with_neutrals = .true.`) when user sets non-default `rhon_0`/`rhon_1`/`rhon_file`. **Bug 3:** Full-MHD `n_order >= 5` (`jorek2vtk` `psi_eq` output). |
| **Git Provenance** | Full-MHD equilibrium & initialization pipeline ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Analysis & Live `DEBUG=1` Proofs

### 1.1 `LIVE DEFAULT` Universal Full-MHD Uninitialized `node%Fprof_eq` Read in `equilibrium.f90:700`
At the end of the Grad–Shafranov equilibrium solve, `models/equilibrium.f90:700` unconditionally invokes `q_profile`:
```fortran
! models/equilibrium.f90:700
call q_profile(node_list,element_list,surface_list,psi_axis,psi_bnd,psi_xpoint,Z_xpoint)
```
Inside `q_profile` $\to$ `diagnostics/determine_q_profile.f90:90-96`:
```fortran
#ifdef fullmhd
      call interp(node_list,element_list,i_elm, 710 ,1,ri,si, Fgi, dFgi_dr,dFgi_ds,dFgi_drs,dFgi_drr,dFgi_dss)  ! ivar = 710 for Fprof_eq
#else
      Fgi = F0
#endif
      B_tot2 =  (Fgi / RRgi)**2 + (grad_psi/ RRgi)**2
```
All four Full-MHD `initial_conditions.f90` files carry the comment:
```fortran
! Fprof_eq was aleady initialised in equilibrium.f90.
```
**That comment is false.** `node_list%node(i)%Fprof_eq` is **never assigned anywhere in `models/equilibrium.f90`** — it is only populated later inside `initial_conditions.f90` (after `equilibrium` returns!). Therefore, on **100% of Full-MHD runs**, `determine_q_profile` interpolates uninitialized heap memory for `Fgi`:
- **Live `DEBUG=1` + MUMPS Reproduction (`jorek_model750` on official `reg_tests/testcases/inxflow_750_TiTe_rhon`, `963d5790a`):**
  - `qprofile.dat` is filled with subnormal heap garbage on every single flux surface: `q = -2.01e-313` to `-4.74e-313` (instead of physical $q \sim 1.1\text{--}4.0$).
  - Under default `write_ps = .true.`, `q_profile.f90:36` passes those subnormal `q` values to `plots/ppplib.f:3274` (`ASCL`), immediately crashing the binary with **`SIGILL`** (FPE trap).
  - With `write_ps = .false.`, `qprofile.dat` written during the first `equilibrium(..., .true.)` call is corrupted (`q ≈ 0`, `B_tot2 = B_pol^2` with zero toroidal field); `equilibrium.f90:703-740` builds neoclassical $T$/$n$ profiles without reading `q`, and time-stepping bootstrap $q$-splines are rebuilt at `jorek2_main.f90:709-710` after `initial_conditions` sets `Fprof_eq`.
  *(Distinct from [DIAG-002](../fem_vacuum_and_diagnostics/DIAG-002_live_integrals3d_2t_nperiod_energy_oob_and_fmhd_q.md), which covers missing perturbed $B_\phi$ and the outer `Fgi` overwrite during time stepping.)*

### 1.2 `model712` & `model750` Unconditionally Wipe Just-Initialized `var_rhon` to `0` / `1e-10`
In `models/model750/initial_conditions.f90:120-136` (and identically `models/model712/initial_conditions.f90:104-116`):
```fortran
    if(with_neutrals)then
      node_list%node(i)%values(1,1,var_rhon) = zrn
      node_list%node(i)%values(1,2,var_rhon) = drn_dpsi * node_list%node(i)%values(1,2,var_psi) + drn_dz * node_list%node(i)%x(1,2,2)
      node_list%node(i)%values(1,3,var_rhon) = drn_dpsi * node_list%node(i)%values(1,3,var_psi) + drn_dz * node_list%node(i)%x(1,3,2)
      node_list%node(i)%values(1,4,var_rhon) = ...
    endif
    node_list%node(i)%values(1,:,var_up) = 0.d0
    if(with_neutrals)then
      node_list%node(i)%values(1,:,var_rhon) = 0.d0   ! <-- WIPES L121-128! (1.d-10 in model712)
      node_list%node(i)%values(1,1,var_rhon) = 0.d0
    endif
```
- **Live Verification (`h5dump` on `/tmp/jorek_runtime_tests/dbg_750_vms/jorek000000.h5`):** Every single DOF of `var_rhon` across the entire mesh is identically `0.0` at $t = 0$, completely discarding the user's configured `neutral_density` profile (`rhon_0`, `rhon_1`, `rhon_coef`, `rhon_file`).

### 1.3 All 4 Full-MHD Models (`710`, `711`, `712`, `750`): `n_order >= 5` Leaves `node%psi_eq(:) = 0`
In `models/model710/initial_conditions.f90:90,116`, `model711:104,131`, `model712:120,146`, and `model750:144,170`:
```fortran
if (n_order .le. 3) then
  do i = 1, node_list%n_nodes
    ...
    node_list%node(i)%psi_eq(:) = node_list%node(i)%values(1,:,1)
    ...
  enddo
endif ! if n_order<=3
```
Because `node%psi_eq(:)` is only copied inside `if (n_order .le. 3)`, **every Full-MHD `n_order >= 5` simulation starts with `psi_eq = 0.d0` across the entire mesh** (corrupting `diagnostics/jorek2vtk.f90:880`, the sole Full-MHD reader of `node%psi_eq`). *(Distinct from [FMHD-014](FMHD-014_all_fullmhd_uninit_psi_norm_bootstrap_wipeout_and_model750_norder5_oob.md), which covers the unguarded `Poisson(..., var_Ti/Te/rhon)` OOB crash in `model750`.)*

---

## 2. Minimal Reproduction

1. **Analytical / Unit Check:** Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_016`).
2. **Live `DEBUG=1` JOREK Reproduction:** Build `jorek_model750` (`DEBUG=1`, `USE_MUMPS=1`, `with_TiTe=.true., with_neutrals=.true.`) from `963d5790a` and run `reg_tests/testcases/inxflow_750_TiTe_rhon/input`:
   - With default `write_ps = .true.`: crashes with `SIGILL` inside `q_profile.f90:36` $\to$ `ASCL` on `q = -2.01e-313`.
   - With `write_ps = .false.`: inspect `qprofile.dat` (`q ~ -10^-313`) and `jorek000000.h5` (`var_rhon == 0.0`).

---

## 3. Fix Proposals

1. **Initialize `node%Fprof_eq` inside `models/equilibrium.f90` BEFORE `L700` (`call q_profile`)** (projecting `F_profile` onto `Fprof_eq` under `#ifdef fullmhd`, identically to `initial_conditions.f90`), so `determine_q_profile` reads valid $F_{\text{eq}}(\psi)$ on every Full-MHD equilibrium.
2. **Remove the stray overwrite lines** `models/model750/initial_conditions.f90:133-136` and `models/model712/initial_conditions.f90:113-116` (or gate behind an explicit flag if zero-neutral init is desired), so user-configured neutral density profiles are preserved.
3. **Move `node_list%node(i)%psi_eq(:) = node_list%node(i)%values(1,:,var_A3)` outside `if (n_order .le. 3)`** across all 4 Full-MHD `initial_conditions.f90` files (`710`, `711`, `712`, `750`).
