# CORE-009: `equil_info.f90` MPI Rank Split on `ES%LCFS_is_lost` + Guaranteed `-Inf` (`SIGFPE`) in `LCFS_shape_parameters`, Full-MHD `psi_axis_init = 0` Divide-by-Zero, & `find_xpoint` OOB Segfault

| Field | Value |
|---|---|
| **Bug ID** | `CORE-009` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` MPI-Rank-Split Physics & Guaranteed `-Inf`/`SIGFPE` on VDE Restarts, Full-MHD `0/0` Crash, & `find_xpoint` Uninitialized OOB Segfault)** |
| **Category** | Equilibrium State Tracking (`models/equil_info.f90`, `jorek2_main.f90`, `communication/mod_import_restart.f90`) |
| **Affected File(s)** | [models/equil_info.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L177), [L364-L377](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L364-L377), [L576-L618](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L576-L618), [L675-L681](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L675-L681), [L1000-L1003](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L1000-L1003), [L1193-L1253](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L1193-L1253), [L1280-L1308](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L1280-L1308); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L545-L582), [L702](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L702), [L815-L827](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L815-L827); [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L277-L311) |
| **Affected Models** | **All JOREK models** (Bugs 1 & 3); **All Full-MHD models** `model710/711/712/750` (Bug 2) |
| **Trigger Conditions** | **Live Default** on multi-rank HDF5 restarts after VDE axis-wall approach (Bug 1) and X-point loss (Bug 3); **Live Opt-In** in Full-MHD under `bench_without_plot = .true.` (`nstep >= 2`) or binary restart (Bug 2) |
| **Git Provenance** | Equilibrium state & VDE LCFS tracking in `models/equil_info.f90` ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Execution Proofs

### 1.1 `LIVE DEFAULT` MPI Rank Split on `ES%LCFS_is_lost` & Guaranteed `-Inf`/`SIGFPE` ([equil_info.f90:L177, L377, L1000-L1003, L1193-L1253, L1280-L1308](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L1280-L1308))
1. **MPI-rank-divergent physics:** `R_axis_t` and `Z_axis_t` are allocated **only on `my_id == 0`** (`live_data.f90:64`, `mod_import_restart.f90:1604`). After `broadcast_equil_state` (`jorek2_main.f90:545`), `jorek2_main.f90:582` and every step at `L702` call `update_equil_state` on **all ranks without a subsequent broadcast**. On rank 0, `allocated(R_axis_t)` is `.true.` $\implies$ `ES%LCFS_is_lost = .true.` $\implies$ `get_psi_n` returns `1.01d0` (SOL) on all rank-0 elements. On every worker rank `my_id > 0`, `allocated(R_axis_t)` is `.false.` $\implies$ `is_LCFS_lost` returns `.false.`, **overwriting** the broadcast `.true.` so worker ranks evaluate physical $\psi_N \in [0, 1]$ — creating discontinuous, MPI-partition-dependent diffusivities (`D_perp`, `ZK_perp`) and sources across rank boundaries!
2. **Guaranteed `-Inf` / `SIGFPE` + uninitialized reads in `LCFS_shape_parameters` (`L1193-1253`):** Whenever `ES%LCFS_is_lost = .true.`, `L1225` (`if (get_psi_n(...) > 1.d0) cycle`) skips **every** quadrature point. The loop exits with `Rmax = -1.d99`, `Rmin = +1.d99`, and uninitialized `R_Zmax, R_Zmin`, immediately computing:
   $$\texttt{LCFS\_Rgeo} = \frac{-10^{99} + 10^{99}}{2} = \mathbf{0.0}, \quad \texttt{LCFS\_a} = -10^{99}, \quad \texttt{LCFS\_epsilon} = \frac{-10^{99}}{0.0} = \mathbf{-\infty}$$
   (guaranteed `SIGFPE` under `DEBUG=1` and `-Inf`/`NaN` in live data!).
3. **Blind to the current run:** `L1282, L1295` only inspect `1..index_start`, never checking `index_start+1..index_now` or current `(ES%R_axis, ES%Z_axis)`.

### 1.2 Full-MHD Division-by-Zero (`0/0 = NaN`) in `ES%psi_axis_init` / `ES%psi_bnd_init` ([equil_info.f90:L364-L374](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L364-L374))
All 4 Full-MHD models (`model710/711/712/750`) divide by `(ES%psi_bnd_init - ES%psi_axis_init)` (e.g., `model750:1619,1622`). Under either:
- **`bench_without_plot = .true.` (step 2):** `jorek2_main.f90:815` skips populating `psi_axis_t(1)`/`psi_bnd_t(1)`; at `index_now = 2`, `equil_info.f90:365` overwrites `ES%psi_axis_init`/`ES%psi_bnd_init` on rank 0 with uninitialized memory (`0.d0` or `sNaN`) $\to$ **immediate divide-by-zero on rank 0** while worker ranks retain initial values!
- **Binary restart (`rst_hdf5 = 0`, step 1):** `import_binary_restart` (`mod_import_restart.f90:277-311`) zeros `psi_axis_t = psi_bnd_t = 0.d0`, so rank 0 immediately divides by `0.d0 - 0.d0 = 0.d0` on step 1 while worker ranks use `ES%psi_axis(t_restart)`!

### 1.3 `find_xpoint` Uninitialized `i_elm_xp_init` OOB Segfault & False `ifail = 0` ([equil_info.f90:L576-L618, L675-L681](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L576-L618))
When an X-point vanishes and every candidate element converges within `r_margin` of the magnetic axis, `L604` clears `include_pt_lw` without ever executing `L611-615`, exiting with uninitialized `i_elm_xp_init` (OOB segfault at `L681`) and returning stale `ifail = 0` from the last `mnewtax` call so callers (`equilibrium.f90:403-404`) accept bogus `psi_xpoint`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_009`).

---

## 3. Fix Proposals

1. Broadcast `ES%LCFS_is_lost` from rank 0 (after also checking current `(ES%R_axis, ES%Z_axis)` and `1..index_now`), guard `LCFS_shape_parameters` with `if (.not. ES%LCFS_is_lost)` and `if (Rmax > Rmin)`, and initialize `R_Zmax = 0.d0; R_Zmin = 0.d0`.
2. Guard `equil_info.f90:365` with `allocated(psi_axis_t) .and. abs(psi_bnd_t(1) - psi_axis_t(1)) > 1.d-12`, record `psi_axis_t(1)/psi_bnd_t(1)` even when `bench_without_plot = .true.`, and broadcast `ES%psi_*_init`.
3. Initialize `i_elm_xp_init = 1; s_xp_init = 0.d0; t_xp_init = 0.d0` before the `find_xpoint` search loops and set `ifail` explicitly from `found_lower`/`found_upper`.
