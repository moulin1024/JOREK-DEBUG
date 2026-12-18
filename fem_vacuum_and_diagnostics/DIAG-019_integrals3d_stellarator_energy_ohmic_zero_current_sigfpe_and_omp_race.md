# DIAG-019: Live `mod_integrals3D.f90` 3D Stellarator Integral Corruptions (`VK_int`/`VK_ext` Energy Non-Additivity, Axisymmetric `BB2`, `200×` Ohmic `J2`), Zero-Current `SIGFPE`, & `JET_MGI` OpenMP Race

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-019` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`LIVE DEFAULT` `mod_integrals3D.f90`: Stellarator `VK_int + VK_ext /= VK_tot`, Axisymmetric `BB2` Corrupting `VP_*`/`mom_par_*`, `~200×` Ohmic `J2` Error Under `USE_EXT_FIELD`, Zero-Net-Current `SIGFPE` Crash on W7-X/Vacuum, & Unsynchronized OpenMP Data Race on `JET_MGI`/`ASDEX_MGI`)** |
| **Category** | Live 3D Macroscopic Diagnostics (`diagnostics/mod_integrals3D.f90`) |
| **Affected File(s)** | [diagnostics/mod_integrals3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L876), [L1327-L1344](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1327-L1344), [L1372-L1380](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1372-L1380), [L1589-L1600](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1589-L1600), [L1653-L1669](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1653-L1669), [L2542-L2552](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L2542-L2552) |
| **Affected Models** | **All models** calling `int3d_new` (specifically stellarator `model180`/`183` for Bugs 1–2, zero-current stellarators/vacuum for Bug 2, and `using_spi` + `JET_MGI`/`ASDEX_MGI` with OpenMP for Bug 3) |
| **Trigger Conditions** | **Live Default** during every `jorek2_main` timestep diagnostic pass (`int3d_new`) |
| **Git Provenance** | Live 3D integral diagnostics (`diagnostics/mod_integrals3D.f90`, [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Analysis & Proofs

### 1.1 Stellarator 3D Metric Errors (`VK_int`/`VK_ext`, `BB2`, and `J2_tot/int/ext`)
*(Distinct from [DIAG-002](DIAG-002_live_integrals3d_2t_nperiod_energy_oob_and_fmhd_q.md) and [STEL-007](../stellarator/STEL-007_model183_cn_dae_theta_instability_mach1_slope_and_live_int3d_bugs.md).)*
1. **`VK_int` & `VK_ext` use axisymmetric $R^2/F_0^2$ instead of 3D stellarator $|\nabla\Phi\times\mathbf{B}_v|^2 / B_v^4$ (`L1592`, `L1656` vs `L1330-1331`):**
   ```fortran
   ! L1330-1331 (VK_tot — CORRECT 3D stellarator perpendicular kinetic energy):
   VK_tot = VK_tot + r0*((dudx**2 + dudy**2 + dudp**2/BigR**2)/Bv2 &
          - (chi(1,0,0)*dudx + chi(0,1,0)*dudy + chi(0,0,1)*dudp/BigR**2)**2/Bv2**2)*xjac*BigR*wst*delta_phi

   ! L1592 (VK_int) & L1656 (VK_ext) — WRONG axisymmetric formula!
   VK_int = VK_int + r0*(dudx**2 + dudy**2)*BigR**2*xjac*BigR*wst*delta_phi/F0**2
   VK_ext = VK_ext + r0*(dudx**2 + dudy**2)*BigR**2*xjac*BigR*wst*delta_phi/F0**2
   ```
   This directly violates additivity **$E_{\text{kin,in}} + E_{\text{kin,ext}} \neq E_{\text{kin,tot}}$** on every 3D stellarator run — dropping both the toroidal electric-field component $(\partial_\phi\Phi/R)^2/B_v^2$ and the 3D field-aligned projection $(\mathbf{B}_v\cdot\nabla\Phi)^2/B_v^4$, while replacing $1/B_v^2$ with $R^2/F_0^2$ (off by **$B_v^2 R^2 / F_0^2$**, which reaches $\sim 200\times$ whenever `USE_EXT_FIELD` uses `F0` as a nominal scaling constant!).
2. **`BB2` uses axisymmetric `(F0**2 + |grad_pol psi|**2)/R**2` (`L876`), corrupting `VP_tot/int/ext` & `local_mom_par_tot/int/ext` (`L1327-1328`, `L1589-1590`, `L1653-1654`):**
   `L876` computes `BB2 = (F0*F0 + dpsidx*dpsidx + dpsidy*dpsidy) / BigR**2` even under `#if STELLARATOR_MODEL`, ignoring the 3D vacuum field $B_v^2$ and $\partial_\phi\psi$ (unlike `VB_tot` and `mag_pres_tot` at `L1334-1337`), systematically corrupting parallel kinetic energy `VP_*` and parallel momentum `local_mom_par_*` across all stellarator runs.
3. **Ohmic heating `J2_tot/int/ext` omits the 3D stellarator factor $B_v^2 R^2 / F_0^2$ (`L1344`, `L1669`):**
   In stellarator `model183` (`j_par = B_v * zj / F0`), Ohmic dissipation density is $\eta j_\parallel^2 = \eta B_v^2 (\texttt{zj}/F_0)^2$, NOT $\eta (\texttt{zj}/R)^2$ (`L1344`, `L1669`). Under `USE_EXT_FIELD` where $F_0$ is not $R B_v$, this produces up to a **$\sim 200\times$ Ohmic dissipation diagnostic error**!

### 1.2 Unguarded Division by `current_in` & `current_tot` (`SIGFPE` / `NaN` on Zero-Net-Current Stellarators & Vacuum Runs, `L2544-L2551`)
```fortran
! diagnostics/mod_integrals3D.f90:2544-2551
 2544: beta_p       = 4.d0 * pressure_in/(R_geo * current_in**2 )     * (GAMMA-1)*fact_mu0
 2546: beta_n       = 100.d0 * beta_t * Bgeo/current_MA * ES%LCFS_a
 2547: li3          = 2.d0 * mag_in /0.5  /( current_in**2 * R_geo ) * fact_mu0
 2548: li3_tot      = 2.d0 * mag_tot/0.5  /(current_tot**2 * R_geo ) * fact_mu0
 2550: R_curr_cent  = sqrt(R2curr / current_tot)
 2551: Z_curr_cent  = Z_curr_cent / current_tot
```
Note that `L2554` guards `if (mag_pressure_out .ne. 0)` just three lines below, yet **none** of `L2544, 2546, 2547, 2548, 2550, 2551` guard `current_in == 0`, `current_tot == 0`, or `R2curr / current_tot < 0`! On **zero-net-current stellarators (W7-X, W7-A)** or currentless vacuum / post-CQ equilibria (`current_tot == 0`, or oscillating sign where `R2curr / current_tot < 0`), `L2544-2551` immediately raises **`SIGFPE` (divide-by-zero / invalid `sqrt`)** under `-ffpe-trap=invalid,zero` or writes `NaN`/`Inf` into `macroscopic_vars.dat`!

### 1.3 OpenMP Data Race on Shared `JET_MGI` / `ASDEX_MGI` (`L1375-L1379`)
Inside the `!$omp parallel ... !$omp do` loop spanning `L445-L1694`:
```fortran
! diagnostics/mod_integrals3D.f90:1375-1379 (inside !$omp do over elements!)
 1375:            if (JET_MGI .or. ASDEX_MGI) then
 1376:               write(*,*) "WARNING: Using SPI, disabling MGI settings"
 1377:               JET_MGI = .false.
 1378:               ASDEX_MGI = .false.
 1379:            end if
```
Multiple OpenMP threads concurrently read and write the shared `phys_module` flags `JET_MGI` and `ASDEX_MGI` with no synchronization, creating a data race and race-dependent MGI suppression across elements processed before vs after the first thread clears the flags.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_019`), which reproduces the stellarator `VK_int + VK_ext /= VK_tot` violation, the $200\times$ Ohmic `J2` discrepancy, and the zero-current / negative-ratio `SIGFPE`/`NaN` at `L2544-2551`.

---

## 3. Fix Proposals

1. Under `#if STELLARATOR_MODEL`, use the exact 3D formula from `L1330-1331` for `VK_int` (`L1592`) and `VK_ext` (`L1656`), define `BB2` consistently with the 3D field magnitude squared (`Bv2 * (1 + |grad psi|^2/F0^2) - (B_v·grad psi)^2/F0^2`), and compute Ohmic `J2_tot/int/ext` with `eta_T_ohm * Bv2 * (ZJ0/F0)**2`.
2. Guard `L2544-2551` with `abs(current_in) > 1.d-30` / `abs(current_tot) > 1.d-30` and `R2curr / current_tot >= 0.d0`, setting outputs to `0.d0` cleanly when net current vanishes.
3. Move the `if (using_spi .and. (JET_MGI .or. ASDEX_MGI))` warning and reset **before** `!$omp parallel` (`L445`).
