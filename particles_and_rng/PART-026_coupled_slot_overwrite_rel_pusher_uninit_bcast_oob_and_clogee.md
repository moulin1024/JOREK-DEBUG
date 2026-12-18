# PART-026: Coupled Kinetic–Fluid Hardcoded Slots `6/7/8` Overwrite Live MHD Channels, Relativistic Pusher Uninit Fields & `1.64e5×` Wall Momentum, Wrong-Comm `MPI_Bcast` Heap Over-Read, & Hesslow $\ln\Lambda_{ee}$

| Field | Value |
|---|---|
| **Bug ID** | `PART-026` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(audited 2026-12-18; stays `T0` on Bug 1 alone)*. Bug 1 is a silent $O(1)$ corruption in the flagship `kinetic_main` workflow: each `ics` group's `imp_q` slot is packed directly after the base coupling variables, while the `ncs` neutral-density diagnostic always writes slot `6` and the `ics` diagnostics write slots `7`/`8`. The neutral density is then added to a second impurity group's charge density, which sets $n_e$ in the kinetic ionisation and collision rates (`mod_particle_evolution.f90:L404-L413`), or to a runaway-electron coupling channel (`j_Phi` in 1T `ncs` + `rep`). Bug 2 only affects the final stored state of particles leaving the mesh (wall-load diagnostics for lost runaway electrons; `T2` on its own). Bug 3 has no effect in practice (see §1.3; `T4`). Bug 4's formula error is real but no production program reaches it (see §1.4; `T3`/`T4`). |
| **Category** | Coupled Kinetic–Fluid Feedback, Relativistic Runaway Pushers & Projection Solvers (`particles/`) |
| **Affected File(s)** | [particles/mod_particle_evolution.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L102-L116), [L542-L550](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L542-L550), [L676-L685](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L676-L685); [particles/mod_coupling_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L405-L501); [particles/pushers/mod_gc_relativistic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_gc_relativistic.f90#L421-L435), [L492-L513](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_gc_relativistic.f90#L492-L513); [particles/pushers/mod_kinetic_relativistic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_kinetic_relativistic.f90#L118-L134), [L352-L364](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_kinetic_relativistic.f90#L352-L364), [L453-L463](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_kinetic_relativistic.f90#L453-L463); [particles/diagnostics/mod_uncoupled_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L724-L732); [particles/pushers/mod_ccoll_relativistic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_ccoll_relativistic.f90#L654-L658) |
| **Affected Models** | `kinetic_main` (multi-species `ncs`/`ics`/`rep`/`epf` coupling), all relativistic runaway electron tracers/couplings, and MPI uncoupled projections |
| **Trigger Conditions** | **Bug 1:** a coupling channel packed into slot `6` while an `ncs` group is present (2T + `n_ics ≥ 2`, 1T + `n_ics ≥ 3`, or `ncs` + `rep`: `j_Phi` in 1T, `P_perp` in 2T), or into slots `7`/`8` while an `ics` group is present (e.g. 2T + `ncs` + `n_ics ≥ 3`, or 2T `ics` + `rep` with `j_Phi` in slot `7`); the `kinetic_main` regression tests (`particle_imp_xpoint_600`: 1T, one `ncs` + one `ics` group; `particle_rep_600`: `rep` alone) do not trigger it. **Bug 2:** Any relativistic GC or full-orbit RK particle crossing the mesh boundary mid-stage, or full-orbit volume-preserving particle hitting the wall on the first half-step. **Bug 3:** none in practice (corrected 2026-12-18; see §1.3). **Bug 4:** only `particles/examples/test_bump.f90` calls the partial-screening collision routines (corrected 2026-12-18; see §1.4). |
| **Git Provenance** | Bug 1: [`b042e72ba`](https://github.com/iterorganization/JOREK/commit/b042e72ba980067991680d9ace399fd0acd06bfe) (2025-02-26, hard-coded slots `6/7/8` in the evolve loop) and [`8d85d2a0a`](https://github.com/iterorganization/JOREK/commit/8d85d2a0aa23401318dddb17891bc40604412df3) (2025-03-07, one `imp_q` slot per `ics` group packed after the base variables). Bug 2: [`9ee34ec4f`](https://github.com/iterorganization/JOREK/commit/9ee34ec4fe621ab84137d5c7d3efa6650ac660be) (2019-12-12, volume-preserving first half-step normalises `particle%p`) and [`d9feea2f5`](https://github.com/iterorganization/JOREK/commit/d9feea2f5891509496fb87befa767839e3b6af78) (2022-11-28, relativistic GC stage sets `ifail = 0` but still evaluates the RHS). Bug 3: [`996d2197b`](https://github.com/iterorganization/JOREK/commit/996d2197bed1885ddb38c88c21a4e1b078591999) (2025-06-11, broadcast over `this_mpi_comm_world`). Bug 4: [`81dcae73d`](https://github.com/iterorganization/JOREK/commit/81dcae73d3cd6005102e9fbdfe355fe70dba1dab) (2022-12-17, partial-screening operators) *(added 2026-12-18)* |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 Hardcoded Diagnostic Slots `6`, `7`, `8` Overwrite Active MHD Coupling Channels (`mod_particle_evolution.f90:106, 112-113, 546, 680-681`)
*(Distinct from [PART-005](PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md), which covers `imp_P_rad` double-dt division.)*
In `particles/mod_coupling_settings.f90:405-501` (`determine_coupling_variables`), active kinetic–fluid coupling channels are dynamically packed into `1..final_var_idx`, followed by `+ 5` diagnostic slots (`final_var_idx+1 .. n_aux_var`). However, `particles/mod_particle_evolution.f90` hardcodes literal indices **`6`**, **`7`**, and **`8`** for diagnostic projections:
```fortran
! particles/mod_particle_evolution.f90:106, 112-113 (and L546, L680-681)
106: jorek_feedback%rhs(:,:,:,:,6) = jorek_feedback%rhs(:,:,:,:,6) + feedback_rhs(:,:,:,:,6) / (sim%tstep_fluid_si/tstep_part_adj)
...
112: jorek_feedback%rhs(:,:,:,:,7) = jorek_feedback%rhs(:,:,:,:,7) + feedback_rhs(:,:,:,:,7) / sim%tstep_fluid_si
113: jorek_feedback%rhs(:,:,:,:,8) = jorek_feedback%rhs(:,:,:,:,8) + feedback_rhs(:,:,:,:,8) / (sim%tstep_fluid_si/tstep_part_adj)
```
In **2T (`WITH_TiTe`)** with `use_ncs` (`1=rho, 2=mom_par, 3=E_Te, 4=E_Ti`) plus `use_ics` with `n_ics = 2` impurity species (`5=ics_indices_kin(1)`, **`6=ics_indices_kin(2)`**):
- **`L106`/`L546`** writes the neutral density diagnostic directly onto **slot `6` = `ics_indices_kin(2)`**, silently corrupting the second impurity species' live charge-density feedback into MHD!
- Adding a 3rd impurity group or combining with `use_rep` (`P_par`, `P_perp`, `j_Phi`) or `use_epf` (`rho_ep`, `PI_RR`, `PI_ZZ`, ...) causes **`L112-113`/`L680-681`** to overwrite live pressure-tensor / runaway-current coupling slots `7` and `8` with radiated power and impurity density!

### 1.2 Relativistic Pushers: Uninitialized Fields on RK Stage Mesh Exit & `1.64×10^5×` Un-Denormalized Half-Step Wall Momentum
*(Distinct from [PART-005](PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md) and [PART-009](PART-009_kinetic_gc_conversion_missing_1_over_R_and_pusher_bugs.md).)*
1. **Uninitialized `E, b, normB, gradB, curlb, dbdt` fed into RHS on mesh exit (`mod_gc_relativistic.f90:422-434, 493-511`; `mod_kinetic_relativistic.f90:454-461`):**
   ```fortran
   ! particles/pushers/mod_gc_relativistic.f90:422-434 (and L493-511; identical pattern in mod_kinetic_relativistic.f90:454-461)
   if(i_elm_new .gt. 0) then
      call fields%calc_EBNormBGradBCurlbDbdt(t,i_elm_new,st_new, solution(3),E,b,normB,gradB,curlb,dbdt)
      ifail = 1
   else
      ifail = 0
   end if
   derivatives = compute_relativistic_gc_rhs(..., normB, E, b, gradB, curlb, dbdt)
   ```
   When a particle exits the mesh during an intermediate RK stage (`i_elm_new <= 0` or `ifail == 0`), the field lookup is skipped, yet `compute_relativistic_*_rhs` (and `radreactforce_gc_rhs` at `L507`) is **unconditionally called on uninitialized `E, b, normB, gradB, curlb, dbdt`** $\to$ `sNaN` / `SIGFPE` crash under `DEBUG=1`, or garbage derivatives corrupting the lost particle's exit position/energy in release builds! Similarly, `mod_kinetic_relativistic.f90:353-362` overwrites `particle%st = st_new` with uninitialized `st_new` when `i_elm_new == 0`.
2. **Volume-preserving full-orbit half-step wall exit returns un-denormalized momentum (`mod_kinetic_relativistic.f90:120-130`):**
   `volume_preserving_first_half_step_jorek` (`L120`) scales `particle%p` into internal normalized units (`scaling_factor = m_e c` / `AMU`), which is only reversed in the second half-step (`L183-193`). When the particle exits the mesh after the first half-step (`L130: if (particle%i_elm .le. 0) return`), it returns immediately **without un-scaling `particle%p`**, leaving lost runaway electrons' stored momentum wrong by `1 / (m_e * c / (AMU * m/s))` $\approx \mathbf{1.64 \times 10^5\times}$ (corrupting wall heat-load exports in `mod_wall_collision`!).

### 1.3 Wrong-Communicator `MPI_Bcast` Causes MUMPS/PaStiX Heap Over-Read (`mod_uncoupled_projection.f90:729-730`)

> **Audit note (2026-12-18): no effect in practice.** The premise that the $n = 0$ and $n > 0$ families have different `ng`/`nnz` does not hold. `assemble_projection_matrix_n0` deliberately builds the same doubled two-harmonic layout as `assemble_projection_matrix`: both set `n_AA = 2*maxval(index(4))` (`L403`, `L799`), both fill $2\times 2$ harmonic blocks per element (the `n0` loops run `im, in = 1, 2`), and both add the same boundary entries. Every family therefore has the same `ng` and `nnz`, and broadcasting rank 0's values over `this_mpi_comm_world` changes nothing. Broadcasting over `this_mpi_comm_n` is still the correct form (`T4`).
```fortran
! particles/diagnostics/mod_uncoupled_projection.f90:729-730
  call MPI_Bcast(a_mat%ng, 1, MPI_INTEGER, 0, this_mpi_comm_world, ierr)
  call MPI_Bcast(a_mat%nnz, 1, MPI_INTEGER, 0, this_mpi_comm_world, ierr)
```
Each toroidal mode family builds its own sparse projection matrix on its sub-communicator `my_comm` (where the $n = 0$ family has 1 harmonic and $n > 0$ families have 2 harmonics, or vice versa with different `nnz`), yet `L729-730` broadcasts rank 0's `a_mat%ng` and `a_mat%nnz` across **`this_mpi_comm_world`** instead of **`my_comm`**, overwriting every other mode family's `a_mat%nnz` with rank 0's count and causing out-of-bounds heap over-reads (or truncated matrix entries) inside MUMPS/PaStiX!

### 1.4 Hesslow (2018) Relativistic Electron–Electron Coulomb Logarithm `sqrt(2*the)` Error (`mod_ccoll_relativistic.f90:656`)

> **Audit note (2026-12-18): real formula error, not reached by production code.** With `the` $= T_e/(m_e c^2)$, Hesslow et al. (2018) use $p_{Te}^2 = 2\theta_e$, so the denominator should be `2.d0 * the`. However, `clogee` lives in `ccoll_coeffs_partialscreening`, which is called only through `ccoll_explicitpush_partialscreening` and the `ccoll_{gc,kinetic}_relativistic_push_partialscreening` wrappers, and their only caller is `particles/examples/test_bump.f90`; `kinetic_main` and `particle_tracer` do not use `mod_ccoll_relativistic` (`T3`/`T4`).
*(Distinct from [PART-005](PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md), which covers `L179`, `L262-271`, `L291`, `L332-339`.)*
```fortran
! particles/pushers/mod_ccoll_relativistic.f90:656
656: clogee = clog0 + (1.d0/5.d0) * log( 1.d0 + ( 2.d0 * ( gamma - 1.d0 ) / sqrt( 2.d0 * the ) )**(5.d0/2.d0) )
```
In Hesslow et al. (2018, *PPCF* 60, 074010, Eq. 5), the relativistic $e\text{–}e$ Coulomb logarithm argument is $\frac{2(\gamma - 1)}{\theta_e}$ (or $\frac{\gamma - 1}{\theta_e/2} = \frac{2(\gamma-1)}{2\theta_e}$ depending on $v_{\text{th},e}^2 = 2 T_e/m_e c^2 = 2\theta_e$, **linear in $\theta_e$**, NOT $\sqrt{2\theta_e}$!). Dividing kinetic energy $(\gamma - 1)$ by velocity $\sqrt{2\theta_e}$ instead of thermal energy $2\theta_e$ (mixing `clogei`'s momentum-ratio $\frac{2p}{\sqrt{2\theta_e}}$ denominator from `L657` into `clogee`'s energy-ratio numerator!) underestimates `clogee` by $\frac{1}{4}\ln\frac{1}{2\theta_e} \approx 1.4\text{–}2.5$ — a **7–15% collisional drag underestimate on every runaway electron** (e.g., `14.65` vs exact `17.19`, **$-14.8\%$**, at $T_e = 10\,\text{eV}, \gamma = 20$ in post-TQ disruption plasmas)!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_026`), which reproduces all four mechanisms quantitatively (slot `6/7/8` collision in `2T + ncs + 2 ics`, uninitialized RK exit, $1.64\times 10^5\times$ momentum error, and `clogee` $-14.8\%$ drag underestimate at $10\,\text{eV}$).

---

## 3. Fix Proposals

1. Replace hardcoded slots `6`, `7`, `8` in `particles/mod_particle_evolution.f90` (`L106, 112-113, 546, 680-681`) with dynamic indices `final_var_idx + 1`, `final_var_idx + 2`, `final_var_idx + 3` allocated in `determine_coupling_variables`.
2. In `mod_gc_relativistic.f90` (`L422-434, 493-511`) and `mod_kinetic_relativistic.f90` (`L454-461`): set `derivatives = 0.d0` and `return` immediately when `i_elm_new <= 0` / `ifail == 0`; in `L130`, un-scale `particle%p` before returning on half-step wall loss; in `L361`, guard `particle%st = st_new` on `i_elm_new /= 0`.
3. In `particles/diagnostics/mod_uncoupled_projection.f90:729-730`: broadcast over `my_comm` instead of `this_mpi_comm_world`.
4. In `particles/pushers/mod_ccoll_relativistic.f90:656`: replace `sqrt( 2.d0 * the )` with `2.d0 * the` (matching Hesslow et al. 2018 Eq. 5).
