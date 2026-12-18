# DIAG-002: Live Simulation `integrals_3D.f90` 2T Drops Electron Energy ($2\times$) & Omits `n_period`, `energy.f90` Hardcoded `eq_g(5)` OOB, & Full-MHD `determine_q_profile.f90` Omits Perturbed $B_\phi$

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1 (Live Simulation Feedback & Energy/Safety-Factor Corruption Across 2T, Periodic, Reduced-MHD, & Full-MHD Runs)** |
| **Category** | Live-Simulation Core Diagnostics (`diagnostics/integrals_3D.f90`, `diagnostics/energy.f90`, `diagnostics/determine_q_profile.f90`) |
| **Affected File(s)** | [diagnostics/integrals_3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integrals_3D.f90#L128), [L302-L387](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integrals_3D.f90#L302-L387), [L463-L531](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integrals_3D.f90#L463-L531); [diagnostics/energy.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/energy.f90#L80-L82); [diagnostics/determine_q_profile.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/determine_q_profile.f90#L90-L105) |
| **Affected Models** | **LIVE SIMULATIONS:** All 2T (`WITH_TiTe`), `n_period > 1`, `with_rho = .false.` / `model001–004`, and Full-MHD (`model710–750`) runs |
| **Trigger Conditions** | **Live Default** during `jorek2_main` time stepping (`core/mod_jorek_timestepping.f90:378, 446`, `models/pellet_module.f90:152`, `models/mod_neutral_source.f90:326`, `models/mod_bootstrap_functions.f90:734`, `models/equilibrium.f90:700`) |
| **Git Provenance** | Legacy core diagnostics ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 `diagnostics/integrals_3D.f90`: 2T Drops Electron Thermal Energy ($2\times$), Uses $T_i$ for Ohmic/Pellet, & Omits `* n_period` on Volume & Live Pellet/Neutral Totals ([L128, L302-L387, L463-L531](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integrals_3D.f90#L302-L387))
```fortran
#ifdef WITH_TiTe
        T0      = eq_g(mp,var_Ti,ms,mt)                  ! BUG: drops var_Te!
        T0_corr = corr_neg_temp1(T0)
        Te0     = corr_neg_temp1(eq_g(mp,var_Te,ms,mt))  ! computed, NEVER used!
#endif
        eta_T_ohm = eta_ohmic * (T0_corr/T_0)**(-1.5d0)  ! BUG: uses Ti/T0 instead of Te/Te_0!
        P_tot     = P_tot + r0 * T0 * xjac * BigR * wst * delta_phi ! BUG: 2x too low!
        call pellet_source2(..., r0_corr, T0_corr/2.d0, ...)        ! BUG: Ti/2 instead of Te!
```
1. **2T (`WITH_TiTe`) errors:** Setting `T0 = var_Ti` silently drops the entire electron thermal energy (**$2\times$ underestimate** of `P_tot`/`P_int`/`P_ext`/`betap(1)` when $T_i = T_e$), evaluates Spitzer Ohmic resistivity at $(T_i/T_0)^{-3/2}$ (**$2\sqrt{2} = 2.83\times$ error** at $T_i = T_e$ since $T_0 \approx 2 T_{e,0}$), and passes `Ti/2` to `pellet_source2` (cutting NGS ablation rate $\propto T_e^{1.64}$ by **$3.12\times$**!). Also `L333-336` hardcode `eq_s(mp, 6, ...)` and `eq_s(mp, 5, ...)`.
2. **Missing `* n_period` (`L128, L463, L488-531`):** Every integral integrates a single field period (`delta_phi = 2*PI/(n_plane*n_period)`). `L505-531` multiply currents/energies by `n_period`, but **NEVER multiply `Volume`, `total_pellet_particles`, `total_plasma_particles`, `total_pellet_volume`, `total_n_particles_inj`, or `total_n_particles`** — leaving all six off by exact factor **$1/n_{\text{period}}$**! Crucially, `total_pellet_particles` / `total_pellet_volume` feed live pellet depletion (`pellet_module.f90:152-172`) and `total_n_particles_inj` feeds live neutral injection (`mod_neutral_source.f90:326-329`)!

### 1.2 `diagnostics/energy.f90`: Hardcoded `eq_g(5,ms,mt)` Causes OOB Read or Uses Temperature as Density ([L80-L82](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/energy.f90#L80-L82))
`density_eq(ms,mt) = abs(eq_g(5,ms,mt))` is executed on every Gauss point during live `jorek2_main` runs:
- In `model001` (`n_var=2`), `model002`/`004` (`n_var=3`), `model003` (`n_var=4`): **out-of-bounds memory read** past `eq_g(1:n_var,:,:)`.
- When `with_rho = .false.` (e.g., `model600` with `var_rho = 0`), index `5` is **`var_T`/`var_Ti`**, weighting kinetic energy $W_{\text{kin}}(n)$ by temperature instead of $\rho = 1$! *(Also `#ifdef fullmhd` includes $\pi$ in `W_mag/W_kin` whereas `#else` omits $\pi$.)*
  - **Live `DEBUG=1` + MUMPS Verification (`jorek_model600`, `with_rho = .false., with_vpar = .true.`):** In `macroscopic_vars.dat`, `E_{kin,00} * (pi/mu0) = 1.7537e-3 J` vs exact `int3d_new` `Kinetic perpendicular = 1.6328 J` — **`931.0×` too small** because `eq_g(5)` reads $T \sim 10^{-3}$ instead of $\rho = 1$!

### 1.3 `diagnostics/determine_q_profile.f90`: Full-MHD Omits Perturbed $B_\phi$ & Factors `Fgi` Outside Quadrature Loop ([L90-L105](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/determine_q_profile.f90#L90-L105))
In Full-MHD, $B_\phi = F_{\text{eq}}/R + (\partial_R A_Z - \partial_Z A_R)$, yet `L91` interpolates ONLY static equilibrium `Fprof_eq` (`ivar=710`), missing all dynamical $B_\phi$ evolution during TQ/CQ/VDEs, AND `L105` multiplies `q(i)` by `Fgi` *outside* the flux-surface integral loop — using only the single last Gauss point's `Fgi` (or the previous surface's stale `Fgi` if all points on surface `i` triggered `cycle`). Directly feeds live bootstrap (`mod_bootstrap_functions.f90:734`) and equilibrium/postproc `q` profiles!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_002`).

---

## 3. Fix Proposals

1. In `integrals_3D.f90`: under `WITH_TiTe`, set `T0 = Ti + Te`, compute `eta_T_ohm` from `Te0/Te_0`, pass `Te0` to `pellet_source2`, use `var_rho`/`var_T` at `L333-336`, and multiply `Volume`, `total_pellet_*`, `total_plasma_particles`, and `total_n_particles*` by `n_period` after `MPI_AllReduce`.
2. In `energy.f90:80-82`: set `density_eq = abs(eq_g(var_rho,ms,mt))` if `with_rho`, else `1.d0`.
3. In `determine_q_profile.f90`: inside the `(k, ig)` loop under `#ifdef fullmhd`, evaluate `F_tot = Fgi + RRgi*(AZ_R - AR_Z)` and accumulate `wgs(ig) * F_tot / (RRgi * grad_psi) * dl`.
