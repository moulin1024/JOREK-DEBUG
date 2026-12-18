# PART-028: Coupled Kinetic Impurity (`use_ics`) & Neutral (`use_ncs`) $\mathbf{E}\times\mathbf{B}$ Galilean-Invariance Failures, Sign-Reversed CX Refrigeration, & Hardcoded `E_norm`

| Field | Value |
|---|---|
| **Bug ID** | `PART-028` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(audited 2026-12-18; stays `T0` on Bug 1)*. Bug 1 is a silent, first-order physics error in the flagship `kinetic_main` workflow: every Homma collision variant samples the background ions around `V∥·b` only, while the impurities are pushed in the full lab-frame fields and so drift at $\mathbf{v}_{E\times B}$. The resulting perpendicular friction drives a spurious radial drift of about $(\nu_{zi}/\Omega_z)\,v_{E\times B}$, which is the same order as the classical radial impurity flux wherever $E_r$ is comparable to $\nabla p_i/(en)$ (pedestal, near-SOL sheath potentials), plus heating that scales with $n_z v_{E\times B}^2$. `use_kin_bg_collisions` is on in the `particle_imp_xpoint_600` regression test. Bug 2 conserves total energy and only splits it wrongly between thermal and flow energy, an $O(M_{E\times B}^2)$ effect (see §1.2; `T3`). Bug 3 cannot be triggered today because `GAMMA` is fixed at 5/3 (see §1.3; `T4`). |
| **Category** | Coupled Kinetic–Fluid Feedback & Collisions (`particles/`, `models/model600/`, `models/model307/`) |
| **Affected File(s)** | [particles/mod_particle_evolution.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L324-L330), [L421-L532](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L421-L532), [L607-L665](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L607-L665); [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1600-L1608), [L1857-L1861](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1857-L1861), [L2074-L2078](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2074-L2078); [models/model307/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L916-L919), [L980-L988](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L980-L988) |
| **Affected Models** | `kinetic_main` coupled to `model600` (1T & 2T) and `model307` (`use_ics = .true.` or `use_ncs = .true.`) |
| **Trigger Conditions** | **Bug 1:** Any coupled kinetic impurity run (`coupling_scheme == 'ics'`, `use_kin_bg_collisions = .true.`) with nonzero electric field $\mathbf{E}_\perp \neq \mathbf{0}$ ($\mathbf{v}_{E\times B} \neq \mathbf{0}$, e.g. H-mode pedestal $E_r$ well or MHD modes). **Bug 2:** any coupled kinetic neutral run (`coupling_scheme == 'ncs'`, `use_kin_cx = .true.` or `use_kin_ionisation = .true.`) with $\mathbf{v}_{E\times B} \neq \mathbf{0}$; the error per event is $m\,v_{E\times B}^2$ in the thermal/flow split, small compared with $\frac{3}{2}T$ unless $v_{E\times B}$ approaches the sound speed (scope corrected 2026-12-18). **Bug 3:** `GAMMA /= 5/3`, which no current model allows: `GAMMA = 5/3` is set in `preset_parameters.f90:L176`, is not in the `model600` namelist, and is not overridden in `model600` or `model307` (scope corrected 2026-12-18). |
| **Git Provenance** | Bug 1: [`b173b5757`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) (2025-03-05, background collisions added with `V∥·b` as the only drift). Bug 2: lab-frame CX/ionisation energy feedback since [`2cbd5b692`](https://github.com/iterorganization/JOREK/commit/2cbd5b6928efb930cdf5e1cc8cf0d217edf30834) (2024-10-17, `kinetic_neutrals` example) and in `mod_particle_evolution.f90` since [`353c87308`](https://github.com/iterorganization/JOREK/commit/353c87308b5cdc30dbf3326c6b17519205756725) (2024-12-13). Bug 3: [`353c87308`](https://github.com/iterorganization/JOREK/commit/353c87308b5cdc30dbf3326c6b17519205756725) (2024-12-13, `E_norm = 1.5d0 / MU_ZERO`) *(corrected 2026-12-18; previously `d45ab4a8a1` / `28b01c20f3` / `fff59c1e6c`, whose full SHAs did not exist and whose short prefixes resolve to later refactoring commits)* |

---

## 1. Detailed Bug Cluster & First-Principles Derivations

*(Strictly distinct from [PART-005](PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md), [PART-006](PART-006_homma_sign_folding_and_takizuka_abe_collisions.md), and [PART-026](PART-026_coupled_slot_overwrite_rel_pusher_uninit_bcast_oob_and_clogee.md).)*

### 1.1 `use_ics` Coulomb Collisions Sample Background Ions With $\mathbf{v}_\parallel$ Only (Omitting $\mathbf{v}_{E\times B}$), Driving Unphysical Radial Pedersen Impurity Transport & Perpetual Ion Heating (`mod_particle_evolution.f90:608-627, 643`)

In [particles/mod_particle_evolution.f90:L423](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L423), the `ncs` branch retrieves the full 3D MHD fluid velocity $\mathbf{V}_{\text{fluid}} = \mathbf{v}_\parallel + \mathbf{v}_{E\times B}$ via `sim%fields%calc_vvector(...)`. By contrast, the `ics` Coulomb-collision block at [L608-L627](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L608-L627) interpolates **only `var_Vpar`** and passes $\mathbf{V}_b = V_\parallel \mathbf{b}$ (`P(1)*B/sim%t_norm`, where `B` is normalized to unit vector at `L566`) as the mean drift velocity of the background plasma:

```fortran
! particles/mod_particle_evolution.f90:608-627 (BUGGY: omits v_ExB from background Maxwellian drift!)
call sim%fields%interp_PRZ(t, particle_tmp%i_elm, [var_Vpar], 1, particle_tmp%st(1), particle_tmp%st(2), &
    particle_tmp%x(3), P, P_s, P_t, P_phi, P_time, R, R_s, R_t, Z, Z_s, Z_t)
...
call sample_velocity_dist_magnetized(n_coll, ran2(1:6,:), kTb, q, n_b, m_b, q_b, P(1)*B/sim%t_norm, v_b)
do l=1,n_coll
  call rng(i_rng)%next(ran)
  call collide_particles(ran(1:3), particle_tmp%q, sim%groups(group_num)%mass, v_new, &
      q_b, m_b, v_b(:,l), n_b, coulomb_log, tstep_part_adj/real(n_coll,8))
end do
...
delta_E_kin = 0.5d0 * particle_tmp%weight * sim%groups(group_num)%mass * ATOMIC_MASS_UNIT &
              * (dot_product(v_old, v_old) - dot_product(v_new, v_new))
```

**First-principles Galilean-invariance derivation:**
1. Full-orbit kinetic impurity ions (`q > 0`) are advanced by `boris_push_cylindrical` in the lab-frame electric and magnetic fields $(\mathbf{E}, \mathbf{B})$, so their guiding centers $\mathbf{E}\times\mathbf{B}$-drift with the bulk plasma at $\mathbf{v}_{E\times B} = \mathbf{E}\times\mathbf{B}/B^2$.
2. Because the Landau/Takizuka–Abe collision operator is Galilean-invariant only when background field particles are sampled around the true local fluid velocity $\mathbf{V}_{\text{fluid}} = V_\parallel \mathbf{b} + \mathbf{v}_{E\times B}$, sampling background ions around $V_\parallel \mathbf{b}$ with $\mathbf{v}_{b,\perp} = \mathbf{0}$ exerts a **fictitious perpendicular collisional drag** $\mathbf{F}_{\text{drag},\perp} = -\nu_{zi} m_z (\mathbf{v}_\perp - \mathbf{0}) \approx -\nu_{zi} m_z \mathbf{v}_{E\times B}$ on co-moving impurity ions!
3. Balancing Lorentz and drag forces $Z e (\mathbf{E}_\perp + \mathbf{v}_\perp \times \mathbf{B}) - \nu_{zi} m_z \mathbf{v}_\perp = \mathbf{0}$ (with $\Omega_z = Z e B / m_z$) yields the steady-state perpendicular impurity drift:
   $$\mathbf{v}_\perp = \frac{\Omega_z^2}{\Omega_z^2 + \nu_{zi}^2}\mathbf{v}_{E\times B} + \frac{\Omega_z \nu_{zi}}{\Omega_z^2 + \nu_{zi}^2}\frac{\mathbf{E}_\perp}{B}.$$
   In an H-mode pedestal with an inward radial electric field $E_r < 0$, this fictitious drag drives an **unphysical inward radial Pedersen impurity pinch** $v_{r,\text{Ped}} = \frac{\Omega_z \nu_{zi}}{\Omega_z^2 + \nu_{zi}^2}\frac{E_r}{B} < 0$ directly across closed flux surfaces!
4. Simultaneously, the electric field continuously performs work $Z e \mathbf{E}_\perp \cdot \mathbf{v}_\perp = m_z \nu_{zi} \frac{\Omega_z^2}{\Omega_z^2 + \nu_{zi}^2} v_{E\times B}^2 > 0$ per impurity ion, which `delta_E_kin` (`L626-627, 643`) deposits every step into `energy_source_Ti` (`var_Ti`/`var_T`) while **zero perpendicular momentum or kinetic energy is removed from `var_u`** — creating a perpetual free-energy source! In a typical pedestal ($E_r = -30\,\text{kV/m}$, $B = 2.5\,\text{T} \implies v_{E\times B} = 12\,\text{km/s}$, $n_z = 5\times 10^{17}\,\text{m}^{-3}$ Neon $A_z = 20$, $\nu_{zi} = 2\times 10^4\,\text{s}^{-1} \ll \Omega_z$), this injects **$+48.0\,\text{kW/m}^3$ of spurious ion heating** continuously in equilibrium!

---

### 1.2 Lab-Frame `aux_E0_Ti`/`aux_E0` Energy Feedback Sign-Flips Charge-Exchange Frictional Heating Into Thermal Refrigeration & Mismatches Ionization $\mathbf{E}\times\mathbf{B}$ Energy (`mod_particle_evolution.f90:457-512`, `model600:1606, 1858-1860, 2075-2077`, `model307:916, 981-987`)

> **Audit note (2026-12-18): real, but much smaller than stated (`T3`).** Total energy is conserved. For CX of a cold stationary neutral, the code takes $\frac{1}{2}m w(\frac{3T_i}{m} + V_\parallel^2 + v_{E\times B}^2)$ out of the plasma, which is exactly what the new fast neutral carries away. Only the split differs: with no perpendicular momentum sink in `var_u`, the thermal energy comes out too low by $m w\,v_{E\times B}^2$ and the flow energy too high by the same amount. Relative to the $\frac{3}{2}T_i$ thermal loss per event this is $O(M_{E\times B}^2)$ with $M_{E\times B} = v_{E\times B}/c_s$, typically $10^{-4}$–$10^{-2}$; the "refrigeration below zero" case needs $T_i \to 0$. The missing perpendicular momentum sink (CX damping of the $\mathbf{E}\times\mathbf{B}$ flow) is a limitation of coupling kinetic particles to reduced MHD rather than a coding error.

In `evolve_ncs_ics` ([particles/mod_particle_evolution.f90:L457-L512](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L457-L512)), kinetic neutrals deposit **lab-frame** kinetic energy into `aux_E0_Ti` / `aux_E0` while projecting **only parallel momentum** (`aux_mom_par0`) and **zero perpendicular momentum** into `var_u`:
- **Charge Exchange (`use_kin_cx = .true.` — Exact Sign Reversal / Spurious Thermal Refrigeration):**
  At `L477-487`, a neutral of velocity $\mathbf{v}_{\text{old}}$ undergoing CX samples $\mathbf{v}_{\text{new}} = \mathbf{v}_{\text{th}} + \mathbf{V}_{\text{fluid}}$ (`vvector` $= V_\parallel\mathbf{b} + \mathbf{v}_{E\times B}$, with $\langle\mathbf{v}_{\text{th}}\rangle = \mathbf{0}$, $\frac{1}{2}m\langle|\mathbf{v}_{\text{th}}|^2\rangle = \frac{3}{2}k_B T_i$) and sets `ionize_source = 0` (`aux_rho0 = 0`):
  $$\langle\Delta E_{\text{kin}}\rangle = \frac{1}{2} m w \left(|\mathbf{v}_{\text{old}}|^2 - \frac{3 k_B T_i}{m} - V_\parallel^2 - v_{E\times B}^2\right), \qquad S_{m_\parallel} = m w (v_{\text{old},\parallel} - V_\parallel).$$
  In `model600` (`L1858-1860`, `L2075-2077`) and `model307` (`L981-987`), the internal-energy source added to $\frac{1}{\gamma-1}\partial_t p_i$ is $S_E + \frac{1}{2}S_\rho V_\parallel^2 - S_{m_\parallel} V_\parallel$:
  - The parallel drift terms cancel properly: $-\frac{1}{2}mw V_\parallel^2 - mw(v_{\text{old},\parallel} - V_\parallel)V_\parallel + \frac{1}{2}mw v_{\text{old},\parallel}^2 = +\frac{1}{2}mw(v_{\text{old},\parallel} - V_\parallel)^2 \ge 0$.
  - **The perpendicular $\mathbf{E}\times\mathbf{B}$ drift terms DO NOT CANCEL** because there is no $-\mathbf{S}_{m_\perp}\cdot\mathbf{v}_{E\times B}$ subtraction! For a cold stationary neutral ($\mathbf{v}_{\text{old}} = \mathbf{0}$) in a plasma with $T_i \to 0, V_\parallel = 0, \mathbf{v}_{E\times B} \neq \mathbf{0}$:
    $$\Delta\dot{\mathcal{E}}_{\text{th},i}^{\text{code}} = \mathbf{-\frac{1}{2} m w\, v_{E\times B}^2 < 0} \qquad \text{vs. exact frictional heating} \qquad \Delta\dot{\mathcal{E}}_{\text{th},i}^{\text{exact}} = \mathbf{+\frac{1}{2} m w\, v_{E\times B}^2 > 0}!$$
    **Exact sign reversal** (and $-m w v_{E\times B}^2$ total thermal energy deficit): CX with stationary cold neutrals in an $\mathbf{E}\times\mathbf{B}$-rotating pedestal or MHD mode **unphysically refrigerates $T_i$ below zero** instead of frictionally heating it!
- **Ionization (`use_kin_ionisation = .true.` — Inconsistent $\mathbf{E}\times\mathbf{B}$ Kinetic Energy Across `model600` & `model307`):**
  - **`model600` (`L1858-1860, 2075-2077`):** Includes $+0.5(\gamma-1)\texttt{aux\_rho0}\,v_{\parallel 0}^2 B^2$ but **omits $+0.5(\gamma-1)\texttt{aux\_rho0}\,\texttt{vv2}$** (unlike fluid `particle_source` at `L1828, 2059`) and omits `aux_rho0` in the `var_u` non-conservative pickup drag (`L1606`). Consequently, ionizing a stationary neutral ($\mathbf{v}_{\text{old}} = \mathbf{0}$) deposits **zero** $\mathbf{E}\times\mathbf{B}$ frictional heating (**$-100\%$ loss** when `fact_conservative_u = 0`), while ionizing a co-moving neutral ($\mathbf{v}_{\text{old}} = \mathbf{v}_{E\times B}$) injects **$+\frac{1}{2} m w_{\text{ion}} v_{E\times B}^2$ of spurious ion thermal heating**!
  - **`model307` (`L916, 984-985`):** Omits `aux_rho0` from the `var_u` pickup drag (`L916`) while **including** `+0.5*(gamma-1)*aux_rho0*vv2` in `var_T` (`L985`), so ionizing a co-moving neutral ($\mathbf{v}_{\text{old}} = \mathbf{v}_{E\times B}$) leaves $\mathbf{v}_{E\times B}$ unchanged (increasing fluid $\mathbf{E}\times\mathbf{B}$ kinetic energy by $+\frac{1}{2}m w_{\text{ion}} v_{E\times B}^2$) **and** adds $+m w_{\text{ion}} v_{E\times B}^2$ to thermal energy — **creating $+150\%$ ($2.5\times$) of $\frac{1}{2}m w_{\text{ion}} v_{E\times B}^2$ out of nothing**!

---

### 1.3 Hardcoded `E_norm = 1.5d0 / MU_ZERO` Assumes $\gamma = 5/3$ (`mod_particle_evolution.f90:328`)

> **Audit note (2026-12-18): latent (`T4`).** `GAMMA = 5.d0 / 3.d0` is set in `models/preset_parameters.f90:L176`, is not in the `model600` namelist, and is not overridden in `model600` or `model307`, so `E_norm = 1.5d0 / MU_ZERO` equals $1/((\gamma - 1)\mu_0)$ in every run that can currently be configured. Using `GAMMA` here is still the right fix.

In [particles/mod_particle_evolution.f90:L328](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L328):
```fortran
! particles/mod_particle_evolution.f90:328 (BUGGY: hardcodes 1 / (5/3 - 1) = 1.5d0!)
E_norm   = 1.5d0 / MU_ZERO                                      ! E_SI   = E_norm * E_jorek
```
In `model600` (`L1858-1860, 2075-2077`) and `model307` (`L981`), the pressure equation solves $\partial_t p + \dots = \texttt{aux\_E0} + (\gamma - 1)\left(\frac{1}{2}\texttt{aux\_rho0}\,V_\parallel^2 - \texttt{aux\_mom\_par0}\,V_\parallel\right)$, where $p_{\text{JOREK}} = \mu_0 p_{\text{SI}} = \mu_0 (\gamma - 1)\mathcal{E}_{\text{th,SI}}$. Thus a volumetric SI power density $\dot{q}_{\text{SI}}\,[\text{W/m}^3]$ must enter `aux_E0` as:
$$\texttt{aux\_E0} = t_{\text{norm}}\,\mu_0 (\gamma - 1)\,\dot{q}_{\text{SI}} = \frac{t_{\text{norm}}}{E_{\text{norm}}}\,\dot{q}_{\text{SI}} \implies E_{\text{norm}}^{\text{exact}} = \frac{1}{(\gamma - 1)\mu_0}.$$
Hardcoding `1.5d0 / MU_ZERO` scales every `ncs`/`ics` ionization loss, ADAS line-radiation sink, and kinetic heating source by $\frac{2/3}{\gamma - 1}$ (e.g. **$4\times$ too small** at isothermal $\gamma = 1.167$; **$+66.7\%$ too large** at 1D $\gamma = 3.0$; **$-33.3\%$ error** at $\gamma = 2.0$) and breaks exact cancellation between `aux_E0` and $(\gamma - 1)(\frac{1}{2}\texttt{aux\_rho0}V_\parallel^2 - \texttt{aux\_mom\_par0}V_\parallel)$!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_028`), which verifies:
1. Steady-state magnetized Langevin/Boris `ics` drift with $\mathbf{v}_{b,\perp} = \mathbf{0}$ vs $\mathbf{v}_{b,\perp} = \mathbf{v}_{E\times B}$: reproduces the unphysical radial Pedersen drift $v_{r,\text{Ped}} = \frac{\Omega_z \nu_{zi}}{\Omega_z^2 + \nu_{zi}^2}\frac{E_r}{B}$ and $+48.0\,\text{kW/m}^3$ spurious pedestal ion heating (vs $0.0\,\text{W/m}^3$ when $\mathbf{v}_{E\times B}$ is included).
2. Exact CX thermal-energy sign flip (`-0.5 * m * w * v_ExB^2 < 0` refrigeration vs `+0.5 * m * w * v_ExB^2 > 0` frictional heating) and co-moving ionization energy non-conservation in `model600` and `model307`.
3. `E_norm` mismatch factor $\frac{2/3}{\gamma - 1} \neq 1$ and broken parallel drift cancellation for $\gamma \neq 5/3$.

---

## 3. Fix Proposals

1. **Include full fluid velocity $\mathbf{V}_{\text{fluid}} = \mathbf{v}_\parallel + \mathbf{v}_{E\times B}$ in `ics` background sampling (`particles/mod_particle_evolution.f90:608-615`):**
   Replace `interp_PRZ(..., [var_Vpar], ...)` and `P(1)*B/sim%t_norm` with `call sim%fields%calc_vvector(t, particle_tmp%i_elm, particle_tmp%st, particle_tmp%x(3), vvector)` and pass `vvector` into `sample_velocity_dist_magnetized` (matching `ncs` at `L423`).
2. **Evaluate `ncs`/`ics` thermal energy transfer in the perpendicular fluid frame $\mathbf{v}_\perp' = \mathbf{v}_\perp - \mathbf{v}_{E\times B}$ (or project perpendicular momentum feedback $\mathbf{S}_{m_\perp}$ into `var_u`):**
   - When `var_u` does not receive kinetic perpendicular momentum feedback (`aux_mom_perp`), compute the thermal energy feedback into `aux_E0_Ti`/`aux_E0` using perpendicular velocities relative to $\mathbf{v}_{\perp,\text{fluid}} = \mathbf{v}_{\text{vector}} - (\mathbf{v}_{\text{vector}}\cdot\mathbf{b})\mathbf{b}$:
     - Ionization: `kinetic_energy_eff = 0.5d0 * m_SI * (dot_product(B, v_old)**2 + norm2(v_old_perp - v_fluid_perp)**2)` (and remove `+ 0.5*(gamma-1)*aux_rho0*vv2` from `model307:985`, or add `aux_rho0` to `model600:1606` and `model307:916` when evolving `var_u` with unprojected $\mathbf{S}_{m_\perp} = \mathbf{0}$ only if $\mathbf{v}_{\text{old},\perp} = \mathbf{0}$).
     - CX & `ics` collisions: `delta_E_kin_eff = 0.5d0 * m_SI * w * ((v_old_par**2 - v_new_par**2) + (norm2(v_old_perp - v_fluid_perp)**2 - norm2(v_new_perp - v_fluid_perp)**2))`, which yields $+\frac{1}{2}m w |\mathbf{v}_{\text{old},\perp} - \mathbf{v}_{E\times B}|^2 \ge 0$ for cold neutrals undergoing CX!
3. **Use `GAMMA` from `phys_module` in `E_norm` (`particles/mod_particle_evolution.f90:328`):**
   ```fortran
   use phys_module, only: GAMMA
   ...
   E_norm = 1.d0 / ((GAMMA - 1.d0) * MU_ZERO)
   ```
