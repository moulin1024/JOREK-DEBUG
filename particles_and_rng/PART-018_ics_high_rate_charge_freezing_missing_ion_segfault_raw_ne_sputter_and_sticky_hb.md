# PART-018: High-Rate `ics` Impurity Charge Freezing ($\Delta q = 0$), Missing Optional `ion*.dat` `SIGSEGV`, Ignored `n_e_corr` in Fluid Sputtering, Non-Contiguous Group Config Abort, & Sticky `flip_i12`

| Field | Value |
|---|---|
| **Bug ID** | `PART-018` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — Tier 1 (Complete Impurity Charge Freezing at $(R_{\text{rec}} + R_{\text{ion}})\Delta t \ge 1$, Guaranteed `SIGSEGV` Without Optional `ion*.dat`, Negative/NaN Fluid Wall Sputtering From Ignored `n_e_corr`, Non-Contiguous Group-ID Crash, & Sticky Implicit-`SAVE` `flip_i12`)** |
| **Category** | Kinetic Impurity Charge Evolution, Wall Sputtering, Group Configs, & Hermite–Birkhoff Fields (`particles/`) |
| **Affected File(s)** | [particles/mod_ionisation_recombination.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_ionisation_recombination.f90#L54-L55); [particles/mod_particle_evolution.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L566-L578); [particles/mod_particle_wall_interaction.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1753-L1836); [particles/mod_particle_group_id.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_group_id.f90#L80-L94); [particles/mod_fields_hermite_birkhoff.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_hermite_birkhoff.f90#L435), [L464](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_hermite_birkhoff.f90#L464) |
| **Affected Models** | Kinetic impurity (`ics`), wall sputtering, multi-group `kinetic_main`, & Hermite–Birkhoff runs *(strictly distinct from [PART-005](PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md), [PART-007](PART-007_eckstein_sputtering_energy_missing_div_Y_and_wall_bugs.md), and [PART-011](PART-011_group_config_misindexing_restart_wipe_and_puffing_mass_loss.md))* |
| **Trigger Conditions** | **Bug 1:** Dense/hot plasmas where $(R_{\text{rec}} + R_{\text{ion}})\Delta t$ approaches or exceeds $1$; **Bug 2:** `ics` with ADAS datasets omitting optional `ion*.dat`; **Bug 3:** Fluid wall sputtering on negative-$n_e$ overshoots or $T_i \neq T_e$; **Bug 4:** Non-contiguous `part_group_configs`; **Bug 5:** `mod_fields_hermite_birkhoff` |
| **Git Provenance** | [`112f3a630`](https://github.com/iterorganization/JOREK/commit/112f3a630e05e758ebe131785d3dba349256ead6) (2024-11-28), [`43176ce70`](https://github.com/iterorganization/JOREK/commit/43176ce70935add64137998a19d88b7a4f6b4fae) (2026-10-22), [`178d27a02`](https://github.com/iterorganization/JOREK/commit/178d27a02afdda95e801bdd8b072d058866e26e8) (2026-06-15), & [`8f992d647`](https://github.com/iterorganization/JOREK/commit/8f992d647730cecbca142a52d4167dd9b8b2c7a0) (2025-11-14) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Independent Two-Draw Monte Carlo Test Freezes Impurity Charge ($\Delta q \equiv 0$) at High Collisional Rates (`mod_ionisation_recombination.f90:L54-L55`)
In [particles/mod_ionisation_recombination.f90:L54-L55](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_ionisation_recombination.f90#L54-L55), single-step charge change $\Delta q \in \{-1, 0, +1\}$ is sampled using two independent uniform draws `ran2(1:2)` against linear probabilities `prob = [R_rec * dt, R_ion * dt]`:
```fortran
delta_q = sum([-1, 1], mask=(prob > ran2))
```
1. **Non-mutually-exclusive transitions & complete charge freezing:** In a continuous-time Markov jump process over $\Delta t$, the first transition occurs with probability $1 - e^{-(R_{\text{rec}} + R_{\text{ion}})\Delta t}$ and chooses ionization vs. recombination with conditional probability $\frac{R_{\text{ion}}}{R_{\text{rec}} + R_{\text{ion}}}$. Testing two independent draws `prob > ran2` allows **both** recombination and ionization to fire simultaneously with probability $P_{\text{both}} = \min(R_{\text{rec}}\Delta t, 1)\min(R_{\text{ion}}\Delta t, 1)$, yielding **`delta_q = -1 + 1 = 0`**! In dense SPI/divertor plasmas ($n_e \sim 10^{21}\,\text{m}^{-3}$, $\Delta t \sim 10^{-6}\,\text{s}$) where $R_{\text{ion}}\Delta t > 1$ and $R_{\text{rec}}\Delta t > 1$ (e.g. $R_{\text{ion}}\Delta t = 50, R_{\text{rec}}\Delta t = 2$), `prob > ran2` is **`[.true., .true.]` with 100% probability**, freezing the impurity ion at $\Delta q = 0$ forever instead of ionizing cleanly to coronal equilibrium!

### 1.2 Unallocated `ad%ionisation_energy` Dereference Causes `SIGSEGV` When Optional `ion*.dat` Is Absent (`mod_particle_evolution.f90:L566-L578`)
`tools/mod_openadas.f90` treats `ion*.dat` ionization-potential files as optional (leaving `ad%ionisation_energy` unallocated when absent). Yet `mod_particle_evolution.f90:L566, L577` unconditionally indexes `ad%ionisation_energy(...)` without checking `allocated(ad%ionisation_energy)`, triggering an immediate `SIGSEGV`.

### 1.3 Fluid Wall Sputtering Requests `n_e_corr` Then Uses Raw Negative `n_e` (`mod_particle_wall_interaction.f90:L1753-L1836`)
At `L1754`, fluid wall sputtering explicitly queries smoothly floored `n_e_corr` alongside raw `n_e`, **then ignores `n_e_corr`** across `L1776, 1781, 1804, 1835`, multiplying by raw `n_e` (which goes negative on FEM edge undershoots) without clamping `Gamma_d >= 0.d0`, and hardcodes 1T-style sound speed $\sqrt{\gamma(T_i + T_e)/m_i}$ instead of isothermal-electron Bohm speed $\sqrt{(T_e + \gamma T_i)/m_i}$!

### 1.4 Non-Contiguous `part_group_configs` Indexing Crash (`mod_particle_group_id.f90:L80-L94`)
`generate_part_groups_in_use` allocates `part_groups_in_use(1:n_in_use)` (`n_in_use = count(...)`), then writes **`part_groups_in_use(i) = ...`** using the uncompacted config slot index `i` (`1..max_groups`) instead of a compacted counter `k = k + 1`! Defining e.g. groups `1` and `3` (`n_in_use = 2`) writes `part_groups_in_use(3)` **out of bounds** and leaves `part_groups_in_use(2)` uninitialized.

### 1.5 Implicit-`SAVE` Sticky `flip_i12` & Rank-0-Only `exit(1)` MPI Deadlock (`mod_fields_hermite_birkhoff.f90:L435, L464`)
- Line `435` declares `logical :: flip_i12 = .false.` (Fortran implicit `SAVE`!) and sets `if (...) flip_i12 = .true.` **with no `else` reset**, so once a single element triggers `flip_i12`, **`flip_i12` remains latched `.true.` for every subsequent element in the run**!
- Line `464` executes `if (my_id == 0) call exit(1)` on initialization failure while worker ranks enter collective `MPI_Bcast`, hanging MPI jobs instead of calling `MPI_Abort`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_018`).

---

## 3. Fix Proposals

1. In `particles/mod_ionisation_recombination.f90:54-55`: sample a single uniform random number $u \in [0, 1)$ against total hazard $R_{\text{tot}} = R_{\text{rec}} + R_{\text{ion}}$, $p_{\text{jump}} = 1 - \exp(-R_{\text{tot}}\Delta t)$ (or sub-cycle when $R_{\text{tot}}\Delta t > 0.2$), choosing $+1$ if $u < p_{\text{jump}} R_{\text{ion}} / R_{\text{tot}}$ and $-1$ if $p_{\text{jump}} R_{\text{ion}} / R_{\text{tot}} \le u < p_{\text{jump}}$.
2. Guard `if (allocated(ad%ionisation_energy))` at `mod_particle_evolution.f90:566, 577`; use `n_e_corr` and `max(Gamma_d, 0.d0)` in `mod_particle_wall_interaction.f90:1776-1835`; use a compacted index `k` in `mod_particle_group_id.f90:87`; remove `= .false.` initializer on `flip_i12` (initializing explicitly per element) and call `MPI_Abort` at `mod_fields_hermite_birkhoff.f90:435, 464`.
