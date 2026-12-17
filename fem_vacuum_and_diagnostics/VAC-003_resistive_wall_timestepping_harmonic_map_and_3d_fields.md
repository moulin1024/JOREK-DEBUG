# VAC-003: Resistive-Wall Time-Stepping Order & Missing Variable-$\Delta t$ Gears, STARWALL `sr%i_tor` Harmonic Mismatch, `triang_fields_at_xyz` Zeroing 3D Currents, & `mod_plasma_response` `n_period` Aliasing

| Field | Value |
|---|---|
| **Bug ID** | `VAC-003` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Wrong Wall Eddy-Current Evolution, Cross-Mode Harmonic Coupling, $\ge 50\%$ 3D RMP Error, & Mode Aliasing)** |
| **Category** | Free-Boundary STARWALL / CARIDDI Vacuum & 3D Plasma Response (`vacuum/`, `models/mod_plasma_response.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L746-L766), [L1956-L1975](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L1956-L1975), [L2054-L2065](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L2054-L2065), [L2550-L2581](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L2550-L2581), [L2910-L2962](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L2910-L2962); [vacuum/mod_vacuum_fields.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/mod_vacuum_fields.f90#L344-L358), [L1186-L1207](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/mod_vacuum_fields.f90#L1186-L1207); [models/mod_plasma_response.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_plasma_response.f90#L259-L276), [L477-L578](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_plasma_response.f90#L477-L578); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/jorek2_main.f90#L682-L693) |
| **Affected Models** | All free-boundary STARWALL/CARIDDI runs (`freeboundary = .true.`) for Bugs A–B; Biot-Savart vacuum-field / wall-force / IMAS postprocessors (`jorek2_fields_xyz[_stel]`, `jorek2_wall_forces`, `jorek2_IDS`) for Bugs C–D |
| **Trigger Conditions** | **Bug A (Production):** Free-boundary resistive-wall runs with changing `tstep`, variable-$\Delta t$ Gears, or time-varying coils. **Bug B (Production):** STARWALL response file with skipped harmonics (`n_period > 1` or mode subset). **Bug C (Diagnostic/Postprocessor + Latent MPI):** `wall_fields_at_xyz`/`coil_fields_at_xyz` with 3D currents (postprocessors only); `mag_field_including_vacuum` `my_id = 0` is **latent** (sole caller `jorek2_IDS.f90:89-94` aborts when `n_mpi > 1`). **Bug D (Diagnostic/Postprocessor):** `n_period > 1` in `plasma_fields_at_xyz[_gvec]` (never called in `jorek2_main` time evolution) |
| **Git Provenance** | `c09cf18402` (2017-11-09, `sr%i_tor`), `e864d533de` (2021-04-20, `jz=0`), `7762e76ff9` (2024-10-07, `mod_plasma_response`) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 Resistive-Wall Time-Stepping Uses Step $n$'s `tstep`/`Y_coils0` for Step $n-1$ & Omits Variable-$\Delta t$ Gears ([vacuum_response.f90:L1956-L1975, L2550-L2581, L2910-L2962](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L1956-L1975))
1. **Wrong execution order:** At the start of step $n$, `jorek2_main.f90:682, 693` ALREADY sets `tstep = h_n` and calls `update_response(h_n)`, and `L1961` ALREADY calls `coil_current_source` (overwriting `Y_coils0` with $\mathbf{Y}_{\text{coils}}^n$), **before** `L1971` calls `evolve_wall_currents` to advance step $n-1$'s wall currents! On a $10\times$ $\Delta t$ change, wall decay over step $n-1$ is off by $10\times$, breaking exact algebraic consistency between plasma $\mathbf{B}_{\text{tan}}$ and wall $\mathbf{Y}$.
2. **Missing variable-$\Delta t$ Gears:** `update_response` (`L2911`) and `evolve_wall_currents` (`L2562`) hardcode constant $\zeta = \texttt{time\_evol\_zeta} = 0.5$ and never rescale `dwall_curr`, `dpsibnd_vec`, or `old_dpsibnd_vec` by $h_n / h_{n-1}$. On a $10\times$ step reduction ($h_n / h_{n-1} = 0.1$), the unscaled $\delta\mathbf{Y}^{n-1}$ is $10\times$ too large, injecting an unphysical $\sim 300\%$ overshoot in wall eddy currents!

### 1.2 Compacting `sr%i_tor` Couples JOREK Mode $n$ to the Wrong STARWALL Harmonic ([vacuum_response.f90:L746-L766, L2054-L2065](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/vacuum_response.f90#L746-L766))
When `read_starwall_response` skips harmonics with `mod(n, n_period) /= 0`, it compacts `sr%i_tor(j) = i_starw` and overwrites `sr%n_tor = j`, erasing original slot `i` while the matrices retain full uncompacted stride `sr%n_tor0` (`L2062`). Thus for a full-spectrum STARWALL file (`n=0,1,2`) used with a periodic JOREK run (`n_period = 2`, JOREK modes `n=0, 2`), JOREK's **`n=2`** silently reads STARWALL's **`n=1`** vacuum response, RWM coupling, and RMP coil fields!

### 1.3 `triang_fields_at_xyz` Zeroes All Poloidal/Vertical Wall & Coil Currents *(Diagnostic / Postprocessor)* + Hardcoded `my_id = 0` *(Latent)* ([mod_vacuum_fields.f90:L344-L358, L1186-L1207](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/vacuum/mod_vacuum_fields.f90#L344-L358))
- **Diagnostic / Postprocessor scope (`jorek2_fields_xyz[_stel]`, `jorek2_wall_forces`, `jorek2_IDS` — NOT called in `jorek2_main` time evolution):** `L348-L358` projects divergence-free $\mathbf{K} = \mathbf{n}\times\nabla_S\Phi$ onto $\hat{\mathbf{e}}_\phi$ only (`jz = 0`), violating $\nabla\cdot\mathbf{J} = 0$! For a window-frame RMP coil of width $W$ and height $H$, deleting the vertical legs loses $H^2/(W^2 + H^2)$ of $B_R$ (**50% loss** for square coils, **80% loss** for $H = 2W$!) and eliminates the poloidal-current $\mathbf{K}_{\text{pol}}\times\mathbf{B}_\phi$ field!
- **Latent / currently unreachable with `n_mpi > 1`:** `mag_field_including_vacuum` (`L1186, 1201, 1207`) passes hardcoded `0` instead of `my_id` into `plasma/wall/coil_fields_at_xyz`, which would cause all $P$ MPI ranks to sum slice `0` $P$ times while dropping slices `1..P-1`; currently its sole caller [communication/IMAS/jorek2_IDS.f90:L89-L94](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/communication/IMAS/jorek2_IDS.f90#L89-L94) explicitly aborts (`stop`) whenever `n_mpi > 1`.

### 1.4 `mod_plasma_response.f90`: `n_period > 1` Stretches One Field Period Over $[0, 2\pi)$ *(Diagnostic / Postprocessor)* ([L259-L276, L477-L578](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_plasma_response.f90#L259-L276))
*(Affects postprocessors `jorek2_fields_xyz[_stel]`, `jorek2_wall_forces`, `jorek2_IDS`; never called during `jorek2_main` time evolution.)* `plasma_fields_at_xyz` evaluates `HZ_local` at $\phi = \frac{2\pi(m_p - 1)}{N_\phi n_{\text{period}}}$ (`L260`), yielding $\cos((i_n n_{\text{period}})\phi) = \cos(i_n \phi_{\text{geom}})$ at geometric angle $\phi_{\text{geom}} = \frac{2\pi(m_p - 1)}{N_\phi} \in [0, 2\pi)$ (`L276, L361`) — **aliasing toroidal mode $n \to n / n_{\text{period}}$** (e.g. $n=3$ with `n_period=3` generates an $n=1$ Biot-Savart field!). Identically, `plasma_fields_at_xyz_gvec` (`L477, 575`) places 1-period `HZ_coord` across $[0, 2\pi)$, stretching a 5-period W7-X stellarator into a 1-period torus!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_vac_003`).

---

## 3. Fix Proposals

1. Advance `evolve_wall_currents` at the end of step $n-1$ (or before `update_response(h_n)`/`coil_current_source`) using step $(n-1)$'s `h_prev`, `Y_coils_prev`, and variable-$\Delta t$ Gears $\zeta_{\text{eff}} = \zeta_0 \frac{2h}{h + h_{\text{prev}}}$ with $h/h_{\text{prev}}$ scaling on lagged increments.
2. Store `sr%i_starwall_orig(j) = i` in `read_starwall_response` (broadcast it) and index STARWALL slots via `sr%i_starwall_orig(i_starwall) - 1` across `vacuum_response.f90` (`L2054-2065`, `j_resp` at `L2115-2118`, `det_psibnd_vec` at `L2274-2276`, `response_index` at `L3131`) as well as `diagnostics/boundary_check.f90:155` (which also uses `*sr%n_tor` instead of `*sr%n_tor0`).
3. Remove lines `348-358` from `triang_fields_at_xyz`, and pass actual `my_id` (`MPI_COMM_RANK`) in `mag_field_including_vacuum`.
4. Remove `/ float(n_period)` at `mod_plasma_response.f90:260`, and loop over all `n_period` periods with `delta_phi = 2*PI/(n_plane*n_period)` in `plasma_fields_at_xyz_gvec`.
