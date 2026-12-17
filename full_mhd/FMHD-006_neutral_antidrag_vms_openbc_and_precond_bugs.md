# FMHD-006: Full-MHD Neutral Recombination Anti-Drag, `model750` VMS Stabilization Cluster, Open-BC & Non-FFT Preconditioner Bugs (`model712` & `model750`)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-006` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical / High — Tier 1–2 (Energy/Momentum Non-Conservation, OOB Memory Corruption, Unstable Open BCs, Broken Preconditioner)** |
| **Category** | Full-MHD Neutrals, VMS, Open BCs, & Assembly (`models/model712/`, `models/model750/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L1618-L1623), [L1805-L1858](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L1805-L1858), [L1918](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L1918), [L2003](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L2003), [L4475](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L4475), [L4808](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L4808), [L5484-L5585](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L5484-L5585), [L5753-L5763](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_elt_matrix_fft.f90#L5753-L5763); [models/model750/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_boundary_matrix_open.f90#L147-L178), [L371-L381](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model750/mod_boundary_matrix_open.f90#L371-L381); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_elt_matrix_fft.f90#L1319-L1324), [L1480-L1519](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_elt_matrix_fft.f90#L1480-L1519), [L3322](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_elt_matrix_fft.f90#L3322); [models/model712/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_boundary_matrix_open.f90#L140-L171), [L308-L318](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model712/mod_boundary_matrix_open.f90#L308-L318) |
| **Affected Models** | `model712`, `model750` (§1.1–§1.2); **all 4 Full-MHD models (`model710`, `model711`, `model712`, `model750`)** for §1.3.1–§1.3.4! |
| **Trigger Conditions** | `with_neutrals = .true.`, opt-in `use_vms` / `use_sc` (default `.false.`), `bc_natural_open = .true.` / `Mach1_openBC = .true.`, `eta_ohmic > 0` during $\Delta\psi$ evolution, or `-DDIRECT_CONSTRUCTION` (off by default) with `n_tor > n_tor_fft_thresh` |
| **Git Provenance** | [`6dfaebacf`](https://github.com/iterorganization/JOREK/commit/6dfaebacf607ab1f792b91b2cc95cc31a3ed4b6e) (2023-05-04 — VMS §1.2); [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (`model750`) & inherited `model710`/`712` commits ([`50c7d660f`](https://github.com/iterorganization/JOREK/commit/50c7d660ff9480b02b49b81824ed00755d1f5474), [`80721fddc`](https://github.com/iterorganization/JOREK/commit/80721fddc348c356dbc753fb163a97d74e9708e6), [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2), [`fea751a8e`](https://github.com/iterorganization/JOREK/commit/fea751a8eb76ce7f5cc9f836d85c51c4cdc4f837), [`d94efc5bd`](https://github.com/iterorganization/JOREK/commit/d94efc5bd6f3f3a57eab1565aee1457c70ba24c3)) for §1.1 & §1.3 |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 Neutral Recombination Anti-Drag in All 3 Velocity Components + Missing Thermal Sink + Wrong `source_neutral` Friction Heating (`model712` & `model750`)
- **All 3 momentum equations** (`model750:1805, 1828, 1858`; `model712:1480, 1497, 1519`) add `+ v * rho0_corr**2 * Srec_T * {UR0, UZ0, Up0}` to the non-conservative momentum RHS, causing runaway acceleration $|\mathbf{u}| \propto \rho^{-1}$ and unbounded kinetic energy growth $E_{\text{kin}} \propto \rho^{-1}$ during recombination (Full-MHD 3-component analogue of `RMHD-002`).
- **Missing recombination ion thermal sink:** Neither `model712` nor `model750` includes `- Ti0 * rho0_corr**2 * Srec_T` in `var_Ti`/`var_T`, causing artificial $T_i \propto \rho^{-1}$ heating during recombination.
- **Wrong friction-heating variable (`model750:1918, 2003`):** Adds `+ (gamma-1)*0.5*vv2 * source_neutral` (the external gas-valve injection rate into the neutral fluid!) instead of `+ (gamma-1)*0.5*vv2 * rho0_corr * rhon0 * Sion_T` (heating plasma at cold valves with zero ionization, while omitting heating where drifted neutrals ionize!).

### 1.2 Catastrophic `model750` VMS Stabilization Cluster (`use_vms` / `use_sc`)
1. **`L4475`:** `if (use_sc) call add_vms_to_elm()` checks `use_sc` instead of `use_vms` (reads uninitialized `vms_*` when `use_sc=.true., use_vms=.false.`, and drops VMS Jacobian when `use_vms=.true., use_sc=.false.`).
2. **`L5585`:** `if(with_neutrals) res(var_rho) = ...` overwrites the plasma continuity residual with the neutral residual (leaving `res(var_rhon) = 0`)!
3. **`L5753-L5754`:** In 1T with impurities, `var_Te == 0`, so `vms_T__p(var_Te)` writes **out of bounds** (`index 0`).
4. **`L5763`:** Uses uninitialized/stale trial-function derivatives `rhon_R/RR/ZZ` instead of test-function `v_R/RR/ZZ`.
5. **`L5497-L5502`:** Completely omits Lorentz force `- (J x B)` from strong-form momentum residuals `res(var_UR/UZ/Up)`, violating residual consistency on every MHD equilibrium ($\nabla p = \mathbf{J}\times\mathbf{B} \Rightarrow \text{res} = +\nabla p \neq 0$)!
6. **`L5484-L5486`:** Dimensionally wrong cylindrical Laplacian (`UR0/R`, `UZ0/R`, `Up0/R` instead of `UR0_R/R`, `UZ0_R/R`, `Up0_R/R`, and `/R` instead of `/R**2` on the $\phi$-derivative cross terms). Also `L5548` multiplies strong-form `res(var_Te)` by test function `v *`, and `L5494` puts an extra factor `R *` on `current_source_Jp`.

### 1.3 Open-Boundary & Preconditioner Bugs (All 4 Full-MHD Models: `model710`, `model711`, `model712`, `model750`)
1. **Non-FFT preconditioner halves `ELM` (`model750:4808`, `model712:3322`, `model711:3036`, `model710:3572` — requires `-DDIRECT_CONSTRUCTION`, off by default in `defaults.mk:300`):** Checks `if (n_tor .le. n_tor_fft_thresh) return` instead of `if (.not. use_fft) return` — whenever `-DDIRECT_CONSTRUCTION` is enabled and a harmonic block has `use_fft = .false.` while `n_tor > n_tor_fft_thresh`, it falls into the FFT finalizer and executes `ELM = 0.5d0 * ELM` (overwriting `RHS` too, though `pc%rhs` is unused for `harmonic_matrix = .true.`).
2. **`element_size_perp` squares `element%size(:,2)` (`model750/mod_boundary_matrix_open.f90:147-178, 421-433`, `model712:140-171, 350-362`, plus `model710`/`711`):** Multiplies `element_size_ij * element_size_perp` where `element_size_perp = ±3*element%size(v, j3)` already includes $d_s d_t$ for `j3 = 4`, giving $3 d_s^2 d_t$ instead of $3 d_s d_t$ in both RHS and trial-function Jacobian `bf_t`. *(Note: `vertex(1) /= 1, 3` is unreachable because `if (direction(2) == 3) return` exits first at `model750:105`/`model712:99`.)*
3. **`Mach1_openBC` repulsive `+zbig` penalty (`model750:371, 491`, `model712:308, 416`, `model711:311-320, 416-445`, `model710:296-305, 399-426`):** Solves $\partial_t u = +z_{\text{big}}(u - u_{\text{target}})$ instead of $-z_{\text{big}}(u - u_{\text{target}})$ — unconditionally unstable under Crank–Nicolson ($|G| = |(M + 0.5\Delta t z_{\text{big}})/(M - 0.5\Delta t z_{\text{big}})| > 1$)!
4. **`Bp0_R`, `Bp0_Z` inverted flux ratio (`model750:1618-1623`, `model712:1319-1324`, `model711:1139-1144`, `model710:1234-1239`):** Uses time-dependent `(psi_bnd - psi_axis)/(ES%psi_bnd_init - ES%psi_axis_init) * psieq_R/Z * dF_dpsi/R` instead of static `Fprofile_R/Z / R` — fails to cancel $J_{\text{pol}}$ by $96\%$ during a current quench when $\Delta\psi = 0.2\,\Delta\psi_{\text{init}}$, corrupting Ohmic heating $\eta_{\text{ohm}} J^2$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_006`).

---

## 3. Fix Proposals

1. Remove `+ v * rho0_corr**2 * Srec_T * {UR0,UZ0,Up0}` (and Jacobians), add recombination thermal sink `- Ti0 * rho0_corr**2 * Srec_T`, and replace `source_neutral` with `rho0_corr * rhon0 * Sion_T` at `model750:1918, 2003`.
2. Fix all 6 VMS items (`use_vms` at `L4475`, `res(var_rhon)` at `L5585`, `var_T` at `L5753-5754`, `v_R/RR/ZZ` at `L5763`, add `-(J x B)` at `L5497-5502`, fix cylindrical Laplacian at `L5484-5486`).
3. Across `model710`–`model750`: change `if (n_tor .le. n_tor_fft_thresh) return` to `if (.not. use_fft) return`; remove extra `element_size_ij` in `R_t/Z_t/eq_t` and `bf_t`; flip `Mach1_openBC` penalty to `-zbig` (RHS) / `+zbig` (ELM); interpolate `Fprofile_R/Z` directly for `Bp0_R/Z` and zero `JR0_A3__p`/`JZ0_A3__p` (`model750:2673, 2683`; `model712:2151, 2161`).
