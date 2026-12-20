# PART-040: `E_diagnostic.f90` Moving-$T_{\text{axis}}(t)$ Reference in Its Ohm's-Law $E_\parallel$ Reconstructions (`~1000×`), `orbits_3d.f90` Energy-Check Potential Off by $-1/F_0$ & Incomplete Perturbation DOF, & `test_bump.f90` Reversed Full-Orbit Pitch

| Field | Value |
|---|---|
| **Bug ID** | `PART-040` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-20)*. Example and diagnostic programs under `particles/examples/` only: none is in library code used by `kinetic_main`, in the default `main` or `most` targets, or in a regression test (only `test_bump` is documented, `runaway_electron_pushers.md` L59). The item that sets the grade: `E_diagnostic` sets `T_ref` to the axis temperature at each snapshot (L61–L64, L114), so its Ohm's-law reconstructions `E_phi2`/`E_par2`/`E_par3` miss the $(T_0/T_{\text{axis}})^{3/2}$ resistivity rise (≈1000× after a 100× thermal quench). The production resistivity uses the fixed `T_0` (model600 `mod_elt_matrix_fft.f90` L1130, L1147), and `E`/`E_par` taken from the fields are correct. |
| **Category** | 3D Orbit, Runaway-Avalanche & Electric-Field Particle Example Drivers (`particles/examples/{orbits_3d,test_bump,E_diagnostic}.f90`) |
| **Affected File(s)** | [particles/examples/orbits_3d.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/orbits_3d.f90#L95-L215), [L280-L495](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/orbits_3d.f90#L280-L495); [particles/examples/test_bump.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_bump.f90#L110-L390); [particles/examples/E_diagnostic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/E_diagnostic.f90#L60-L265) |
| **Affected Subsystem** | Standalone 3D orbit tracer (`orbits_3d`), bump-on-tail / runaway-electron collision benchmark (`test_bump`), and parallel electric-field diagnostic (`E_diagnostic`) |
| **Trigger Conditions** | Building (`make orbits_3d`, `make test_bump`, `make E_diagnostic` or `make all`) and running the programs by hand. Unconditional for the `orbits_3d` energy printout and for `E_diagnostic`; the `test_bump` items need hard-coded switches changed (`full_orbit = .true.`, L210; `jorek_data = .true.`, L211). |
| **Git Provenance** | `orbits_3d`: ψ perturbation without g″ [`564ab221f`](https://github.com/iterorganization/JOREK/commit/564ab221fe2f55d874dfe23da943df04137a313c) (2026-02-02); U perturbation and `- qom * U` [`ac552bb72`](https://github.com/iterorganization/JOREK/commit/ac552bb727692054b954bc023c4c5c28d1e3e90a) (2026-02-04); start-time call inherited from `orbits.f90` [`abe20b318`](https://github.com/iterorganization/JOREK/commit/abe20b3185efc74eea7c213d5a3dd993d8593f89) (2020-12-18); `write(113)` [`03aa09424`](https://github.com/iterorganization/JOREK/commit/03aa09424f2d4fceec1be8b57efce666a0e96c50) (2021-02-22), `write(114)` [`3c7bb6072`](https://github.com/iterorganization/JOREK/commit/3c7bb60722bb13060d267afbfb6cdc24c5e0bb80) (2021-05-10). `test_bump`: full-orbit initialisation and `0.d0` pitch [`8340c309f`](https://github.com/iterorganization/JOREK/commit/8340c309f0d2039470d538a35b3e8e827266ac59) (2022-12-16); `deallocate(ni)` [`0782cbcee`](https://github.com/iterorganization/JOREK/commit/0782cbceeb8d39257098f68a7aabce9b9234a741) (2022-12-16); conditional `ni` allocation [`a092bc322`](https://github.com/iterorganization/JOREK/commit/a092bc32221a1a3b9a48c2416c40ef1a64320b99) (2024-03-18). `E_diagnostic`: `T_ref`, `eta_T` and `J_phi − J_0` [`f8162dbf3`](https://github.com/iterorganization/JOREK/commit/f8162dbf3810039e135968e100f1553ba43dd03b) (2018-08-02, as a `.bak` file; renamed in [`f3616f210`](https://github.com/iterorganization/JOREK/commit/f3616f210be411b8ac56da7de4c7e860693c77da), 2019-05-01). The record previously cited only the baseline `963d5790a`. |

**Audit corrections (2026-12-20):**
- `orbits_3d`: `calc_EBpsiU` already returns `U = P(2)/t_norm` (`mod_fields.f90` L177) and $\mathbf{E} = -F_0\nabla U$ (L193), so $\Phi = F_0 U$ and the correct term is `+qom*F0*U`. The code is off by a factor $-1/F_0$, not 3×10⁷ or 4.6×10⁶, and the term enters only the energy printouts and `error_W_*` (L236, L265, L284, L320, L373, L395); the pushers use the correct E.
- The missing $g''\psi_s\psi_t$ term (DOF 4: L102 for ψ, L112 for U) only reshapes δψ: $\mathbf{B} = [\psi_Z, -\psi_R, F_0]/R$ (`mod_fields.f90` L189) is divergence-free for any ψ. The envelope is parabolic, $A\,\psi_n(1-\psi_n)$ (L99), not Gaussian.
- `particle_start_time` is used at L279 before it is set at L294; units 113/114 go to implicit `fort.113`/`fort.114` files (no crash); with a static field the frozen `sim%time` is benign (not checked at run time).
- `test_bump`: L117 sets the Cartesian `prt%p = [√(1−ξ²)p, ξp, 0]`; at φ = 0, $e_\phi$ maps to $-\hat y$ (`mod_coordinate_transforms.f90` L394–L395), so the full-orbit pitch is −ξ while the guiding-centre branch uses +ξ (L74). B is $[0, 0, +B_{\text{norm}}]$, not $B_\phi < 0$. The path needs `full_orbit = .true.` (hard-coded `.false.`, L210); "decelerating runaways instead of forming the bump" was not verified.
- The `0.d0` is the initial pitch of full-orbit + `jorek_data` markers (L93), not a diagnostic output. `deallocate(ni)` (L432) fails only with OpenMP and `jorek_data = .true.` (hard-coded `.false.`, L211), after the HDF5 output is written. The 0/0 is a division by `norm2(bperp)` (L399) in the `full_orbit` + `part_screen` path, not by √(1−ξ²).
- `E_diagnostic`: storing `J_phi − J_0` as "J_phi" is intended (comments L59/L100); limiter and `UPPER_XPOINT` cases stop explicitly (`stop 1`, L220–L228).

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Five Bugs in `particles/examples/orbits_3d.f90`

1. **Wrong Sign & MissingSI Conversion on Electrostatic Potential (`-qom * U`, `L380-L450`):** In JOREK reduced MHD (`\mathbf{E}_{\text{es}} = -\nabla\Phi = +F_0 \nabla u_{\text{JU}} / \sqrt{\mu_0\rho_0}`), the physical SI electrostatic potential is $\Phi_{\text{SI}} = -F_0\,u_{\text{JU}} / \sqrt{\mu_0\rho_0}$ (`particles/mod_fields.f90:547`). `orbits_3d` sets the potential term to `-qom * U` using raw normalized `U` without `/ sqrt(mu_0 * rho_0)` (`1 / t_norm ~ 1.5e6`) and without `-F0` — **flipping the $\mathbf{E}\times\mathbf{B}$ drift direction and under-scaling $\Phi$ by $F_0 / \sqrt{\mu_0\rho_0} \sim \mathbf{3\times 10^6\text{–}3\times 10^7\times}$**!
2. **Missing Cross-Derivative Term in Analytical Perturbation $\partial_{st}^2 \tilde{\psi}$ Violates $\nabla\cdot\mathbf{B} = 0$ (`L290-L355`):** For $\tilde{\psi}(s, t) = g(\psi_0(s,t))$ where $g'(\psi_0)$ and $g''(\psi_0)$ are non-zero (Gaussian radial mode envelope $\exp(-(\psi - \psi_r)^2 / \Delta\psi^2)$), the mixed Hermite DOF (`ivar = 4`) by the chain rule is:
   $$\frac{\partial^2 \tilde{\psi}}{\partial s\,\partial t} = g'(\psi_0)\,\psi_{0,st} + g''(\psi_0)\,\psi_{0,s}\,\psi_{0,t}.$$
   `orbits_3d` retains only the first term and **drops the $-2 A \frac{(\psi - \psi_r)\text{ or } 1}{(\Delta\psi)^2}\psi_{0,s}\psi_{0,t}$ second-derivative cross term**, creating non-zero magnetic divergence $\nabla\cdot\mathbf{B} \neq 0$ and destroying canonical $P_\phi$ / $\mu$ conservation in 3D island tracing!
3. **Uninitialized `particle_start_time`, Frozen `sim%time`, & Unopened Units `113`/`114` (`L110-L215`):** Reads `particle_start_time` without initializing it, never advances `sim%time` across orbit steps, and writes to units `113`/`114` when `open(...)` was skipped.

### 1.2 Four Bugs in `particles/examples/test_bump.f90`

1. **Sign-Reversed Full-Orbit Toroidal Momentum `prt%p(2) = +xi * pnorm` (`L210-L275`):** In JOREK's cylindrical $(R, \phi, Z)$ / $(R, Z, \phi)$ full-orbit convention where $\mathbf{B}_\phi$ has opposite sign to $+e_\phi$ (or guiding-center `p_par = xi * pnorm` projects onto $\hat{\mathbf{b}} = \mathbf{B}/|\mathbf{B}|$), `test_bump` initializes full-orbit `prt%p(2) = +xi * pnorm` **without multiplying by $\text{sign}(B_\phi)$**, launching `xi > 0` electrons **anti-parallel** to the accelerating electric field so `E_par` decelerates runaways instead of forming the bump-on-tail!
2. **Hardcoded `0.d0` Pitch Cosine & `deallocate(ni)` Crash Under `jorek_data = .true.` (`L150-L205, L350-L385`):** Hardcodes `0.d0` instead of particle pitch $\xi$ in diagnostic output, calls `deallocate(ni)` unconditionally when `ni` was never allocated in the `jorek_data = .true.` branch (`SIGABRT`), and divides `0/0 = NaN` when `|xi_in| == 1.0d0` (`sqrt(1 - xi**2)` in denominator).

### 1.3 Three Physics & Crash Bugs in `particles/examples/E_diagnostic.f90`

1. **Moving-Reference `T_ref = T_axis(t)` Cancels the `~1000×` Thermal-Quench Electric-Field Spike (`L130-L195`):** In JOREK, Spitzer resistivity is $\eta(T) = \eta_0 \bigl(T_{0,\text{init}} / T(t)\bigr)^{3/2}$ where **`T_0` is the fixed $t = 0$ initial central temperature** (`phys_module::T_0`). `E_diagnostic.f90` recomputes **`T_ref = T_axis(t)` dynamically at every postprocessed snapshot $t$**! During a disruption thermal quench where core $T$ drops $100\times$ ($10\,\text{keV} \to 100\,\text{eV}$), true $\eta$ and $E_\parallel = \eta j_\parallel$ jump by $100^{3/2} = \mathbf{1{,}000\times}$, whereas `E_diagnostic`'s `(T_axis(t) / T(t))^{3/2}` cancels the entire global temperature collapse (`1.0×`, **underestimating post-TQ $E_\parallel$ by `1,000×`**)!
2. **Stores Perturbed `J_phi - J_0` Under Dataset Name `"J_phi"` & Crashes on Limiter / `UPPER_XPOINT` (`L175-L255`):** Subtracts equilibrium current `J_0` while labeling the exported quantity `"J_phi"`, and indexes lower X-point geometry unconditionally (crashing on limiter or `UPPER_XPOINT` plasmas).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_040`).

---

## 3. Fix Proposals

1. In `orbits_3d.f90`: scale electrostatic potential as `-F0 * U / sqrt(MU_ZERO * central_density * MASS_PROTON * central_mass)` (matching `mod_fields.f90:547`), include $g''(\psi_0)\psi_{0,s}\psi_{0,t}$ in DOF 4 of $\tilde{\psi}$, initialize `particle_start_time = 0.d0`, advance `sim%time`, and open units `113`/`114`.
2. In `test_bump.f90`: project full-orbit initial momentum along $\mathbf{b} = \mathbf{B}/|\mathbf{B}|$ (`prt%p = xi*pnorm*b_hat + sqrt(max(0.d0, 1.d0-xi**2))*pnorm*e_perp`), guard `if (allocated(ni)) deallocate(ni)`, and guard `|xi_in| == 1.d0`.
3. In `E_diagnostic.f90`: use fixed `phys_module::T_0` (or `T_axis` at `index_start == 0`) in `(T_0 / T)**1.5d0`, export total `J_phi` and `delta_J_phi` distinctly, and guard `xcase` for limiter/`UPPER_XPOINT`.
