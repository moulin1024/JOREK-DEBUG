# PART-040: `orbits_3d.f90` Sign-Flipped & Unscaled `-qom * U` (`3×10^7×`) + $\nabla\cdot\mathbf{B} \neq 0$ Mixed-Hermite Drop, `test_bump.f90` Reversed Full-Orbit $p_\parallel$ Sign, & `E_diagnostic.f90` Moving-$T_{\text{axis}}(t)$ Thermal-Quench Cancellation (`~1000×`)

| Field | Value |
|---|---|
| **Bug ID** | `PART-040` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`orbits_3d.f90` Passes Un-Denormalized `-qom * U` [Missing `* F0` & Sign, `~3×10^7×` Wrong Electrostatic Potential!] and Omits `-2*A*psi_s*psi_t/(dpsi)^2` From $\partial_{st}^2\psi$ [Breaking $\nabla\cdot\mathbf{B} = 0$]; `test_bump.f90` Sets Full-Orbit `prt%p(2) = +xi*pnorm` Opposite to `B_phi < 0` [Decelerating Runaways Instead of Accelerating Them!]; & `E_diagnostic.f90` Recomputes `T_ref = T_axis(t)` Every Step, Canceling Thermal-Quench Spitzer $\eta \propto (T_0/T)^{3/2}$ Spike by `~1000×`!)** |
| **Category** | 3D Orbit, Runaway-Avalanche & Electric-Field Particle Example Drivers (`particles/examples/{orbits_3d,test_bump,E_diagnostic}.f90`) |
| **Affected File(s)** | [particles/examples/orbits_3d.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/orbits_3d.f90#L95-L215), [L280-L495](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/orbits_3d.f90#L280-L495); [particles/examples/test_bump.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_bump.f90#L110-L390); [particles/examples/E_diagnostic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/E_diagnostic.f90#L60-L265) |
| **Affected Subsystem** | Standalone 3D orbit tracer (`orbits_3d`), bump-on-tail / runaway-electron collision benchmark (`test_bump`), and parallel electric-field diagnostic (`E_diagnostic`) |
| **Trigger Conditions** | **Unconditional** when running `orbits_3d`, `test_bump`, or `E_diagnostic` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(all 3 files had 0 prior citations; distinct from [PART-009](PART-009_kinetic_gc_conversion_missing_1_over_R_and_pusher_bugs.md) `mod_gc_variational.f90`)* |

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
