# PART-008: Broken Parallel Filter & Dirichlet BCs in `mod_coupled_projection`, $M\times$ Over-Counting of `rep`/`epf` Feedback, `mod_projection_functions` (6 Bugs), & `mod_radiation` $10^{20}\times$ Error

| Field | Value |
|---|---|
| **Bug ID** | `PART-008` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Field-Aligned Modes Damped $\propto n^4$; $M\times$ Inflated RE/EP MHD Coupling; $10^{20}\text{–}10^{26}\times$ Projection Errors)** |
| **Category** | Kinetic-to-Fluid Coupling & Projection (`particles/`) |
| **Affected File(s)** | [particles/diagnostics/mod_coupled_projection.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/diagnostics/mod_coupled_projection.f90#L280-L289), [L455-L505](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/diagnostics/mod_coupled_projection.f90#L455-L505), [L645-L684](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/diagnostics/mod_coupled_projection.f90#L645-L684); [particles/mod_particle_evolution.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_evolution.f90#L118-L134), [L852-L853](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_evolution.f90#L852-L853); [particles/projection_functions/mod_projection_functions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/projection_functions/mod_projection_functions.f90#L78), [L117](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/projection_functions/mod_projection_functions.f90#L117), [L135](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/projection_functions/mod_projection_functions.f90#L135), [L194](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/projection_functions/mod_projection_functions.f90#L194), [L211-L214](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/projection_functions/mod_projection_functions.f90#L211-L214), [L240](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/projection_functions/mod_projection_functions.f90#L240); [particles/projection_functions/mod_radiation.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/projection_functions/mod_radiation.f90#L36-L48) |
| **Affected Models** | Kinetic-MHD coupled simulations (`rep`, `epf`, `ncs`, `ics`) and neutral/radiation projectors |
| **Trigger Conditions** | `filter_parallel > 0` or Dirichlet BCs in `mod_coupled_projection`; multi-subcycle `M = nstep_inner_loop / inner_stepsize > 1` with `rep`/`epf`; any caller of `mod_projection_functions` or `proj_Lz` (`model500/555`) |
| **Git Provenance** | `9e78d04a96` (2025-10-08, `filter_parallel`), `962c57790e` (2025-11-26, `rep`/`epf` normalization) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 `mod_coupled_projection.f90`: Broken Parallel Filter & Broken Dirichlet BCs
- **Parallel filter (`L455, 482, 494, 502-504`):** Both the direct-sum path and the FFT path factor `HZ_p` ($\partial_\phi H_m$) outside the **entire** `Bgrad_v_star = (F0/R^2 * v + [v, psi]/R)` instead of multiplying ONLY the toroidal term by `HZ_p` and the poloidal bracket by `HZ`!
  - For $n = 0$ ($\partial_\phi H_1 \equiv 0$), the parallel filter **vanishes identically**!
  - For a strictly **field-aligned** mode $f(\theta, \phi) = \cos(m\theta - n\phi)$ ($m = qn$, true $\mathbf{B}\cdot\nabla f \equiv 0$), the buggy operator multiplies the poloidal derivative by $n$ and phase-shifts by $90^\circ$, yielding $\langle(\mathbf{B}\cdot\nabla f)_{\text{bug}}^2\rangle / (B_\phi/R)^2 = \frac{1}{2}(n^2 + n^4)$ ($1$ for $n=1$, $10$ for $n=2$, $325$ for $n=5$, $5{,}050$ for $n=10$) — **aggressively damping field-aligned physical structures $\propto n^4$**!
- **Dirichlet BCs (`L280-289, 649-681`):** Hardcodes `do k = 1, 2` and `nz_bnd += 4/8` in a coupled `n_tor`-harmonic matrix: writes **out of bounds** (`n_AA + 1`) when `n_tor == 1`, leaves all harmonics $k \ge 3$ unconstrained when `n_tor >= 3` (breaking $\cos/\sin$ rotational invariance), and uses `elseif` at `L665` skipping corner nodes' second BC set!

### 1.2 $M\times$ Over-Counting of `rep` & `epf` Fluid-Coupling Feedback ([mod_particle_evolution.f90:L118-L134, L852-L853](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_evolution.f90#L118-L134))
In `particles/kinetic_main.f90:352-377`, `jorek_feedback%rhs` is zeroed once per fluid step, then `evolve_particle_group` is called $M = \texttt{sim\%nstep\_inner\_loop} / \texttt{inner\_stepsize}$ times with `nstep_part_adj = inner_stepsize`. Whereas `ncs`/`ics` divide by the full fluid step (`sim%tstep_fluid_si / tstep_part_adj = sim%nstep_inner_loop`), `rep` divides only by `nstep_part_adj` (`L119`) and `epf` divides only by `nstep_part_adj / proj_collection_period` (`L852-L853`, also dividing by `0` if `nstep_part_adj < proj_collection_period`!), and then both **accumulate with `+`** across all $M$ calls — **inflating $j_\phi, P_\parallel, P_\perp, \boldsymbol{\Pi}_{\text{EP}}, \rho_{\text{EP}}$ coupled back into MHD by factor $M$** whenever $M > 1$!

### 1.3 Six Bugs in `mod_projection_functions.f90` + $10^{20}\times$ Unit Bug in `mod_radiation.f90`
- `mod_projection_functions.f90`: (a) `L135` passes `pa%q + 1` to `SCD` (0-indexed $\Rightarrow 10^{-60}$ zeroes H/D ionization!), (b) `L194` `CCD * CENTRAL_DENSITY` ignores local `n_e` and is **$10^{20}\times$ too small**, (c) `L117` leaves uncancelled `central_mass * ATOMIC_MASS_UNIT` in denominator (**$3\times 10^{26}\times$ too large**), (d) `L78` omits `(\gamma - 1)` and multiplies by `rho(1)` instead of $1$ or $1/\rho(1)$, (e) `L211-214` inverts CX energy sign (`v_local^2 - v_n^2` heats hot plasma with cold neutrals!) and uses $2 k_B T_e/m$ instead of $3 k_B T_i/m$, (f) `L240` inverts CX momentum sign (`-pa%v`).
- `mod_radiation.f90:38, 48`: `n_n = P(1)` omits `* central_density * 1.d20`, making charge-exchange impurity radiation `PRC * n_n` **$10^{20}\times$ too small**!
- *(Also `mod_particle_evolution.f90:465-466`: CX probability uses `n_e, T_e` instead of `n_i, T_i`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_008`).

---

## 3. Fix Proposals

1. In `mod_coupled_projection.f90`: split `Bgrad` into toroidal $T = \frac{F_0}{R^2} v$ (`* HZ_p`) and poloidal $P = \frac{1}{R}[v, \psi]$ (`* HZ`), matching `mod_uncoupled_projection.f90:537-561`; loop `do k = 1, n_tor` with `2*n_tor`/`4*n_tor` allocations and replace `elseif` at `L665` with `endif; if (...)`.
2. In `mod_particle_evolution.f90`: normalize `rep` by `real(sim%nstep_inner_loop, 8)` and `epf` by total collections across the full fluid step (guarding `iterations == 0`).
3. Fix all 6 lines in `mod_projection_functions.f90` (`pa%q`, `CCD * n_e`, remove `central_mass*AMU`, `(gamma-1)/rho(1)`, `v_n^2 - 3 kT_i/m`, `+pa%v`), and multiply `n_n = P(1) * central_density * 1.d20` in `mod_radiation.f90:38`.
