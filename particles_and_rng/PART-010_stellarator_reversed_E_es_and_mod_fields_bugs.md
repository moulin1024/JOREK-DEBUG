# PART-010: Stellarator `calc_EBpsiU` Reverses Electrostatic Field $\mathbf{E}_{\text{es}}$ ($200\%$ $\mathbf{v}_{E\times B}$ Reversal & $2\times$ Spurious $E_\parallel$), `calc_vvector` Hardcoded `[1,2,7]`, & `mod_fields_linear` $N\times$ $E_\phi$ Blow-Up

| Field | Value |
|---|---|
| **Bug ID** | `PART-010` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Every Stellarator Particle Has Reversed $\mathbf{E}\times\mathbf{B}$ Drift & Uncancelled $2\times$ Spurious $E_\parallel$)** |
| **Category** | Kinetic Field Evaluation (`particles/mod_fields.f90`, `particles/mod_fields_linear.f90`) |
| **Affected File(s)** | [particles/mod_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L128-L156), [L182-L199](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L182-L199), [L446](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L446), [L534](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L534); [particles/mod_fields_linear.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L85-L89), [L296-L304](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L296-L304), [L492](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L492), [L570](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L570); [particles/diagnostics/mod_particle_diagnostics.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_particle_diagnostics.f90#L518) |
| **Affected Models** | **Live Production:** All `STELLARATOR_MODEL` (`model180`, `model183`) particle runs; CX fluid velocity (`calc_vvector`); Full-MHD particle diagnostics (`calc_EBpsiU`); time-dependent particle tracking with `stop_at_end = .false.` |
| **Trigger Conditions** | **Live Default** for all `STELLARATOR_MODEL` kinetic particle simulations (`calc_EBpsiU`); **Live** for CX reactions (`mod_particle_evolution.f90:423`), Full-MHD particles, and `stop_at_end = .false.` |
| **Git Provenance** | `STELLARATOR_MODEL` field extension in `mod_fields.f90` ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 Opposite Sign of Electrostatic Field $\mathbf{E}_{\text{es}}$ in `STELLARATOR_MODEL` `calc_EBpsiU` ([particles/mod_fields.f90:L182-L190](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L182-L190))
```fortran
#if STELLARATOR_MODEL
  chi = get_chi(R,Z,phi,fields%node_list,fields%element_list,i_elm,st(1),st(2))
  B = (/ chi(1,0,0)      + (psi_Z*chi(0,0,1) - psi_phi*chi(0,1,0))/(F0*R), &
         chi(0,1,0)      - (psi_R*chi(0,0,1) - psi_phi*chi(1,0,0))/(F0*R), &
         chi(0,0,1)/R    + (psi_R*chi(0,1,0) - psi_Z * chi(1,0,0))/F0         /)
  E = [-U_R, -U_Z, -U_phi*R_inv]/t_norm                                           ! BUG: OPPOSITE SIGN!
  E = E - P_time(1)/F0*(/ chi(1,0,0), chi(0,1,0), chi(0,0,1)*R_inv /)
```
In `model183`, $\mathbf{B}_v = \nabla\chi$, $\mathbf{A} = \mathbf{A}_v + \frac{\psi}{F_0}\nabla\chi$, and the velocity potential $\Phi$ (`P(2)`) has the **opposite sign** from tokamak $u$ ($\Phi = -F_0 u = -\phi_{\text{es}}$):
1. `models/model183/mod_equations.f90:231, 388, 613`, `jorek2vtk.f90:1355-1360`, and `mod_energy3D.f90:136-138` all define $\mathbf{v}_{E\times B}^{\text{MHD}} = +\frac{\nabla\Phi \times \mathbf{B}_v}{B_v^2}$ (which in the tokamak limit $\chi = F_0\phi$ gives $(+\frac{R}{F_0}\Phi_Z, -\frac{R}{F_0}\Phi_R, 0)$ vs tokamak $(-Ru_Z, +Ru_R, 0) \implies \Phi = -F_0 u$).
2. Ideal MHD induction (`model183/mod_equations.f90:240`) is $\partial_t(\psi/F_0) = +\frac{\mathbf{B}\cdot\nabla\Phi}{B_v^2}$.

Since $\mathbf{B}\cdot\nabla\chi = B_v^2$, Faraday's law $\mathbf{E} = \mathbf{E}_{\text{es}} - \frac{\partial_t\psi}{F_0}\nabla\chi$ satisfies ideal MHD $\mathbf{E}\cdot\mathbf{B} = 0$ and $\mathbf{E}_{\text{es}}\times\mathbf{B}_v / B_v^2 = \mathbf{v}_{E\times B}^{\text{MHD}}$ **if and only if $\mathbf{E}_{\text{es}} = +\nabla\Phi / t_{\text{norm}}$**! With `L189`'s minus sign:
- Every stellarator kinetic particle's $\mathbf{E}\times\mathbf{B}$ drift is **reversed ($-\mathbf{v}_{E\times B}^{\text{MHD}}$, 200% vector error)**!
- Instead of cancelling in ideal MHD, the parallel electric field **doubles**: $\mathbf{E}_{\text{code}}\cdot\mathbf{B} = -2\,(\mathbf{B}\cdot\nabla\Phi)/t_{\text{norm}} \neq 0$, injecting massive unphysical parallel acceleration on every tracked ion/electron!
- *(Related)* `mod_particle_diagnostics.f90:518` computes `E_tot = E + q*F0*U`, which under `STELLARATOR_MODEL` has both the wrong sign and a spurious factor of `F0` (should be `E - q*U`).

### 1.2 `mod_fields.f90` `calc_vvector` Hardcoded `[1,2,7]`, Uninitialized Full-MHD `psi`/`U`, & Negative `P(3)` in `calc_NjTj`
- **`calc_vvector` (`L534`, live caller `mod_particle_evolution.f90:423`):** Hardcodes `i_var(3) = [1, 2, 7]` instead of `[var_psi, var_u, var_vpar]`, reading the wrong variable (e.g. `Te`/`rhoimp` or OOB) whenever `var_vpar /= 7` (and ignoring `STELLARATOR_MODEL`/`fullmhd`).
- **`fullmhd` `calc_EBpsiU` (`L128-156`):** Leaves `intent(out)` `psi` and `U` completely uninitialized (corrupting $P_\phi$, $\psi_n$, and total energy in diagnostics/projections) and ignores `flag_zero_dpsidt`.
- **`calc_NjTj` (`L446`):** Uses raw `P(3)` (`var_rhoimp`) without `max(P(3), 0.d0)`, allowing negative impurity densities from FEM Gibbs oscillations.

### 1.3 `mod_fields_linear.f90`: `stop_at_end = .false.` Inflates $E_\phi$ by Restart Stride $N$ + MPI Deadlock ([L85-L89, L296, L492, L570](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L492))
When `stop_at_end = .false.` reaches the final restart file, `L492` flips `f%static = .true.` while `node%deltas` still holds the $N$-step difference `values(t_next) - values(t_prev)`. Subsequent `do_interp_PRZ_1/2` calls (`L88, L570`) then divide that $N$-step delta by `dt = 1/t_jorek` (single fluid step), inflating $E_\phi = -\partial_t\psi/R$ by the restart stride **$N$ ($10\text{–}100\times$!)**. Additionally, `last_file_before_time` (`L296`) returns inside `if (my_id == 0)` before `MPI_Bcast` at `L304` $\implies$ MPI deadlock.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_010`).

---

## 3. Fix Proposals

1. In `particles/mod_fields.f90:189`: change `E = [-U_R, -U_Z, -U_phi*R_inv]/t_norm` to `E = [+U_R, +U_Z, +U_phi*R_inv]/t_norm` (and fix `mod_particle_diagnostics.f90:518` under `#if STELLARATOR_MODEL` to `particle%E - particle%q * U`).
2. Use `[var_psi, var_u, var_vpar]` (guarded by `with_vpar`) in `calc_vvector`; assign `psi = A3; U = 0.d0` and honor `flag_zero_dpsidt` in `fullmhd` `calc_EBpsiU`; clamp `max(P(3), 0.d0)` in `calc_NjTj`.
3. In `mod_fields_linear.f90`: zero `deltas` (or preserve `time_next - time_prev`) when freezing at the final restart file, and broadcast the found-flag before returning in `last_file_before_time`.
