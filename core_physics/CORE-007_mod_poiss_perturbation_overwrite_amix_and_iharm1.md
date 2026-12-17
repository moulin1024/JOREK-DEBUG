# CORE-007: `mod_poiss.f90` Overwrites Perturbation Solves (`itype=1,2,3,-2`), Applies GS `amix` to Linear Projections ($-25\%$ to $-100\%$), & Hardcoded `i_harm=1` Across 13 RMHD Models

| Field | Value |
|---|---|
| **Bug ID** | `CORE-007` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 ($-25\%$ to $-100\%$ Initial Equilibrium/Flow Corruption & Zero $u_{n>0}$ Perturbation Across 13 RMHD Models)** |
| **Category** | Shared Equilibrium & Linear Projection Solver (`models/mod_poiss.f90`, `models/model*/initial_conditions.f90`) |
| **Affected File(s)** | [models/mod_poiss.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L231), [L785-L815](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L785-L815); [models/element_matrix_poisson.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_poisson.f90#L93); [models/element_matrix_poisson_inverse.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_poisson_inverse.f90#L90); [models/element_matrix_GS_inverse.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_inverse.f90#L90); [models/model600/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initial_conditions.f90#L264-L296) (and 12 sibling RMHD models) |
| **Affected Models** | All JOREK models (`mod_poiss.f90`); 13 RMHD models (`002, 003, 004, 303, 305, 306, 307, 333, 401, 500, 501, 502, 600`) for hardcoded `i_harm = 1` |
| **Trigger Conditions** | **Live Default:** 3D RMHD `n_tor > 1` perturbation init (`u_{n>0} = 0` while `w_{n>0} /= 0`) & `n_tor = 2, tauIC /= 0`. **Live Opt-In:** Any run with `amix > 0` (widely used in high-$\beta$ runs & 5 regtests) combined with `n_order >= 5`, `forceSDN`, or `tauIC /= 0` |
| **Git Provenance** | Legacy `mod_poiss` & RMHD `initial_conditions` ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Description & Mathematical Proof

In [models/element_matrix_poisson.f90:L93](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_poisson.f90#L93), [element_matrix_poisson_inverse.f90:L90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_poisson_inverse.f90#L90), and [element_matrix_GS_inverse.f90:L90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_inverse.f90#L90), ALL linear Poisson/GS solves explicitly solve in **perturbation form** for $\delta f = f_{\text{exact}} - f_{\text{old}}$ (`! solve for perturbation only`), just like `itype = 0` projection. Yet [models/mod_poiss.f90:L231, L790-L814](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L785-L815) applies nonlinear Grad–Shafranov Picard under-relaxation `amix_used = amix` to EVERY `itype` AND **overwrites** `values` instead of adding `rhs_vec` for `itype = 1, 2, 3, -2`:

```fortran
elseif (itype .eq. 0) then
  node_list%node(i)%values(1,k,ivar_out) = node_list%node(i)%values(1,k,ivar_out) + (1.d0 - amix_used) * rhs_vec%val(index)
...
else  ! itype = 1, 2, 3, -2: ALL solve for perturbation delta_f = f_exact - f_old!
  node_list%node(i)%deltas(i_harm,k,ivar_out) = node_list%node(i)%values(i_harm,k,ivar_out) - rhs_vec%val(index)
  node_list%node(i)%values(i_harm,k,ivar_out) = amix_used * node_list%node(i)%values(i_harm,k,ivar_out) &
                                              + (1.d0 - amix_used) * rhs_vec%val(index)
endif
```

Simultaneously, **13 RMHD `initial_conditions.f90` files** (`model002, 003, 004, 303, 305, 306, 307, 333, 401, 500, 501, 502, 600`; only `model199` passes `in`) hardcode harmonic `1` inside `do in = 2, n_tor`:
```fortran
do in = 2, n_tor
  ...
  call Poisson(my_id, 1, ..., var_w, var_u, 1, ...)  ! BUG: hardcoded harmonic 1 instead of in!
enddo
```

### Quantitative Physical Impact
1. **One-shot linear projections (`itype = 0`, `amix > 0`):** Every equilibrium profile projected from zero (`rho, T, Ti, Te, zj, Vpar, rhon` for `n_order >= 5`, Full-MHD `Fprof_eq`, `forceSDN` symmetrization) is scaled by $(1 - a)$ — **$-25\%$ to $-50\%$ error** for typical `amix = 0.25–0.50`!
2. **Default `amix = 0` in all 13 RMHD models (`n_tor > 1`):**
   - Non-axisymmetric velocity perturbations $u_{n>0}$ are **never solved** ($u_{n>0} \equiv 0$ while $w_{n>0} \neq 0$, violating $w = \Delta_{\text{pol}} u$ at $t=0$).
   - With `tauIC /= 0` and `n_tor = 2`: `in = 2` solves on `i_harm = 1` where $\delta u_{n=0} = 0$, **overwriting $u_{n=0}$ to `0.0` (`-100%` error!)**; on odd `n_tor`, the boundary value $u_{\text{dia}}|_{\partial\Omega} = -\tau_{\text{IC}}\rho_1 T_{i,1}$ is wiped to `0`.
3. **With `amix > 0` and `tauIC /= 0`:** Each of the $k = n_{\text{tor}} - 1$ calls to `itype = 1` on `i_harm = 1` iterates $u_j = (2a - 1)u_{j-1} + (1 - a)^2 \tilde{u}_{\text{dia}} \to \frac{1-a}{2}\tilde{u}_{\text{dia}}$:
   - `amix = 0.25, n_tor = 3`: $u_{\text{final}}/\tilde{u}_{\text{dia}} = \mathbf{0.53125}$ (**$-46.9\%$** error in initial diamagnetic flow).
   - `amix = 0.25, n_tor = 13`: $u_{\text{final}}/\tilde{u}_{\text{dia}} = \mathbf{0.3752}$ (**$-62.5\%$** error).
   - `amix = 0.50, any n_tor >= 2`: $u_{\text{final}}/\tilde{u}_{\text{dia}} = \mathbf{0.2500}$ (**$-75.0\%$** error).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_007`).

---

## 3. Fix Proposal

1. In [models/mod_poiss.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L231): set `amix_used = 0.d0` by default and apply `amix` / `amix_freeb` **only** inside `if (itype .eq. -1)`.
2. At [models/mod_poiss.f90:L811-L813](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L810-L814): update perturbation solves additively: `deltas = rhs_vec%val(index)` and `values = values + rhs_vec%val(index)`.
3. In all 13 RMHD `initial_conditions.f90` files, replace hardcoded harmonic `1` with `in` in the `do in = 2, n_tor` `call Poisson(...)` statement.
