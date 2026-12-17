# CORE-004: Limiter Equilibrium `psi_bnd` Clamped to `0.d0`, 2T Free-Boundary Current Feedback Missing `Ti_0/Te_0` Scaling, and `n_jropes` RHS Overwrite

| Field | Value |
|---|---|
| **Bug ID** | `CORE-004` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **High — Tier 1 (Collapses Non-Zero-Offset Limiter Equilibria; Distorts 2T Free-Boundary $\beta_p$)** |
| **Category** | Grad-Shafranov Equilibrium Solver (`models/equilibrium.f90`, `models/element_matrix_GS_perturbation.f90`) |
| **Affected File(s)** | [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L203), [L263-L289](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L263-L289), [L309-L315](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L309-L315), [L400-L427](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L400-L427), [L522-L552](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L522-L552); [models/element_matrix_GS_perturbation.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/element_matrix_GS_perturbation.f90#L132-L142), [L170-L177](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/element_matrix_GS_perturbation.f90#L170-L177) |
| **Affected Models** | All tokamak MHD models using `equilibrium()` |
| **Trigger Conditions** | **Bug A:** `xpoint = .false.` with $\psi_{\text{lim}} > 0$ ($\psi_{\text{axis}} < \psi_{\text{lim}}$) or $\psi_{\text{lim}} < 0$ ($\psi_{\text{axis}} > \psi_{\text{lim}}$). **Bug B:** `with_TiTe = .true.`, `freeboundary_equil = .true.`, `newton_GS_freebnd = .false.`, analytical $T_i/T_e$. **Bug C:** `n_jropes > 0` |
| **Git Provenance** | `8d76395034` (2018-10-25, Javier Artola) |

---

## 1. Detailed Bug Description

### Bug A: Limiter `psi_bnd` Clamped Against Hardcoded `0.d0` ([equilibrium.f90:L263, L279-L289](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L263-L289) & [L400, L416-L427](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L400-L427))
```fortran
ES%psi_bnd = 0.d0
if (xpoint2) then ... endif
if (.not. xpoint2) then
  if (ES%axis_is_psi_minimum) then
    ES%psi_bnd = min(ES%psi_lim, ES%psi_bnd)   ! BUG: ES%psi_bnd is ALWAYS 0.d0 here!
  else
    ES%psi_bnd = max(ES%psi_lim, ES%psi_bnd)   ! BUG: ES%psi_bnd is ALWAYS 0.d0 here!
  endif
endif
```

### Bug B: 2T Analytical Free-Boundary Current Feedback Never Scales `Ti_0, Ti_1, Te_0, Te_1` ([equilibrium.f90:L203, L309-L315](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L309-L315))
`FF_0`, `FF_1`, `T_0`, `T_1` are scaled by `current_FB_fact`, while `temperature_i.f90` and `temperature_e.f90` (analytical profiles) read `Ti_0, Ti_1, Te_0, Te_1` — leaving $p'$ unscaled relative to $FF'$!

### Bug C: Current-Rope (`n_jropes`) GS RHS Overwrite vs. Addition & $0/0$ NaN ([element_matrix_GS_perturbation.f90:L170-L177](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/element_matrix_GS_perturbation.f90#L170-L177) & [equilibrium.f90:L522-L552](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equilibrium.f90#L522-L552))
- `element_matrix_GS_perturbation.f90:174` assigns `rhs_ij = current_jropes(nj) * ...` (overwriting background $FF'/R - R p'$ and earlier ropes), while `equilibrium.f90:552` **adds** `+ zjz` to nodal `values(1,1,3)`, violating $\Delta^*\psi = j$ at $t=0$.
- `equilibrium.f90:523` divides by `rr = sqrt((R-R_j)^2 + (Z-Z_j)^2)`, producing `0/0 = NaN` if a node sits on the rope center.
- `element_matrix_GS_perturbation.f90:132-142` retains an obsolete `fact_private = -1.d0` Jacobian sign flip after `density`/`temperature`/`ffprime` removed reflection.

---

## 2. Mathematical Proof

1. **Bug A:** Since `if (xpoint2)` and `if (.not. xpoint2)` are disjoint, `ES%psi_bnd = 0.d0` on entry to `L283`. Whenever a free-boundary or GEQDSK limiter plasma has positive PF flux offset ($\psi_{\text{lim}} > 0$, $\psi_{\text{axis}} < \psi_{\text{lim}}$), `min(psi_lim, 0.d0) = 0.d0` truncates the plasma at $\psi = 0$ — and if $\psi_{\text{axis}} > 0$, makes $\Delta\psi = \psi_{\text{bnd}} - \psi_{\text{axis}} < 0$, inverting $\psi_N \le 0$ and collapsing the equilibrium profiles!
2. **Bug B:** In $\Delta^*\psi = FF' - R^2 p'$, scaling $FF'$ by $c = \texttt{current\_FB\_fact}$ while leaving $p' \propto (T_{i,0} + T_{e,0})$ unscaled distorts poloidal beta by $\beta_p^{\text{code}} = \beta_p^{\text{target}} / c$ and breaks `T_0 == Ti_0 + Te_0`.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_004`).

---

## 4. Impact Analysis

- Breaks free-boundary limiter equilibrium construction whenever PF coils produce non-zero flux offset at the limiter (and overwrites `psi_bnd` post-convergence at `L421-424`, corrupting initial `zj` and `q_profile`).
- Alters equilibrium $\beta_p$, Shafranov shift, and current profile in 2T free-boundary Picard runs with analytical $T_i, T_e$.

---

## 5. Fix Proposal

1. Replace `L281-286` with `ES%psi_bnd = ES%psi_lim` and `L419-424` with `psi_bnd = psi_lim` in `models/equilibrium.f90`.
2. Save `Ti_0_old, Ti_1_old, Te_0_old, Te_1_old` at `L203` and scale them by `current_FB_fact` when `with_TiTe = .true.` at `L313-315`.
3. Change `element_matrix_GS_perturbation.f90:174` to `rhs_ij = rhs_ij + ...`, differentiate $(1 - r^2/w^2)^2$ in Cartesian coordinates without `/rr` in `equilibrium.f90:522-550`, and remove obsolete `fact_private = -1.d0` at `element_matrix_GS_perturbation.f90:132-142`.
