# CORE-004: Limiter Equilibrium `psi_bnd` Clamped to `0.d0`, 2T Free-Boundary Current Feedback Missing `Ti_0/Te_0` Scaling, and `n_jropes` RHS Overwrite

| Field | Value |
|---|---|
| **Bug ID** | `CORE-004` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2** *(confirmed on 2026-12-19; borderline `T1`)*. Bug A is a silent error in free-boundary limiter equilibria, but only when the free-boundary flux offset gives $\psi_{\text{lim}} > 0$ (axis at the flux minimum). No test is shown to reach that case, and `freeb_equil_iterate_area` bypasses it; a realistic triggering case would make this `T1` under the free-boundary rule. Bug B shifts the pressure/current balance of 2T free-boundary equilibria with analytical temperature profiles; Bug C is limited to `n_jropes > 0` (models `002`/`003`/`004`/`600`). |
| **Category** | Grad-Shafranov Equilibrium Solver (`models/equilibrium.f90`, `models/element_matrix_GS_perturbation.f90`) |
| **Affected File(s)** | [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L203), [L263-L289](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L263-L289), [L309-L315](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L309-L315), [L400-L427](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L400-L427), [L522-L552](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L522-L552); [models/element_matrix_GS_perturbation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L132-L142), [L170-L177](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L170-L177) |
| **Affected Models** | Bug A: free-boundary limiter equilibria (any model calling `equilibrium()`); Bug B: 2T models in free boundary (`model600` with `with_TiTe`, `401`, `502`, `711`, `712`, `750`); Bug C: models whose namelist reads `n_jropes` (`002`/`003`/`004`/`600`) |
| **Trigger Conditions** | **Bug A:** free-boundary limiter equilibrium (`freeboundary_equil`, `xpoint = .false.`) with $\psi_{\text{lim}} > 0$ ($\psi_{\text{axis}} < \psi_{\text{lim}}$) or $\psi_{\text{lim}} < 0$ ($\psi_{\text{axis}} > \psi_{\text{lim}}$); bypassed by `freeb_equil_iterate_area`. The fixed-boundary loop was fixed in 2024 (`99a29297b`). **Bug B:** `with_TiTe = .true.`, `freeboundary_equil = .true.`, analytical $T_i/T_e$ with `newton_GS_freebnd = .false.` (default `.true.`) OR `cte_current_FB_fact > -1.d90`. **Bug C:** Opt-in `n_jropes > 0` (default `0`) |
| **Git Provenance** | **Bug A:** [`9716283f5`](https://github.com/iterorganization/JOREK/commit/9716283f56ad852086c3ea5fa0891e4d852f7d25) (2010-12-08, the first free-boundary solver: `psi_bnd = 0.d0` followed by `min(psi_lim, psi_bnd)`); post-convergence block [`93aa0810f`](https://github.com/iterorganization/JOREK/commit/93aa0810f1d328dc4f011d8f514e21130eb4ab31) (2021-01-15, IMAS-3480). [`247fa18c4`](https://github.com/iterorganization/JOREK/commit/247fa18c4188222eebff691cb2250ae264443073) (2018-12-21) only split the X-point and limiter branches and added the `max` branch; [`99a29297b`](https://github.com/iterorganization/JOREK/commit/99a29297bb383212e3ba4a3466901bf03b7c7f06) (2024-11-28) fixed only the fixed-boundary loop (L143). **Bug B:** [`d6f403dce`](https://github.com/iterorganization/JOREK/commit/d6f403dce3ab11e481fe6b9177335f1d7eb7c107) (2016-12-15, including the unscaled restart path); the previously cited `a75380f5a` (2021-01-11) only moved the block. **Bug C:** [`9f9e67ba7`](https://github.com/iterorganization/JOREK/commit/9f9e67ba7c520254397f6892f27fea20237f51d3) (2021-11-08). |

---

## 1. Detailed Bug Description

### Bug A: Limiter `psi_bnd` Clamped Against Hardcoded `0.d0` ([equilibrium.f90:L263, L279-L289](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L263-L289) & [L400, L416-L427](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L400-L427))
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

### Bug B: 2T Analytical Free-Boundary Current Feedback Never Scales `Ti_0, Ti_1, Te_0, Te_1` ([equilibrium.f90:L203, L309-L315](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L309-L315))
`FF_0`, `FF_1`, `T_0`, `T_1` are scaled by `current_FB_fact`, while `temperature_i.f90` and `temperature_e.f90` (analytical profiles) read `Ti_0, Ti_1, Te_0, Te_1` — leaving $p'$ unscaled relative to $FF'$!

### Bug C: Current-Rope (`n_jropes`) GS RHS Overwrite vs. Addition & $0/0$ NaN ([element_matrix_GS_perturbation.f90:L170-L177](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L170-L177) & [equilibrium.f90:L522-L552](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L522-L552))
- `element_matrix_GS_perturbation.f90:174` assigns `rhs_ij = current_jropes(nj) * ...` (overwriting background $FF'/R - R p'$ and earlier ropes), while `equilibrium.f90:552` **adds** `+ zjz` to nodal `values(1,1,3)`, violating $\Delta^*\psi = j$ at $t=0$.
- `equilibrium.f90:523` divides by `rr = sqrt((R-R_j)^2 + (Z-Z_j)^2)`, producing `0/0 = NaN` if a node sits on the rope center.
- `element_matrix_GS_perturbation.f90:132-142` retains an obsolete `fact_private = -1.d0` Jacobian sign flip and `psi_norm = 2.d0 - psi_norm` reflection after `density`/`temperature`/`ffprime` removed reflection (Jacobian-only; RHS unaffected). *(Bonus: `communication/broadcast_phys.f90:1698-1699` unpacks `Z_jropes` twice and never unpacks `w_jropes` on non-root MPI ranks. Latent: the GS assembly runs on the root rank only, `mod_poiss.f90` L105 and `MPI_COMM_SELF` at L209.)*

---

## 2. Mathematical Proof

1. **Bug A:** Since `if (xpoint2)` and `if (.not. xpoint2)` are disjoint, `ES%psi_bnd = 0.d0` on entry to `L283`. Whenever a free-boundary limiter plasma has a positive PF flux offset ($\psi_{\text{lim}} > 0$, $\psi_{\text{axis}} < \psi_{\text{lim}}$), `min(psi_lim, 0.d0) = 0.d0` truncates the plasma at $\psi = 0$ — and if $\psi_{\text{axis}} > 0$, makes $\Delta\psi = \psi_{\text{bnd}} - \psi_{\text{axis}} < 0$, inverting $\psi_N \le 0$ and collapsing the equilibrium profiles!
2. **Bug B:** In $\Delta^*\psi = FF' - R^2 p'$, scaling $FF'$ by $c = \texttt{current\_FB\_fact}$ while leaving $p' \propto (T_{i,0} + T_{e,0})$ unscaled distorts poloidal beta by approximately $\beta_p^{\text{code}} \approx \beta_p^{\text{target}} / c$ ($c$ itself differs between the buggy and the correct run). The GS solution still balances forces with the user's $T_i$/$T_e$, and the restart path is equally unscaled (`mod_import_restart.f90` L544–L547, L1999–L2002), so the run stays self-consistent. No code enforces or uses a `T_0 == Ti_0 + Te_0` invariant.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_004`).

---

## 4. Impact Analysis

- Breaks free-boundary limiter equilibrium construction when PF coils produce a positive flux offset at the limiter (and overwrites `psi_bnd` post-convergence at `L421-424`; `zj` is filled only in reduced MHD and `q_profile` only with `nice_q`). The post-convergence clamp is harmless in fixed boundary, where $\psi = 0$ on the wall. `initial_conditions` takes `ES%psi_bnd` from `update_equil_state`, i.e. the unclamped $\psi_{\text{lim}}$, so the initial $n$/$T$ profiles and the GS $p'(\psi)$ disagree and the mismatch carries into the time evolution. `freeb_equil_iterate_area` bypasses Bug A (L291–L293, L429–L431). The `freebound_equil_limiter*` tests (`model199`, 1T) run this branch; whether $\psi_{\text{lim}} > 0$ in any of them is not verified.
- Alters equilibrium $\beta_p$, Shafranov shift, and current profile in 2T free-boundary Picard runs with analytical $T_i, T_e$.

---

## 5. Fix Proposal

1. **Bug A (`models/equilibrium.f90`):** Replace `L281-286` with `ES%psi_bnd = ES%psi_lim` (safe because `update_equil_state` already ran at `L249` with the boundary fallback in `equil_info.f90:274-291`). For **`L416-427`**, **do NOT blindly assign `psi_bnd = psi_lim`**: `find_limiter` (`L417`) returns sentinel `psi_lim = ±999.d0` on fixed-boundary limiter plasmas (`n_limiter = 0`, constant $\psi = 0$ on boundary, `find_limiter.f90:273, 310`)! Instead call `update_equil_state` and use `ES%psi_bnd` (or replicate `equil_info.f90:274-291`'s boundary-node fallback when `find_limiter` fails).
2. **Bug B (`models/equilibrium.f90` & `communication/mod_import_restart.f90`):** Save `Ti_0_old, Ti_1_old, Te_0_old, Te_1_old` at `L203` and scale them by `current_FB_fact` when `with_TiTe = .true.` at `L313-315`; apply the exact same scaling fix to **`communication/mod_import_restart.f90:L544-L548` and `L1999-L2003`**.
3. **Bug C:** Change `element_matrix_GS_perturbation.f90:174` to `rhs_ij = rhs_ij + ...`, differentiate $(1 - r^2/w^2)^2$ in Cartesian coordinates without `/rr` in `equilibrium.f90:522-550`, remove both `fact_private = -1.d0` AND `psi_norm = 2.d0 - psi_norm` at `element_matrix_GS_perturbation.f90:132-142`, and fix `w_jropes` unpacking in `communication/broadcast_phys.f90:1699`.
