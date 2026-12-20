# CORE-004: Limiter Equilibrium `psi_bnd` Clamped to `0.d0`, 2T Free-Boundary Current Feedback Missing `Ti_0/Te_0` Scaling, and `n_jropes` RHS Overwrite

| Field | Value |
|---|---|
| **Bug ID** | `CORE-004` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2**. A limiter offset can reverse the normalized flux interval at either sign of the axis extremum. No enabled regression has been shown to reach that offset. The other issues concern non-unit feedback with analytical species temperatures and opt-in current ropes. |
| **Category** | Grad-Shafranov Equilibrium Solver (`models/equilibrium.f90`, `models/element_matrix_GS_perturbation.f90`) |
| **Affected File(s)** | [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L203), [L263-L289](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L263-L289), [L309-L315](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L309-L315), [L400-L427](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L400-L427), [L522-L552](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L522-L552); [models/element_matrix_GS_perturbation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L132-L142), [L170-L177](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L170-L177) |
| **Affected Models** | Bug A: free-boundary limiter equilibria (any model calling `equilibrium()`); Bug B: 2T models in free boundary (`model600` with `with_TiTe`, `401`, `502`, `711`, `712`, `750`); Bug C: models whose namelist reads `n_jropes` (`002`/`003`/`004`/`600`) |
| **Trigger Conditions** | **Bug A** requires a valid limiter within the vertical bounds in a free-boundary equilibrium (`freeboundary_equil`, `xpoint = .false.`) with $\psi_{\text{lim}} > 0$ ($\psi_{\text{axis}} < \psi_{\text{lim}}$) or $\psi_{\text{lim}} < 0$ ($\psi_{\text{axis}} > \psi_{\text{lim}}$); bypassed by `freeb_equil_iterate_area`. The fixed-boundary loop was fixed in 2024 (`99a29297b`). **Bug B** requires 2T analytical temperatures and non-unit `current_FB_fact` in free boundary. Picard feedback or a specified constant can supply that factor. **Bug C** requires a fresh start with `n_jropes > 0` (default zero) |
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
`equilibrium.f90` L309–315 scales `FF_0`, `FF_1`, `T_0` and `T_1`. The analytical branches of `temperature_i.f90` and `temperature_e.f90` use separate `Ti_0, Ti_1, Te_0, Te_1` at L48–51. Only the numerical branches scale the species profile derivatives by `current_FB_fact` at L154–165.

### Bug C: Current-Rope (`n_jropes`) GS RHS Overwrite vs. Addition & $0/0$ NaN ([element_matrix_GS_perturbation.f90:L170-L177](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/element_matrix_GS_perturbation.f90#L170-L177) & [equilibrium.f90:L522-L552](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L522-L552))
- `element_matrix_GS_perturbation.f90:174` assigns `rhs_ij = current_jropes(nj) * ...` (overwriting background $FF'/R - R p'$ and earlier ropes), while `equilibrium.f90:552` **adds** `+ zjz` to nodal `values(1,1,3)`, violating $\Delta^*\psi = j$ at $t=0$.
- `equilibrium.f90:523` divides by `rr = sqrt((R-R_j)^2 + (Z-Z_j)^2)`, producing `0/0 = NaN` if a node sits on the rope center.
- `element_matrix_GS_perturbation.f90:132-142` retains an obsolete `fact_private = -1.d0` Jacobian sign flip and `psi_norm = 2.d0 - psi_norm` reflection after `density`/`temperature`/`ffprime` removed reflection (Jacobian-only; RHS unaffected). *(Bonus: `communication/broadcast_phys.f90:1698-1699` unpacks `Z_jropes` twice and never unpacks `w_jropes` on non-root MPI ranks. Latent: the GS assembly runs on the root rank only, `mod_poiss.f90` L105 and `MPI_COMM_SELF` at L209.)*

---

## 2. Mathematical Proof

1. **Limiter flux.** With no X point and the limiter inside the vertical bounds, the initial `psi_bnd` remains zero until the minimum or maximum test. For a minimum at $-1.5$ and limiter at $-0.5$, the computed span is $+1$. Adding 2 to both fluxes preserves the physical span but the code returns $0-0.5=-0.5$. Reversing both signs gives the maximum-axis counterpart. A clamp can also shorten a span without reversing it.
2. **Feedback.** At fixed density, shape and flux interval, let $c$ scale the $FF^\prime$ term. In the analytical two-temperature control the ratio $p^\prime/FF^\prime$ changes by $1/c$. At $c=1.5$ it falls to two thirds of its original value. With constant density the numerical temperature slopes also scale by $c$, preserving the ratio. This calculation gives no scaling law for the converged poloidal beta. The restart code also leaves the analytical species parameters unscaled (`mod_import_restart.f90` L544–547 and L1999–2002).

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_core_004` checks both orientations of the limiter offset and the two local feedback ratios. It does not solve a free-boundary equilibrium or exercise current ropes.

---

## 4. Impact Analysis

- The post-convergence clamp at L421–424 can repeat the error. `initial_conditions` obtains the limiter flux through `update_equil_state`, so the initialized profiles can disagree with the profiles used in the Grad–Shafranov solve. `freeb_equil_iterate_area` overrides the clamp at L291–293 and L429–431. The model199 `freebound_equil_limiter*` tests enter the limiter path, but the triggering flux signs have not been verified.
- How much the feedback mismatch changes the converged current, pressure and Shafranov shift requires a paired equilibrium solve.

---

## 5. Fix Proposal

1. **Bug A (`models/equilibrium.f90`):** Replace `L281-286` with `ES%psi_bnd = ES%psi_lim` (safe because `update_equil_state` already ran at `L249` with the boundary fallback in `equil_info.f90:274-291`). For **`L416-427`**, **do NOT blindly assign `psi_bnd = psi_lim`**: `find_limiter` (`L417`) returns sentinel `psi_lim = ±999.d0` on fixed-boundary limiter plasmas (`n_limiter = 0`, constant $\psi = 0$ on boundary, `find_limiter.f90:273, 310`)! Instead call `update_equil_state` and use `ES%psi_bnd` (or replicate `equil_info.f90:274-291`'s boundary-node fallback when `find_limiter` fails).
2. Scale the analytical species amplitudes from saved originals in `models/equilibrium.f90` and mirror the policy in both restart paths (`communication/mod_import_restart.f90` L544–548 and L1999–2003). Keep the existing scaling for tabulated slopes and test analytical, numerical and mixed profiles for double application.
3. **Bug C:** Change `element_matrix_GS_perturbation.f90:174` to `rhs_ij = rhs_ij + ...`, differentiate $(1 - r^2/w^2)^2$ in Cartesian coordinates without `/rr` in `equilibrium.f90:522-550`, remove both `fact_private = -1.d0` AND `psi_norm = 2.d0 - psi_norm` at `element_matrix_GS_perturbation.f90:132-142`, and fix `w_jropes` unpacking in `communication/broadcast_phys.f90:1699`.
