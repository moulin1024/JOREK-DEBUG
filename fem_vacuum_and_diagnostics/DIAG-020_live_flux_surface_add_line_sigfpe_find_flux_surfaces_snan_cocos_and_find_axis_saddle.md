# DIAG-020: Live `flux_surface_add_line` `/0` `SIGFPE` & `7.43×` Ill-Posed Tangent Blow-Up, `find_flux_surfaces` Uninitialized `tht` `sNaN` & COCOS-8 Core-to-PFR Splicing, & `find_axis` X-Point Saddle Lock-On

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-020` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE` Core Contour & Axis Trackers Called Every Step in `equil_info.f90`, `equilibrium.f90`, `mod_bootstrap_functions.f90`, & X-Point Grid Builders: `flux_surface_add_line` Divides by `psi_r = 0` / `psi_s = 0` [`SIGFPE`] and Solves an Orthogonal Tangent-Space $2\times 2$ System Causing `7.43×` Blow-Up & $17.4^\circ$ Tangent Rotation; `find_flux_surfaces` Reads Uninitialized `tht(1:3)` `sNaN` on Every Corner Crossing [`ifound == 3`] and Splices Core to PFR When $\psi_{\text{axis}} > \psi_X$; & `find_axis` Locks Onto Hyperbolic X-Point Saddles With $\det H(\psi) < 0$)** |
| **Category** | Live Magnetic-Axis & Flux-Surface Contour Extraction (`diagnostics/flux_surface_add_line.f90`, `diagnostics/find_flux_surfaces.f90`, `diagnostics/find_axis.f90`) |
| **Affected File(s)** | [diagnostics/flux_surface_add_line.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/flux_surface_add_line.f90#L56-L77), [L121-L130](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/flux_surface_add_line.f90#L121-L130); [diagnostics/find_flux_surfaces.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L26), [L182-L245](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L182-L245), [L297-L374](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L297-L374); [diagnostics/find_axis.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_axis.f90#L141-L186) |
| **Affected Models** | **All tokamak JOREK models** (`equil_info.f90`, `equilibrium.f90`, `mod_bootstrap_functions.f90`, `grid_xpoint*.f90`, `grid_flux_surface.f90`) |
| **Trigger Conditions** | **Bug 1:** Flux-aligned elements ($\psi_s = 0$ or $\psi_r = 0$) or curved contours in `flux_surface_add_line`. **Bug 2:** Any vertex-touching contour (`ifound == 3` under `DEBUG=1`), positive-$I_p$ COCOS-8 equilibria ($\psi_{\text{axis}} > \psi_X$), or 4-crossing saddle/bulge elements (`ifound == 4`). **Bug 3:** X-point / island saddle entering `axis_srch_radius` during VDEs or failed `mnewtax` retries |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

*(Strictly distinct from [DIAG-011](DIAG-011_live_psi_minmax_integral_current_flux_surface_add_point_and_jorek2help_bugs.md) [`psi_minmax.f90` & `flux_surface_add_point.f90` `ifound > 4`] and [SOLV-012](../solvers_and_timestepping/SOLV-012_mnewtax_fallback_singular_hessian_pastix_dangling_and_matrix_structure_oob.md) [`mnewtax.f90` internal fallback].)*

1. **`flux_surface_add_line.f90` Unguarded `/ psi_r`, `/ psi_s` (`SIGFPE`), Orthogonal `SolveM2` `7.43×` Blow-Up, & Tangent-Rotating Component Clamp (`L58-L76, L121-L130`):**
   ```fortran
   delta_ri = 0.5d0 * (surface_list%psi_values(j) - psi_test) / psi_r
   delta_si = 0.5d0 * (surface_list%psi_values(j) - psi_test) / psi_s
   call solveM2(0.25d0*drr1,-0.25d0*drr2,0.25d0*dss1,-0.25d0*dss2,delta_ri,delta_si,dl1,dl2)
   ```
   - With no pre-solve `abs(psi_values(j) - psi_test)` check, any flux-aligned element where $\psi_s \equiv 0$ (or $\psi_r \equiv 0$) evaluates `0.0 / 0.0 = NaN` (`SIGFPE` under `DEBUG=1`).
   - Scaling endpoint tangents $\mathbf{d}_1, \mathbf{d}_2$ shifts the cubic Hermite midpoint by $\Delta\mathbf{p}_i = \frac{1}{4}(\mathbf{d}_1\delta l_1 - \mathbf{d}_2\delta l_2) \in \text{span}\{\mathbf{d}_1, \mathbf{d}_2\}$ (**tangent** to the contour, $\det A = \frac{1}{16}(\mathbf{d}_2\times\mathbf{d}_1) = \mathcal{O}(\kappa\Delta l^2) \to 0$), whereas `L65-L66` requests componentwise $\frac{\Delta\psi}{2}(1/\psi_r, 1/\psi_s)$ instead of normal $\frac{\Delta\psi}{|\nabla\psi|^2}\nabla\psi$ (`5,000×` too large and $90^\circ$ wrong for $\psi = r + 0.01 s^2$), saturating `dl1, dl2 = ±0.2` for all 11 iterations ($1.2^{11} = \mathbf{7.43\times}$ blow-up).
   - `L121-L124` resets `drr1` without `dss1` when `abs(drr1) > 0.7`, rotating the tangent off $\nabla\psi^\perp = \mathbf{0}$ (e.g. by $17.4^\circ$), and `L126` increments `n_pieces` without checking `n_pieces_max`.
2. **`find_flux_surfaces.f90` Uninitialized `tht(1:3)` `sNaN` Trap (`ifound == 3`) & COCOS-8 / 4-Crossing Splicing Bugs (`L26, L189, L221-L244, L298-L372`):**
   - `real*8 :: tht(4)` (`L26`) is only assigned inside `elseif (ifound == 4)` (`L221`), yet `if (ifound == 3)` executes `tht_copy(k) = tht(k)` (`L189`), trapping immediately on `sNaN` (`DEBUG=1`) whenever a contour hits an element corner.
   - At `L337`, `if (surface_list%psi_values(j) .gt. psi_xpoint(Xneigh))` hardcodes `axis_is_psi_minimum == .true.`: for positive-$I_p$ / COCOS-8 equilibria ($\psi_{\text{axis}} > \psi_X$), Core/PFR surfaces enter the SOL left/right pairing branch, **splicing the Core across the X-point to the Private Flux Region**. General `ifound == 4` elements (`L221-L244, L369-L372`) sort by `atan2` and hardcode `(itht(1:2))`, `(itht(3:4))` across the $\theta = 0$ branch cut (`50%` wrong pairing without testing $\psi(r_{\text{av}}, s_{\text{av}})$).
3. **Live `find_axis.f90` Accepts Hyperbolic X-Point Saddles ($\det H(\psi) < 0$) & Overwrites `s_axis_init` (`L141-L186`):**
   `find_axis` accepts the first `mnewtax` stationary point (`\nabla\psi = \mathbf{0}`, `ifail == 0`) with **zero check on $\det H(\psi) = \psi_{RR}\psi_{ZZ} - \psi_{RZ}^2 > 0$** or extremum polarity: when an X-point enters `search_radius`, `(R_axis, Z_axis, psi_axis)` locks onto `(R_xpoint, Z_xpoint, psi_xpoint)`, collapsing `psi_bnd - psi_axis = 0` (`psi_norm = ±Inf/NaN`). Also `L175-L176` saves `s_axis_init = s; t_axis_init = t` *after* a failed `mnewtax` call has already clobbered `(s, t)` to `0.0`/`1.0`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_020`).

---

## 3. Fix Proposals

1. In `flux_surface_add_line.f90`, check `abs(psi_values(j) - psi_test)` before solving, solve the 1D normal scalar update $\nabla\psi\cdot\frac{1}{4}(\mathbf{d}_1 - \mathbf{d}_2)\,\delta l = \Delta\psi$, reset `(drr1, dss1)` jointly as a vector, and guard `n_pieces < n_pieces_max`.
2. In `find_flux_surfaces.f90`, delete unused `tht` from `ifound == 3`, orient `L337` by `ES%axis_is_psi_minimum`, and disambiguate `ifound == 4` pairings via the center value $\psi(r_{\text{av}}, s_{\text{av}})$.
3. In `find_axis.f90`, save `(s, t)` *before* `mnewtax` and reject roots with $\psi_{RR}\psi_{ZZ} - \psi_{RZ}^2 \le 0$ or $(R - R_0)^2 + (Z - Z_0)^2 > \text{search\_radius}^2$.
