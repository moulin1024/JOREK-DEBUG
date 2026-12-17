# STEL-003: `model183` Open-BC `Psi0_xy` Sign Flip & Axisymmetric `dl` Area, `mod_chi` Derivative Errors, Broken `nu_phi_source`, & Missing `delta_p` Gears Scaling

| Field | Value |
|---|---|
| **Bug ID** | `STEL-003` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical / High — Tier 1 (Corrupted 2nd Derivatives, $-17\text{–}35\%$ Peak Sheath Area Error, Corrupted 3D Vacuum Field, Unstable Poloidal Source)** |
| **Category** | Stellarator JOREK3D Open BCs, Vacuum Field, & Time-Stepping (`models/model183/`, `models/mod_chi.f90`) |
| **Affected File(s)** | [models/model183/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L269-L273), [L400-L416](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L400-L416), [L448-L452](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L448-L452); [models/mod_chi.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_chi.f90#L442-L445), [L485-L496](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_chi.f90#L485-L496), [L531](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_chi.f90#L531); [models/model183/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_elt_matrix_fft.f90#L244-L248), [L341-L344](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_elt_matrix_fft.f90#L341-L344); [models/model183/mod_equations.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_equations.f90#L290-L306) |
| **Affected Models** | `model183` (and `model180` via `mod_chi.f90`) |
| **Trigger Conditions** | **Active in regtests:** `bc_natural_open = .true.` (items 1–2), `use_domm = .false.` (item 3a), variable-$\Delta t$ Gears (`time_evol_zeta /= 0`, item 5). **Opt-in:** `use_ext_field = .true.` (items 3b–3c), `nu_phi_source /= 0` (item 4; default `0.d0` at `preset_parameters.f90:555`) |
| **Git Provenance** | [`15a2469ea5`](https://github.com/iterorganization/JOREK/commit/15a2469ea54be3387c2b5281a27e4c143bfae52f) (2021-09-22, `Psi0_xy`), [`e2f101434e`](https://github.com/iterorganization/JOREK/commit/e2f101434e873514024081e08254449b99227d0a) (2026-11-30, `BigR * dl`), plus `mod_chi` / `mod_equations` |

---

## 1. Detailed Bug Cluster & Proofs

1. **Inverted Jacobian-Gradient Sign in `Psi0_xy` & `Psi_xy` ([model183/mod_boundary_matrix_open.f90:L273, L452](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L273)):**
   In `mod_boundary_matrix_open.f90`, `xjac = x_t*y_s - x_s*y_t` (swapped $(s,t)$ relative to `mod_elt_matrix_fft.f90`), so `Psi0_y = (+Psi0_s*x_t - Psi0_t*x_s)/xjac` (`L259`). Differentiating gives `- (xjac_x / xjac) * Psi0_y`, yet `L273` and `L452` copy `- xjac_x*(-Psi0_s*x_t + Psi0_t*x_s)/xjac**2` without swapping signs — flipping the sign (`+2 (J_R/J) Psi_Z` error) and cascading into `Psi0_xphi`, `Psi0_yphi`, `Psi0_phiphi`, and `Lap_Psi0`!
2. **Axisymmetric `BigR * dl` Instead of 3D Surface Area `BigR * normal_mag` ([model183/mod_boundary_matrix_open.f90:L400, L416, L489-L511](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L400-L416)):**
   The exact 3D surface element is $dS = R\sqrt{R_\sigma^2 + Z_\sigma^2 + \left(\frac{R_\phi Z_\sigma - R_\sigma Z_\phi}{R}\right)^2}\,d\sigma\,d\phi = \texttt{BigR}\cdot\texttt{normal\_mag}\,d\sigma\,d\phi$. Using axisymmetric `BigR * dl` omits the 3D toroidal tilt factor, underestimating sheath particle/heat fluxes by up to **$-17.4\%$ locally** (**$-4.7\%$ integrated**) on a W7-X-like helical-axis rotating ellipse (and up to **$-34.9\%$ locally** on compact strongly tilted helical surfaces) and breaking particle recycling conservation at `density_reflection = 1.0`.
3. **Three `models/mod_chi.f90` Vacuum-Field Derivative Bugs:**
   - **`L443` (`get_chi_corr`):** `chi_pp` omits **`2.d0*`** on `(R_p*x_p_x*chi_x + R_p*y_p_x*chi_y + Z_p*x_p_y*chi_x + Z_p*y_p_y*chi_y)` (drops half the $\mathcal{O}(N_p^2)$ metric term in $\chi_{\phi\phi}$ and $\partial_\phi B_v^2$).
   - **`L531` (`get_chi_corr_ext`):** `get_chi_corr_ext(0,1,1) = B_p(3)` uses $\partial_\phi B_\phi$ instead of `B_p(2)` ($\partial_\phi B_Z = \chi_{Z\phi}$)!
   - **`L487` (`get_chi_corr_ext`):** Passes `B_harm_st` instead of `B_st(i_dim)` for harmonic 1 ($n=0$), leaving `B_st` uninitialized (`SIGFPE` under `DEBUG=1` + corrupted axis L'Hôpital derivatives).
4. **Poloidal Momentum Source (`nu_phi_source /= 0`) Broken in Both RHS & LHS ([model183/mod_elt_matrix_fft.f90:L341-L344](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_elt_matrix_fft.f90#L341-L344), [mod_equations.f90:L290-L306](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_equations.f90#L290-L306)):**
   - `eq(var_Phi_pol, :, :, :, 1)` only fills slot `1` (zero in slots `2:4`), injecting spurious $n > 0$ poloidal torque even when $\Phi_0 \equiv S_{\Phi,\text{pol}}$.
   - Placing `nu_phi_source` inside `- (...)/Bv2` in `amat(var_Phi, var_Phi/rho)` flips both Jacobian signs — yielding amplification factor $G = \frac{1 - 2\lambda}{1 - \lambda}$ under implicit Euler (singular at $\lambda = \Delta t\nu_\Phi = 1$, unstable $|G| > 1$ for all $\lambda > 2/3$!).
5. **Missing `delta_p = delta_p * tstep / tstep_prev` ([model183/mod_elt_matrix_fft.f90:L244-L248, L301-L305](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_elt_matrix_fft.f90#L244-L248)):**
   Scales `delta_g, delta_s, delta_t` by `tstep/tstep_prev` for variable-$\Delta t$ Gears, omitting `delta_p` — breaking 3D chain-rule cancellation in $\partial_\phi(\delta u^{n-1})|_{R,Z}$!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_003`).

---

## 3. Fix Proposals

1. Flip sign inside `- xjac_x * (Psi0_s*x_t - Psi0_t*x_s) / xjac**2` at `model183/mod_boundary_matrix_open.f90:273, 452`.
2. Replace `BigR * dl` with `BigR * normal_mag` at `model183/mod_boundary_matrix_open.f90:400, 416, 489, 494, 506, 511`.
3. In `models/mod_chi.f90`: add `2.d0*` at `L443`, pass `B_st(i_dim)` at `L487`, set `get_chi_corr_ext(0,1,1) = B_p(2)` at `L531`.
4. Change `,1)` to `,:)` at `model183/mod_elt_matrix_fft.f90:341-344`, move `nu_phi_source` outside `- (...)/Bv2` **while preserving `/Bv2`** (`+ nu_phi_source*rho0/Bv2*inprod(v,-Phi_pol)` at `model183/mod_equations.f90:293` and `+ nu_phi_source*rho/Bv2*inprod(v,S_phi_pol-Phi0_pol)` at `L306`, matching `L272`), and add `delta_p = delta_p*tstep/tstep_prev` after `model183/mod_elt_matrix_fft.f90:247`.
