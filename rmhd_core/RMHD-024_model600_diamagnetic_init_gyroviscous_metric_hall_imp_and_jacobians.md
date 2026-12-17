# RMHD-024: `model600`/`model303` 2T & Bi-Quintic Diamagnetic Init Bugs, $O(R^3, R^2)$ Gyro-Viscous Metric Residual, Hall Mass-vs-Electron Density, `use_ncs` $E\times B$ Energy Leak, & Core Jacobians

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-024` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **High — Tier 1 (Spurious 2T/Bi-Quintic Initial Flows, Finite-$R$ Gyro-Viscous Equilibrium Residual, Hall $n_e$ Error with Impurities, & `model600` Core Jacobian/FFT Bugs)** |
| **Category** | Core Reduced-MHD Initialization, Diamagnetic/Hall, & Jacobians (`models/model600/`, `models/model303/`) |
| **Affected File(s)** | [models/model600/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/initial_conditions.f90#L95-L100), [L160-L167](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/initial_conditions.f90#L160-L167), [L195-L208](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/initial_conditions.f90#L195-L208), [L228-L257](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/initial_conditions.f90#L228-L257); [models/model303/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/initial_conditions.f90#L156-L169); [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1556-L1562), [L1588-L1607](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1588-L1607), [L1859](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1859), [L2076](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2076), [L2465](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2465), [L2649-L2650](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2649-L2650), [L2916-L2938](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2916-L2938), [L3318-L4417](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L3318-L4417), [L4712-L4980](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L4712-L4980); [models/model303/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_elt_matrix_fft.f90#L850-L854) |
| **Affected Models** | `model600`, `model303` *(distinct from [RMHD-011](RMHD-011_diamagnetic_viscosity_Wdia_gradTi_and_R2_mismatch.md), [RMHD-017](RMHD-017_model401_2t_temp_floor_inflation_diamag_init_and_namelist.md), [RMHD-018](RMHD-018_model303_401_open_bc_neo_nan_ohmic_cap_and_tg_bugs.md))* |
| **Trigger Conditions** | `tauIC /= 0` (Bugs 1–3); `normalized_velocity_profile = .false.` (Bug 1c); `use_ncs = .true.` (Bug 3b); `NEO = .true.`, 1T `Wdia`, `tgnum_Ti/Te/T /= 0`, or `get_terms` diagnostic with `use_fft = .true.` (Bug 4) |
| **Git Provenance** | [`9f59147b99`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23) & [`a690c33963`](https://github.com/iterorganization/JOREK/commit/a690c339631fd626fefd2a4fcd338e5f3ad518a1) (2021-12-13) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### Bug 1: `model600` & `model303` Initialization Bugs (`tauIC /= 0`, `n_order >= 5`, & `Omega` Cross-Derivatives)
1. **2T diamagnetic initialization (`model600/initial_conditions.f90:L95-L100, L160-L167`):** Computes `zp = zn * (zTi + zTe)` and sets `var_u = -tauIC * zp = -tauIC * (p_i + p_e)`. Because `model600/mod_elt_matrix_fft.f90:1588-1592, 1666` uses $2\tau_{\text{IC}}\nabla p_i$, zero initial perpendicular ion velocity $\mathbf{v}_E + \mathbf{v}_{*i} = 0$ requires $u_{\text{eq}} = -2\tau_{\text{IC}} p_i$. Whenever $T_i \neq T_e$, the run launches with spurious initial flow $\mathbf{v}_i(0) = \tau_{\text{IC}}\frac{R^2}{\rho}\nabla\phi\times\nabla(p_e - p_i)$ (for $T_i/T_e = 2$, $u_{\text{eq}}$ is **$-25\%$ too small**).
2. **Bi-quintic `n_order >= 5` skips `var_u` initialization completely (`model600:L228-L257`, `model303:L156-L169`):** Projects `rho, T/Ti/Te, Vpar, rhon` via `Poisson(0, ...)` without initializing `var_u`, then calls `Poisson(2, var_u, var_w)` on identically zero `var_u`, leaving $u = w = 0$ at $t = 0$ even when `tauIC /= 0`.
3. **$\partial_s\partial_t(R^2\Omega)$ copy-paste typos in `model600/initial_conditions.f90:L195, L206, L207`:** Identical to `RMHD-018` in `model303`/`401` — `L195` writes `x(1,2,1)**2` ($R_s^2$) instead of `x(1,2,1)*x(1,3,1)` ($R_s R_t$); `L206` uses `x(1,3,2)` instead of `x(1,2,2)` ($\psi_t Z_s$); `L207` writes `x(1,3,2)*x(1,3,2)` ($Z_t^2$) instead of `x(1,3,2)*x(1,2,2)` ($Z_t Z_s$).

### Bug 2: Gyro-Viscous Cancellation Drops $O(R^3, R^2)$ Cylindrical Metric Terms (`model600:L1588-L1592`, `model303:L850-L854`)
In `var_u`, the gyro-viscous / diamagnetic convection terms (`L1588-L1592` in `model600`, `L850-L854` in `model303`) are:
$$S_{\text{coded}} = -v\tilde{\tau} R^4 [p_i, w] - \tilde{\tau} R^3 p_{i,Z}(\nabla v\cdot\nabla u) - v\tilde{\tau} R^4\bigl(u_{RZ}(p_{i,RR}-p_{i,ZZ}) - p_{i,RZ}(u_{RR}-u_{ZZ})\bigr), \qquad \tilde{\tau} \equiv 2\tau_{\text{IC}}.$$
Exact symbolic expansion of the cylindrical gyro-viscous projection $\int R^2(v_Z F_{\text{gv},R} - v_R F_{\text{gv},Z})\,dR\,dZ$ (which cancels `L1569-L1570` when $\mathbf{v}_E + \mathbf{v}_{*i} = 0$, i.e., $u = -\tilde{\tau} p_i$ at constant $\rho$) shows that pulling $R^4$ outside $\nabla\cdot$ while using $w = u_{RR} + u_R/R + u_{ZZ}$ drops an $O(R^3, R^2)$ metric residual:
$$S_{\text{exact}} - S_{\text{coded}} = v\left[-3\tilde{\tau} R^3(p_{i,R} u_{RZ} - p_{i,Z} u_{RR}) + \tilde{\tau} R^2 p_{i,Z} u_R\right].$$
While the leading $O(R^4)$ convection cancels identically, a strictly stationary $\mathbf{v}_i = \mathbf{v}_E + \mathbf{v}_{*i} = 0$ equilibrium retains the nonzero finite-$R$ residual $3\tilde{\tau}^2 R^3(p_{i,RR} p_{i,Z} - p_{i,R} p_{i,RZ}) + \tilde{\tau}^2 R^2 p_{i,R} p_{i,Z}$.

### Bug 3: Hall Term Uses Mass Density Instead of Electron Density (`with_impurities`) & `use_ncs` $E\times B$ Energy Leak
1. **Hall + impurities (`model600:L1556-L1557`):** Computes `Pe0 = (r0 + alpha_e*rimp0)*Te0` (`L5655`) yet divides by mass density `r0_corr` instead of electron density `ne = r0_corr + alpha_e*rimp0_corr` (and omits impurity `Pe0`/`Pi0` terms from Hall/diamagnetic/NEO Jacobians). At $n_e/n_D = 2$ (high-$Z$ impurity injection), the Hall term is **$2\times$ too large**.
2. **Kinetic neutral coupling `use_ncs` (`model600:L1606, L1859, L2076`):** Under default `fact_conservative_u = 1`, `var_u` (`L1612`) exerts drag $-\texttt{aux\_rho0}\,\mathbf{v}_E$ (removing $-\frac{1}{2}\texttt{aux\_rho0}\,v_\perp^2$ of kinetic energy), yet `var_Ti`/`var_T` (`L1859`/`L2076`) includes only `+0.5*(gamma-1)*aux_rho0*vpar0^2*BB2` and omits `+0.5*(gamma-1)*aux_rho0*vv2`, leaking $-\frac{1}{2}\texttt{aux\_rho0}\,v_\perp^2$ from total energy. Conversely, when `tauIC /= 0` (`fact_conservative_u = 0`), `var_u:L1606` has no `aux_rho0` drag term at all (unlike `var_vpar:L1747`).

### Bug 4: `model600` Core Jacobian & `get_terms` FFT Bugs
1. **`NEO` `amat(var_u, var_psi)` `-Btheta2_psi` sign flip (`model600:L2465`):** Because `L2461-L2464` includes `-r0*Vpar0*Btheta2` inside the `-2*Btheta2_psi/(Btheta2+epsil)**3` quotient-rule term, `L2465` requires **`+Btheta2_psi`**, not `-Btheta2_psi`. The error is $-2 B^2 B_{\theta,\psi}^2 \rho v_\parallel/(B_\theta^2+\epsilon)^2$ (**$3\times$ error** for $B_\theta^2 \gg \epsilon$, **wrong sign** for $B_\theta^2 < \epsilon$).
2. **1T `W_dia` Jacobian $2\times$ too large (`model600:L2649-L2650`):** `W_dia_Ti` (`L2368-L2369`) evaluates $\partial W_{\text{dia}}/\partial T_i$ with `2*tauIC`, but in 1T mode $T_i = T/2$ so $\partial W_{\text{dia}}/\partial T = \frac{1}{2}W_{\text{dia,Ti}}$.
3. **All 28 $E\times B$ Taylor–Galerkin energy Jacobian lines in `model600` (`L3318-L4417`):** Use **`BigR**2`** instead of **`BigR**3`** matching the RHS (`L1818, 1820, 1917, 1919, 2056, 2058`) — $3\text{–}6\times$ Jacobian error in tokamaks. *(Also `amat(var_vpar, var_psi)` `L2916-L2938` omits toroidal `vpar0_p`/`r0_p` TG terms and `amat_k`; `L1298,1306,1315` set `dZK*_prof_drho` without checking `r0 > zkperp_density_floor`; `L1598` vs `L2469` mixes `r0` vs `r0_corr` in Gear `delta_u`.)*
4. **`get_terms` runs full 5-block matrix FFT on transposed arrays (`model600:L4712-L4980`, `L1562`):** Unlike `model500:L2121`, `model600` omits `if (present(get_terms)) cycle` before `if (use_fft)` at `L4712`, executing the full matrix FFT loop on diagnostic arrays `ELM_p(mp, i_term, j_pol_var)` and writing garbage into `ELM(max_terms+1:DIM0, :)`; `L1562` also tags `aux_jre_ind` with `factor(var_psi, 6)` beyond `n_terms_psi = 5`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_024`).

---

## 3. Fix Proposals

1. In `model600/initial_conditions.f90`: set 2T `var_u = -2.d0 * tauIC * (zn * zTi)` (and matching ion-pressure derivatives), add `var_u` projection in the `n_order >= 5` branch (`model600` & `model303`), and fix the 3 cross-derivative typos at `L195, L206, L207`.
2. Restore the missing $-3\tilde{\tau} R^3(p_{i,R} u_{RZ} - p_{i,Z} u_{RR}) + \tilde{\tau} R^2 p_{i,Z} u_R$ cylindrical metric terms in `var_u` gyro-viscous cancellation (with matching Jacobians).
3. Divide the Hall term (`L1556-L1557`) by `r0_corr + alpha_e * rimp0_corr`, add `+0.5*(GAMMA-1)*v*aux_rho0*vv2*BigR` to `var_Ti`/`var_T` (and `+BigR**3*aux_rho0*(v_x*u0_x+v_y*u0_y)*(1-fact_conservative_u)` to `var_u:L1606`).
4. Fix `model600`: `+Btheta2_psi` at `L2465`, `* 0.5d0` on `W_dia_Ti` at `L2649-L2650`, `BigR**3` across all 28 $E\times B$ TG energy Jacobians (`L3318-L4417`), and add `if (present(get_terms)) cycle` before `L4712` + bump `n_terms_psi = 6`.
