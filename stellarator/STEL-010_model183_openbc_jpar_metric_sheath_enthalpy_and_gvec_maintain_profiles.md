# STEL-010: Stellarator `model183` Open-Boundary $j_\parallel$ Missing `1/BigR` Metric Factor, Sheath Enthalpy/Recycling Conservation Failures, & `maintain_profiles` Tokamak vs. GVEC $T_{\text{equil}}$ Mismatch

| Field | Value |
|---|---|
| **Bug ID** | `STEL-010` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. Bug 1 is a real, silent formula error in `model183`'s open boundary: the toroidal-derivative group of $\mathbf{B}_v\cdot\nabla(\mathbf{B}_v\cdot\nabla\Psi)$ is divided by `BigR` once instead of `BigR**2`, so it comes out $R$ (in metres) times too large in both the RHS and the Jacobian. The `−450%`/`−100%` figures are relative to a $\Psi_{\phi\phi}$ term that should cancel, not to the boundary current: in the vacuum toroidal-field limit the error is roughly $(R-1)\,(n a/(m R))^2$ of the boundary $zj$, about `4%` for resonant harmonics in W7-X geometry, well under `1%` in the W7-A geometry of the regression tests, and larger for components varying faster toroidally than poloidally. `bc_natural_open` is an opt-in mode the rubric places at `T1`. Bug 2 is narrower than stated: at the raw `preset_parameters.f90:L81` default `gamma_sheath = 4.5` the wall still cools at $(2 - r_\rho - 4.5) < 0$, though `docs/howto/physics_options/boundary_conditions/sheath_heatflux_bc.md:L105-L109` instructs users to convert physical Stangeby $\gamma_{\text{Stangeby}} = 7\text{–}8$ into `gamma_sheath = 1.11–1.44` (`model183` omits `gamma_stangeby` from `/in1/`), for which `with_vpar = .false.` heats the wall (and even at `4.5`, omits the convective+kinetic Stangeby offset relative to `with_vpar = .true.`); the grazing-angle mass source needs `density_reflection > 0` (default `0`) (`T2` on its own). Bug 3 needs the opt-in `maintain_profiles = .true.` (default `.false.`); the comment quoted from `initialise_parameters.f90` refers to `write_ps`, and exporting GVEC `pressure` only for `model180` is deliberate (*"pressure and j_field only needed in model180"*) (`T2` on its own). |
| **Category** | Stellarator JOREK3D Open Boundaries, Sheath Conservation, & Transport Stabilization (`models/model183/`, `communication/`) |
| **Affected File(s)** | [models/model183/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L80-L90), [L343-L362](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L343-L362), [L399-L418](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L399-L418), [L464-L512](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L464-L512); [models/model183/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_elt_matrix_fft.f90#L366-L412); [communication/mod_export_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L638-L646); [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1324-L1352); [communication/broadcast_nodes.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/broadcast_nodes.f90#L60-L118) |
| **Affected Models** | `model183` |
| **Trigger Conditions** | **Bug 1:** Every open-boundary `model183` run (`bc_natural_open = .true.`, active in 2 of 6 official `model183` regression tests: `w7a_sbc_dirichletT_183` and `w7a_sbc_localT_dT_183`; corrected 2026-12-18 from "4 of 6"). **Bug 2:** `bc_natural_open = .true.` with natural sheath BCs (`sbc_T` or `sbc_rho`), both under default `with_vpar = .false.` and `with_vpar = .true.`. **Bug 3:** Any `model183` run with `maintain_profiles = .true.`. |
| **Git Provenance** | [`15a2469ea5`](https://github.com/iterorganization/JOREK/commit/15a2469ea54be3387c2b5281a27e4c143bfae52f) (2021-09-22, Bug 1), [`231d113315`](https://github.com/iterorganization/JOREK/commit/231d113315726569200c6c40e741004d366987fe) (2025-03-19, Bug 3), [`36635488c4`](https://github.com/iterorganization/JOREK/commit/36635488c45b8d86b461a5b00e730214f8fd9387) (2026-05-11, Bug 2 sheath heat-flux term) / [`e2f101434e`](https://github.com/iterorganization/JOREK/commit/e2f101434e873514024081e08254449b99227d0a) (2026-11-30, Bug 2 `with_vpar`-dependent Bohm weight `a_bohm`) *(corrected 2026-12-18: the previous Bug 3 link used a full SHA that does not exist, and Bug 2 was dated 2026-12-01 with only `e2f101434e`)* |

---

## 1. Detailed Bug Cluster & First-Principles Derivations

*(Strictly distinct from [STEL-002](STEL-002_model180_open_bc_curlB_missing_Bp_over_R.md), [STEL-003](STEL-003_model183_openbc_Psi0xy_3D_area_mod_chi_and_gears.md), [STEL-004](STEL-004_biquintic_elm_stride_scramble_openbc_side_chi_ohmic_jacobian_and_semianalytical_div.md), [STEL-007](STEL-007_model183_cn_dae_theta_instability_mach1_slope_and_live_int3d_bugs.md), [STEL-008](STEL-008_mod_chi_uninit_axis_nan_and_model183_2t_bc_bypass.md), and [CORE-005](../core_physics/CORE-005_loop_voltage_bc_missing_2pi.md).)*

### 1.1 Missing `1/BigR` Cylindrical Metric Factor (`/BigR` Instead of `/BigR**2`) in Toroidal Projection of $\mathbf{B}_v\cdot\nabla(\mathbf{B}_v\cdot\nabla\Psi)$ (`model183/mod_boundary_matrix_open.f90:344-350, 465-473`)

On $\partial\Omega$, `model183` enforces the pointwise parallel-current definition $B_v^2\,zj = \nabla\cdot(B_v^2\nabla^\perp\Psi) = B_v^2\nabla^2\Psi + \nabla(B_v^2)\cdot\nabla\Psi - \mathbf{B}_v\cdot\nabla(\mathbf{B}_v\cdot\nabla\Psi)$ in **both** the residual RHS (`L344-350`) and implicit Jacobian LHS (`L465-473`) under `zbig = 1.d12`:

```fortran
! models/model183/mod_boundary_matrix_open.f90:343-350 (and identical LHS at L464-473)
Lap_Psi0 = Psi0_xx + Psi0_x/BigR + Psi0_yy + Psi0_phiphi/BigR**2
Bv_parderiv_Bv_parderiv_Psi0 = chi(1,0,0)*(chi(2,0,0)*Psi0_x + chi(1,0,0)*Psi0_xx + chi(1,1,0)*Psi0_y + chi(0,1,0)*Psi0_xy &
                            + (chi(1,0,1)*Psi0_phi + chi(0,0,1)*Psi0_xphi)/BigR**2 - 2.d0*chi(0,0,1)*Psi0_phi/BigR**3) &
                            + chi(0,1,0)*(chi(1,1,0)*Psi0_x + chi(1,0,0)*Psi0_xy + chi(0,2,0)*Psi0_y + chi(0,1,0)*Psi0_yy &
                            + (chi(0,1,1)*Psi0_phi + chi(0,0,1)*Psi0_yphi)/BigR**2) &
                            + chi(0,0,1)*(chi(1,0,1)*Psi0_x + chi(1,0,0)*Psi0_xphi + chi(0,1,1)*Psi0_y + chi(0,1,0)*Psi0_yphi &
                            + (chi(0,0,2)*Psi0_phi + chi(0,0,1)*Psi0_phiphi)/BigR**2)/BigR   ! BUG: /BigR instead of /BigR**2!
```

**3D cylindrical vector-calculus & dimensional proof:**
In cylindrical coordinates $(R, Z, \phi)$ where `chi(1,0,0)` $= \chi_R$, `chi(0,1,0)` $= \chi_Z$, `chi(0,0,1)` $= \chi_\phi \equiv \partial_\phi\chi$:
$$\mathbf{B}_v = \nabla\chi = \chi_R\,\hat{\mathbf{e}}_R + \chi_Z\,\hat{\mathbf{e}}_Z + \frac{\chi_\phi}{R}\,\hat{\mathbf{e}}_\phi, \qquad f \equiv \mathbf{B}_v\cdot\nabla\Psi = \chi_R\Psi_R + \chi_Z\Psi_Z + \frac{\chi_\phi\Psi_\phi}{R^2}.$$
Because the physical $\phi$-component of $\nabla f$ is $(\nabla f)_\phi = \frac{1}{R}\partial_\phi f$, dotting $\mathbf{B}_v$ with $\nabla f$ brings **two** $1/R$ metric factors (one from $(\mathbf{B}_v)_\phi = \chi_\phi / R$ and one from $(\nabla f)_\phi = \partial_\phi f / R$):
$$(\mathbf{B}_v)_\phi (\nabla f)_\phi = \left(\frac{\chi_\phi}{R}\right)\left(\frac{1}{R}\partial_\phi f\right) = \frac{\chi_\phi}{\mathbf{R^2}}\left(\chi_{R\phi}\Psi_R + \chi_R\Psi_{R\phi} + \chi_{Z\phi}\Psi_Z + \chi_Z\Psi_{Z\phi} + \frac{\chi_{\phi\phi}\Psi_\phi + \chi_\phi\Psi_{\phi\phi}}{R^2}\right).$$
Dividing by `BigR` instead of `BigR**2` at `L349` and `L470`:
1. **Violates dimensional homogeneity by major radius $R$:** $[\chi_R^2\Psi_{RR}] = \text{T}^3$, whereas $[\chi_\phi^2\Psi_{\phi\phi}/R^3] = \text{T}^3\cdot\text{m}$.
2. **Destroys parallel $\Psi_{\phi\phi}$ cancellation:** In the pure-toroidal vacuum limit $\chi = -F_0\phi$ ($\mathbf{B}_v = -\frac{F_0}{R}\hat{\mathbf{e}}_\phi$), $\nabla^\perp\Psi$ is purely poloidal so $\Psi_{\phi\phi}$ must cancel identically between $B_v^2\nabla^2\Psi \supset +\frac{F_0^2}{R^4}\Psi_{\phi\phi}$ and $-\mathbf{B}_v\cdot\nabla(\mathbf{B}_v\cdot\nabla\Psi) \supset -\frac{F_0^2}{R^4}\Psi_{\phi\phi}$. Instead, `div_Bv2_pgrad_Psi0` leaves the uncancelled parallel second derivative:
   $$\Delta(B_v^2\,zj)_{\text{spurious}} = \frac{F_0^2(1 - R)}{R^4}\,\Psi_{\phi\phi}\big|_{R,Z},$$
   which equals **$-4.5\,\frac{F_0^2}{R^4}\Psi_{\phi\phi}$ ($450\%$ spurious parallel-Laplacian error with inverted sign)** in **W7-X** ($R \approx 5.5\,\text{m}$) and **$-1.0\,\frac{F_0^2}{R^4}\Psi_{\phi\phi}$ ($100\%$ error)** in **W7-A** ($R \approx 2.0\,\text{m}$), and is nonzero **even for the $n = 0$ equilibrium harmonic** on any 3D rotating stellarator boundary ($x_p, y_p \neq 0 \implies \Psi_{\phi\phi}|_{R,Z} \neq 0$)!

---

### 1.2 Sheath Energy & Mass Conservation Failures in `model183` Open Boundaries (`model183/mod_boundary_matrix_open.f90:84-86, 358-361, 400, 415-416, 485-512`)

1. **`sbc_T` omits $83\%\text{–}95\%$ of sheath heat exhaust and drives spurious wall temperature heating when `with_vpar = .false.` (the `model183` default) or `.not. mach1`:**
   In `models/model183/mod_equations.f90:388-399`, the pressure equation ($\partial_t(\rho T)$) keeps $\mathbf{v}\cdot\nabla p + \gamma p\nabla\cdot\mathbf{v}$ in strong form and integrates **only** thermal conduction $-\nabla\cdot(\boldsymbol{\kappa}\cdot\nabla T)$ by parts. As documented in `docs/howto/physics_options/boundary_conditions/sheath_heatflux_bc.md:65-107`, JOREK's $\gamma_{\text{sheath}} \equiv (\gamma - 1)(\frac{1}{2}\gamma_{\text{Stangeby}} - 1 - \frac{1}{2}\gamma)$ parameterizes **only the conductive fraction** $-(\gamma_{\text{sheath}} - 1)\rho T v_{\parallel,n}$ because a Mach-1 volume $v_\parallel$ field already removes convective enthalpy $\gamma\rho T v_{\parallel,n}$ and ion kinetic energy $\frac{1}{2}\gamma(\gamma-1)\rho T v_{\parallel,n}$.
   Unlike `model600` (which gates all sheath BCs on `with_vpar`), `model183` supports `sbc_rho`/`sbc_T` with `with_vpar = .false.` (`a_bohm = 1.d0 - density_reflection` at `L84`), removing full Bohm mass flux $(1 - r_\rho)\rho c_s |\mathbf{b}\cdot\mathbf{n}|$ in `rhs_ij_5` (`L400`) while `rhs_ij_6` (`L415-416`) still removes **only** $(\gamma_{\text{sheath}} - 1)\rho T c_s |\mathbf{b}\cdot\mathbf{n}|$:
   - For physical Stangeby sheath transmission $\gamma_{\text{Stangeby}} = 7.0\text{–}8.0$ at $\gamma = 5/3$ ($\gamma_{\text{sheath}} = 1.111\text{–}1.444$), total $(\gamma-1)Q_{\text{Stangeby}} = (2.333\text{–}2.667)\rho T c_s |\mathbf{b}\cdot\mathbf{n}|$, whereas `rhs_ij_6` removes only $(0.111\text{–}0.444)\rho T c_s |\mathbf{b}\cdot\mathbf{n}|$ — **missing $83.3\%\text{–}95.2\%$ ($6\times\text{–}21\times$ underestimate) of sheath heat exhaust**!
   - Worse, because $p = \rho T$, the local wall temperature evolves as:
     $$\rho\frac{\partial T}{\partial t}\bigg|_{\text{sheath}} = \frac{\partial p}{\partial t}\bigg|_{\text{sheath}} - T\frac{\partial\rho}{\partial t}\bigg|_{\text{sheath}} = \mathbf{+(2 - r_\rho - \gamma_{\text{sheath}})}\,\rho T c_s |\mathbf{b}\cdot\mathbf{n}| > 0$$
     for all $\gamma_{\text{sheath}} < 2 - r_\rho$ ($\gamma_{\text{Stangeby}} < 8.67$ at $r_\rho = 0$): **spurious sheath heating instead of cooling**!
2. **Broken grazing-angle mass conservation when `with_vpar = .true., mach1 = .true.`:**
   `models/model183/mod_boundary_ndotB.f90:179, 202` smooths imposed Mach-1 $v_\parallel$ across grazing angles via $\tanh((\mathbf{b}\cdot\mathbf{n})/c_1)$ (default $c_1 = \sin 5^\circ \approx 0.0872$), so actual volume normal outflow scales quadratically as $\Gamma_{\text{vol}} \approx \rho c_s (\mathbf{b}\cdot\mathbf{n})\tanh((\mathbf{b}\cdot\mathbf{n})/c_1) = O((\mathbf{b}\cdot\mathbf{n})^2/c_1)$ for $|\mathbf{b}\cdot\mathbf{n}| \ll c_1$. Yet `sbc_rho` (`L85, 361`) recycles unsmoothed `-density_reflection * rho * cs * abs(bdotn_normalized)`, yielding $\Gamma_{\text{net}} = \Gamma_{\text{vol}} + \Gamma_{\text{sbc}} < 0$ across the entire 3D helical grazing band $s_{\min}/r_\rho < |\mathbf{b}\cdot\mathbf{n}| \lesssim r_\rho c_1$: **the solid wall acts as an unphysical net mass source**!

---

### 1.3 `maintain_profiles = .true.` Diffuses Temperature Toward Unconfigured Tokamak `temperature(psi_n)` Instead of GVEC $T_{\text{init}}(s) = \mu_0 p_{\text{GVEC}}(s)/\rho_{\text{init}}(s)$ (`model183/mod_elt_matrix_fft.f90:367, 385, 403`)

*(Distinct from [STEL-004](STEL-004_biquintic_elm_stride_scramble_openbc_side_chi_ohmic_jacobian_and_semianalytical_div.md) Item 1.4, which only noted 2nd derivatives filling plane `1` instead of `1:n_plane`.)*

In `model180/initial_conditions.f90:55-70`, stellarator initial temperature is constructed from the 3D GVEC MHD equilibrium pressure $T_{\text{init}}(s) = \mu_0 p_{\text{GVEC}}(s)/\rho_{\text{init}}(s)$ so that $\nabla(\rho T) = \mu_0\nabla p_{\text{GVEC}} = \mu_0\mathbf{j}\times\mathbf{B}$ (`model183/initialise_parameters.f90:150` explicitly comments `"! Set false because temperature profiles are not valid in stellarator models"`). However:
1. `communication/mod_export_restart.f90:640`, `communication/mod_import_restart.f90:1326`, and `communication/broadcast_nodes.f90:62, 115` guard `anode%pressure` under `#if JOREK_MODEL == 180` instead of `#if STELLARATOR_MODEL`, discarding $p_{\text{GVEC}}$ before `model183` starts!
2. `models/model183/mod_elt_matrix_fft.f90:367, 385, 403` evaluates `T_equil` in $-\nabla\cdot(\boldsymbol{\kappa}\cdot\nabla(T - T_{\text{equil}}))$ by calling tokamak analytic `temperature_i` / `temperature_e` / `temperature` (whose `T_1, T_coef(:)` remain at tokamak presets!). At $t = 0$, $T_{\text{init}}(s) - T_{\text{tok}}(s) \neq 0$ injects an $O(1)$ spurious heat source/sink that relaxes stellarator pressure away from $p_{\text{GVEC}}(s)$ on the transport timescale, destroying 3D MHD equilibrium force balance!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_010`), which proves:
1. Toroidal vacuum limit $\chi = -F_0\phi$ at W7-X ($R = 5.5\,\text{m}$) and W7-A ($R = 2.0\,\text{m}$): exact $\nabla\cdot(B_v^2\nabla^\perp\Psi)$ has $0.0$ coefficient on $\Psi_{\phi\phi}$, whereas `/BigR` leaves $(1 - R)F_0^2\Psi_{\phi\phi}/R^4$ (**$-450\%$** in W7-X, **$-100\%$** in W7-A).
2. Sheath heat/temperature balance at $\gamma_{\text{Stangeby}} = 7.0, \gamma = 5/3, r_\rho = 0$: `sbc_T` removes only $4.76\%$ ($1/21$) of total Stangeby heat flux and heats wall temperature at rate $+(2 - \gamma_{\text{sheath}}) = +0.889\,\rho T c_s |\mathbf{b}\cdot\mathbf{n}| > 0$; grazing angle $|\mathbf{b}\cdot\mathbf{n}| = 0.02, c_1 = \sin 5^\circ, r_\rho = 1, s_{\min} = 0$ injects net mass $\Gamma_{\text{net}} = -0.774\,\rho c_s |\mathbf{b}\cdot\mathbf{n}| < 0$ from the wall.
3. Parabolic GVEC pressure $p_{\text{GVEC}}(s) = p_0(1 - s^2)$ with uniform $\rho_0$: `T_init(0.5) - T_tok(0.5)` produces an $O(1)$ non-stationary $t = 0$ thermal conduction residual.

---

## 3. Fix Proposals

1. In [models/model183/mod_boundary_matrix_open.f90:L349, L470](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L349), replace trailing `/BigR` with `/BigR**2`.
2. In [models/model183/mod_boundary_matrix_open.f90:L358-L418, L485-L512](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L358-L418):
   - When `.not. (with_vpar .and. mach1)`, add convective enthalpy + sheath kinetic outflow `GAMMA * (1.d0 + 0.5d0*(GAMMA - 1.d0)) * (1.d0 - density_reflection) * abs(bdotn_normalized)` to `(gamma_sheath - 1.d0) * abs_ndotB` in `sbc_T` (RHS and LHS).
   - When `with_vpar .and. mach1`, evaluate actual normal parallel outflow `vpar_n = max(0.d0, vpar0_interp * ndotB)` (matching `model600`) for both recycled particle flux and conductive sheath heat flux.
3. Change `#if JOREK_MODEL == 180` around `pressure` to `#if STELLARATOR_MODEL` in `mod_export_restart.f90:640`, `mod_import_restart.f90:1326`, and `broadcast_nodes.f90:62, 115`, and reconstruct $T_{\text{equil}} = \mu_0 p_{\text{GVEC}} / \rho_0$ (with `TiTe_ratio` split for 2T) inside `model183/mod_elt_matrix_fft.f90:366-412`.
