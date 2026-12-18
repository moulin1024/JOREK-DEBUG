# RMHD-036: `model305`/`model306` Unupdated `model303` Clones Omit All ECCD Boundary Conditions & Six 2T Models Apply Full 1T `T_min` Floor Un-Halved to Single Species $T_i, T_e$

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-036` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`model305`/`model306` `mod_boundary_conditions.f90` Are Byte-for-Byte 7-Variable `model303` Clones Applying Zero Dirichlet or Open-Inflow BCs to Hyperbolic ECCD Fields `var_jec`/`var_jec1`/`var_jec2`; & Six 2T Models Apply Total-MHD `T_min` Un-Halved to $T_i$ and $T_e$, Inflating Floored Sheath $c_s$ by $+41.4\%$, Cutting Floored Spitzer $\eta$ by $-64.6\%$ & $\eta_{\text{num}}$ by $-87.5\%$, and Inflating Floored $\kappa_\parallel$ by $5.66\times$)** |
| **Category** | ECCD Boundary Conditions & Two-Temperature Transport/Sheath Floors (`models/model305/`, `models/model306/`, `models/model502/`, `models/model600/`, `models/mod_plasma_functions.f90`) |
| **Affected File(s)** | [models/model305/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_boundary_conditions.f90#L316-L365); [models/model306/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_boundary_conditions.f90#L316-L365); [models/model502/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_boundary_conditions.f90#L493-L513); [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L497-L517); [models/initialise_and_broadcast_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/initialise_and_broadcast_parameters.f90#L57-L59); [models/mod_plasma_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L49-L51), [L180-L185](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L180-L185), [L260-L265](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L260-L265), [L345-L350](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L345-L350), [L379-L384](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L379-L384) |
| **Affected Models** | **Bug 1:** `model305` (`n_var = 8`), `model306` (`n_var = 9`). **Bug 2:** All 2T tokamak models (`model401`, `502`, `600`, `711`, `712`, `750`) when `T_min` is configured |
| **Trigger Conditions** | **Bug 1:** Every `model305` / `model306` run (all 2D and 3D non-FFT runs `n_tor <= n_tor_fft_thresh = 100`). **Bug 2:** Any 2T simulation configuring an explicit temperature floor `T_min` (e.g. `SPI_600_rhon_TiTe/input:155` `T_min = 5.d-5`, `502_plume_file:611` `T_min = 1.d-5`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

*(Strictly distinct from [RMHD-019](RMHD-019_model305_306_mach1_var_jec_nan_build_breaks_and_vt0.md) [`initial_conditions.f90`], [RMHD-028](RMHD-028_model305_306_fft_missing_eccd_equations_and_model501_502_rotation_decay.md) [`mod_elt_matrix_fft.f90`], [RMHD-030](RMHD-030_model333_3d_singular_precond_and_model306_333_open_bc_nan_and_sign.md) [`mod_boundary_matrix_open.f90`], [CORE-012](../core_physics/CORE-012_plasma_functions_raw_t_min_transport_explosion_and_coulomb_log.md) [`T_raw < T_min` sentinel bypass], and [RMHD-017](RMHD-017_model401_2t_temp_floor_inflation_diamag_init_and_namelist.md) / [RMHD-024](RMHD-024_model600_303_open_bc_2t_floor_corner_mach1_rmp_and_no_mach1.md) [`corr_neg_temp1` `T_1` floor].)*

### 1.1 `model305` & `model306` `mod_boundary_conditions.f90` Omit All Boundary Conditions on `var_jec`, `var_jec1`, `var_jec2`

Both [models/model305/mod_boundary_conditions.f90:L316-L365](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_boundary_conditions.f90#L316-L365) and [models/model306/mod_boundary_conditions.f90:L316-L365](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_boundary_conditions.f90#L316-L365) are unupdated byte-for-byte copies of 7-variable `model303/mod_boundary_conditions.f90`:
```fortran
do k=1, n_var
  ...
  if (        apply_psi_BC      &
         .or. apply_current_BC  &
         .or. ((k .eq. var_u)    .and. apply_dirichlet_1234) &
         .or. ((k .eq. var_w)    .and. apply_dirichlet_1234) &
         .or. ((k .eq. var_rho)  .and. apply_dirichlet_all)  &
         .or. ((k .eq. var_T)    .and. apply_dirichlet_all)  &
         .or. ((k .eq. var_Te)   .and. apply_dirichlet_all)  &
         .or. ((k .eq. var_Ti)   .and. apply_dirichlet_all)  &
         .or. ((k .eq. var_vpar) .and. apply_dirichlet_all)  &
         .or. ((k .eq. var_rhon) .and. apply_dirichlet_all)  &
     ) then
```
Because `var_Te = var_Ti = var_rhon = 0` while `var_jec = 8` (`model305`) and `var_jec1 = 8, var_jec2 = 9` (`model306`), `k = 8` and `k = 9` never match any condition. In `mod_elt_matrix.f90` (active by default since `n_tor_fft_thresh = 100`), $j_{\text{ec}}$ obeys the first-order hyperbolic reaction–advection PDE $\partial_t j_{\text{ec}} + \nu_{\text{fast}} j_{\text{ec}} - \texttt{JJ\_par}\,\hat{\mathbf{b}}\cdot\nabla j_{\text{ec}} = S_{\text{EC}}$ without integration by parts:
- On closed flux-surface walls (`apply_dirichlet_all = .true.`) and under `no_mach1_bc = .true.`, **zero Dirichlet constraints** are applied to `var_jec` / `var_jec1` / `var_jec2`.
- On open field lines intersecting targets with `JJ_par /= 0` (e.g. `namelist/model305/intearcomp305:17` `JJ_par = 2.57d0`), the inflow boundary ($\texttt{JJ\_par}\,\hat{\mathbf{b}}\cdot\mathbf{n} > 0$) lacks the required hyperbolic inflow Dirichlet condition $j_{\text{ec}} = 0$, leaving every entering characteristic mathematically under-determined.

### 1.2 Six 2T Models Apply Total-MHD `T_min` ($T = T_i + T_e$) Un-Halved to Individual Species $T_i$ and $T_e$

In JOREK's dimensionless normalization (`models/phys_module.f90:963`, `docs/compiling/input.md:543`), `T_min` represents **total 1T MHD temperature** $T = T_i + T_e = 2 T_e$ (matching `Tie_min_neg = 0.5 * T_min_neg` at `models/model600/mod_elt_matrix_fft.f90:666`). However:
1. All six 2T Mach-1 boundary modules ([models/model502/mod_boundary_conditions.f90:L493-L512](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_boundary_conditions.f90#L493-L513), `model600:497-516`, `model401:493-512`, `model711:465-484`, `model712:464-483`, `model750:466-485`) clamp each species to full `T_min`:
   ```fortran
   Ti0 = max(node_list%node(inode)%values(1,1,var_Ti), T_min)
   Te0 = max(node_list%node(inode)%values(1,1,var_Te), T_min)
   cs0 = sqrt(gamma*(Ti0+Te0))
   ```
   clamping $T_{i0} + T_{e0} = 2\,T_{\min}$ and inflating floored sheath sound speed by **$c_{s,\text{2T}} / c_{s,\text{1T}} = \sqrt{2} = 1.4142\times$ (`+41.4%`)**.
2. [models/initialise_and_broadcast_parameters.f90:L58-L59](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/initialise_and_broadcast_parameters.f90#L57-L59) and [models/mod_plasma_functions.f90:L50-L51, L182, L261, L346, L380](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L180-L185) compare single-species `Te0` against full `T_min` with reference `Te_0 = 0.5 * T_0`, yielding for an identical $T_i = T_e$ cold SPI/MGI cloud (`SPI_600` vs `SPI_600_rhon_TiTe` with `T_min = 5.d-5`):
   - **Floored Spitzer resistivity & viscosity:** $(T_{\min} / (T_0/2))^{-3/2} = \mathbf{2^{-3/2} = 0.3536\times}$ (**`-64.6%` too low**);
   - **Floored hyper-resistivity & hyper-viscosity:** $\mathbf{2^{-3} = 0.125\times}$ (**`-87.5%`**);
   - **Floored parallel thermal conductivity $\kappa_{\parallel,i}, \kappa_{\parallel,e}$:** $\mathbf{2^{+5/2} = 5.6569\times}$ (**`+465.7%` too high**).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_036`).

---

## 3. Fix Proposals

1. In `models/model305/mod_boundary_conditions.f90:344` and `models/model306/mod_boundary_conditions.f90:344`, add `var_jec` (`var_jec1`, `var_jec2`) to the `apply_dirichlet_all` guard and enforce inflow Dirichlet `jec = 0` on open boundaries where `JJ_par * b_dot_n_inward > 0.d0`.
2. Define `Tie_min = 0.5d0 * T_min` in all 2T `mod_boundary_conditions.f90` files, `initialise_and_broadcast_parameters.f90:58-59`, and 2T `mod_plasma_functions.f90` / element-matrix transport calls.
