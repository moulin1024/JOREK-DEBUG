# RMHD-024: `LIVE DEFAULT` Corner $1/3$ Mach-1 Triple Penalty, `model600` 2T Open-BC Target $c_s$ Inflation ($+17\text{–}41\%$), Ignored `no_mach1_bc`, Unconstrained Non-Contiguous RMPs, & Bi-Quintic Truncation

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-024` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` at Every Target–Wall Corner; $+17\text{–}41\%$ Target $c_s$ in 2T `bc_natural_open` Runs; Silently Ignored `no_mach1_bc`; Unconstrained RMP Harmonics)** |
| **Category** | Core Reduced-MHD Boundary Conditions (`models/model600/`, `models/model303/`) |
| **Affected File(s)** | [models/model600/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L39), [L144](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L144), [L292-L301](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L292-L301), [L325](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L325), [L381](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L381), [L433-L447](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L433-L447); [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L107), [L292-L314](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L292-L314), [L333-L371](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L333-L371), [L459-L476](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L459-L476), [L556-L630](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L556-L630); [models/model303/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L310-L366), [L464-L465](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L464-L465), [L522-L524](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L522-L524) |
| **Affected Models** | `model600`, `model303` *(distinct from [RMHD-003](RMHD-003_grazing_sheath_ion_heating.md), [RMHD-012](RMHD-012_mach1_bc_ExB_spurious_Btot.md), [RMHD-017](RMHD-017_model401_2t_temp_floor_inflation_diamag_init_and_namelist.md), [RMHD-018](RMHD-018_model303_401_open_bc_neo_nan_ohmic_cap_and_tg_bugs.md), [FEM-003](../fem_vacuum_and_diagnostics/FEM-003_biquintic_c2_continuity_mach1_h1ss_and_hz_coord_pp.md))* |
| **Trigger Conditions** | **Live Default** at every `bnd_type == 3` wall–target corner in X-point/divertor grids (Bug 2); opt-in `bc_natural_open = .true.` in 2T `model600` (Bug 1), `no_mach1_bc = .true.` (Bug 3), non-contiguous RMP harmonics (Bug 4), `n_order >= 5` / `vpar_smoothing` (Bug 5) |
| **Git Provenance** | [`9f59147b99`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23) & [`51b0d6b113`](https://github.com/iterorganization/JOREK/commit/51b0d6b11370756d0bf3d46013ad690867946b38) (2021-08-03) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### Bug 1 (2T `model600` `bc_natural_open = .true.`): `corr_neg_temp1(Ti0/Te0)` Inflates Target $c_s$ by $+17\text{–}41\%$
In [models/model600/mod_boundary_matrix_open.f90:L292-L301](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L292-L301) (active whenever `bc_natural_open = .true.`, default `.false.`):
```fortran
T0_corr  = corr_neg_temp1(T0)
Ti0_corr = corr_neg_temp1(Ti0)   ! BUG: missing * 2.d0 / 2.d0!
Te0_corr = corr_neg_temp1(Te0)   ! BUG: missing * 2.d0 / 2.d0!
```
Whereas `model600/mod_elt_matrix_fft.f90:640, 653` correctly scales `corr_neg_temp(Ti0*2.d0)/2.d0` because `T_1 = Ti_1 + Te_1 = 2*Te_1`, `mod_boundary_matrix_open.f90` omits `* 2.d0 / 2.d0` right on the divertor targets where $T_i, T_e \sim T_1/2$!
- At target edge temperature $T_i = T_e = 0.5\,T_1$:
  $$T_{s,\text{corr}} = T_1\bigl(0.5 + 0.5 e^{2(0.5 - 1)}\bigr) = (1 + e^{-1})\,T_s = \mathbf{1.3679\,T_s}\quad (+36.8\%\text{, up to }+100\%\text{ as }T_s \to 0).$$
- Target sound speed $c_{s0} = \sqrt{\gamma(T_{i0,\text{corr}} + T_{e0,\text{corr}})}$ (`L298`) is inflated by **$+17.0\%$** (up to **$+41.4\%$**), biasing `mach_one_bnd_integral` Mach-1 outflow (`L361`), grazing particle/heat fluxes (`L344, L349, L353`), and neutral reflection (`L367`). *(Also `L433-L447` omits the 2T `Ti-Te` cross-Jacobian through `cs0`.)*

### Bug 2 (`LIVE DEFAULT` Corner BC): `bnd_type == 3` Triple-Penalizes `var_vpar` to $1/3$ of Mach-1
At every corner node joining a closed wall (`bnd = 2`) and an open target (`bnd = 1`), `bnd_type = 3` sets both `dirichlet%Vpar = .true.` and `mach1 = .true.` (`preset_parameters.f90:397, 458`). In [models/model600/mod_boundary_conditions.f90:L333-L370, L580-L630](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L333-L370) (and [models/model303/mod_boundary_conditions.f90:L342-L365](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L342-L365)):
- On the `3–2` edge: Dirichlet adds `+zbig` to `a_mat(index(1))` and `L370` skips Mach-1.
- On the `3–1` edge: `L333` (`bnd_type /= 3`) **does not skip Dirichlet**, adding a **second** `+zbig` to `a_mat(index(1))` and `+zbig` to `a_mat(index(iv_dir_open))`, after which `L580-L630` **also** adds Mach-1 (`+zbig` on `index(1)` and `+zbig * element_size_0` on `index(iv_dir_open)`).
- The assembled corner equation is:
  $$3 z_{\text{big}}\,\delta v_\parallel - z_{\text{big}}(M_T\delta T + M_u\delta u_b) = z_{\text{big}} M_{\text{RHS}} \implies \delta v_{\parallel,n=0} = \tfrac{1}{3}(v_{\text{Mach1}} - v_{\parallel,0}) + \tfrac{1}{3}(M_T\delta T + M_u\delta u_b),$$
  enforcing only **$1/3$ of the Mach-1 condition** on all $n > 0$ harmonics, $1/3$ per-step relaxation on $n = 0$, and a corrupted mixed diagonal $z_{\text{big}}(1 + \text{element\_size\_0})$ on the open-edge derivative DOF.

### Bug 3: `model600/mod_boundary_conditions.f90` Silently Ignores `no_mach1_bc = .true.`
`no_mach1_bc` is read in `model600/initialise_parameters.f90:53`, logged as active, and imported at [mod_boundary_conditions.f90:L38](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L38), yet `L310-L313` never checks `.not. no_mach1_bc` (contrast `model303/mod_boundary_conditions.f90:247-248`). Setting `no_mach1_bc = .true.` in `model600` silently keeps Mach-1 BCs enabled.

### Bug 4: Non-Contiguous RMP Harmonics Leave Intermediate Harmonics Unconstrained
At [models/model600/mod_boundary_conditions.f90:L294-L295](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L294-L295) (and [models/model303/mod_boundary_conditions.f90:L312-L313](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L312-L313)):
```fortran
if ( (RMP_on) .and. (in .lt. RMP_har_cos_spectrum(1))                    ) apply_psi_BC = .true.
if ( (RMP_on) .and. (in .gt. RMP_har_sin_spectrum(Number_RMP_harmonics)) ) apply_psi_BC = .true.
```
If RMPs are applied to non-contiguous harmonics (e.g., $n = 1$ and $n = 3$, `cos=(2,6)`, `sin=(3,7)`), intermediate non-RMP harmonics (`in = 4, 5`, i.e. $n = 2$) satisfy neither the RMP loop (`L239`) nor `L294-L295`, leaving $\psi_{n=2}$ **completely unconstrained** on the boundary.

### Bug 5: Bi-Quintic Open-BC Truncation, `bn_b` Sign Flip, `0/0=NaN`, & `U0_bb/ps0_b` Jacobian Mismatch in `model600`
1. [model600/mod_boundary_matrix_open.f90:L39, L144, L325, L381](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_matrix_open.f90#L39) hardcodes `direction(2)` and `do j = 1, 2` / `do l = 1, 2`, silently dropping all 2nd-derivative boundary DOFs (`5`/`6`) in `n_order >= 5` runs.
2. [model600/mod_boundary_conditions.f90:L459, L475-L476](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L459-L476) omits the edge-orientation sign flip on `bn_b` (inverting `factor_b` by $-1$ on 50% of edges under `vpar_smoothing = .true.`, matching `RMHD-018` in `303/401`) and divides `bn/abs(bn)` without guarding `bn == 0` (`0/0 = NaN`, also `model303:L464-L465`).
3. [model600/mod_boundary_conditions.f90:L107, L556-L558](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L556-L558) unconditionally adds `U0_bb/ps0_b` to `dMach1BC` RHS for `n_order >= 5` while compile-time constant `logical, parameter :: include_2nd_derivatives = .false.` (`L107`) disables the matching `dMach1BC_ubb` Jacobian block *(and if a developer toggles `include_2nd_derivatives = .true.` in 1T mode, `L685-L707` lacks `if (with_TiTe)` and indexes `kTi = kTe = 0`)* .

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_024`).

---

## 3. Fix Proposals

1. In `model600/mod_boundary_matrix_open.f90:L293-L294`, use `corr_neg_temp1(Ti0*2.d0)/2.d0` and `corr_neg_temp1(Te0*2.d0)/2.d0`, add the 2T `Ti-Te` cross-Jacobian, and generalize `direction` / `j, l` loops to `n_degrees_1d = (n_order+1)/2`.
2. At `bnd_type == 3` corners, do not apply Dirichlet to `index(1)` or `index(iv_dir_open)` on the open `3–1` edge (or apply Dirichlet exclusively without Mach-1), so the corner solves a consistent 1× penalty.
3. Gate `apply_cs` on `.not. no_mach1_bc` in `model600/mod_boundary_conditions.f90:L311`; track an `is_rmp_harmonic` boolean across the `n_rmp_harm` loop instead of range-comparing `in` against endpoints `1` and `Number_RMP_harmonics`; flip `bn_b` identically to `bn_1`, guard `bn == 0`, gate `L556-L557` consistently with `include_2nd_derivatives`, and guard `L685-L707` with `if (with_TiTe) ... else ... kT`.
