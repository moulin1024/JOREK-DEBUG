# FMHD-020: Full-MHD (`model710`–`750`) Strong-Form Mach-1 Sheath BC (`Mach1_openBC = .false.`) Hardcodes `RHS = 0` on All 3D ($n > 0$) Harmonics, & `freeboundary = .true.` Silently Unconstrains Non-STARWALL RMP Harmonics (`model600`, `303`, `710`–`750`)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-020` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a` — **Live 3D Binary Reproduced on `jorek_model750`**) |
| **Severity** | **High — T2** *(re-graded from T0 on 2026-12-18)*. Bug 1 is not a `preset_parameters.f90` default: `Mach1_openBC` defaults to `.true.` (`preset_parameters.f90:712`), which skips this routine (`L296`), though all four standard `G4` Full-MHD regression inputs (`inxflow_710/711/712/750_TiTe_rhon`) explicitly set `Mach1_openBC = .false.` (because pure defaults `Mach1_openBC = .true., bc_natural_open = .false.` apply no Mach-1 BC at all, while `Mach1_openBC = .true., bc_natural_open = .true.` hits `FMHD-006`'s `+zbig` instability). It is also JOREK's standard incremental strong-form treatment, shared with `model600` (`mod_boundary_conditions.f90:608-616`) and flagged by the developers (`6997435be`, 2022-10-23): enforcing $\delta\tilde{\mathbf{u}}_n = \mathbf{G}(U_0^k)\delta\tilde{U}_n^k$ (`RHS = 0` for $n \ge 1$, default `Mach1_fix_B = .true.`) preserves the linearized constraint to $O(|\tilde{U}_n|^2)$ around a stationary $n = 0$ target state, while accumulating a first-order path-integral drift $-\int \dot{\mathbf{G}}(U_0)\tilde{U}_n\,dt = O(\Delta\ln T_0\cdot\tilde{U}_n)$ during transient $n = 0$ target cooling/heating (plus dropping $\pm n\tilde{A}_{R,Z}/R$ if `Mach1_fix_B = .false.`) and failing to relax any initial 3D violation (the 84.6% single-step figure imposed an uncompensated $10^{-3}$ violation and compared against `Mach1_openBC = .true.`, whose `+zbig` sign flip in `FMHD-006` inverts the residual). Bug 2 is silent but needs `freeboundary` with a STARWALL response omitting the RMP harmonic plus `RMP_on` (`model600` since `9f59147b9`, 2021-03-23; `model303` since at least 2016); the full-MHD `RMP_on` variant is unreachable (`T4`). |
| **Category** | Full-MHD & Reduced-MHD 3D Boundary Conditions (`models/model710`–`750/`, `models/model600/`, `models/model303/`) |
| **Affected File(s)** | [models/model750/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L313-L372), [L499-L528](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L499-L528), [L792-L803](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L792-L803), [L877-L888](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_boundary_conditions.f90#L877-L888); [models/model712/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_boundary_conditions.f90#L313-L372), [L790-L886](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_boundary_conditions.f90#L790-L886); [models/model711/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_boundary_conditions.f90#L313-L372), [L787-L883](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_boundary_conditions.f90#L787-L883); [models/model710/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_conditions.f90#L313-L372), [L499-L516](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_conditions.f90#L499-L516), [L787-L882](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_boundary_conditions.f90#L787-L882); [models/model600/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L239-L241), [L292-L299](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_boundary_conditions.f90#L292-L299); [models/model303/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L259-L265), [L319-L326](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_boundary_conditions.f90#L319-L326) |
| **Affected Models** | **Bug 1:** All 4 Full-MHD models (`model710`, `model711`, `model712`, `model750`). **Bug 2:** `model600`, `model303` (and latent in `model710`–`750` once `RMP_on` is exposed in `&in1`). |
| **Trigger Conditions** | **Bug 1:** 3D (`n_tor >= 3`) Full-MHD divertor/open-field-line runs with explicit `Mach1_openBC = .false.` (default is `.true.` at `preset_parameters.f90:712`, overridden to `.false.` in `reg_tests/testcases/inxflow_710`, `inxflow_711`, `inxflow_712`, `inxflow_750_TiTe_rhon`). **Bug 2:** `model600` or `model303` runs combining `freeboundary = .true.` on a subset of toroidal harmonics (`sr%i_tor`, e.g. $n = 0, 1$ STARWALL) with fixed-boundary `RMP_on = .true.` on an omitted harmonic (e.g. $n = 2$ or $3$). |
| **Git Provenance** | [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09, Full-MHD `mod_boundary_conditions.f90`); legacy RMP/STARWALL interaction in `model303`/`model600` |

---

## 1. Detailed Bug Cluster, Proofs, & Live 3D Binary Evidence

*(Strictly distinct from [FMHD-008](FMHD-008_fullmhd_centrifugal_ohmic_hall_eta_araz_and_bc_bugs.md) Bug 5 [`bn/(R*Btot)`, `cs_direction`, `R_bb`, `index_node`], [FMHD-012](FMHD-012_model750_1t_strong_mach1_missing_var_t_jacobian.md) [1T `var_T` Jacobian], and [RMHD-024](../rmhd_core/RMHD-024_model600_303_open_bc_2t_floor_corner_mach1_rmp_and_no_mach1.md) Bug 4 [non-contiguous `Number_RMP_harmonics`].)*

### 1.1 Strong-Form Mach-1 Sheath BC (`Mach1_openBC = .false.`) Hardcodes `RHS = 0.d0` on Every 3D Harmonic `in > 1` Across All 4 Full-MHD Models (`model750:499-526, 792-802, 878-887` & `710/711/712`)

In all four Full-MHD models (`model710`, `711`, `712`, `750`), setting `Mach1_openBC = .false.` (used by all four `G4` Full-MHD regression inputs; `preset_parameters.f90:712` defaults `Mach1_openBC = .true.`) activates the strong-form `Zbig = 1.d12` Bohm/Mach-1 sheath boundary condition $\mathbf{u} = \pm c_s \hat{\mathbf{b}}$ on open-field-line target nodes (`bnd == 1, 4, 5, 11, 15`). Inside this routine:
1. Lines `499-526` (`model750`) reconstruct `A3, AR, AZ, uR, uZ, up, Ti, Te` **solely from the axisymmetric $n = 0$ harmonic `values(1, :, :)`** and hardcode `A3_p = 0.d0`, `AR_p = 0.d0`, `AZ_p = 0.d0` (`! WARNING: ARE WE ASSUMING TOROIDAL AXISYMMETRY???`).
2. Worse, for every non-axisymmetric Fourier harmonic `in > 1` ($n \ge 1$), **both the nodal value RHS (`L792-802`) and tangential derivative RHS (`L878-887`) hardcode `0.d0`**:

```fortran
! models/model750/mod_boundary_conditions.f90:792-802 (and L878-887; identical in 710, 711, 712!)
if (in .eq. 1) then
  if (var_VVV(k) == var_uR) BC_tmp = uR    - factor * beta       * BR
  if (var_VVV(k) == var_uZ) BC_tmp = uZ    - factor * beta       * BZ
  if (var_VVV(k) == var_up) BC_tmp = up    - factor * beta       * Bp
  call boundary_conditions_add_RHS( index_node, var_VVV(k), in, index_min, index_max, RHS_loc, &
                                    - Zbig * BC_tmp, a_mat%i_tor_min, a_mat%i_tor_max)
else
  call boundary_conditions_add_RHS( index_node, var_VVV(k), in, index_min, index_max, RHS_loc, &
                                    0.d0, a_mat%i_tor_min, a_mat%i_tor_max)    ! BUG: zero 3D Mach-1 residual!
endif
```

**Mathematical & physical proof:**
In JOREK's incremental implicit formulation $A\,\delta U = R(U^n)$, enforcing a nonlinear boundary constraint $\mathcal{C}(\mathbf{u}, T_i, T_e, \mathbf{B}) \equiv \mathbf{u} - s_{\parallel} c_s(T_i, T_e)\frac{\mathbf{B}}{|\mathbf{B}|} = \mathbf{0}$ across all toroidal harmonics via penalty `Zbig` requires:
$$Z_{\text{big}}\left(\frac{\partial\mathcal{C}}{\partial U}\bigg|_{n=0}\delta U^{(in)}\right) = -Z_{\text{big}}\,\mathcal{C}_n(U^n) \quad \forall\, in \in [1, n_{\text{tor}}],$$
where $\mathcal{C}_n(U^n) = \frac{1}{\pi}\int_0^{2\pi} \mathcal{C}(U^n(\phi))\,H_{in}(\phi)\,d\phi$ is the $in$-th Fourier projection of the current 3D sheath residual! Setting `RHS = 0.d0` for all `in > 1` solves $\delta\mathbf{u}^{(in)} = \frac{\partial(\pm c_s\mathbf{b})}{\partial(T, \mathbf{A})}\big|_{n=0}\delta(T, \mathbf{A})^{(in)}$ with **zero restoring residual**:
- Any existing 3D departure from $\mathbf{u}^{(in)} = (\pm c_s\mathbf{b})^{(in)}$ (from initial 3D perturbations, nonlinear mode coupling $n_1 + n_2 \to n_3$ in $c_s(\phi)\mathbf{b}(\phi)$, or finite-$\Delta t$ truncation error) is **permanently frozen on the divertor targets forever** instead of relaxing to $\mathcal{C}_n = \mathbf{0}$!
- **Live 3D `jorek_model750` empirical verification (`n_tor = 3, n_plane = 4, tstep = 0.02`, `exit = 0`):** Evolving a non-sheath-compatible $10^{-3}$ $n = 1$ 3D perturbation on `inxflow_750_TiTe_rhon` for 1 step (`gmres_tol = 1e-13`, exact coupled 3D MUMPS solve) with `Mach1_openBC = .false.` vs weak-form 3D `Mach1_openBC = .true.` (`bc_natural_open = .true.`, note `FMHD-006`'s `+zbig` sign inversion in the latter also flips the initial residual) completes with `exit = 0` on both runs while diverging on the $n = 1$ parallel/toroidal velocity `var_up` by **`max_abs_diff = 8.463482e-04`** (**`84.6%` of the $10^{-3}$ 3D mode amplitude in a single step**; `uR`: `2.073e-05`, `uZ`: `2.877e-05`).

---

### 1.2 `(.not. freeboundary)` Silently Unconstrains Non-STARWALL RMP Harmonics (`model600:239-240, 292-299`; `model303:263-264, 319-325`; & Latent Full-MHD `RMP_on` Unpinning `var_AR`/`var_AZ`)

1. **Both RMP BC and Dirichlet BC skipped when `freeboundary = .true.` on a subset of harmonics (`model600` & `model303`):**
   ```fortran
   ! models/model600/mod_boundary_conditions.f90:239-240, 292-299 (and model303:263-264, 319-325)
   if (((in.eq.RMP_har_cos_spectrum(n_rmp_harm)) .or. (in.eq.RMP_har_sin_spectrum(n_rmp_harm))) &
      .and. (.not. freeboundary)) then
      ... ! Apply Zbig RMP BC on var_psi
   endif
   ...
   apply_psi_BC = .false.
   if (k == var_psi) then
     if ( (RMP_on) .and. (in .lt. RMP_har_cos_spectrum(1))                    ) apply_psi_BC = .true.
     if ( (RMP_on) .and. (in .gt. RMP_har_sin_spectrum(Number_RMP_harmonics)) ) apply_psi_BC = .true.
     if ( (.not. RMP_on) .and. (in .ge. 2)              )                       apply_psi_BC = .true.
     if (in .eq. 1)                                                             apply_psi_BC = .true.
     if (is_freebound(in,k))                                                    apply_psi_BC = .false.
   endif
   ```
   STARWALL (`is_freebound(in, var_psi)`) can couple only a subset of toroidal modes (e.g. $n = 0, 1$ free-boundary VDE/kink with `is_freebound = .false.` on $n = 3$, while `RMP_on = .true.` applies an $n = 3$ RMP spectrum). Because `L240` tests the global scalar `(.not. freeboundary)` instead of `(.not. is_freebound(in, var_psi))`, **no RMP BC is applied to $n = 3$**, while `L294-298` **also sets `apply_psi_BC = .false.`** for $n = 3$, and STARWALL **also skips $n = 3$**! All boundary DOFs of $\psi_{n=3}$ are left **100% unconstrained** (`exit = 0`)!
2. **Latent Full-MHD `RMP_on` defect (`model710–750/mod_boundary_conditions.f90:308-371`):**
   *(Currently unreachable from `&in1` because `RMP_on` was omitted from `model710–750/initialise_parameters.f90`, cf. [FMHD-018](FMHD-018_model750_712_jacobians_neo_bootstrap_and_namelist_bugs.md).)* Once `RMP_on` is exposed in `&in1`, `L336-352` constrains only `var_A3`, yet `L362-371` disables wall Dirichlet BCs on **`var_AR` and `var_AZ` as well** (`(k == var_A3) .or. (k == var_AR) .or. (k == var_AZ)`), unpinning $A_R^{(n)}, A_Z^{(n)}$ around the entire wall!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_020`), which proves:
1. Fourier projection of a 3D Mach-1 residual $\mathcal{C}(\phi) = u(\phi) - c_s(\phi) b(\phi)$ on `n_tor = 3, n_plane = 4` (`RHS = 0` freezes 100% of the initial $n = 1$ sheath error, matching the live `8.463e-04` single-step discrepancy measured on 3D `jorek_model750`).
2. Exact boolean truth table of `(apply_RMP_BC, apply_psi_BC, is_freebound)` for $n = 3$ (`in = 6, 7`) when `freeboundary = .true.` (on $n = 0, 1$) and `RMP_on = .true.` (on $n = 3$): all three evaluate to `.false.` (`0` boundary constraints applied!).

---

## 3. Fix Proposals

1. **Evaluate 3D Mach-1 sheath residual across toroidal planes & project onto all harmonics `in = 1..n_tor` (`models/model710`–`750/mod_boundary_conditions.f90`):**
   Reconstruct `(A3, AR, AZ, A3_p, AR_p, AZ_p, uR, uZ, up, Ti, Te)` (and their `_b` tangential derivatives) on `n_plane` toroidal planes `mp = 1..n_plane`, evaluate $\mathcal{C}(\phi_{mp}) = \mathbf{u}(\phi_{mp}) - \text{factor}(\phi_{mp})\,\beta(\phi_{mp})\,\mathbf{B}(\phi_{mp})$ (and $\partial_b\mathcal{C}(\phi_{mp})$), and project `-Zbig * C_in` into `RHS_loc` for **all `in = 1..n_tor`** (not just `in == 1`).
2. **Replace `(.not. freeboundary)` with `(.not. is_freebound(in, var_psi))` (`model600:240`, `model303:264`, and `var_A3` in `model710–750:314`), and keep `apply_psi_BC = .true.` for `var_AR` and `var_AZ` under `RMP_on` in `model710–750:362-371`** until vector-potential RMP profiles $(A_{R,\text{RMP}}, A_{Z,\text{RMP}})$ are provided.
