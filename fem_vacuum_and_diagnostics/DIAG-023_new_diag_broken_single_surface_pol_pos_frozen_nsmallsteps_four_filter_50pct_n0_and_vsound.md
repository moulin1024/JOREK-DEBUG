# DIAG-023: `new_diag` Single-Surface `create_pol_pos` Always Fails (`ierr = 99`), `mod_straight_field_line` Freezes `nsmallsteps` & Flips $\theta^*$ Helicity, `mod_four_filter` Breaks `mabs` & Cuts $n = 0$ Modes by `-50%`, and `V_sound` Is Divided by $|\mathbf{B}|$

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-023` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`mod_position` Drops `nTht` on `100%` of Single-Surface `create_pol_pos(PsiN, nTht)` Calls [`ierr = 99`] and Stretches $\theta^*$ by $N_\theta/(N_\theta-1)$ [`+20%` at $N_\theta = 6$]; `mod_straight_field_line` Never Updates `(rn, zn)` Inside `FL_SMALLSTEPS` [`3×` Step Loss] and Reverses $\theta^*$ Handedness [$m \to -m$] When $(\psi_{\text{bnd}} - \psi_{\text{axis}})/F_0 < 0$; `mod_four_filter` Breaks All 3 `mabs` Branches & Loses `-50%` of Every $n = 0$ Mode; & `mod_expression` Outputs `V_sound` Too Small by $|\mathbf{B}|$ [`5.3×` in ITER])** |
| **Category** | `jorek2_postproc` / `new_diag` Coordinate, Straight-Field-Line, Spectral-Filter, & Expression Engine (`diagnostics/new_diag/`, `diagnostics/postproc/postproc_help.f90`) |
| **Affected File(s)** | [diagnostics/new_diag/mod_position.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_position.f90#L292-L314), [L327-L362](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_position.f90#L327-L362), [L483-L492](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_position.f90#L483-L492), [L581](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_position.f90#L581); [diagnostics/new_diag/mod_straight_field_line.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_straight_field_line.f90#L412-L415), [L428-L497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_straight_field_line.f90#L428-L497); [diagnostics/new_diag/mod_four_filter.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_four_filter.f90#L223-L231), [L319-L332](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_four_filter.f90#L319-L332), [L522-L537](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_four_filter.f90#L522-L537); [diagnostics/new_diag/mod_expression.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L518), [L1285-L1365](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L1285-L1365), [L1489-L1511](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L1489-L1511), [L2011](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L2011); [diagnostics/postproc/postproc_help.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/postproc_help.f90#L58), [L413](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/postproc_help.f90#L413), [L683-L687](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/postproc_help.f90#L683-L687) |
| **Affected Models** | `jorek2_postproc` & `new_diag` diagnostic suite across all models |
| **Trigger Conditions** | Single-surface `pol_pos`, straight-field-line tracing (`four2d`/`theta_star`), `apply_four_filter` (`mabs_*` or $n = 0$ modes), or `V_sound`/`Vstar_e`/Full-MHD expressions |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

*(Strictly distinct from [DIAG-001](DIAG-001_new_diag_curvature_machpol_and_integrals3D.md) [`B_R/B_Z` & `Mach_pol` line ordering] and [DIAG-012](DIAG-012_new_diag_aliasing_1char_hdf5_vtk_binary_and_postproc_driver_bugs.md) [`nTht=6, nphi=4` hardcode & 1-char HDF5 names].)*

1. **`mod_position.f90` — Broken Single-Surface `create_pol_pos`, Stretched $\theta^*$, Reversed `bnd_pos` Sides 3/4, & Shifted `iplane` (`L292-L313, L327-L361, L483-L492, L581`):**
   - `L327-L330`: `if (present(PsiN) .and. present(nTht))` recursively calls `create_pol_pos(..., PsiNmin=PsiN, PsiNmax=PsiN, nPsiN=1)` **omitting `nTht=nTht`**, falling straight into `ierr = 99` on 100% of single-surface calls (`L336` also writes `(min < 0) .and. (max > 1)` instead of `.or.`).
   - `L361`: assigns `theta_star = 2*PI*(j-1)/(nTht-1)` to periodic points sampled at $2\pi(j-1)/N_\theta$, stretching $\theta^*$ by $\frac{N_\theta}{N_\theta - 1}$ (`+20%` at $N_\theta = 6$; `0/0 = NaN` at `nTht = 1` and `nR/nZ/n = 1` at `L292-L313`).
   - `L483-L492` omits `1 - s_or_t` on sides 3 & 4 (duplicating `(0,0)` and dropping `(1,1)`), and `L581` uses `real(iplane)` instead of `real(iplane - 1)`.
2. **`mod_straight_field_line.f90` — Frozen `(rn, zn)` Inside `FL_SMALLSTEPS` & Reversed $\theta^*$ Handedness ($m \to -m$) (`L414, L428-L497`):**
   `rn, zn` are initialized before `do i = 1, NSMALLSTEPS` (`nsmallsteps = 3`) and **never updated (`rn = rp; zn = zp` omitted!)**, repeating the first sub-step 3 times (`3×` shorter step, triggering false `nmaxsteps too small` aborts). When $(\psi_{\text{bnd}} - \psi_{\text{axis}})/F_0 < 0$, traced points wind clockwise ($0 \to -2\pi$) while `L494-L496` labels `t2` increasing $0 \to +2\pi$, flipping $m \to -m$.
3. **`mod_four_filter.f90` — Broken `mabs` Filters, `-50%` $n = 0$ Hermitian Loss, & Nyquist Overwrite (`L223-L231, L319-L332, L522-L537`):**
   - `L320-L323` passes `m_end=+mabs_start` and `m_start=-mabs_start` (ignoring `mabs_end`!); `L326` `mabs_end=K` omits `m_start` (keeping all $m < -K$); `L331` `mabs_start=K` passes `m_start=-K` without `m_end` (keeping $|m| < K$!).
   - At $n = 0$, keeping signed $+m$ (`cp(1, m+1)`) while zeroing conjugate $-m$ (`cp(1, N-m+1)`) violates Hermitian symmetry of `c2r_2d`, cutting every filtered $n = 0$ mode amplitude by **`-50%` (`0.5 * cos(m*theta)`)**, while even-grid Nyquist bin `m_max + 1` is zeroed when `-m_max` is rejected.
4. **`mod_expression.f90` & `postproc_help.f90` — `V_sound` Divided by $|\mathbf{B}|$ (`5.3×`), `get_expr_num` OOB, 2T `Vstar_e` Using `Ti0`, & Full-MHD Uninit `Bnorm` (`L518, L1285-L1365, L1489-L1511, L2011`):**
   `Vsound = sqrt(GAMMA*T0_corr)/sqrt(BB2)` is divided by $|\mathbf{B}|$, yet `case ('V_sound')` outputs `Vsound / fact_time` instead of `Vsound * fact_vpar` (**too small by $|\mathbf{B}| \approx 5.3\times$ in ITER**, inflating `Mach_pol` by $|\mathbf{B}|$); `get_expr_num` loops to `exprs_all%n_expr` instead of `expr_list%n_expr`; `Vperp_e`/`Vstar_e` uses ion `Ti0`; `#ifdef fullmhd` leaves `Bnorm`/`Btan` uninitialized; and `postproc_help.f90:58, 686` omits `case ('qprofile')` and prints `'Switches to SI units.'` for `spi-state`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_023`).

---

## 3. Fix Proposals

1. Pass `nTht=nTht` at `mod_position.f90:329`, use `.or.` at `L336`, divide by `real(nTht)` at `L361`, orient sides 3/4 with `1.d0 - s_or_t`, and use `real(iplane - 1)` at `L581`.
2. Add `rn = rp; zn = zp` inside `FL_SMALLSTEPS` and orient `deltaphi` by `sign(deltaphi, (psi_bnd - psi_axis)*F0)` in `mod_straight_field_line.f90`.
3. Fix all three `mabs_*` ranges and preserve $n = 0$ Hermitian conjugate pairs (and Nyquist bin) in `mod_four_filter.f90`; scale `'V_sound'` by `fact_vpar`, bound `get_expr_num` by `expr_list%n_expr`, and use `Te0` in `Vstar_e` in `mod_expression.f90`.
