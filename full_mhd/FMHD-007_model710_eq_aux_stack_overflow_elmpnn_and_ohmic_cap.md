# FMHD-007: `model710` `eq_aux` Stack Buffer Overflow (`'epf'`), Unreset `ELM_pnn` Accumulation Across `model710/711/712/750`, & Uncapped `eta_T_ohm` ($10^{10}\times$) in `model711/712`

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Stack Buffer Overflow Corrupting EP Pressure Force, Unbounded 3D FFT `ELM_pnn` Matrix Corruption, & $10^{10}\times$ Cold-SOL Ohmic Heating Blow-Up)** |
| **Category** | Full-MHD Tokamak Models (`models/model{710,711,712,750}/`) |
| **Affected File(s)** | [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L53), [L377-L381](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L377-L381), [L566-L577](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L566-L577), [L719-L722](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L719-L722); [models/model711/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L350-L357), [L627-L633](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L627-L633), [L927-L946](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L927-L946); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L385-L393), [L663-L666](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L663-L666), [L983-L1002](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L983-L1002); [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L837-L840) |
| **Affected Models** | `model710` (Bugs 1–2), `model711` & `model712` (Bugs 2–3), `model750` (Bug 2) |
| **Trigger Conditions** | **Live Opt-In:** `use_epf = .true.` in `model710` (Bug 1); `eta_ohmic > 1e-12` + `n_tor > n_tor_fft_thresh` (default `2`) across `710/711/712/750` (Bug 2); `eta_ohmic > 0` in X-point runs in `711/712` (Bug 3) |
| **Git Provenance** | Full-MHD FFT & EP coupling extensions ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `model710` Stack Buffer Overflow in `eq_aux_g/s/t/p` + Absent Optional-Arg Dereference ([L53, L377-L381, L566-L577](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L53))
```fortran
real*8, dimension(n_plane,n_var,n_gauss,n_gauss) :: eq_aux_g, eq_aux_s, eq_aux_t, eq_aux_p ! n_var = 8!
...
if (.not. present(aux_nodes)) then
  do i=1,n_vertex_max
    aux_nodes(i)%values(:,:,:) = 0.d0   ! BUG: dereferences absent optional argument!
  enddo
endif
...
if (present(aux_nodes)) then
  do k=1,n_aux_var                      ! BUG: n_aux_var = 12 under 'epf' > n_var = 8!
    eq_aux_g(mp,k,ms,mt) = ...
```
In `model710`, `n_var = 8`, whereas enabling `'epf'` sets `n_aux_var = 12` (`particles/mod_coupling_settings.f90:500-501`). In Fortran column-major layout `(n_plane, 8, n_gauss, n_gauss)`, writing `k = 9..12` at Gauss point `(ms, mt)` **overwrites `k = 1..4` (`PI_RR, PI_ZZ, PI_PHIPHI, PI_RZ`) at the next Gauss point `(ms+1, mt)`** — corrupting the converged EP pressure-tensor force $\nabla\cdot\boldsymbol{\Pi}_{\text{EP}}$ and overflowing each stack array by `4 * n_plane * 8` bytes at `(n_gauss, n_gauss)`. *(Note: the absent-`aux_nodes` dereference at `L377-381` is latent in standard `jorek2_main`/`kinetic_main`, which always pass `aux_nodes`, whereas the `eq_aux` stack buffer overflow is 100% live whenever `'epf'` is enabled in `model710`.)*

### 1.2 Unreset `ELM_pnn` Accumulating Across Test Functions, Elements, & Timesteps (`model710/711/712/750`)
`ELM_pnn` is a persistent per-OpenMP-thread workspace (`thread_struct(tid)%ELM_pnn`) holding $\partial_{\phi\phi}$ Ohmic-heating Jacobian entries when `eta_ohmic > 1e-12` in 3D FFT mode (`n_tor > 2`).
- In `model710:719-722` and `model750:837-840`, `ELM_pnn` is NOT reset inside the `(i, j)` test-function loop, so row `(i, j)` receives the cumulative sum of **all prior test functions** $(i', j') \le (i, j)$ (up to $16\times$ cubic / $36\times$ quintic).
- In `model711:350-357, 627-633` and `model712:385-393, 663-666`, `ELM_pnn` is reset **neither at subroutine entry nor inside `(i, j)`**, growing **unboundedly across every test function, every element, and every timestep** of the entire simulation!

### 1.3 `model711`/`712` Uncapped `eta_T_ohm` in Cold X-Point SOL ([model711:L927-L946](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L927-L946), [model712:L983-L1002](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L983-L1002))
`eta_T` is capped at `T_min` when `xpoint2 .and. Te0 < T_min`, whereas `eta_T_ohm` uses `Te0_corr = max(Te0, 1.d-12)` (`model711:856`) with no `T_min` cap (unlike `model710:993-996`). For $T_{\min} = 10^{-5}$ and cold $T_{e0} \to 10^{-12}$, Ohmic heating exceeds magnetic dissipation by **$(T_{\min}/10^{-12})^{3/2} = 3.16\times 10^{10}\times$**.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_007`).

---

## 3. Fix Proposals

1. In `model710/mod_elt_matrix_fft.f90`: dimension `eq_aux_{g,s,t,p}` with `n_aux_var` (as in `model600:246`), index with `PI_*_idx_kin`, and delete lines `377-381`.
2. Zero `ELM_pnn = 0.d0` at entry in `model711`/`712`, and zero `ELM_pnn(:,:,1:n_var) = 0.d0` inside the `(i, j)` loop across `model710/711/712/750`.
3. Add the `if (eta_T_dependent .and. xpoint2 .and. Te0 < T_min)` cap to `eta_T_ohm` / `deta_dT_ohm` in `model711`/`712`.
