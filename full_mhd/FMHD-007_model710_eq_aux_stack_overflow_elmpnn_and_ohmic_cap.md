# FMHD-007: `model710` `eq_aux` Stack Buffer Overflow (`'epf'`), Unreset `ELM_pnn` Accumulation Across `model710/711/712/750`, & Uncapped `eta_T_ohm` ($10^{10}\times$) in `model711/712`

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-19)*. The code observations hold, but the impact was overstated. The item that sets the grade: the unreset `ELM_pnn` buffer is silent but affects only the matrix (Jacobian), and it needs `eta_ohmic > 1e-12` (default `0`). The `model710` `eq_aux` out-of-bounds index is real, but in the supported `epf` setup the extra slots are zeroed placeholders, so the aliased writes add exactly 0 and nothing is corrupted (bounds-checked builds abort). The `model711`/`712` uncapped `eta_T_ohm` changes the solved equations only in a rare edge case (a user-raised `T_min` with $T_{e0}$ driven to about 0). No regression test exercises any of the three paths. |
| **Category** | Full-MHD Tokamak Models (`models/model{710,711,712,750}/`) |
| **Affected File(s)** | [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L53), [L377-L381](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L377-L381), [L566-L577](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L566-L577), [L719-L722](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L719-L722); [models/model711/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L350-L357), [L627-L633](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L627-L633), [L927-L946](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L927-L946); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L385-L393), [L663-L666](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L663-L666), [L983-L1002](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L983-L1002); [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L837-L840) |
| **Affected Models** | `model710` (Bugs 1–2), `model711` & `model712` (Bugs 2–3), `model750` (Bug 2) |
| **Trigger Conditions** | **Opt-in:** `use_epf = .true.` in `model710` (Bug 1; no effect in epf-only runs); `eta_ohmic > 1e-12` (default `0`) + `n_tor > n_tor_fft_thresh` (default `2`) across `710/711/712/750` (Bug 2; Jacobian-only); `eta_ohmic > 0` with a user `T_min > 1e-12` and $T_{e0} < T_{\min}$ in X-point `711/712` runs (Bug 3). No regression test sets `eta_ohmic` or `epf` for these models. |
| **Git Provenance** | **`eq_aux` arrays and absent-argument dereference:** [`8cdf2f9dd`](https://github.com/iterorganization/JOREK/commit/8cdf2f9ddf7aacb75cc9ba6407cef56002cbed2c) (2022-01-04; the loop then stopped at `n_var`). **Out-of-bounds index:** [`ac36a8a1f`](https://github.com/iterorganization/JOREK/commit/ac36a8a1f0d00c6f7d1c60bb4c4eef9cf46bb457) (2026-03-13, loop changed to `n_aux_var`), restructured in [`27ea491fa`](https://github.com/iterorganization/JOREK/commit/27ea491fae56153985e18317790fbb252655e978) (2026-03-31); the `+5` placeholder slots date from [`b173b5757`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) (2025-03-05). **`ELM_pnn`:** [`640f5cab8`](https://github.com/iterorganization/JOREK/commit/640f5cab8a591501251e2a21b308d923606e2397) (`model710`, 2022-03-28), [`d94efc5bd`](https://github.com/iterorganization/JOREK/commit/d94efc5bd6f3f3a57eab1565aee1457c70ba24c3) (`711`/`712`, 2022-03-28), [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (`model750`, 2023-02-09). **Uncapped `eta_T_ohm`:** code block from [`9e36098ce`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280) (`711`, 2020-10-09) and [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (`712`, 2020-10-10); it started affecting results when [`d94efc5bd`](https://github.com/iterorganization/JOREK/commit/d94efc5bd6f3f3a57eab1565aee1457c70ba24c3) added the Ohmic term to the right-hand side. The previously cited `963d5790a` is the baseline merge, not an origin. |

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
In `model710`, `n_var = 8`, whereas enabling `'epf'` sets `n_aux_var = 12` (`particles/mod_coupling_settings.f90:500-501`). In Fortran column-major layout `(n_plane, 8, n_gauss, n_gauss)`, writing `k = 9..12` at Gauss point `(ms, mt)` **overwrites `k = 1..4` (`PI_RR, PI_ZZ, PI_PHIPHI, PI_RZ`) at the next Gauss point `(ms+1, mt)`** and runs `4 * n_plane` doubles past the end of each array at `(n_gauss, n_gauss)`. **No corruption in the supported setup:** slots 8–12 are the unused `+5` placeholders; their projection right-hand side is zeroed (`kinetic_main` L245) and nothing fills it, so each aliased write adds `+0.0` and leaves `PI_RR..PI_RZ` unchanged, and the write past the end stores the same value back. Bounds-checked builds abort here. Real corruption would need a coupling scheme that puts non-zero data at `k >= 9`, and in such setups the hard-coded indices 1–6 at L1071–L1111 are already wrong (see PART-029). *(Note: the absent-`aux_nodes` dereference at `L377-381` is latent in standard `jorek2_main`/`kinetic_main`, which always pass `aux_nodes`, whereas the out-of-bounds index is live whenever `'epf'` is enabled in `model710` since `ac36a8a1f`, but harmless there as explained above.)*

### 1.2 Unreset `ELM_pnn` Accumulating Across Test Functions, Elements, & Timesteps (`model710/711/712/750`)
`ELM_pnn` is a per-OpenMP-thread workspace (`thread_struct(tid)%ELM_pnn`, allocated and zeroed on every `construct_matrix` call, `data_structure` L339/L349) holding $\partial_{\phi\phi}$ Ohmic-heating Jacobian entries when `eta_ohmic > 1e-12` in 3D FFT mode (`n_tor > 2`).
- In `model710:719-722` and `model750:837-840`, `ELM_pnn` is NOT reset inside the `(i, j)` test-function loop, so row `(i, j)` receives the cumulative sum of **all prior test functions** $(i', j') \le (i, j)$ (up to $16\times$ cubic / $36\times$ quintic).
- In `model711:350-357, 627-633` and `model712:385-393, 663-666`, `ELM_pnn` is reset **neither at subroutine entry nor inside `(i, j)`**, so it accumulates over all test functions and all elements a thread handles within one matrix build (not across timesteps: the buffer is re-zeroed on every `construct_matrix` call).

**Jacobian-only:** `ELM_pnn` feeds only `ELM`; the right-hand-side Ohmic term uses Gauss-point values. Whether the `711`/`712` accumulation is large enough to stall convergence was not verified.

### 1.3 `model711`/`712` Uncapped `eta_T_ohm` in Cold X-Point SOL ([model711:L927-L946](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L927-L946), [model712:L983-L1002](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L983-L1002))
`eta_T` is capped at `T_min` when `xpoint2 .and. Te0 < T_min`, whereas `eta_T_ohm` uses `Te0_corr = max(Te0, 1.d-12)` (`model711:856`) with no `T_min` cap (unlike `model710:993-996`). For $T_{\min} = 10^{-5}$ and cold $T_{e0} \to 10^{-12}$, Ohmic heating exceeds magnetic dissipation by **$(T_{\min}/10^{-12})^{3/2} = 3.16\times 10^{10}\times$**. This is a worst case: it needs a user-raised `T_min` (the default `1e-20`, `preset_parameters.f90` L292, reverses the mismatch), $T_{e0} \le 10^{-12}$ (a zero or negative undershoot) and `eta_ohmic = eta`. The uncapped value does enter the solved $T_e$ equation (`model711` L1383, `model712` L1574).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_007`).

---

## 3. Fix Proposals

1. In `model710/mod_elt_matrix_fft.f90`: dimension `eq_aux_{g,s,t,p}` with `n_aux_var` (as in `model600:246`), index with `PI_*_idx_kin`, and delete lines `377-381`.
2. Zero `ELM_pnn = 0.d0` at entry in `model711`/`712`, and zero `ELM_pnn(:,:,1:n_var) = 0.d0` inside the `(i, j)` loop across `model710/711/712/750`.
3. Add the `if (eta_T_dependent .and. xpoint2 .and. Te0 < T_min)` cap to `eta_T_ohm` / `deta_dT_ohm` in `model711`/`712`.
