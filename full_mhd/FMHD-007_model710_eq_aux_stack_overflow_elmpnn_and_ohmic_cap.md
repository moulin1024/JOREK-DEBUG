# FMHD-007 — FFT Ohmic Jacobian accumulation, out-of-bounds EPF indices and cold X-point resistivity

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. The opt-in Ohmic Jacobian reuses contributions from earlier rows. Model710 also indexes outside its auxiliary arrays under EPF. The supported zero placeholders limit the expected numerical effect of in-array aliases, but out-of-bounds access remains undefined. Models 711 and 712 can use different cold resistivity coefficients in induction and heating. No regression case exercises these paths. |
| **Category** | Full-MHD Tokamak Models (`models/model{710,711,712,750}/`) |
| **Affected File(s)** | [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L53), [L377-L381](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L377-L381), [L566-L577](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L566-L577), [L719-L722](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L719-L722); [models/model711/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L350-L357), [L627-L633](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L627-L633), [L927-L946](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L927-L946); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L385-L393), [L663-L666](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L663-L666), [L983-L1002](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L983-L1002); [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L837-L840) |
| **Affected Models** | `model710` (Bugs 1–2), `model711` & `model712` (Bugs 2–3), `model750` (Bug 2) |
| **Trigger Conditions** | Model710 with `use_epf=.true.` for the invalid subscripts. FFT assembly with `eta_ohmic > 1e-12` (default zero) and `n_tor > n_tor_fft_thresh` (default threshold 2) for the workspace error. For the cold mismatch in 711/712, use temperature-dependent nonzero resistivity and Ohmic heating with `xpoint2` and `Te0 < T_min`. |
| **Git Provenance** | **`eq_aux` arrays and absent-argument dereference:** [`8cdf2f9dd`](https://github.com/iterorganization/JOREK/commit/8cdf2f9ddf7aacb75cc9ba6407cef56002cbed2c) (2022-01-04; the loop then stopped at `n_var`). **Out-of-bounds index:** [`ac36a8a1f`](https://github.com/iterorganization/JOREK/commit/ac36a8a1f0d00c6f7d1c60bb4c4eef9cf46bb457) (2026-03-13, loop changed to `n_aux_var`), restructured in [`27ea491fa`](https://github.com/iterorganization/JOREK/commit/27ea491fae56153985e18317790fbb252655e978) (2026-03-31); the `+5` placeholder slots date from [`b173b5757`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) (2025-03-05). **`ELM_pnn`:** [`640f5cab8`](https://github.com/iterorganization/JOREK/commit/640f5cab8a591501251e2a21b308d923606e2397) (`model710`, 2022-03-28), [`d94efc5bd`](https://github.com/iterorganization/JOREK/commit/d94efc5bd6f3f3a57eab1565aee1457c70ba24c3) (`711`/`712`, 2022-03-28), [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (`model750`, 2023-02-09). **Uncapped `eta_T_ohm`:** code block from [`9e36098ce`](https://github.com/iterorganization/JOREK/commit/9e36098ceabb632ddf99440acf47ffa7f3d65280) (`711`, 2020-10-09) and [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (`712`, 2020-10-10); it started affecting results when [`d94efc5bd`](https://github.com/iterorganization/JOREK/commit/d94efc5bd6f3f3a57eab1565aee1457c70ba24c3) added the Ohmic term to the right-hand side. The previously cited `963d5790a` is the baseline merge, not an origin. |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `model710` invalid subscripts in `eq_aux_g/s/t/p` and latent optional-argument dereference ([L53, L377-L381, L566-L577](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L53))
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
With EPF, `particles/mod_coupling_settings.f90` L500–501 sets `n_aux_var = 12`. The second subscript of each array has extent 8. In contiguous storage, indices 9–12 would overlap slots 1–4 at the next Gauss point and extend up to `4*n_plane` doubles beyond the array at the last point. The EPF-only projection zeroes placeholder slots 8–12 (`kinetic_main` L245). Adding zero to an existing finite entry would preserve that entry, but this observation cannot establish safety past the end of the array. Bounds checks can stop on the first invalid index. See PART-029 for mixed coupling. The separate absent-argument path is latent because `jorek2_main` and `kinetic_main` pass `aux_nodes`.

### 1.2 `ELM_pnn` accumulates within a matrix build
`ELM_pnn` is a per-OpenMP-thread workspace (`thread_struct(tid)%ELM_pnn`, allocated and zeroed on every `construct_matrix` call, `data_structure` L339/L349) holding $\partial_{\phi\phi}$ Ohmic-heating Jacobian entries when `eta_ohmic > 1e-12` in 3D FFT mode (`n_tor > 2`).
- In `model710:719–722` and `model750:837–840` the reset occurs once per element. A later test-function row receives the sum of its own contribution and all preceding rows in that element. The sign and size depend on the entries.
- In `model711:350–357,627–633` and `model712:385–393,663–666` earlier elements assigned to the same thread also contribute. A new `construct_matrix` call clears the workspace.

**Jacobian-only:** `ELM_pnn` feeds only `ELM`; the right-hand-side Ohmic term uses Gauss-point values. Whether the `711`/`712` accumulation is large enough to stall convergence was not verified.

### 1.3 `model711`/`712` different lower temperature limits in the X-point SOL ([model711:L927-L946](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_elt_matrix_fft.f90#L927-L946), [model712:L983-L1002](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L983-L1002))
For `eta_T_dependent` and `xpoint2` with `Te0 < T_min`, induction evaluates `eta_T` at `T_min`. Heating evaluates `eta_T_ohm` at `Te0_corr = max(Te0, 1.d-12)`, subject to its own upper cap. With equal positive `eta_ohmic` and `eta` and both temperatures below the upper caps, the coefficient ratio is $(T_{\min}/T_{e,\mathrm{corr}})^{3/2}$. At $T_e=0$ it is $3.16\times10^{10}$ for a user setting of $10^{-5}$ and $10^{-12}$ for the default $10^{-20}$ (`preset_parameters.f90` L292). These are examples of coefficient ratios. Actual power also depends on the fields. The coefficient enters the temperature equation at `model711` L1383 and `model712` L1574.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_fmhd_007` tracks one synthetic Jacobian entry over two rows and two elements, checks the EPF array offsets and compares both cold coefficients against warm and non-X-point controls. It does not execute out-of-bounds accesses or measure solver convergence.

---

## 3. Fix Proposals

1. In `model710/mod_elt_matrix_fft.f90`: dimension `eq_aux_{g,s,t,p}` with `n_aux_var` (as in `model600:246`), index with `PI_*_idx_kin`, and delete lines `377-381`.
2. Zero `ELM_pnn = 0.d0` at entry in `model711`/`712`, and zero `ELM_pnn(:,:,1:n_var) = 0.d0` inside the `(i, j)` loop across `model710/711/712/750`.
3. Define a common lower temperature policy for induction and Ohmic heating in models 711 and 712. Apply it consistently to the coefficients and derivatives, retaining the separate upper caps. Test the default and raised floors.
