# DIAG-022: `jorek2_four` & `fourier.f90` Erase `100%` of Resonant Helical Modes ($m\cdot n > 0$), Pass Uninitialized `ES` Into `determine_theta_mag`, Alias Nyquist Mode via `n_plane - 1` (`/0` at `n_plane = 1`), & Overflow `COMPLEX(4)` in `dfftw`

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-022` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) — **2D FFTW3 Mode-Erasure Live Reproduced With `gfortran-15`**) |
| **Severity** | **High — T2 (Straight-Field-Line Fourier Postprocessor `jorek2_four`: Calls `det_modes()` Before `initialise_parameters` & Passes Uninitialized `ES` [`R_axis = psi_axis = psi_bnd = 0`] Into `determine_theta_mag`; Outputs Only $j = 1..(n_{\text{tor}}+1)/2$ [$k_2 \ge 0$] of 2D `r2c` FFT, Reporting `0.0` [`3.08×10⁻¹⁸` Live FFTW3 Verified] for `100%` of Field-Aligned Resonant Modes $\cos(m\theta^* - n\phi)$; Uses `nequidist_tor = n_plane - 1` Causing `0/0`/OOB at `n_plane = 1` & Nyquist Aliasing of $n_{\max}$; Overflows 8-Byte `complex` Buffer `2×` Without `-fdefault-real-8`; & Writes Header to Closed Unit `42`)** |
| **Category** | Straight-Field-Line Magnetic-Coordinate Fourier Postprocessor (`diagnostics/jorek2_four.f90`, `diagnostics/fourier.f90`) |
| **Affected File(s)** | [diagnostics/jorek2_four.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_four.f90#L21), [L30-L42](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_four.f90#L30-L42), [L52-L60](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_four.f90#L52-L60), [L89-L119](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_four.f90#L89-L119); [diagnostics/fourier.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/fourier.f90#L32), [L44-L52](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/fourier.f90#L44-L52), [L66-L79](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/fourier.f90#L66-L79), [L89](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/fourier.f90#L89), [L111-L122](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/fourier.f90#L111-L122) |
| **Affected Models** | Standalone postprocessor `jorek2_four` (`Makefile:154`) across all tokamak models |
| **Trigger Conditions** | Unconditional when running `jorek2_four` or calling `fourier::transform_qttys` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster, Proofs, & Live FFTW3 Verification

1. **Pre-Init `det_modes()` & Completely Uninitialized `ES` Passed to `determine_theta_mag` ([diagnostics/jorek2_four.f90:L31-L41, L89](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_four.f90#L30-L42)):**
   `jorek2_four.f90` calls `det_modes()` (`L31`, which uses `n_period`) *before* `initialise_parameters` (`L36`), calls `boundary_from_grid` (`L41`), **never calls `update_equil_state`**, and passes uninitialized `ES` (`R_axis = Z_axis = psi_axis = psi_bnd = 0`) into `determine_theta_mag(..., ES, ...)` at `L89`.
2. **`100%` Erasure of All Field-Aligned Resonant Modes $\cos(m_0\theta^* - n_0\phi)$ ($m_0 > 0, n_0 > 0$) — Live FFTW3 Verified (`fourier.f90:49, 112`; `jorek2_four.f90:100-115`):**
   `fourier.f90:112` calls `dfftw_plan_dft_r2c_2d(fftw_plan, nequidist_pts, nequidist_tor, vve(:,:,k,l), vfour(:,:,k,l), FFTW_ESTIMATE)`, storing only non-negative poloidal frequencies $m = i - 1 \in \{0, \dots, N_\theta/2\}$ along dimension 1 and full toroidal frequencies $k_2 = j - 1 \in \{0, \dots, N_\phi - 1\}$ along dimension 2:
   $$\text{vfour}(i, j) = \frac{1}{N_\theta N_\phi}\sum_{a=0}^{N_\theta-1}\sum_{b=0}^{N_\phi-1} f(\theta_a^*, \phi_b)\,e^{-2\pi i\left(\frac{(i-1)a}{N_\theta} + \frac{(j-1)b}{N_\phi}\right)}.$$
   For any resonant tokamak tearing/kink mode $f(\theta^*, \phi) = \cos(m_0\theta^* - n_0\phi) = \frac{1}{2}e^{i(m_0\theta^* - n_0\phi)} + \frac{1}{2}e^{-i(m_0\theta^* - n_0\phi)}$ ($m_0, n_0 > 0$), the stored $m = +m_0$ (`i = m_0 + 1`) amplitude lies at negative toroidal DFT bin $k_2 \equiv -n_0 \pmod{N_\phi} \implies j = N_\phi - n_0 + 1$, while **`vfour(m_0 + 1, n_0 + 1) == 0` identically**! Live `gfortran-15` + `-lfftw3` verification with $(L, M) = (8, 3)$ and $\cos(2\theta^* - \phi)$ confirmed `vfour(3, 2) = (-3.08e-18, -8.64e-17)` (`0.0`) vs `vfour(3, 3) = (0.500000, 0.0)`. Because `jorek2_four.f90:100, 110` outputs only `j = 1 .. (n_tor+1)/2` (`n = 0 .. n_max`) and `i = 1 .. nTht/2+1` (`m >= 0`), **100% of resonant $m\cdot n > 0$ helical modes vanish**.
3. **`nequidist_tor = n_plane - 1` Crash / OOB / Nyquist Aliasing (`fourier.f90:44, 112, 121`; `jorek2_four.f90:100, 110`):**
   - At `n_plane = 1`: `nequidist_tor = 0` causes `0/0 = NaN` (`L76, L121`), NULL `fftw_plan`, and 0-size OOB read `vfour(i, 1, k, ivar)`.
   - Whenever `n_plane - 1 < (n_tor + 1)/2` (e.g. `n_tor = 3, n_plane = 2`), `jorek2_four.f90:110` reads `vfour` out of bounds.
   - On standard power-of-2 FFT meshes `n_plane = 2*n_max` (e.g. `n_tor = 5` [$n_{\max} = 2$], `n_plane = 4`), `nequidist_tor = 2*n_max - 1 = 3 < 2*n_max` violates Nyquist sampling and **aliases 100% of $n = n_{\max}$ onto $n_{\max} - 1$**!
4. **`COMPLEX(4)` `2×` Heap Overflow Without `-fdefault-real-8` & Orphaned Unit-42 Header (`jorek2_four.f90:21, 56, 60`; `fourier.f90:32, 89`):**
   Declares default `complex :: vfour` (8 B without `-fdefault-real-8`) for 16-B double-precision `dfftw_plan_dft_r2c_2d`; writes `# Psi_N ...` to closed unit `42` at `jorek2_four.f90:60` (creating stray `fort.42`); and indexes `element(i_elm_out)` at `fourier.f90:89` without checking `ifail`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_022`).

---

## 3. Fix Proposals

1. Call `det_modes()` *after* `initialise_parameters` and call `update_equil_state(0, node_list, element_list, bnd_elm_list, xpoint, xcase)` before `determine_theta_mag` in `jorek2_four.f90`.
2. Declare `complex*16, allocatable :: vfour(:,:,:,:)`, set `nequidist_tor = max(4, 2 * max(1, n_tor - 1))` with `if (ifail /= 0) cycle` in `fourier.f90`, move `write(42,...)` inside `open(42,...)` (`L103`), and output both $-m$ (from conjugate bin `nequidist_tor - (j-1) + 1`) and $+m$ (from bin `j`).
