# NUM-005: Uninitialized Read Beyond Nyquist & Single-Precision `cmplx()` Truncation Across All 21 Copies of `my_fft`

| Field | Value |
|---|---|
| **Bug ID** | `NUM-005` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/my-fft-bounds-and-precision`, [`d2b98e481`](https://github.com/moulin1024/JOREK/commit/d2b98e481d0a8b464fe6c06525987c1ca9615ec0)); still open in `upstream/develop` (`e0b2b812d`) |
| **Severity** | **High — Tier 1 (SIGFPE Crash Under `DEBUG=1` & Silent Single-Precision Truncation Without `-fdefault-real-8`)** |
| **Category** | Toroidal FFT Assembly Wrappers (`models/*/mod_elt_matrix_fft.f90`, `particles/diagnostics/`) |
| **Affected File(s)** | All **21** copies of `my_fft`, e.g. [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L5835-L5837) (`model002`, `003`, `004`, `180`, `183`, `199`, `303`, `305`, `306`, `307`, `333`, `401`, `500`, `501`, `502`, `600`, `710`, `711`, `712`, `750`, and `particles/diagnostics/mod_coupled_projection.f90`) |
| **Affected Models** | **Every** JOREK FFT-assembled physics model (20 models) + kinetic coupled projection |
| **Trigger Conditions** | **Bug A (uninitialized read):** Unconditional on every `my_fft` call; triggers immediate `SIGFPE` under `DEBUG=1` (`-finit-real=snan -ffpe-trap=invalid`). **Bug B (precision truncation):** Unconditional unless compiled with `-fdefault-real-8` / `-r8` |
| **Git Provenance** | `9f59147b99` (2021-03-23, M. Hoelzl in `model600`; legacy pattern across all 21 copies) |

---

## 1. Detailed Bug Description

Across all 21 copies of `my_fft` (e.g., [models/model600/mod_elt_matrix_fft.f90:L5831-L5837](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L5831-L5837)):

```fortran
! models/model600/mod_elt_matrix_fft.f90:5831-5837 (BUGGY on L5835-L5836!)
tmp_fft(1:n) = in_fft(1:n)
call RFT2(tmp_fft,n,1)

do i=1,n                                          ! BUG 1: RFT2 only populates 1 .. n/2+1 complex pairs!
  out_fft(i) = cmplx(tmp_fft(2*i-1),tmp_fft(2*i)) ! BUG 2: missing kind=8 truncates to single precision!
enddo
```

---

## 2. Mathematical & Standards Proof

### 2.1 Real-to-Complex FFT Output Bounds (Bug 1)
For a real sequence $x_0, \dots, x_{n-1}$ of even length $n$, Hermitian symmetry $X_{n-k} = \overline{X_k}$ implies only the $n/2 + 1$ unique Fourier modes $k = 0, 1, \dots, n/2$ exist. `RFT2(tmp_fft, n, 1)` writes **only** `tmp_fft(1 : 2*(n/2) + 2)` ($n + 2$ real values = $n/2 + 1$ complex pairs).
- Looping `do i = 1, n` accesses `tmp_fft(n+3 : 2*n)` ($n/2 - 1$ complex pairs = $n - 2$ real elements) which are **never written by `RFT2`** (uninitialized stack/sNaN memory!).
- Under `DEBUG=1` with `-finit-real=snan -ffpe-trap=invalid`, converting those signaling NaNs inside `cmplx(...)` immediately triggers `SIGFPE`!

### 2.2 Fortran Intrinsic `cmplx(x, y)` Default-Kind Truncation (Bug 2)
By the Fortran 90/95/2003/2008/2018 standard, `cmplx(x, y)` **without** an explicit `kind=` argument ALWAYS returns **default single-precision `complex(kind=4)`**, *even when both arguments `x` and `y` are `real*8` (`kind=8`)*!
- Assigning the single-precision result to `complex*16 :: out_fft(i)` silently truncates every Fourier mode of every FEM matrix/RHS entry from 53-bit significand ($\varepsilon_{64} \approx 1.11 \times 10^{-16}$) down to 24-bit significand ($\varepsilon_{32} \approx 5.96 \times 10^{-8}$ — **losing ~9 decimal digits of precision**!) on any build that does not promote default real via `-fdefault-real-8` / `-r8`.

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_num_005`).
2. Compile any JOREK model with `DEBUG=1` (`-finit-real=snan -ffpe-trap=invalid`) or without `-fdefault-real-8`: `my_fft` immediately traps on `SIGFPE` at `i = n/2 + 2` (or truncates `out_fft` to 7 digits).

---

## 4. Impact Analysis

- Affects **all 20 FFT-assembled JOREK models** plus `mod_coupled_projection.f90`.
- Breaks `DEBUG=1` sNaN trapping across the entire codebase and silently degrades matrix/RHS precision to single precision (`~1e-7`) on builds without implicit real-8 promotion (degrading Newton solver convergence and linear eigenvalue precision).

---

## 5. Fix Proposal (Branch `bugfix/my-fft-bounds-and-precision`, `d2b98e481`)

Apply across all 21 copies of `my_fft`:

```diff
-do i=1,n
-  out_fft(i) = cmplx(tmp_fft(2*i-1),tmp_fft(2*i))
+do i=1,n/2+1
+  out_fft(i) = cmplx(tmp_fft(2*i-1),tmp_fft(2*i),kind=8)
 enddo
```
