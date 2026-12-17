# NUM-005: Latent Single-Precision `cmplx()` Portability Hazard & Unread Uninitialized Tail Across All 21 Copies of `my_fft`

| Field | Value |
|---|---|
| **Bug ID** | `NUM-005` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/my-fft-bounds-and-precision`, [`d2b98e481`](https://github.com/moulin1024/JOREK/commit/d2b98e481d0a8b464fe6c06525987c1ca9615ec0)); still open in `upstream/develop` (`963d5790a`) |
| **Severity** | **Low/Medium — Latent Portability Hazard & Standard UB (Not Active in Any Shipped JOREK Build)** |
| **Category** | Toroidal FFT Assembly Wrappers (`models/*/mod_elt_matrix_fft.f90`, `model333/mod_elm_apply_fft.f90`, `particles/diagnostics/`) |
| **Affected File(s)** | All **21** copies of `my_fft`, e.g. [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5835-L5837) (`model002`, `003`, `004`, `180`, `183`, `199`, `303`, `305`, `306`, `307`, `333/mod_elm_apply_fft.f90`, `401`, `500`, `501`, `502`, `600`, `710`, `711`, `712`, `750`, and `particles/diagnostics/mod_coupled_projection.f90`) |
| **Affected Models** | Only compiled when `USE_FFTW` is **off**; **latent** under all shipped JOREK `Make.inc` / `defaults.mk` configurations |
| **Trigger Conditions** | **Latent in shipped builds:** Every shipped GNU `Make.inc` sets `-fdefault-real-8` and Intel `defaults.mk:90` sets `-r8`. Only triggers if built with `USE_FFTW` off AND **without** real-8 promotion (which causes both single-precision truncation and `SIGFPE` on `real(8)->complex(4)` sNaN conversion under `DEBUG=1`), or under Intel `DEBUG=1` `-check uninit` |
| **Git Provenance** | [`9f59147b99`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23 in `model600`; legacy pattern across all 21 copies) |

---

## 1. Detailed Bug Description

Across all 21 copies of `my_fft` (e.g., [models/model600/mod_elt_matrix_fft.f90:L5831-L5837](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5831-L5837)):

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

### 2.1 Real-to-Complex FFT Tail Loop (Unread Garbage — Non-Trapping in Shipped GNU Builds)
For a real sequence $x_0, \dots, x_{n-1}$ of even length $n$, `RFT2(tmp_fft, n, 1)` writes only `tmp_fft(1 : n + 2)` ($n/2 + 1$ complex pairs). Every array access in `do i = 1, n` stays within allocated bounds (`tmp_fft(2*n+2)`, `out_fft(n_plane)`), and **no caller reads slots `n/2+2 .. n`** (all callers are guarded by `l <= n_plane/2` or `k <= (n_tor+1)/2`, and `mod_startup_teardown.f90:331` enforces `n_plane >= 2*(n_tor - 1)`).
- **Empirically verified with `gfortran DEBUG=1 + -fdefault-real-8`:** **does NOT trap** (`exit=0`) because `cmplx(r8, r8)` with `-fdefault-real-8` bit-copies sNaN without floating-point conversion.
- It traps **only** (a) in builds *without* `-fdefault-real-8`, where the `real(8) -> complex(4)` conversion triggers `SIGFPE` (a symptom of the missing `kind=8` below), or (b) under strict uninitialized-read checks (e.g., Intel `DEBUG=1` `-check uninit`).

### 2.2 Fortran Intrinsic `cmplx(x, y)` Default-Kind Portability Hazard
By the Fortran standard, `cmplx(x, y)` **without** `kind=8` returns default single-precision `complex(kind=4)`, truncating ~9 digits (`5.96e-8` relative error) if compiled without real-8 promotion. However, Intel `defaults.mk:90` always adds `-r8`, and every shipped GNU `Make.inc` adds `-fdefault-real-8` (though `defaults.mk:50` adds it only to `F77FLAGS`), making this a **latent portability hazard** rather than an active production bug.

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_num_005`).
2. Compile `my_fft` **without** `-fdefault-real-8`: `cmplx(r8, r8)` truncates `out_fft` to 7 digits, and adding `DEBUG=1` (`-finit-real=snan -ffpe-trap=invalid`) triggers `SIGFPE` at `i = n/2 + 2`. With `-fdefault-real-8`, `gfortran DEBUG=1` does not trap and modes `1..n/2+1` are accurate.

---

## 4. Impact Analysis

- **Current production impact:** **None** in shipped JOREK builds (all supported Intel/GNU configs promote default real to 8 bytes, and callers never read modes `> n/2+1`; also inactive whenever `USE_FFTW` is enabled).
- **Hardening value:** Keeping branch `d2b98e481` eliminates standard Fortran UB (uninitialized read of `tmp_fft(n+3:2*n)`) and removes silent dependence on `-fdefault-real-8` / `-r8`.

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
