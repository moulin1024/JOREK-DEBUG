# DIAG-031: `plots/ppplib.f` Log-Axis `.999` Rounding `645.0 / 0.0` `SIGFPE` (Live Reproduced), Missing `NTOT == 0` Guard, `DLCH2` 81-Char Escape Overflow, `ADV2` `%%Page: 100100` Merge, `CPLOTFE` Literal Mutation, & `jorek2_main` Leaks

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-031` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3 (Live `gfortran-15 -ffpe-trap=zero` Reproduced `exit = -4`: `NFRAME` `.999` Log-Axis Rounding [`AINT(ABS(y) + .999)`] Collapses `YB(1) == YT(1) == k` Whenever $E_{\min}, E_{\max} \in [10^k, 1.002305\times 10^k)$, Causing `LPLOT`/`OFRAME` to Divide `645.0 / 0.0` During Default `write_ps = .true.` End-of-Run Energy Plots; `LPLOT` Reads Uninitialized `xp(1), yp2(1)` When `iplot == 0` [`jorek2_main:1077` Also Leaks 6 `tr_allocate` Arrays]; `DLCH2` Overflows `STROUT*81`; `ADV2` Emits `%%Page: 100100`; & `CPLOTFE` Mutates `NX = ABS(NX)`)** |
| **Category** | PostScript Diagnostic Plotting Library & End-of-Run Energy Summaries (`plots/ppplib.f`, `jorek2_main.f90`, `plots/plot_grid.f90`) |
| **Affected File(s)** | [plots/ppplib.f](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/ppplib.f#L310-L435), [L860-L1085](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/ppplib.f#L860-L1085), [L1910-L2240](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/ppplib.f#L1910-L2240), [L3450-L3920](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/ppplib.f#L3450-L3920), [L4850-L5350](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/ppplib.f#L4850-L5350); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L1045-L1155); [plots/plot_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/plot_grid.f90#L105-L160) |
| **Affected Models** | **All JOREK models (`001`–`750`)** running with default `write_ps = .true.` (`jorek2.ps` PostScript output) |
| **Trigger Conditions** | **Bug 1:** End-of-run `write_ps = .true.` log-energy plot (`IOP = 2`) when `E_min, E_max` lie within $0.23\%$ above a decade $10^k$ (e.g. steady equilibrium / `nstep <= 2`) or when `iplot == 0` (`nstep == 0`); **Bug 2:** Flat contour fields, `>= 100`-page `jorek2.ps`, PostScript parentheses strings, or negative literal `NX` in `CPLOTFE` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(407 KB `plots/ppplib.f` had 0 prior citations!)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `NFRAME` `.999` Log-Axis Ceiling Trick Collapses `YB(1) == YT(1)` & Triggers `645.0 / 0.0` `SIGFPE` in `LPLOT` (Live `gfortran-15` Reproduced)

In [plots/ppplib.f:L880-L1060](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/plots/ppplib.f#L880-L1060), `NFRAME` computes integer log10 axis bounds `[YB(1), YT(1)]` (`y_min_log = log10(YMIN)`, `y_max_log = log10(YMAX)`) using a fixed `.999` offset instead of `FLOOR` / `CEILING`:
```fortran
! For positive log10(YMAX) = k + eps with 0 <= eps < 0.001:
YT(1) = AINT(ABS(YMAX_LOG) + 0.999)   ! -> truncates (k + 0.999 + eps) to k when eps < 0.001!
YB(1) = AINT(YMIN_LOG)                ! -> k!
```
Whenever $0 \le \log_{10}(E_{\min}) \le \log_{10}(E_{\max}) < k + 0.001$ — i.e., **$E_{\min}, E_{\max} \in [10^k,\; 1.0023052\times 10^k)$** (or symmetrically $(0.997700\times 10^{-k}, 10^{-k}]$ for negative decades!) — **both `YB(1)` and `YT(1)` round to the exact same integer $k$ (`YT(1) - YB(1) == 0.0`)**! Immediately afterwards, `OFRAME` / `LPLOT` scales plot height by `645.0 / (YT(1) - YB(1))` = **`645.0 / 0.0`**!
- **Live Verification (`gfortran-15 -ffpe-trap=zero`):** Calling `NFRAME` + `LPLOT` (`IOP = 2`) on `x = [0.d0, 1.d0], y = [1.000d0, 1.002d0]` immediately trapped hardware divide-by-zero (`exit = -4`!).

### 1.2 Missing `NTOT == 0` Guard in `LPLOT` & 6 Leaked `tr_allocate` Arrays in `jorek2_main.f90:1047-1152`

At the end of `jorek2_main.f90` (`L1068-L1152`, `if (write_ps)`), JOREK allocates 6 plot buffers (`xp`, `yp`, `yp2`, etc.) via `tr_allocate`, counts valid timesteps `iplot`, and unconditionally calls `NFRAME(..., iplot, ...)` and `LPLOT(..., iplot, ...)` even when **`iplot == 0`** (`nstep == 0` or negative/zero mode energies)! Inside `ppplib.f`, `LPLOT` lacks an `if (NTOT <= 0) return` guard and immediately reads `X(1), Y(1)` (`xp(1), yp2(1)`, completely uninitialized when `iplot == 0`!), while `jorek2_main.f90` never calls `tr_deallocate` on any of the 6 arrays (and `plots/plot_grid.f90:107, 154` similarly omits empty-plot / allocation cleanup).

### 1.3 Four Additional `plots/ppplib.f` PostScript & Memory-Safety Defects

1. **`FILLTRIA` / `COLORBAR` / `P3PLOT` Constant-Field Divide-by-Zero & Uninitialized `X3` (`L3450-L3920, L4850-L5350`):** Divides contour color interpolation by `(ZMAX - ZMIN) == 0.0` on spatially uniform fields (`0/0 = NaN`) and reads uninitialized `X3` on degenerate cells.
2. **`DLCH2` `CHARACTER*81 STROUT` PostScript Escape Buffer Overflow (`L1920-L2020`):** Escapes `(` and `)` into `\(` and `\)` inside an `81`-character `STROUT` buffer from an `80`-character input string — overflowing `STROUT(82:)` whenever `>= 2` parentheses appear in a label!
3. **`ADV2` `I3` Format Merges `%%Page: 100100` (`L320-L385`):** Formats DSC PostScript page headers with `(A, 2I3)` without separating whitespace, emitting **`%%Page: 100100`** on page 100 (breaking Ghostscript / `gv` / `ps2pdf` page navigation!).
4. **`CPLOTFE` Mutates `INTENT(IN)` Dummy `NX = ABS(NX)` (`L4900-L5100`):** Passing a negative integer literal constant (e.g., `-32` to select grid-overlay mode) executes `NX = ABS(NX)` in-place, causing `SIGSEGV` when the literal resides in `.rodata`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_031`).

---

## 3. Fix Proposals

1. In `plots/ppplib.f` (`NFRAME`): use exact `FLOOR(YMIN_LOG)` and `CEILING(YMAX_LOG)` with `if (YT(1) <= YB(1)) YT(1) = YB(1) + 1.0`, and return immediately from `NFRAME`/`LPLOT` when `NTOT <= 0`.
2. Guard `if (iplot > 0)` around `NFRAME`/`LPLOT` and `tr_deallocate` all 6 plot buffers at `jorek2_main.f90:1077-1152`.
3. In `plots/ppplib.f`: widen `STROUT` to `CHARACTER*162` in `DLCH2`, format `ADV2` DSC headers with `(A, I6, 1X, I6)`, copy `NX_LOC = ABS(NX)` in `CPLOTFE`, and guard `ZMAX == ZMIN` in `FILLTRIA`/`COLORBAR`/`P3PLOT`.
