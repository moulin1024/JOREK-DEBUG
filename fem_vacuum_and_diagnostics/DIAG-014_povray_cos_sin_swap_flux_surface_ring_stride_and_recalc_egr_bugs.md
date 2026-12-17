# DIAG-014: `jorek2_povray*` Swapped `cos`/`sin` Helicity Flip & Crashes, `flux_surface` Wrong X-Point Ring Stride, & `recalc_egr` `rst_file_ind_fmt(-1)` OOB & LHD Line-Wrap

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-014` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3 (`POSTPROC` Visualization & Standalone Utilities: `jorek2_povray` Swaps `cos`/`sin` for All $n > 0$ Harmonics, Emits Negative RGBs, Crashes on Non-Stellarator `element(0)`, & OOBs for `n_order > 3`; `jorek2_povray_old` `nplot > n_phi` OOB, Uninit `Z_xpoint`/`ES`, & `0/0 = NaN`; `flux_surface` Wrong `n_tht` Ring Stride on X-Point Grids & OOB; `recalc_egr` `rst_file_ind_fmt(-1)` OOB & LHD `(12E18.8)` Line-Wrap)** |
| **Category** | Standalone Povray, Flux-Surface, & Growth-Rate Postprocessors (`diagnostics/jorek2_povray.f90`, `jorek2_povray_old.f90`, `flux_surface.f90`, `recalc_egr.f90`) |
| **Affected File(s)** | [diagnostics/jorek2_povray.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_povray.f90#L26-L31), [L47-L90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_povray.f90#L47-L90), [L231](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_povray.f90#L231), [L250-L252](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_povray.f90#L250-L252); [diagnostics/jorek2_povray_old.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_povray_old.f90#L69-L108), [L161-L395](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_povray_old.f90#L161-L395); [diagnostics/flux_surface.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/flux_surface.f90#L31), [L95-L106](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/flux_surface.f90#L95-L106); [diagnostics/recalc_egr.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/recalc_egr.f90#L39-L65) |
| **Affected Models** | Standalone postprocessors applicable to all models |
| **Trigger Conditions** | Running `jorek2_povray` (any non-stellarator / 3D / `n_order>3` run), `jorek2_povray_old` (`nplot > n_phi`, limiter, `UPPER_XPOINT`, or `no_zero` axisymmetric), `flux_surface` on any X-point grid, or `recalc_egr` on missing step / LHD (`n_coord_period >= 10`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`diagnostics/jorek2_povray.f90` (5 bugs):**
   - **Swapped `cos`/`sin` (`L69`)**: Tests `mod(itor,2) == 1` instead of `mod(itor,2) == 0` (per `models/det_modes.f90:14-18`, even indices are `cos`, odd $\ge 3$ are `sin`), swapping $a_n\cos(n\phi) + b_n\sin(n\phi) \to a_n\sin(n\phi) + b_n\cos(n\phi)$ and **reversing 3D helicity**!
   - **Negative RGBs (`L250-L252`)**: `v_norm = min(max(v,vmin),vmax) / (vmax - vmin)` omits `- vmin`: at default `vmin = -8, vmax = 8`, `v = -8` gives `v_norm = -0.5` $\implies$ `rgbt = (1.0, -1.0, -1.0, 0.0)`!
   - **Guaranteed non-stellarator crash (`L47-L48`)**: Calls `update_equil_state` **before** `boundary_from_grid`, reading `bnd_element(1)%element = 0` $\implies$ OOB `element(0)` crash!
   - **`n_order > 3` OOB (`L31, L55, L90`)**: Declares `H1(nsub+1, 2, 2)` vs `(2, (n_order+1)/2)` and loops `idof = 1, 4` instead of `n_degrees`; `L231` omits 3 commas in `992 format(...)`.
2. **`diagnostics/jorek2_povray_old.f90` (6 bugs):** `nplot > n_phi` OOB write on `(nplot, n_phi)` arrays (`L69, L277-L311`); uninitialized `Z_xpoint(1)` when `xpoint=.false.` and wrong slot/sign (`1` vs `2`, `<` vs `>`) for `UPPER_XPOINT` (`L46, L79-L89, L161, L231`); stale `x_cart(ip-1,:)` across `cycle` (`L219-L261`); `0/0 = NaN` in `normalized_value` (`L94, L388`) + millions of stray `write(80/81,*)` debug lines (`L390-L391`); uninitialized `ES` passed to `find_flux_surfaces` (`L197`); missing `case default` uninit `rgbt` (`L361-L378`).
3. **`diagnostics/flux_surface.f90:L31, L95-L106`**: Assumes every flux-surface ring has stride `n_tht`, whereas X-point grids (`define_final_grid.f90:615-618`) have **`n_tht - 1`** (single-null) or **`n_tht - 2`** (double-null) elements per ring, jumping across flux surfaces on every ring past ring 1 and risking `i_elm > element_list%n_elements` OOB; also ignores `ierr` from `import_restart`.
4. **`diagnostics/recalc_egr.f90:L39-L65`**: Indexes `rst_file_ind_fmt(-1)` OOB whenever `restart_file_exists` returns `-1`; fixed `'(12E18.8)'` (`L49, L65`) wraps rows across two lines for $N_{\text{fp}} \ge 10$ (LHD: $1 + 2(1+5) = 13 > 12$); unchecked `time(ts) - time(ts-1) == 0` div-by-zero.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_014`).

---

## 3. Patch Proposals

```diff
--- a/diagnostics/jorek2_povray.f90
+++ b/diagnostics/jorek2_povray.f90
@@ -47,2 +47,2 @@
-  call update_equil_state(node_list, element_list, bnd_elm_list, ES, 0)
   call boundary_from_grid(node_list, element_list, bnd_node_list, bnd_elm_list)
+  call update_equil_state(node_list, element_list, bnd_elm_list, ES, 0)
@@ -69,1 +69,1 @@
-    if ( (itor == 1) .or. (mod(itor,2)==1) ) then
+    if ( (itor == 1) .or. (mod(itor,2)==0) ) then
@@ -250,1 +250,1 @@
-    v_norm = min(max(v,vmin),vmax) / (vmax-vmin)
+    v_norm = (min(max(v,vmin),vmax) - vmin) / (vmax - vmin)
--- a/diagnostics/recalc_egr.f90
+++ b/diagnostics/recalc_egr.f90
@@ -40,2 +40,3 @@
   i_fmt = restart_file_exists(index_now)
+  if (i_fmt < 1) cycle
   write(filein,rst_file_ind_fmt(i_fmt)) 'jorek', index_now
@@ -49,1 +50,1 @@
-  write(20,'(12E18.8)',advance='no') time(ts), (Wmag(imf), Wkin(imf), imf=0, n_mf-1)
+  write(20,'(*(E18.8))',advance='no') time(ts), (Wmag(imf), Wkin(imf), imf=0, n_mf-1)
```
*(In `jorek2_povray.f90`, size `H1` by `(n_order+1)/2`, loop `1..n_degrees`, and fix `992 format`; in `flux_surface.f90`, walk `neighbours(3)` with bounds check `1..n_elements`; in `recalc_egr.f90`, use `'(*(E18.8))'` on `L65` and guard `time(ts) > time(ts-1)`.)*
