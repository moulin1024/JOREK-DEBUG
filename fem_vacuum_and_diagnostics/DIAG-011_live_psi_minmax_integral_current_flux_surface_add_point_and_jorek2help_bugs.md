# DIAG-011: Live `psi_minmax` Dropped Cubic/Quadratic/2D Extrema, `integral_current` Missing `pprime_fact`/Refinement Skip & Sign, `flux_surface_add_point` Stack OOB, `jorek2help` MPI Deadlock, & `diagnostics.f90` OOB

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-011` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE` Production Core Diagnostics Called from `equilibrium.f90`, `jorek2_main.f90`, `kinetic_main`, & `find_flux_surfaces.f90`: `psi_minmax` Drops 2nd S-Cubic Extremum, 100% of Pure Quadratic Edge Extrema, & All Interior 2D Extrema; `integral_current` Omits `pprime_fact` & AMR Refinement Skip and Inverts Physical $I_p$ Sign; `flux_surface_add_point` Stack Buffer Overflow When `ifound > 4`; `jorek2help` Rank-0 `stop` MPI Deadlock; `axis_is_psi_minimum` Unchecked `find_RZ` `element(0)` OOB)** |
| **Category** | Live Flux-Surface, Current-Integral, & Startup Diagnostics (`diagnostics/psi_minmax.f90`, `integral_current.f90`, `flux_surface_add_point.f90`, `jorek2help.f90`, `diagnostics.f90`, `determine_PhiN.f90`, `print_grid.f90`, `mod_integrals3D_nompi.f90`) |
| **Affected File(s)** | [diagnostics/psi_minmax.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/psi_minmax.f90#L21-L75); [diagnostics/integral_current.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integral_current.f90#L34-L36), [L102-L110](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integral_current.f90#L102-L110); [diagnostics/flux_surface_add_point.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/flux_surface_add_point.f90#L12-L30); [diagnostics/jorek2help.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2help.f90#L39-L57); [diagnostics/diagnostics.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/diagnostics.f90#L38-L68), [L172-L174](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/diagnostics.f90#L172-L174); [diagnostics/determine_PhiN.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/determine_PhiN.f90#L31-L45); [diagnostics/print_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/print_grid.f90#L58); [diagnostics/mod_integrals3D_nompi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D_nompi.f90#L5) |
| **Affected Models** | **All JOREK models** (`psi_minmax`, `flux_surface_add_point`, `jorek2help`, `diagnostics` run live in equilibrium, grids, and `kinetic_main`; `integral_current` runs live in `freeboundary_equil=.true.`) |
| **Trigger Conditions** | **Bug 1:** Any S-shaped cubic edge, pure quadratic edge (`AA = 0`), or interior 2D $\psi$ extremum (magnetic axis / island O-point) queried by `find_flux_surfaces` or `find_theta_psi`. **Bug 2:** Free-boundary equilibrium with `newton_GS_freebnd=.true.` (`delta_psi_GS < 10000`), `refinement=.true.`, or negative physical `current_ref`. **Bug 3:** Any element with `ifound > 4` edge crossings in `find_flux_surfaces`. **Bug 4:** `mpirun -np N ./jorek_model* --help` (or `-v`/`-p`/`-a`). **Bug 5:** `find_RZ` failure in `axis_is_psi_minimum` or `variable_value_R_Z_phi` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE` `diagnostics/psi_minmax.f90`: Drops 2nd S-Cubic Extremum, 100% of Quadratic Edge Extrema, & All Interior 2D Extrema (`L21-L75`)
Called live from `find_flux_surfaces.f90:80` and OpenMP loops in `particles/initialisers/mod_initialiser_functions.f90:674, 1081`:
1. **Drops 2nd interior extremum on every S-shaped cubic edge (`L61-L71`)**: Evaluates `R = ROOT(AA,BB,CC,DET,1.d0)` and calls `ROOT(...,-1.d0)` **only** `IF (ABS(R) .GT. 1.d0)`. When both roots lie in $[-1, 1]$, the second extremum is skipped! Example: `PSIM = PSIP = 0, PSIMR = PSIPR = 1` gives $X(S) = \frac{1}{2}S(S^2-1)$ with exact range $[-\frac{1}{3\sqrt{3}}, +\frac{1}{3\sqrt{3}}] \approx [-0.19245, +0.19245]$, yet `psi_minmax` returns **`[-0.19245, 0.0]`**, causing `find_theta_psi` to drop the element for $\psi \in (0, 0.19245)$!
2. **Misses 100% of pure quadratic edge extrema (`AA = 0`, `L57-L71`)**: For any parabolic edge $\psi(s) = -4s(1-s)$ ($X(S) = S^2 - 1$, `PSIM = PSIP = 0, PSIMR = -2, PSIPR = +2`), `AA = 0, BB = 2, CC = 0`. `solvers/root.f90:9-11` rejects `A == 0` and returns `1.d20` for both signs, so `psi_minmax` returns **`(0.0, 0.0)`** instead of **`(-1.0, 0.0)`**!
3. **Misses all strictly-interior 2D extrema (`L21-L75`)**: Inspects only the 4 boundary edges; e.g., $\psi(s,t) = (s - \frac{1}{2})^2 + (t - \frac{1}{2})^2$ (magnetic axis / island O-point) has true minimum `0.0` vs edge minimum `0.25`.

### 1.2 `LIVE` `diagnostics/integral_current.f90`: Missing `pprime_fact`, Missing AMR Skip, & Inverted Physical $I_p$ Sign (`L34-L36, L102-L110`)
Called live from `models/equilibrium.f90:226, 298` (`freeboundary_equil = .true.`):
1. **Omits `pprime_fact = (psi_bnd - psi_axis) / delta_psi_GS` (`L102`)**: `element_matrix_GS_perturbation.f90:50-53, 154` scales pressure-driven current by `pprime_fact` whenever `delta_psi_GS < 10000.d0` (set automatically by `newton_GS_freebnd = .true.`), causing `integral_current` to disagree with the actual GS RHS.
2. **Missing `if (refinement .and. element%n_sons /= 0) cycle` (`L34-L36`)**: Multi-counts every parent/refined region by $(1 + d)\times$.
3. **Inverted sign vs JOREK physical $I_p$ (`L102, L108`)**: Returns $+\frac{1}{\mu_0}\int(\frac{FF'}{R} - Rp')\,dA = -I_{p,\text{SI}}$ (opposite of `integrals.f90:305,334` and `mod_integrals3D.f90:1583,2423`), causing positive-feedback divergence `(I - (-I))/(-I) = -2` in `equilibrium.f90:303-304` if `current_ref` is supplied with JOREK's physical sign; `f8.5` at `L110` also overflows for $\le -10\text{ MA}$.

### 1.3 `LIVE` `flux_surface_add_point.f90` Stack OOB, `jorek2help.f90` MPI Deadlock, `diagnostics.f90` OOB, & Minor Latent Defects
1. **`diagnostics/flux_surface_add_point.f90:L12-L30`**: `find_flux_surfaces.f90:25-26` passes fixed length-4 stack arrays `r_psi(4), s_psi(4), dpsi_dr(4), dpsi_ds(4)` and STILL calls `flux_surface_add_point` after printing a warning when `ifound > 4`, overflowing all 4 stack arrays (and reading uninit `r_psi/s_psi` if `iv` is out of `1..4`).
2. **`diagnostics/jorek2help.f90:L39-L57`**: Called ONLY on rank 0 before collective `MPI_Barrier`/`MPI_BCAST` (`jorek2_main.f90:218`, `mod_startup_teardown.f90:58`, `mod_particle_sim.f90:197`), executing bare `stop` on `--help`/`-v`/`-p`/`-a` $\implies$ **multi-rank MPI deadlock**.
3. **`diagnostics/diagnostics.f90:L38-L68, L172-L174`**: `axis_is_psi_minimum` (live in `kinetic_main`) ignores `ifail` from `find_RZ` $\implies$ OOB `element(0)` read inside `interp`; `variable_value_R_Z_phi` returns uninitialized value on `error /= 0` and uses a thread-unsafe `SAVE`d cache.
4. *(Latent/minor: `diagnostics/determine_PhiN.f90:L31-L45` reads `q(0)` OOB for `n_psi <= 2` and leaves `q(1) = 0` for `n_psi < 35` [live caller `export_nemec` hardcodes `400`]; dead `diagnostics/print_grid.f90:L58` reads `values(1,:,6)` OOB for models `001`–`004`; `diagnostics/mod_integrals3D_nompi.f90:L5` writes non-ISO-C99 `#define NOMPIVERSION=1`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_011`).

---

## 3. Patch Proposals

```diff
--- a/diagnostics/psi_minmax.f90
+++ b/diagnostics/psi_minmax.f90
@@ -60,12 +60,24 @@
-  DET = BB**2 - 4.d0*AA*CC
-  IF (DET .GE. 0.d0) THEN
-    R = ROOT(AA,BB,CC,DET,1.d0)
-    IF (ABS(R) .GT. 1.d0) THEN
-      R = ROOT(AA,BB,CC,DET,-1.d0)
-    ENDIF
-    IF (ABS(R) .LE. 1.d0) THEN
-      CALL CUB1D(PSIM,PSIMR,PSIP,PSIPR,R,PSMIMA,DUMMY)
-      psma = max(psma,psmima)
-      psmi = min(psmi,psmima)
-    ENDIF
-  ENDIF
+  if (abs(AA) .le. 1.d-14 * max(abs(BB), abs(CC))) then
+    if (BB .ne. 0.d0) then
+      R = -CC / BB
+      if (abs(R) .le. 1.d0) then
+        call CUB1D(PSIM,PSIMR,PSIP,PSIPR,R,PSMIMA,DUMMY)
+        psma = max(psma,psmima); psmi = min(psmi,psmima)
+      end if
+    end if
+  else
+    DET = BB**2 - 4.d0*AA*CC
+    if (DET .ge. 0.d0) then
+      do k_root = -1, 1, 2
+        R = ROOT(AA,BB,CC,DET,dble(k_root))
+        if (abs(R) .le. 1.d0) then
+          call CUB1D(PSIM,PSIMR,PSIP,PSIPR,R,PSMIMA,DUMMY)
+          psma = max(psma,psmima); psmi = min(psmi,psmima)
+        end if
+      end do
+    end if
+  end if
--- a/diagnostics/integral_current.f90
+++ b/diagnostics/integral_current.f90
@@ -35,6 +35,7 @@
   element = element_list%element(ielm)
+  if (refinement .and. (element%n_sons .ne. 0)) cycle
@@ -102,1 +103,2 @@
-      current = current + (zFFprime / x_g(ms,mt) - (zn * dT_dpsi + dn_dpsi * zT) * x_g(ms,mt)) * wst * xjac
+      pprime_fact = merge((psi_bnd - psi_axis) / delta_psi_GS, 1.d0, delta_psi_GS < 10000.d0)
+      current = current + (zFFprime / x_g(ms,mt) - (zn * dT_dpsi + dn_dpsi * zT) * x_g(ms,mt) * pprime_fact) * wst * xjac
--- a/diagnostics/flux_surface_add_point.f90
+++ b/diagnostics/flux_surface_add_point.f90
@@ -15,6 +15,7 @@
+if (ifound < 1 .or. ifound > 4 .or. iv < 1 .or. iv > 4) return
```
*(In `jorek2help.f90`, return `do_stop` and finalize MPI collectively across all ranks; in `diagnostics.f90`, initialize `variable_value_R_Z_phi = 0.d0` and check `if (ifail /= 0)` before `interp` in `axis_is_psi_minimum`; in `mod_integrals3D_nompi.f90:5`, change `#define NOMPIVERSION=1` to `#define NOMPIVERSION 1`.)*
