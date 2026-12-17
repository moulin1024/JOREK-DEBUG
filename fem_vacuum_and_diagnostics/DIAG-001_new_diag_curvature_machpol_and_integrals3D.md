# DIAG-001: Postprocessing Diagnostic Bugs (`new_diag` Curvature & `Mach_pol`, `mod_integrals3D`, `mod_energy3D`, `domains`)

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Medium — T3 (Diagnostics Only — Underlying MHD State Unaffected)** |
| **Category** | Postprocessing & Live Diagnostics (`diagnostics/`, `models/domains.f90`) |
| **Affected File(s)** | [diagnostics/new_diag/mod_expression.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L1297-L1302), [L1336-L1337](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L1336-L1337), [L1494-L1497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L1494-L1497); [diagnostics/mod_integrals3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1981); [diagnostics/mod_energy3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_energy3D.f90#L99); [models/domains.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/domains.f90#L78-L86) |
| **Git Provenance** | [`f37a63e3c`](https://github.com/iterorganization/JOREK/commit/f37a63e3c146eb5d69490c8d5771908d6ace236c) (2011, `domains`), [`e96b0ca17`](https://github.com/iterorganization/JOREK/commit/e96b0ca17ce168ed56d987b96f82f9d205bd7747) (2014, `Mach_pol`), [`9515b7407`](https://github.com/iterorganization/JOREK/commit/9515b74077629d34d1ef268c5ff0a010de0867ca) (2019, `Bnorm`), [`e2a439232`](https://github.com/iterorganization/JOREK/commit/e2a439232c3f014e3c77224e99b1b60bed7ba03f) (2020, `B_R/B_Z`), [`f8249b389`](https://github.com/iterorganization/JOREK/commit/f8249b38915019d415149efcd6ef938647f84d01) (2021, `mod_energy3D`) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 Dimensionally Wrong `B_R`, `B_Z` (Corrupts `curvat_*`, `gradPdotCurv`) in `new_diag` ([mod_expression.f90:L1297-L1302, L1336-L1337](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L1297-L1338))
```fortran
! Reduced-MHD (L1336-1337) and Full-MHD (L1297-1298, where Btot isn't even computed until L1302!!):
B_R = ( BR_R + BZ_R + Bp_R ) / Btot   ! BUG: missing BR*, BZ*, Btor*!
B_Z = ( BR_Z + BZ_Z + Bp_Z ) / Btot   ! BUG: missing BR*, BZ*, Btor*!
```
**Proof:** Since $B_{\text{tot}} = \sqrt{B_R^2 + B_Z^2 + B_\phi^2}$, the exact chain-rule derivatives of $|\mathbf{B}|$ are:
$$\frac{\partial |\mathbf{B}|}{\partial R} = \frac{B_R \partial_R B_R + B_Z \partial_R B_Z + B_\phi \partial_R B_\phi}{|\mathbf{B}|}, \qquad \frac{\partial |\mathbf{B}|}{\partial Z} = \frac{B_R \partial_Z B_R + B_Z \partial_Z B_Z + B_\phi \partial_Z B_\phi}{|\mathbf{B}|}.$$
Omitting the factors `BR`, `BZ`, `Btor` in the numerator makes `B_R` and `B_Z` **dimensionally wrong** ($[\text{m}^{-1}]$ instead of $[\text{T}/\text{m}]$, off by a factor of $1/|\mathbf{B}|$ and missing the signs of $B_R, B_Z, B_\phi$!). In Full-MHD (`L1297–L1298`), it also reads stale/uninitialized `Btot` computed 4 lines later at `L1302`! Directly corrupts magnetic curvature `curvat_R/Z/phi` and interchange drive `gradPdotCurv` in `jorek2_postproc`.

### 1.2 `Mach_pol` Computed 2 Lines Before `Vtheta` ([mod_expression.f90:L1494-L1497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_expression.f90#L1494-L1497))
```fortran
Mach_par = Vpar0 / Vsound          ! L1493
Mach_pol = Vtheta / Vsound         ! L1494: BUG — Vtheta is initialized to 0 at L1472, so Mach_pol is ALWAYS 0!
Vtheta   = -1./Btheta * (...) + Vpar0 * Btheta  ! L1496-1497
```
Result: `'Mach_pol'` is **always identically `0.0`** in all `jorek2_postproc` runs since 2014 (`e96b0ca17`).

### 1.3 `mod_integrals3D.f90` — 8 Missing OpenMP Reductions & Corrupted `Bnorm`
- 8 shared accumulators (`SAW_tot`, `momentum_x`, `momentum_y`, `local_Prb_cooling`, `local_pn_e`, `local_pn_i`, `local_radiation_cooling`, `local_radiation_cooling_phi`) are updated inside the OpenMP loop without `reduction(+:...)` (non-deterministic data races under multi-threading).
- `Bnorm` (`L1981`) swaps `dpsidx`/`dpsidy` (correct form $(\psi_Z n_R - \psi_R n_Z)/R$), and `grad_t` (`L1810`) is unnormalized, leaving `int_B_norm` (`L2173`) missing a $1/|\nabla t|^2$ factor.

### 1.4 Stellarator `mod_energy3D.f90:L99` Passes Exhausted Loop Index `i = 5` to `get_chi`
In `diagnostics/mod_energy3D.f90:99`, after `do i = 1, 4` finishes (`i = 5`), `get_chi` is called with `i` instead of `ife` as `i_elm`, corrupting `W_mag`/`W_kin` mode-family diagnostics whenever compiled without `USE_DOMM` (GVEC `get_chi_corr`).

### 1.5 `models/domains.f90:L78-L86` Checks Lower X-Point `(1)` in `UPPER_XPOINT` Branch
`UPPER_XPOINT` checks `psi_xpoint(1)` and `Z_xpoint(1)` instead of `(2)`, misclassifying core/SOL/private-flux regions in upper-single-null domain integrals.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_001`).

---

## 3. Impact Analysis

- **Underlying MHD evolution:** Completely **unaffected** (diagnostic/postprocessing only).
- **Published figures (`2014–2026`):** Any figure plotting `curvat_*`, `gradPdotCurv`, `Mach_pol`, OpenMP-parallel `SAW_tot`/`momentum_x/y`/radiative cooling from `mod_integrals3D`, non-`USE_DOMM` stellarator `energy3d` (`W_mag`/`W_kin`), or `UPPER_XPOINT` domain-separated integrals.

---

## 4. Fix Proposals

```diff
--- a/diagnostics/new_diag/mod_expression.f90
+++ b/diagnostics/new_diag/mod_expression.f90
@@ -1297,8 +1297,8 @@
-          B_R  = ( BR_R + BZ_R + Bp_R ) / Btot
-          B_Z  = ( BR_Z + BZ_Z + Bp_Z ) / Btot
           Btheta   = sqrt( BR*BR + BZ*BZ )
           BB2      = Btor**2 + BR**2 + BZ**2
           Btot     = sqrt(BB2)
+          B_R      = ( BR*BR_R + BZ*BZ_R + Btor*Bp_R ) / Btot
+          B_Z      = ( BR*BR_Z + BZ*BZ_Z + Btor*Bp_Z ) / Btot
@@ -1336,2 +1336,2 @@
-          B_R      = ( BR_R + BZ_R + Bp_R ) / Btot
-          B_Z      = ( BR_Z + BZ_Z + Bp_Z ) / Btot
+          B_R      = ( BR*BR_R + BZ*BZ_R + Btor*Bp_R ) / Btot
+          B_Z      = ( BR*BR_Z + BZ*BZ_Z + Btor*Bp_Z ) / Btot
@@ -1493,5 +1493,5 @@
             Mach_par = Vpar0 / Vsound
-            Mach_pol = Vtheta / Vsound
             Vtheta   = -1./Btheta * (  ( u0_R + 2.d0*tauIC/r0 * (Ti0_R*r0 + r0_R*Ti0) ) * ps0_R  + &
               ( u0_Z + 2.d0*tauIC/r0 * (Ti0_Z*r0 + r0_Z*Ti0) ) * ps0_Z) + Vpar0 * Btheta
+            Mach_pol = Vtheta / Vsound
```
Also add the 8 missing accumulators to `!$omp parallel do reduction(+:...)` in `mod_integrals3D.f90`, replace `i` with `ife` at `mod_energy3D.f90:99`, and replace `(1)` with `(2)` in `models/domains.f90:78-86`.
