# STEL-006: W7-X/W7-A Divertor Grid Extension Crash, Zero Extension $\mathbf{B}$, `-23.1%` Missing `s_factor`, Stripped `B_vac`, `16×` MGRID Extrapolation Error, & Non-Periodic PCHIP Seam Break

| Field | Value |
|---|---|
| **Bug ID** | `STEL-006` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC`/Preproc Stellarator Divertor Workflow `docs/howto/assets/stellarator_with_divertor/`: `w7x_extend_grid_harmonic.py` Unconditionally Crashes on Nonexistent Private `plot_settings` Before Writing Output, Overwrites Outer `R_target, Z_target` Shell [`-7.7%` Shrink], Leaves `B_R, B_Z, B_phi = 0` Throughout Extension With Step-Cliff LCFS Derivatives, Omits `s_factor = 52/40` Rescaling on Interior `P, A, B, J` `_s`/`_st` Handles [`-23.1%` Error], Strips All 12 `B_vac_*` Blocks, & Has Dead Toroidal Cosine Taper; `w7x_mgrid2bvac.py` Linearly Extrapolates Past `phi_mg[-1]` [`16×` Worse Ripple Error]; `w7a_modify_gvec2jorek_to_divertor.py` Uses Non-Periodic PCHIP at `theta=0` [`82%`–`100%` Seam Derivative Error])** |
| **Category** | Stellarator Divertor Grid & MGRID Preprocessing Tools (`docs/howto/assets/stellarator_with_divertor/`) |
| **Affected File(s)** | [docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py#L62-L75), [L123-L150](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py#L123-L150), [L437-L481](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py#L437-L481), [L725-L785](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py#L725-L785), [L884](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py#L884), [L937-L938](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py#L937-L938), [L1032-L1205](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_extend_grid_harmonic.py#L1032-L1205); [docs/howto/assets/stellarator_with_divertor/w7x_mgrid2bvac.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_mgrid2bvac.py#L152), [L219-L225](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_mgrid2bvac.py#L219-L225), [L261-L273](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7x_mgrid2bvac.py#L261-L273); [docs/howto/assets/stellarator_with_divertor/w7a_modify_gvec2jorek_to_divertor.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7a_modify_gvec2jorek_to_divertor.py#L220-L226), [L253-L259](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/assets/stellarator_with_divertor/w7a_modify_gvec2jorek_to_divertor.py#L253-L259) |
| **Affected Models** | Stellarator `model180` / `model183` W7-X and W7-A divertor grid & external vacuum field workflows |
| **Trigger Conditions** | Running any of the 3 official W7-X/W7-A divertor preprocessing scripts in `docs/howto/stellarator_with_divertor.md` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `w7x_extend_grid_harmonic.py` (7 Bugs)
1. **Unconditional `ModuleNotFoundError` before writing output (`L937-L938, L1122, L1205`)**: `plot_phi_diagnostic` imports nonexistent private module `plot_settings` (`sys.path.insert(0, '/tokp/work/elwa/analysis')`, completely unused) and is invoked unconditionally on `L1122` **before** `write_gvec_file` (`L1205`), guaranteeing a crash before `gvec2jorek_harmonic_12.dat` is written.
2. **Off-by-one `N_EXT` shell loop overwrites outer target boundary (`L725, L1032-L1053`)**: Total shells are `N_FLUX + N_EXT = 53` (`0..52`), where `40` is LCFS, `41..51` are `N_EXT - 1 = 11` interior shells, and `52` (`-1`) is `R_target, Z_target`. Passing `N_EXT = 12` to `harmonic_ring_mapping` generates 12 strictly interior shells (`1/13..12/13`), and `for irad in range(N_EXT): data_real['R'][:, N_FLUX + irad, iphi] = R_shells[irad, :]` (`irad = 11 -> index 52 = -1`) overwrites `R_target, Z_target` with the `12/13` interior shell, shrinking the `150 mm` envelope to `138.5 mm` (`-7.7%`).
3. **`B_R, B_Z, B_phi` left identically `0.0 T` in entire SOL/divertor extension (`L1143-L1169`)**: `phys_value` omits `B_R, B_Z, B_phi` (and `A_*`), leaving `|B| = 0` for `irad = 41..52` and creating a huge step-cliff radial derivative from `~2.5 T` to `0.0 T` at the LCFS.
4. **Missing `s_factor` rescaling on interior `P, A, B, J` `_s`/`_st` derivatives (`L1176-L1187`)**: `mod_import_gvec.f90:376-437` multiplies **every** `_s`/`_st` block by `s_factor = 1/(n_rad - 1)`. Because `n_rad` grows `41 -> 53`, interior handles must scale by `ratio = 52/40 = 1.3`. Rescaling only `R_s, R_st, Z_s, Z_st` underestimates every interior `P, B, J` radial/mixed handle by **`40/52 - 1 = -23.1%`** with a 30% slope jump at the LCFS.
5. **Silently strips all 12 `B_vac_*` blocks (`L62-L75, L127-L150`)**: `ALL_NAMES` omits the 12 `B_vac_*` blocks written by `w7x_mgrid2bvac.py`, causing `mod_import_gvec.f90:296` (`USE_EXT_FIELD=1`) to abort immediately.
6. **Dead toroidal cosine taper (`L437-L481`)**: For every `iphi` outside `[phi_idx_min, phi_idx_max]` where `0 < f_phi < 1`, `get_divertor_segments_at_phi` returns `[]` $\implies$ `compute_scale_at_phi` returns `ones` $\implies$ `1.0 + f_phi*(1.0 - 1.0) = 1.0`, leaving a hard step discontinuity and toroidal Fourier ringing.
7. **Corrupted header `n_phi = 2*params[4]` (`L123`), bypassed 1-point Newton clamp (`L779-L785`: `.squeeze()` produces `ndim == 1`), & non-periodic PCHIP seam (`L884`)**.

### 1.2 `w7x_mgrid2bvac.py`: Missing Periodic Toroidal Wrap (`L152, L219-L225, L261-L273`)
`phi_grid = linspace(0, 2*pi/nfp, nphi, endpoint=False)` omits the periodic closing plane `2*pi/nfp` (`B(2*pi/nfp) = B(0)`). Whenever `N_PHI_SAMPLE` does not divide `nphi` (e.g., default `N_PHI_SAMPLE = 36` with `nphi = 24`), queries in `(phi_mg[-1], 2*pi/nfp)` trigger `RegularGridInterpolator(..., fill_value=None)` **linear extrapolation** outward instead of periodic interpolation. On a W7-X 10-coil ripple $B(\phi) = -2.5 - 0.15\cos(10 N_{\text{fp}}\phi)$ (`nphi = 24`, query $\phi = 70^\circ$): exact `-2.4740 T`, periodic linear `-2.4634 T` (err `0.0106 T`), vs buggy extrapolation **`-2.3018 T` (err `0.1722 T` — `16.2×` worse)**!

### 1.3 `w7a_modify_gvec2jorek_to_divertor.py`: Non-Periodic PCHIP at Periodic $\theta = 0$ (`L220-L226, L253-L259`)
Uses `scipy.interpolate.PchipInterpolator(tht_closed, ring_closed)` for periodic $\theta \in [0, 2\pi]$. PCHIP uses a one-sided forward difference at `tht[0] = 0`, ignoring `ring[-1]`. On a rotating W7-A ellipse ($a = 0.08, b = 0.16, n_\theta = 48$) at tilt $\alpha = -1^\circ$, exact $R_\theta(0) = +0.002792$ vs PCHIP **`0.000000` (`100%` error)**; at $\alpha = -2^\circ$, $+0.005584$ vs `+0.001028` (**`81.6%` error**), breaking stellarator up-down symmetry at $\theta = 0$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_006`).

---

## 3. Fix Proposals

1. In `w7x_extend_grid_harmonic.py`: remove the dead `plot_settings` import; pass `N_EXT - 1` interior rings to `harmonic_ring_mapping` and write `N_FLUX : N_FLUX + N_EXT - 1`; include `B_R, B_Z, B_phi` (and preserve/extend `B_vac_*` blocks) in `phys_value`/`ALL_NAMES`; rescale **all** interior `*_s` and `*_st` blocks by `ratio`; blend taper from nearest active divertor profile; preserve `metadata['n_phi']` and guard `step = np.atleast_2d(step)`.
2. In `w7x_mgrid2bvac.py`: append `2*pi/nfp` to `phi_mg` and `B[0:1]` to `BR_mg, BZ_mg, Bphi_mg` before building `RegularGridInterpolator`.
3. In `w7a_modify_gvec2jorek_to_divertor.py` (and `w7x_extend_grid_harmonic.py:884`): use `CubicSpline(tht_closed, ring_closed, bc_type='periodic')` (or periodic Fourier / wrapped-stencil PCHIP) for poloidal derivatives.
