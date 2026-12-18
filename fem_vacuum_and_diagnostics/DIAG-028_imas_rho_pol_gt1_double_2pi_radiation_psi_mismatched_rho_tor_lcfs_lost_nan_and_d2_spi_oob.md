# DIAG-028: IMAS `mod_jorek2IMAS.f90` `rho_pol_norm > 1.3` Inside LCFS, Double `-2*pi` Scaling on Radiation `grid%psi`, Mismatched `[0,1]` vs `[0.01,0.995]` `rho_tor_norm` (`+41.4%` Step-1 Bias), `LCFS_is_lost` `sqrt(-1e99) = NaN`, & Pure-$\text{D}_2$ SPI `imp_type(0)` OOB

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-028` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (IMAS `core_profiles` `rho_pol_norm = sqrt(Psi_N)` Reaches `~1.30 > 1` Inside the Core LCFS; `fill_radiation_IDS:1124` Multiplies Already-SI `grid%psi` by `fact_psi = -2*pi` a Second Time [`-6.283×` & Inverted Sign!]; `rho_tor_norm` Sums `[0,1]` `q_prof` Onto `[0.01,0.995]` Nodes With a `2×` Step-1 Trapezoidal Error; `ES%LCFS_is_lost` Evaluates `sqrt(-1.d99) = NaN`; Pure-$\text{D}_2$ SPI Indexes `imp_type(0)` OOB; & `2*pi`-Inclusive Wall Mesh Emits `2*n_pol` Zero-Area Triangles)** |
| **Category** | IMAS IDS Data-Dictionary Exporter (`communication/IMAS/mod_jorek2IMAS.f90`) |
| **Affected File(s)** | [communication/IMAS/mod_jorek2IMAS.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L510-L590), [L1110-L1140](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L1110-L1140), [L1480-L1575](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L1480-L1575), [L2180-L2260](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L2180-L2260), [L2620-L2740](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L2620-L2740) |
| **Affected Subsystem** | `jorek2_IDS` IMAS exporter (`equilibrium`, `core_profiles`, `radiation`, `wall`, and `spi` IDSs) |
| **Trigger Conditions** | **Bug 1:** Every `core_profiles` IDS export; **Bug 2:** Every `radiation` IDS export; **Bug 3:** Any VDE/disruption slice where `ES%LCFS_is_lost == .true.`; **Bug 4:** Pure-Deuterium (`D2` / `H2`) SPI pellet export (`spi` IDS); **Bug 5:** Every 3D `wall` / GGD IDS export |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [DIAG-005](DIAG-005_imas_ids_filename_psi_sign_and_species_bugs.md), [DIAG-015](DIAG-015_imas2jorek_cross_ids_grid_mismatch_and_live_plots_suite_bugs.md), and [DIAG-017](DIAG-017_imas_jorek2ids_drds_as_z_shape_crash_and_ids_to_vtk_1e16_bezier_bugs.md))* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `core_profiles` `rho_pol_norm > 1.30` Inside LCFS & Mismatched `rho_tor_norm` Grid Quadrature (`L1480-L1575`)

1. **`rho_pol_norm` Exceeds `1.30` Inside the Core:** `fill_core_profiles_IDS` invokes `average(..., flux_av=.true.)` (inheriting [DIAG-027](DIAG-027_postproc_flux_av_68pct_psin_inflation_backwards_bnd_pos_sides34_rhs_terms_vtk_and_average_h5.md)'s $R_{\text{LFS}}^2 / \langle R^2 \rangle_\psi$ coordinate inflation!) and takes `rho_pol_norm = sqrt(Psi_N_col)` — placing core plasma profiles at **`rho_pol_norm = sqrt(1.68) ≈ 1.30`** well outside the IMAS `[0, 1]` separatrix domain!
2. **Mismatched `[0, 1]` `q_prof` Integrated Onto `[0.01, 0.995]` Grid + `2×` Step-1 Trapezoidal Error (`L1515-L1565`):** `fill_core_profiles_IDS` evaluates `q_prof(1:n_psi)` on one $\psi_N$ grid (`[0, 1]`), then integrates $\Phi_{\text{tor}}(\psi_k) = \int_0^{\psi_k} q(\psi)\,d\psi$ onto the `[0.01, 0.995]` `core_profiles` grid assuming identical knot positions, and sets the first bin to `q_prof(1) * dpsi` instead of `0.5d0 * (q_axis + q_prof(1)) * dpsi` (**`2×` magnetic flux in bin 1 $\implies +41.4\%$ `rho_tor_norm(1)` error**).

### 1.2 `fill_radiation_IDS:1124` Multiplies Already-SI `grid%psi` by `fact_psi = -2*pi` a Second Time

In [communication/IMAS/mod_jorek2IMAS.f90:L1115-L1135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L1115-L1135), `grid%psi` was **already converted to IMAS COCOS-11 SI Webers ($\psi_{\text{SI}} = -2\pi\psi_{\text{JU}}$)** during the shared GGD grid builder! At `L1124`, `fill_radiation_IDS` executes:
```fortran
radiation%grid_ggd(1)%grid_subset(1)%element(...)... ! and grid%psi = grid%psi * fact_psi
```
multiplying `grid%psi` by `fact_psi = -2.d0 * PI` **a second time** — **flipping the COCOS sign back to $+4\pi^2 \psi_{\text{JU}}$ and inflating poloidal magnetic flux in the `radiation` IDS by `-6.2832×`**!

### 1.3 `ES%LCFS_is_lost` `sqrt(-1.d99) = NaN`, Pure-$\text{D}_2$ SPI `imp_type(0)` OOB, & `2*pi`-Inclusive Degenerate Wall Triangles

1. **`sqrt(-1.d99) = NaN` After Thermal/Vertical Quench LCFS Loss (`L2180-L2260`):** When a VDE touches the wall (`ES%LCFS_is_lost == .true.`), `equil_info` sets sentinel `ES%psi_bnd = -1.d99` (or unbracketed `psi_norm < 0`), which `mod_jorek2IMAS` feeds straight into `sqrt(psi_norm)` without guarding `ES%LCFS_is_lost` or `psi_norm < 0` (`NaN` / `SIGFPE`)!
2. **Pure-$\text{D}_2$ SPI Pellet Indexes `imp_type(0)` Out-of-Bounds (`L2620-L2740`):** In `fill_spi_IDS`, pure-hydrogenic ($\text{D}_2$ / $\text{H}_2$) SPI shards with `0%` impurity fraction have impurity species index `0` (or `n_adas == 0`), yet `fill_spi_IDS` unconditionally indexes **`imp_type(i_imp)` at `i_imp = 0`** (`SIGSEGV` / Fortran bounds abort)!
3. **`2*pi`-Inclusive Toroidal Seam Creates `2 * n_pol` Zero-Area Degenerate Wall Triangles (`L510-L590`):** Toroidal wall/GGD triangulation spaces `n_phi` planes across `[0, 2*pi]` **inclusive** (`phi(1) = 0`, `phi(n_phi) = 2*pi`, so `vertex(plane = n_phi)` coincides identically in 3D Cartesian `(X, Y, Z)` with `vertex(plane = 1)`!) AND connects `plane = n_phi` back to `plane = 1`, emitting **`2 * n_pol` zero-area degenerate triangles** (`area = 0`, undefined unit normals $\mathbf{0}/0 = \text{NaN}$ in downstream ray-tracers!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_028`).

---

## 3. Fix Proposals

1. Fix `average(..., flux_av=.true.)` per `DIAG-027`, interpolate `q_prof` onto the exact `core_profiles` $\psi_N$ knots, and integrate $\Phi_{\text{tor}}$ via exact trapezoidal rule `0.5d0 * (q(k) + q(k-1)) * (psi(k) - psi(k-1))` starting from $\psi_N = 0$.
2. Remove the duplicate `* fact_psi` multiplication at `mod_jorek2IMAS.f90:1124`.
3. Guard `ES%LCFS_is_lost` / `max(0.d0, psi_norm)` before `sqrt(...)`, check `i_imp >= 1 .and. n_adas >= i_imp` before indexing `imp_type(i_imp)` in `fill_spi_IDS`, and space periodic toroidal planes as `(i_phi - 1) * 2.d0 * PI / dble(n_phi)` (`[0, 2\pi)` exclusive).
