# DIAG-007: Divertor Strike-Point & Target Heat-Load Postprocessor Bugs (`jorek2_strikes_ordered`, `jorek2_target2vtk`, `util/plot_wallload.py`, & `divertor_desc`)

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-007` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Guaranteed Segfault & Identically Zero `heat_flux.dat` in `jorek2_strikes_ordered`, Inverted `nV3.n` Sign & Toroidal Phase Corruption in `jorek2_target2vtk`, Overwritten `eload` with `iangle` in `plot_wallload.py`, & Truncated Multi-Part Wall Search)** |
| **Category** | Divertor Target Heat-Load & Wall-Load Postprocessors (`diagnostics/`, `util/`) |
| **Affected File(s)** | [diagnostics/jorek2_strikes_ordered.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_strikes_ordered.f90#L21-L36), [L126-L141](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_strikes_ordered.f90#L126-L141), [L330-L360](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_strikes_ordered.f90#L330-L360), [L953-L1145](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_strikes_ordered.f90#L953-L1145), [L1225-L1268](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_strikes_ordered.f90#L1225-L1268); [diagnostics/jorek2_target2vtk.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_target2vtk.f90#L188-L204), [L258-L291](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_target2vtk.f90#L258-L291), [L333-L473](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_target2vtk.f90#L333-L473), [L518-L561](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_target2vtk.f90#L518-L561); [util/plot_wallload.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_wallload.py#L67-L85), [L118-L125](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_wallload.py#L118-L125), [L234-L243](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_wallload.py#L234-L243); [diagnostics/divertor_desc.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/divertor_desc.f90#L130-L148) |
| **Affected Models** | Standalone & `make most` divertor target heat-flux, strike-point, and kinetic wall-load postprocessors (`jorek2_target2vtk`, `jorek2_strikes_ordered`, `util/plot_wallload.py`, `divertor_desc`) |
| **Trigger Conditions** | **Postproc (Unconditional):** Every execution of `jorek2_strikes_ordered`, `jorek2_target2vtk`, and `util/plot_wallload.py` (with PyVista or limiter contour); multi-part divertor geometries in `divertor_desc` |
| **Git Provenance** | [`4a56a8f3c`](https://github.com/iterorganization/JOREK/commit/4a56a8f3c0146bce21dcf751741a3e8c79fe04f5) (2025-10-08, `jorek2_strikes_ordered.f90`), [`d43eac029`](https://github.com/iterorganization/JOREK/commit/d43eac02930acab090bcad8d03f9dee5ce92563a) (2026-01-23, `jorek2_target2vtk.f90`), [`61c11c6ca`](https://github.com/iterorganization/JOREK/commit/61c11c6ca2d2534d7a265aeaad8150da1b899ba6) (2022-12-19, `plot_wallload.py`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `diagnostics/jorek2_strikes_ordered.f90`: Guaranteed Segfault, Identically Zero `heat_flux.dat`, & Multi-Rank MPI Corruption
1. **Unallocated `heatflux_par` and `dens_norm` (`L33, L330-342`):** `L330-331` allocates `heatflux_div`, `dens_div`, and `temp_div`, but **never allocates `heatflux_par` or `dens_norm`** before passing `heatflux_par(k, m)` and `dens_norm(k, m)` into `quantities_local` at `L341-342` — **guaranteed immediate `SIGSEGV`** on rank 0!
2. **`heat_flux.dat` is IDENTICALLY ZERO & drops poloidal $B_p$ (`L1225, L1236-1267`):** Inside `quantities_local`:
   ```fortran
   psi = 0.d0; psi_s = 0.d0; psi_t = 0.d0
   do i_tor = 1, n_tor
     call interp(node_list,element_list,i,1,i_tor,sg,tg,PS,PS_s,PS_t,PS_st,PS_ss,PS_tt)
     psi = psi + PS * HZ_local(i_tor)  ! BUG: psi_s and psi_t are NEVER accumulated!
   enddo
   ...
   heatflux_surf_norm = - gamma_sheath*(rho * T * Vpar * psi_s) / R / sqrt(R_s**2 + Z_s**2)
   ```
   Because `psi_s` and `psi_t` stay `0.d0`, `psi_x = psi_y = 0.d0`, `BB2 = F0**2 / BigR**2` (missing all poloidal field), and **`heatflux_surf == 0.0` identically at every target point**! (Additionally, `L1266` hardcodes `psi_s / sqrt(R_s**2 + Z_s**2)` with `normal = 1`, wrong on `s=const` walls, and `L1242-1249` hardcodes 1T indices `5, 6, 7`.)
3. **MPI type/buffer-size corruption (`L990-991, L1029-1030, L1094-1142`):**
   - Rank 0 receives `INTEGER` arrays `n_turn_plus_tmp`/`n_turn_minus_tmp` using **`MPI_DOUBLE_PRECISION`** (`8` bytes/int, 2× heap overflow) while workers send `MPI_INTEGER` (`4` bytes/int)!
   - `R_strike`, `Z_strike`, `P_strike`, and `scalars` are **`real*4`** (`L21, 50`), yet `MPI_Recv`/`MPI_Send` use **`MPI_DOUBLE_PRECISION`** (2× heap overwrite!).
   - `L953, 961-962`: `MPI_Reduce` puts `nk_all` on rank 0 only, yet all worker ranks allocate `connection_length_plus_all(nk_all, n_phi)` with uninitialized `nk_all`; `L964-967, 1037-1038` open the same output files on all ranks (`status='replace'`), clobbering rank 0's output; `L1099-1100` loops `1..i_strike0` (rank 0's count) when printing worker `j`'s data; `L126-141` never calls `broadcast_equil_state`!

### 1.2 `diagnostics/jorek2_target2vtk.f90` (`make most`): Inverted `nV3.n` Sign, Toroidal Phase Aliasing, Normalization/2T Errors, & `xtime` OOB
1. **Inverted sign on kinetic energy flux `nV3.n` on `s=const` targets (`L425, L445` vs `L386, L405`):**
   - On `t=const` walls (`L386, 405`): both `nV.n` and `nV3.n` have the same `-` sign (`-rho * ... * psi_s * normal`).
   - On `s=const` walls (`L425, 445`): `nV.n = +(rho * Vpar * psi_t * normal)/...`, but `L445` writes **`scalars(inode, 13) = -rho * (Vpar*sqrt(BB2))**2 * Vpar * psi_t * normal / R / sqrt(R_t**2 + Z_t**2)`** — opposite sign to `nV.n`, flipping kinetic energy heat flux inward/outward on every `s=const` target!
2. **Toroidal angle / `n_period` mismatch (`L188-204`):** `L188-194` computes `phi` in a dead loop that is never stored, while `HZ(i_tor, m)` from `initialise_basis` uses $\phi_m = \frac{2\pi(m-1)}{n_{\text{plane}} n_{\text{period}}}$. When `periodic = .false.` (default), `L203` plots at `angle = 2*pi*(m-1)/((n_plane-1)*n_period)`, stretching the phase by $\frac{n_{\text{plane}}}{n_{\text{plane}}-1}$ (seam jump!). When `periodic = .true.` with `n_period > 1`, `L201` plots `angle = 2*pi*(m-1)/n_plane` across $[0, 2\pi)$ while `HZ` spans only one field period $[0, 2\pi/n_{\text{period}})$, aliasing mode $n \to n/n_{\text{period}}$!
3. **Sheath heat-flux normalization & 2T errors (`L338-350, L403, L443, L466-472, L522-526`):** `scalars(:, 6, 7, 8)` multiply by hardcoded `* 1.5` instead of `/(gamma - 1)`, whereas `scalars(:, 11)` (`nvT_gam`, `L403, L443, L526`) uses raw `gamma_sheath` instead of `(gamma_sheath - 1.d0 + gamma)` and **omits `/(gamma - 1)` altogether**! Variable indices `5, 6, 7` are hardcoded (omitting `Te` in 2T models!).
4. **Corner-node misclassification (`L258-291, L377-423`) & `xtime` OOB (`L559`):** Any `s=const` segment connecting two corner nodes (`boundary in {3, 9}`) enters the first `t=const` branch (leaving `tg` / `normal` stale or wrong!); `L559` evaluates `xtime(index_start - 10)`, causing an **out-of-bounds read** whenever `index_start <= 10`!

### 1.3 `util/plot_wallload.py`: Overwrites `eload` With `iangle`, Infinite-Line Limiter Distance, & Mis-Labeled Histogram
1. **`L120-122` clobbers energy load with incidence angle:**
   ```python
   wallmesh.cell_data['eload'][wallid] = eload
   wallmesh.cell_data['eloadlog10'][wallid] = np.log10(eload)
   wallmesh.cell_data['eload'][wallid] = iangle   # BUG: overwrites 'eload', leaves 'iangle' = 0!
   ```
   Every exported PyVista VTK wall mesh has `eload` silently replaced by `iangle` (radians) and `iangle` left identically zero!
2. **`L70-75` infinite-line distance & `limiter=None` crash:** Computes perpendicular distance to the **infinite line** extending each limiter segment rather than the **finite segment** (clamping projection parameter $t \in [0, 1]$), so a triangle near one divertor leg snaps to a collinear distant segment! Also accesses `limiter.shape` unconditionally even when `limiter=None` (default argument!).
3. **`L234-242` (`plotianglehist`):** Weights the histogram by `pload` (particle load) while labeling the legend `"Weighted with heat load"`, and calls undefined global `s1.plot` instead of `ax.plot`!

### 1.4 `diagnostics/divertor_desc.f90:L130-L148`: `return` Aborts Multi-Part Divertor Search After Part 1
Inside `striked_wall`, `parts: do i = 1, ubound(divertor%divparts, 1)` executes `return` (`L137, 144`) instead of **`cycle parts`** whenever a ray segment lies outside part `i`'s `zmax`/`zmin` range — immediately aborting the search without ever checking parts `2..N` (e.g., upper divertor in double-null or multi-segment divertors)!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_007`).

---

## 3. Fix Proposals

1. In `jorek2_strikes_ordered.f90`: allocate `heatflux_par(n_R_start, n_phi)` and `dens_norm(n_R_start, n_phi)`; accumulate `psi_s` and `psi_t` in `quantities_local:1240` and pass wall orientation/normal; change `MPI_DOUBLE_PRECISION` to `MPI_INTEGER` (`L990-991`) and `MPI_REAL` (`L1094-1142`); guard file opens and allocations with `if (my_id == 0)`; call `broadcast_equil_state`; loop `1..i_strike` at `L1099-1100`.
2. In `jorek2_target2vtk.f90`: flip `L445` sign to `+rho * ...`; evaluate `HZ` at the actual `angle` (and wrap over all `n_period` periods when `periodic=.true.`); replace `gamma_sheath` with `(gamma_sheath - 1.d0 + gamma)` at `L403, L443`, scale `L522-L526` by `1.d0/(gamma-1.d0)` consistently, and use model variable indices (`var_rho, var_T/Te/Ti, var_vpar`); dispatch `s=const` vs `t=const` by `iv1` (`2, 4` vs `1, 3`); guard `index_start > 10` at `L559`.
3. In `util/plot_wallload.py`: fix `L122` to `wallmesh.cell_data['iangle'][wallid] = iangle`; guard `if limiter is not None:` and clamp segment projection $t \in [0, 1]$; use `ax.plot` and pass/label `eload` consistently in `plotianglehist`.
4. In `diagnostics/divertor_desc.f90:137, 144`: replace `return` with `cycle parts`.
