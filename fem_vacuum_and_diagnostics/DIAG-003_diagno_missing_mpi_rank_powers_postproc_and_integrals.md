# DIAG-003: `jorek2_diagno[_spi]` Missing `MPI_COMM_RANK` ($N_{\text{MPI}}\times$ Core Replication), `jorek2_powers` $+50\%$ Kinetic Power / Missing `* normal` / $+66.7\%$ Wetted Area, `jorek2_postproc` (5 Bugs), & `integrals.f90` Stale SOL Sources

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Postprocessor / `make most`: Silent $N_{\text{MPI}}\times$ Mesh Truncation, $+50\%$ Power / $+66.7\%$ Wetted Area, & Uninitialized `spi_state`/`int2d`/`RHS_terms_vtk`)** |
| **Category** | Flagship Diagnostics & Postprocessors (`diagnostics/jorek2_diagno*.f90`, `jorek2_powers.f90`, `postproc/exec_commands.f90`, `integrals.f90`) |
| **Affected File(s)** | [diagnostics/jorek2_diagno.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_diagno.f90#L38-L45), [L99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_diagno.f90#L99), [L130-L137](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_diagno.f90#L130-L137); [diagnostics/jorek2_diagno_spi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_diagno_spi.f90#L60), [L176](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_diagno_spi.f90#L176); [diagnostics/jorek2_powers.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_powers.f90#L186-L261), [L348-L390](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_powers.f90#L348-L390); [diagnostics/postproc/exec_commands.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L597), [L1926-L1930](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L1926-L1930), [L2095-L2137](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L2095-L2137), [L3181-L3449](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L3181-L3449), [L4019](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L4019); [diagnostics/integrals.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integrals.f90#L190-L222), [L273-L321](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integrals.f90#L273-L321) |
| **Affected Models** | Flagship `make most` postprocessors (`jorek2_diagno`, `jorek2_diagno_spi`, `jorek2_powers`, `jorek2_postproc`) — **Postprocessor-only** (not called in `jorek2_main`) |
| **Trigger Conditions** | Running `jorek2_diagno`/`jorek2_diagno_spi` with `n_mpi > 1`; any `jorek2_powers` run; `jorek2_postproc` commands `spi_state`, `int2d`, `gourdon` (`fact_phi=-1`), `for time`, `RHS_terms_vtk` |
| **Git Provenance** | Flagship diagnostics & `jorek2_postproc` ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 `jorek2_diagno` & `jorek2_diagno_spi` Never Call `MPI_COMM_RANK` ([jorek2_diagno.f90:L38-L45, L99, L134-L135](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_diagno.f90#L38-L45); [jorek2_diagno_spi.f90:L60, L176](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_diagno_spi.f90#L176))
Both executables initialize MPI and invoke `Integrals_3D` / `int3d_new`, which query real `n_mpi = MPI_COMM_SIZE` and partition elements `[my_id*ife_delta+1, (my_id+1)*ife_delta]`. Because **neither program ever calls `MPI_COMM_RANK`**, every rank passes `my_id = 0`:
- All $N_{\text{MPI}}$ ranks integrate **only elements `1..ceil(n_el/N_MPI)`** (inner core on flux-aligned meshes!), and `MPI_AllReduce(MPI_SUM)` sums $N_{\text{MPI}}$ identical copies of that core slice while completely discarding the pedestal, SOL, and divertor!
- All $N_{\text{MPI}}$ ranks race to write `energies.txt` / `rad_history.dat`, neither calls `MPI_Finalize`, and `jorek2_diagno.f90:134-135` passes uninitialized `Z_axis` to `plot_profiles`.

### 1.2 `jorek2_powers.f90`: $+50\%$ Kinetic Power, Missing `* normal` Sign, $-40\%$ Peak Heat Flux (`+66.7%` Wetted Area), & 2T Index Corruption ([L186-L261, L348-L390](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_powers.f90#L348-L390))
1. **Parallel kinetic power (`nV2_*`, `L349, 360, 371, 382`):** Multiplies by spurious `* 1.5` ($\frac{1}{\gamma-1}$ applies to thermal internal energy, NOT $\frac{1}{2}\rho v^2$!), inflating all 4 kinetic power outputs by **exact $+50\%$**.
2. **Missing `* normal` (`L229-232, 258-261`):** `d_Dperp`, `d_Kperp`, `d_TDn` omit `* normal`, giving the **exact inverted sign** on every $t = 0$ (`iv1 = 1`) and $s = 0$ (`iv1 = 4`) boundary edge!
3. **Peak heat flux `Q_*` & wetted area (`L356, 367, 378, 389, 422-453`):** `nTV_*` (enthalpy flux) is scaled by `2.5` while `Q_*` (local parallel flux density) is scaled by `1.5`, making every peak heat flux **$40\%$ too small ($3/5$)** and every **wetted area** (`nTV_* / Q_*`) and wetted length **$+66.7\%$ too large ($5/3$)**!
4. **Hardcoded indices `5, 6, 7` (`L186, 192`):** In 2T models (`6=Ti, 7=Te, 8=Vpar`), reads `Te` as `Vpar` and drops `Te` from `T`; `T00 = max(T, 0.001)` (`L206`) inflates divertor $\kappa_\parallel \propto T^{5/2}$ by $\sim 10\times$.

### 1.3 Five Silent Corruption Bugs in `jorek2_postproc` ([exec_commands.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L1926-L1930))
1. **`spi_state` (`L1928-1929`):** `Z_av = Z_av / atoms_left` (should be `zz / atoms_left`; `Z_av` is uninitialized!) and `phi_av = -atan2(yy, xx) / atoms_left` (divides scale-invariant angle by `atoms_left` $\sim 10^{22} \implies \approx 0$ or $2\pi$!).
2. **`int2d` (`L2095, 2134-2137`):** Passes uninitialized local `aminor` (corrupting `beta_n`) and `ES%psi_lim` instead of `ES%psi_bnd` (misclassifying separatrix on diverted equilibria!).
3. **`gourdon` (`L4019`):** `phi_max2 = 2*pi - (2*pi)/real(n_phi) * fact_phi` lacks parentheses around `2*pi - 2*pi/n_phi`; for `fact_phi = -1`, yields $+2\pi(1 + 1/n_\phi)$ instead of $-2\pi(1 - 1/n_\phi)$, breaking toroidal reversal and $2\pi$ periodicity!
4. **`for time` (`L597` vs `jorek2_postproc.f90:41`):** Queries `'loop_unit'` (singular) instead of registered `'loop_units'` (plural), branching on an uninitialized integer!
5. **`RHS_terms_vtk` (`L3181, 3247, 3449`):** `logical :: get_terms` is never initialized before `element_matrix_fft`, and `vtk_phi_value` is fetched via `get_int_setting` *(both still open after PR #77 / `963d5790a` fixed `aux_nodes`, `only_itor` buffer zeroing, and solver selection)*.

### 1.4 `diagnostics/integrals.f90`: Stale SOL Sources & `var_rhon` OOB Read ([L191, L278-L320](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/integrals.f90#L273-L321))
`call sources(...)` sits inside `if (in_plasma(...))`, so every SOL Gauss point (`else` branch, `L319-320`) integrates the **stale `heat_src`/`part_src` from the last in-plasma point**; and under `WITH_Impurities`, `L191` reads `eq_g(var_rhon, ...)` (OOB index `0` in impurity-only runs!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_003`).

---

## 3. Fix Proposals

1. Call `MPI_COMM_RANK(MPI_COMM_WORLD, my_id, ierr)` and `MPI_Finalize(ierr)` in `jorek2_diagno.f90` and `jorek2_diagno_spi.f90`, guard file I/O with `if (my_id == 0)`, and use `ES%Z_axis` at `jorek2_diagno.f90:134-135`.
2. In `jorek2_powers.f90`: remove `* 1.5` on `nV2_*`, multiply `d_Dperp`/`d_Kperp` by `normal`, scale `Q_*` by `2.5`, and use `var_rho`/`var_T`/`var_Vpar`.
3. In `exec_commands.f90`: fix `Z_av = zz / atoms_left` & `phi_av = -atan2(yy, xx)`, pass `ES%psi_bnd` & `ES%a_minor`, parenthesize `(2*pi - 2*pi/real(n_phi))*fact_phi`, fix `'loop_units'`, and initialize `get_terms = .true.` + `get_float_setting`.
4. In `integrals.f90`: move `call sources(...)` before `if (in_plasma(...))` and read `var_rhoimp` under `WITH_Impurities`.
