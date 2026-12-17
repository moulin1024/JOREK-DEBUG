# DIAG-009: `jorek2vtk_GaussVortTerms` Triple OOB Neighbour Builder, Hardcoded `n_var=7`, Broken `visco_num_W_2` / `rot_Vstar_2` / `Source_term_2`, & `jorek2_wall_forces` `rst_file_ind_fmt(-1)` Crash

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-009` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **High — Tier 1 (Guaranteed Heap OOB Writes & Reads in `jorek2vtk_GaussVortTerms`, Missing Curvature Terms in Hyperviscosity & Factor-of-3 Error in `rot_Vstar_2`, & `i_fmt = -1` Crash in `jorek2_wall_forces`)** |
| **Category** | Vorticity Balance & Wall-Force Postprocessors (`diagnostics/jorek2vtk_GaussVortTerms.f90`, `diagnostics/jorek2_wall_forces.f90`) |
| **Affected File(s)** | [diagnostics/jorek2vtk_GaussVortTerms.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_GaussVortTerms.f90#L181-L196), [L692-L693](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_GaussVortTerms.f90#L692-L693), [L841-L882](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_GaussVortTerms.f90#L841-L882), [L931-L1003](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_GaussVortTerms.f90#L931-L1003), [L1180-L1222](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_GaussVortTerms.f90#L1180-L1222); [diagnostics/jorek2_wall_forces.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_wall_forces.f90#L123-L132) |
| **Affected Models** | `make most` vorticity-equation balance postprocessor (`jorek2vtk_GaussVortTerms`) & free-boundary wall-force postprocessor (`jorek2_wall_forces`; see also [VAC-003 §1.4](VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) for the `mod_plasma_response` `n_period > 1` aliasing causing bogus sideways $(F_x, F_y)$ wall forces) |
| **Trigger Conditions** | **Postproc (Unconditional):** Every execution of `jorek2vtk_GaussVortTerms`; any missing restart step in `[istart, iend]` in `jorek2_wall_forces` |
| **Git Provenance** | [`5315df05c`](https://github.com/iterorganization/JOREK/commit/5315df05c398446e46048cf4349ed392400ae6a0) (2022-04-04, `jorek2vtk_GaussVortTerms.f90`), [`e799cfe4f`](https://github.com/iterorganization/JOREK/commit/e799cfe4f98172a26084bf7a7092ed08792a6287) (2025-06-04, `jorek2_wall_forces.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `diagnostics/jorek2vtk_GaussVortTerms.f90` (`make most`): Triple Heap OOB in Neighbour Builder (`L1180-L1222`)
```fortran
allocate(element_neighbours(3,element_list%n_elements))   ! BUG 1: only 3 rows, but iside_i in {1..4}!
...
do i = 1, (element_list%n_elements - 1)
  if ( ... ) then
    do j = (i - n_tht + 1), (i + n_tht + 1)               ! BUG 2: at i=1, j = 2 - n_tht <= 0!
      if ( neighbours(..., element_list%element(j), iside_i, iside_j) ) then
        element_neighbours(iside_i, i) = j                ! OOB write when iside_i == 4!
      endif
    enddo
  else
    do j = (i + 1), (i + n_tht + 2*n_leg + 4)             ! BUG 3: exceeds element_list%n_elements!
```
1. **Guaranteed OOB write on side 4 (`L1180, 1199, 1207, 1217`):** Every quadrilateral element has `4` sides (`iside_i` $\in \{1, 2, 3, 4\}$), yet `element_neighbours` is allocated with first dimension **`3`**, corrupting `element_neighbours(1, i+1)` (and overflowing the heap on the last element) on every side-4 match!
2. **Guaranteed OOB read at `i = 1` (`L1197`):** `mod(i-1, n_tht) == 0` is `.true.` at `i = 1`, entering `do j = 2 - n_tht, 2 + n_tht`, which reads `element_list%element(j)` for non-positive indices $j \le 0$!
3. **Upper-bound OOB (`L1205`):** Near the end of the `n_element_less_private` block, `i + n_tht + 2*n_leg + 4` can exceed `element_list%n_elements` (and `L1215` can drop $\le 0$ when `i <= n_open*(n_tht + 2*n_leg)`).

### 1.2 Hardcoded `n_var = 7` Column Layout (`L181-L196, L956-L986`)
`L182, 196` allocates `scalars(n_elements, n_var + 22)` using runtime `n_var`, while `L956-986` writes hardcoded columns `1..29` (`7 + 22`). For any model with `n_var < 7` (e.g., `model199`/`302` with `n_var = 5` or `6`), `scalars(ife, 28..29)` writes **out of bounds**; for any model with `n_var > 7` (e.g., 2T `model303` `n_var = 8`, impurities/neutrals `n_var = 9..10`), every VTK scalar name from `n_var+1` onward is shifted onto the wrong physical quantity!

### 1.3 Outputs Broken `visco_num_W_2` Instead of Exact `visco_num_W` (`L692-L693, L841-L845, L931-L943, L979, L1003`)
`L682-690` computes exact curved-element second derivatives `w0_xx, w0_yy` (including all metric-curvature and Jacobian-gradient terms), and `L841-842` uses them for `visco_num_W` (`RHS_local(31)`). Meanwhile `L692-693` defines truncated `w0_2xx, w0_2yy` that **drop every first-derivative metric/curvature term**, used in `visco_num_W_2` (`RHS_local(32)`). Yet `L943` (`Equil+Visco`), `L979` (`Visco_NUM_W` VTK), and `L1003` (`Sum_visco_num_W`) all export **`RHS_local(32)` (`visco_num_W_2`)** and silently discard the exact `RHS_local(31)` (`visco_num_W`)!

### 1.4 Factor-of-3 Error in `rot_Vstar_2` & Function-Instead-of-Derivative in `Source_term_2` (`L854-L857, L875-L882`)
1. **Missing factor `3.` in `rot_Vstar_2` (`L856-857`):** Integrating by parts the diamagnetic term $-\tau_{\text{IC}} R^3 p_Z (\nabla v \cdot \nabla u)$ gives $+\tau_{\text{IC}} v\,\nabla\cdot(R^3 p_Z \nabla u)$:
   $$\nabla\cdot(R^3 p_Z \nabla u) = R^3\bigl(p_{RZ} u_R + p_Z u_{RR} + p_{ZZ} u_Z + p_Z u_{ZZ}\bigr) + \mathbf{3}\,R^2 p_Z u_R.$$
   `L857` writes `- tauIC * BigR**2. * (p0_y * u0_x)`, **omitting the factor of `3.`** (67% error on the curvature term!).
2. **`Source_term_2` uses $S(\psi_N)$ instead of $dS/d\psi_N$ (`L875-882`):** Expanding $\nabla\cdot(R^3 S(\psi_N)\nabla u)$ requires $\nabla S = \frac{dS}{d\psi_N}\nabla\psi_N$, yet `L880-881` inserts `0.5 * particlesource * (tanh((psi_norm - particlesource_psin)/particlesource_sig) - 1.)` — the **source value $S(\psi_N)$ itself** instead of its derivative $\frac{dS}{d\psi_N} = \frac{\text{particlesource}}{2\sigma}\operatorname{sech}^2(\dots)$ (wrong by $1/\sigma$ and wrong sign/shape!)!

### 1.5 `diagnostics/jorek2_wall_forces.f90:L123-L132`: Out-of-Bounds `rst_file_ind_fmt(-1)` Crash on Missing Restart Step
```fortran
do istep = istart, iend, delta_step
  i_fmt = restart_file_exists(istep) ! -1 if it does not exist, otherwise index for restart file digit format
  write(file_in, rst_file_ind_fmt(i_fmt)) 'jorek', istep
```
When any step `istep` in `[istart, iend]` is absent (which the loop explicitly intends to skip via `if (ierr2 /= 0) cycle` at `L132`!), `restart_file_exists(istep)` returns **`-1`**, and `L126` immediately indexes `rst_file_ind_fmt(-1)` (valid bounds `1..N`), crashing out of bounds before `import_restart` is ever reached! *(Note: in addition, `jorek2_wall_forces` calls `plasma_fields_at_xyz` in `models/mod_plasma_response.f90:260`, which divides `phi` by `n_period` — documented in [VAC-003 §1.4](VAC-003_resistive_wall_timestepping_harmonic_map_and_3d_fields.md) — aliasing symmetric $n \ge 2$ modes into $n=1$ and generating bogus sideways wall forces $(F_x, F_y)$!)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_009`).

---

## 3. Fix Proposals

1. In `jorek2vtk_GaussVortTerms.f90`: allocate `element_neighbours(4, element_list%n_elements)` (`L1180`) and clamp `j` loop bounds to `[1, element_list%n_elements]` (`L1197, 1205, 1215`); map VTK scalar columns relative to `n_var` (or verify `n_var == 7`); export `RHS_local(31)` (`visco_num_W`) at `L943, 979, 1003`; restore `3.d0 * tauIC * BigR**2 * (p0_y * u0_x)` at `L857`; replace `L880-881` with the analytic derivative $\frac{dS}{d\psi_N}\frac{d\psi_N}{d\psi}$ (including `sech**2 / particlesource_sig`).
2. In `jorek2_wall_forces.f90:125-126`: add `if (i_fmt < 0) cycle` immediately before `write(file_in, rst_file_ind_fmt(i_fmt))`.
