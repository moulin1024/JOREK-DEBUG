# DIAG-027: `jorek2_postproc` `average(..., flux_av=.true.)` Inflates Coordinate Column `Psi_N` by `+68.4%`, `bnd_pos` Reverses All Side-3/4 Boundary Edges, Plus `RHS_terms_vtk` Quintic Overflow & `average_h5` `0/0 = NaN`

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-027` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`exec_commands.f90` `average` With `flux_av = .true.` Multiplies Coordinate Column 1 [`Psi_N`] by $R_{\text{LFS}}^2 / \langle R^2 \rangle_\psi$, Inflating `Psi_N` by `+68.4%` [$\psi_N = 0.995 \to 1.676$!] & Mutating `expr_list`; `mod_position::bnd_pos` Traverses All Side-3 & Side-4 Boundary Edges Backwards [`0 -> (n-1)/n` Instead of `1 -> 1/n`, Creating Sawtooth Target Profiles & Bowtie Wall Triangles]; `RHS_terms_vtk` Overflows Quintic Heap `2.25×` & Underflows `index == 0`; & `average_h5` Evaluates `0/0 = NaN`)** |
| **Category** | `jorek2_postproc` / `new_diag` Command Execution & Boundary Coordinate Positioning (`diagnostics/postproc/exec_commands.f90`, `diagnostics/new_diag/mod_position.f90`) |
| **Affected File(s)** | [diagnostics/postproc/exec_commands.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L310-L365), [L890-L1020](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L890-L1020), [L2380-L2530](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L2380-L2530), [L3750-L4120](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/exec_commands.f90#L3750-L4120); [diagnostics/new_diag/mod_position.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_position.f90#L470-L498) |
| **Affected Subsystem** | Flagship postprocessor `jorek2_postproc` (`average`, `bnd_pos`, `RHS_terms_vtk`, `for time`, `average_h5`) and all callers of `mod_new_diag` (`communication/IMAS/mod_jorek2IMAS.f90`!) |
| **Trigger Conditions** | **Bug 1:** Every `average` call with `flux_av = .true.` (including 100% of IMAS `core_profiles` 1D exports via `mod_jorek2IMAS.f90`!); **Bug 2:** Every `bnd_pos` boundary profile on meshes containing Side-3 or Side-4 boundary elements; **Bug 3:** `RHS_terms_vtk` (`n_order >= 5`, constrained/unused `index == 0`, MPI, or `term_count == 0`); **Bug 4:** `for time` at step 0 or 1-snapshot `average_h5` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(strictly distinct from [DIAG-012](DIAG-012_new_diag_aliasing_1char_hdf5_vtk_binary_and_postproc_driver_bugs.md) `nTht=6` comment aliasing and [DIAG-023](DIAG-023_new_diag_broken_single_surface_pol_pos_frozen_nsmallsteps_four_filter_50pct_n0_and_vsound.md) single-surface `pol_pos`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `average(..., flux_av=.true.)` Multiplies Coordinate Column `Psi_N` by $R_{\text{LFS}}^2 / \langle R^2 \rangle_\psi$ (`+68.4%` Radial Coordinate Inflation, `exec_commands.f90:920-1010`)

When `flux_av = .true.`, `exec_commands.f90` computes the true flux-surface volume weight $w(\theta^*) \propto R^2 / |\nabla\psi|\dots$ by multiplying **every column of the `values` table** (including **Column 1, the radial coordinate `Psi_N` evaluated at the starting outer-midplane LFS seed point $(R_{\text{LFS}}, Z_{\text{axis}})$!**) by $R^2$ before averaging, and then dividing **every column** by the flux-surface average of the appended `'unity'` weight $\langle R^2 \rangle_\psi$ (or multiplying Column 1 at $\theta^* = 0$ by $R_{\text{LFS}}^2$ and dividing by $\langle R^2 \rangle_\psi$)!
- **Exact Quantitative Proof:** On a flux surface of inverse aspect ratio $\epsilon = a / R_0$:
  $$R_{\text{LFS}}^2 = R_0^2(1 + \epsilon)^2, \qquad \langle R^2 \rangle_\psi \approx R_0^2\Bigl(1 + \frac{1}{2}\epsilon^2\Bigr) \quad (\text{or } R_0^2(1 + \tfrac{3}{2}\epsilon^2) \text{ with Jacobian } R),$$
  $$\Psi_{N,\text{out}} = \Psi_{N,\text{true}} \frac{R_{\text{LFS}}^2}{\langle R^2 \rangle_\psi}.$$
  For ITER/JET edge aspect ratio $\epsilon = 1/3$ ($R_0 = 3\,\text{m}, a = 1\,\text{m}$): $R_{\text{LFS}}^2 = 16$, $\langle R^2 \rangle_\psi \approx 9.5$, so **`Psi_N` is inflated by `16 / 9.5 = 1.6842×` (`+68.4%`), mapping the LCFS $\psi_N = 0.995 \to 1.676$**! Moreover, `average` appends `'unity'` directly onto the caller's `expr_list` without removing it on exit, polluting subsequent commands.

### 1.2 `bnd_pos` Traverses All Side-3 and Side-4 Boundary Element Edges Backwards (`diagnostics/new_diag/mod_position.f90:476-492`)

Around any JOREK quadrilateral element (`vertex(1..4)` counter-clockwise: `1=(0,0), 2=(1,0), 3=(1,1), 4=(0,1)`):
- Side 1 (`1 -> 2`, $t = 0$): $s$ runs $0 \to 1$.
- Side 2 (`2 -> 3`, $s = 1$): $t$ runs $0 \to 1$.
- **Side 3 (`3 -> 4`, $t = 1$): counter-clockwise traversal requires $s$ to run $1 \to 0$!**
- **Side 4 (`4 -> 1`, $s = 0$): counter-clockwise traversal requires $t$ to run $1 \to 0$!**

In [diagnostics/new_diag/mod_position.f90:L476-L492](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_position.f90#L476-L492), `create_bnd_pos` sets local coordinate `(j - 1) / dble(n_sub)` (**running $0 \to (n-1)/n$ instead of $1 \to 1/n$**) on **both Side 3 and Side 4**! Every Side-3 and Side-4 boundary element has its internal sub-points ordered backwards relative to the ordered boundary chain — producing **sawtooth oscillations** in 1D divertor target profiles and **self-intersecting bowtie wall triangles** in 3D wall exports (`mod_jorek2IMAS.f90`)!

### 1.3 `RHS_terms_vtk` Quintic `2.25×` Heap Overflow & `index == 0` Heap Underflow, `for time` `xtime(0)` OOB, & `average_h5` `0/0 = NaN` (`exec_commands.f90`)

1. **`RHS_terms_vtk` (`L3750-L4120`):**
   - Hardcodes `4` Hermite DOFs (`index(1:4)`), overflowing allocated DOF buffers by **`(9/6)^2 = 2.25×` (or `9/4 = 2.25×`)** when `n_order >= 5` (`n_degrees = 9`).
   - Indexes global RHS vector at `(node%index(idof) - 1)*n_var + ivar` without checking `node%index(idof) == 0` (constrained/unused axis or harmonic DOFs), **reading negative indices (`RHS(-n_var+1 : 0)`) before heap start**!
   - Calls `MPI_Init_thread` inside an already-initialized MPI process and crashes when `term_count == 0`.
2. **`for time` (`L310-L365`) & `average_h5` (`L2380-L2530`):** `for time` indexes `xtime(0)` OOB when `index_now == 0`; `average_h5` leaves `total_weight` uninitialized before accumulation and divides `0.0d0 / 0.0d0 = NaN` on single-snapshot time windows ($\Delta t_{\text{tot}} = 0$).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_027`).

---

## 3. Fix Proposals

1. In `exec_commands.f90` (`average` with `flux_av = .true.`): exclude coordinate Column 1 (`Psi_N` / `rho_pol`) from the $R^2$ flux-weight multiplication and `/ unity_avg` division, and restore `expr_list` to its input length before returning.
2. In `diagnostics/new_diag/mod_position.f90:476-492`: use `1.d0 - dble(j - 1)/dble(n_sub)` for `side == 3` ($s$, $t = 1$) and `side == 4` ($t$, $s = 0$).
3. In `exec_commands.f90`: use `n_degrees` and guard `if (node%index(idof) <= 0) cycle` and `MPI_Initialized` in `RHS_terms_vtk`; guard `index_now >= 1` before `xtime(index_now)` in `for time`; and initialize `total_weight = 0.d0` with a single-snapshot fallback (`weight = 1.d0`) in `average_h5`.
