# STEL-009: Bi-Quintic (`n_order >= 5`) Silent Hermite Basis Truncation (`n_order + 1` Instead of `n_degrees`) in `init_chi_elements`, `mod_energy3D`, 3D Open-BC `mod_poiss`, & `mod_import_gvec`

| Field | Value |
|---|---|
| **Bug ID** | `STEL-009` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Low — T4** *(re-graded from T0 on 2026-12-18)*. All four `n_order+1` loops are real ($n_{\text{degrees}} = ((n_{\text{order}}+1)/2)^2 = 9 \neq 6$ at bi-quintic order), but no supported workflow reaches them. `import_gvec` stops with *"The GVEC import can only be used with cubic finite elements!"* unless `n_order = 3` ([`57983bb71`](https://github.com/iterorganization/JOREK/commit/57983bb71e19460810fb369e6d44ebc5fa39b7b0), 2023-09-06), and it is `model180`'s only equilibrium source (any other option stops). The `mod_poiss` loop is inside `#if JOREK_MODEL == 180`. `model183`'s `initial_conditions` stops, so it always restarts from a cubic `model180` file (`mod_import_restart.f90:L1184-L1189` also aborts with *"ERROR: Polynomial order mismatch during field import"* if an `N_ORDER=5` `model183` binary attempts to import a cubic `model180` restart), and no routine converts a cubic stellarator grid to bi-quintic (`transform_to_bi_quintic` has no callers). No `model180`/`183` regression test uses `n_order ≠ 3`. `energy3D` is called only from post-processing (`recalc_egr`, `exec_commands`), not every step. The fix (`n_order+1` → `n_degrees`) is still needed before any bi-quintic stellarator support. |
| **Category** | Stellarator 3D Geometry, Vacuum Potential, GVEC Import & Energy Integrals (`models/`, `diagnostics/`, `communication/`) |
| **Affected File(s)** | [models/mod_chi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L605-L616); [diagnostics/mod_energy3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_energy3D.f90#L64-L85); [models/mod_poiss.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L532-L543); [communication/mod_import_gvec.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_gvec.f90#L470-L491) |
| **Affected Models** | `model180`, `model183` (and any 3D stellarator `Poisson` / `energy3D` / GVEC workflow) compiled with `N_ORDER=5` (`n_degrees = 9`) or `N_ORDER=7` (`n_degrees = 16`) |
| **Trigger Conditions** | Any bi-quintic (`n_order = 5`) or higher-order (`n_order >= 5`) stellarator simulation, which no supported workflow can produce (see Severity) (`compute_chi_on_gauss_points` runs on every `model183` startup; `energy3D` runs in post-processing; `mod_poiss` runs whenever `chi_correction` is solved with `bc_natural_open`; `mod_import_gvec` runs on every GVEC equilibrium import). |
| **Git Provenance** | [`933659593`](https://github.com/iterorganization/JOREK/commit/93365959310ec0591376cf8c4ca744c2ca6c5ec8) (2022-09-21, `mod_chi`), [`9e006f5e3`](https://github.com/iterorganization/JOREK/commit/9e006f5e36f4986b25cd0cd40c1209440b492170) (2023-03-30, `mod_poiss`), [`cd08afead`](https://github.com/iterorganization/JOREK/commit/cd08afead847287c10f01cc1350e6fc065ee82a6) (2023-06-05, `mod_energy3D`, file created), [`60c4294a4`](https://github.com/iterorganization/JOREK/commit/60c4294a40b13d9f92856f1bd1356cafc6cc5ad1) (2021-01-28, `mod_import_gvec`; unreachable at `n_order ≠ 3` since the [`57983bb71`](https://github.com/iterorganization/JOREK/commit/57983bb71e19460810fb369e6d44ebc5fa39b7b0) guard, 2023-09-06) *(corrected 2026-12-18; previously `f8249b3891` / `9e006f5e36` / `590bf6ad06`, whose full SHAs did not exist and whose short prefixes resolve to unrelated commits)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

*(Strictly distinct from [STEL-004](STEL-004_biquintic_elm_stride_scramble_openbc_side_chi_ohmic_jacobian_and_semianalytical_div.md), which covers explicit-shape `ELM(DIM0, DIM0)` dummy matrix dimensions in `mod_elt_matrix_fft.f90` / `element_matrix_poisson3d.f90`, and [FEM-012](../fem_vacuum_and_diagnostics/FEM-012_gvec_eqdsk_helena_nemec_and_perturbation_importer_exporter_bugs.md), which covers `mod_import_gvec` `n_tor` indexing.)*

For a 2D tensor-product polynomial basis of odd order $p = \texttt{n\_order}$, each vertex carries $((p+1)/2)^2 = \texttt{n\_degrees}$ Hermite DOFs:
- $p = 3$ (bi-cubic): $\texttt{n\_degrees} = 4 = p + 1$ ($1, \partial_s, \partial_t, \partial_{st}$).
- $p = 5$ (bi-quintic): **$\texttt{n\_degrees} = 9$**, whereas **$\texttt{n\_order} + 1 = 6$**! DOFs $j = 1..6$ span $\{1, \partial_s, \partial_t, \partial_{st}, \partial_{ss}, \partial_{tt}\}$, while **DOFs $j = 7, 8, 9$ carry all higher mixed tensor-product modes $\{\partial_{sst}, \partial_{stt}, \partial_{sstt}\}$**!
- $p = 7$ (bi-septic): **$\texttt{n\_degrees} = 16$**, whereas **$\texttt{n\_order} + 1 = 8$** ($50\%$ of DOFs dropped!).

Because all underlying arrays (`nodes(i)%x(:, 1:n_degrees, :)`, `element%size(1:4, 1:n_degrees)`, `H(1:4, 1:n_degrees, :, :)`, `node%index(1:n_degrees)`) are allocated to `n_degrees = 9`, looping `j = 1, n_order + 1` (`1..6`) stays strictly inside `[1, 9]`, **throwing zero compiler warning and zero `-fcheck=bounds` runtime error (`exit = 0`)** while silently corrupting four stellarator subsystems:

### 1.1 Cached Vacuum Magnetic Potential `element%chi` Evaluated at Wrong 3D $(R, Z)$ Coordinates & Jacobians (`models/mod_chi.f90:606`)
```fortran
! models/mod_chi.f90:605-616 (init_chi_elements — BUGGY: j = 1, n_order+1 drops j = 7, 8, 9!)
do i=1,n_vertex_max
  do j=1,n_order+1
    do ms=1, n_gauss
      do mt=1, n_gauss
        do mp=1,n_plane
          do i_tor=1,n_coord_tor
            x_g(mp,ms,mt)  = x_g(mp,ms,mt)  + nodes(i)%x(i_tor,j,1) * element%size(i,j) * H(i,j,ms,mt)    * HZ_coord(i_tor,mp)
```
`init_chi_elements` precomputes and caches `element%chi` ($\chi, \nabla\chi, \nabla\nabla\chi$, i.e. the 3D stellarator vacuum magnetic field $\mathbf{B}_v$ and its spatial derivatives!) on every Gauss point for the entire `model180`/`model183` simulation. Dropping $j = 7, 8, 9$ breaks $C^2$ partition-of-unity geometric reproduction across curved 3D flux-surface elements: `element%chi` is evaluated at **different physical $(R, Z)$ coordinates** than the $(R, Z)$ coordinates evaluated inside `model183/mod_elt_matrix_fft.f90:183` (which loops `j = 1, n_degrees`), mismatching $\mathbf{B}_v(R,Z,\phi)$ against the PDE metric $(x_s, x_t, y_s, y_t)$ at every interior Gauss point!

### 1.2 Live 3D Stellarator Magnetic & Kinetic Energies Truncate Both Geometry and Fields (`diagnostics/mod_energy3D.f90:65`)
```fortran
! diagnostics/mod_energy3D.f90:64-85 (BUGGY: drops j = 7, 8, 9 from both (R,Z) and all PDE fields k = 1..n_var!)
do i=1,n_vertex_max
  do j=1,n_order+1
```
Both the 3D Jacobian determinant `xjac` and all reconstructed fields ($\Psi, \Phi, \rho, v_\parallel$) omit $j = 7, 8, 9$, silently corrupting `energies(1:n_tor, 1:2, index_now)` ($W_{\text{mag}}, W_{\text{kin}}$) in every bi-quintic stellarator run.

### 1.3 3D Open-Boundary `chi_correction` Laplace-Neumann RHS Drops DOFs `7..9` & Mis-Strides Vertices `i >= 2` (`models/mod_poiss.f90:535-537`)
```fortran
! models/mod_poiss.f90:532-543 (Poisson mode 4: chi_correction open-BC RHS assembly!)
do i=1,n_vertex_max
  inode1 = element%vertex(i)
  do j = 1, n_order+1
    do i_tor=1, n_coord_tor
      index_ij = (i-1)*(n_order+1)*n_coord_tor + (j-1)*n_coord_tor + i_tor
      index_large_i = n_coord_tor*(node_list%node(inode1)%index(j) - 1) + i_tor
      rhs_vec%val(index_large_i) = rhs_vec%val(index_large_i) + RHS(index_ij)
```
When solving the 3D vacuum Laplace–Neumann problem $\nabla^2\chi_{\text{corr}} = 0$ with inhomogeneous Neumann BC $\mathbf{n}\cdot\nabla\chi_{\text{corr}} = -\mathbf{n}\cdot\nabla\chi_0$ on $\partial\Omega$, `L535-537` never scatters DOFs `j = 7, 8, 9` into `rhs_vec%val` (leaving their inhomogeneous Neumann RHS identically zero!) and strides `RHS` by `(n_order+1)*n_coord_tor` (`6 * n_coord_tor`) instead of `n_degrees * n_coord_tor` (`9 * n_coord_tor`).

### 1.4 GVEC Equilibrium Importer Leaves `node%index(7:9) == 0` & Under-Counts Global Matrix Size by `33%` (`communication/mod_import_gvec.f90:471-474, 487-490`)
```fortran
! communication/mod_import_gvec.f90:471-474 (and L487-490)
do i_order=1,n_order+1
  node_list%node(i_node)%index(i_order) = n_index_start + i_order
end do
n_index_start = n_index_start + n_order + 1
```
Under `n_order = 5`, every non-axis node receives global indices only for `i_order = 1..6`, leaving `node%index(7:9) == 0` (either silently dropping `3/9 = 33.3%` of all global DOFs via `index_node >= my_ind_min` checks or indexing row `0` during assembly).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_009`), which evaluates the exact 1D/2D quintic Hermite basis functions $H_{i,j}(s,t)$ on $[0,1]^2$ for the mixed bi-quadratic polynomial $f(s,t) = s^2 t^2$ (whose mixed derivatives $\partial_{sst}, \partial_{stt}, \partial_{sstt}$ live in DOFs $j = 7, 8, 9$): full `1..n_degrees` (`9`) reproduces $f(1/2, 1/2) = 1/16 = 0.0625$ exactly ($0$ error), whereas `1..n_order+1` (`6`) yields $25/256 = 0.09765625$ — a **`+56.25%` (`9/16`) pointwise interpolation error** at the element center while staying strictly within array bounds `[1, 9]`.

---

## 3. Fix Proposals

Replace `n_order + 1` with `n_degrees` across all four locations:
1. [models/mod_chi.f90:L606](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L606): `do j = 1, n_degrees`.
2. [diagnostics/mod_energy3D.f90:L65](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_energy3D.f90#L65): `do j = 1, n_degrees`.
3. [models/mod_poiss.f90:L535, L537](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L535-L537) (and ensure `boundary_matrix_open_chi_correction` packs `RHS` with stride `n_degrees * n_coord_tor`): `do j = 1, n_degrees` and `index_ij = (i-1)*n_degrees*n_coord_tor + (j-1)*n_coord_tor + i_tor`.
4. [communication/mod_import_gvec.f90:L471, L474, L487, L490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_gvec.f90#L471-L490) (plus axis DOF block `L463-469, 479-485` for `n_order >= 5`): assign all `1..n_degrees` indices and advance `n_index_start` by `n_degrees`.
