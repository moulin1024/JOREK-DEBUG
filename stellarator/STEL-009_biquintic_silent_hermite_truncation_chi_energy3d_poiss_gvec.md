# STEL-009: Bi-Quintic (`n_order >= 5`) Silent Hermite Basis Truncation (`n_order + 1` Instead of `n_degrees`) in `init_chi_elements`, `mod_energy3D`, 3D Open-BC `mod_poiss`, & `mod_import_gvec`

| Field | Value |
|---|---|
| **Bug ID** | `STEL-009` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`100%` Silent `exit = 0` Even Under `DEBUG=1` `-fcheck=bounds`: In-Bounds Loop Truncation `1..n_order+1` [`6`] Instead of `1..n_degrees` [`9`] Silently Drops All Mixed Bi-Quintic Hermite Modes $\partial_{sst}, \partial_{stt}, \partial_{sstt}$ From Cached Stellarator Vacuum Field `element%chi`, 3D Energy Diagnostics `energy3D`, 3D Open-BC Poisson RHS Assembly, & GVEC Global Matrix DOF Indexing)** |
| **Category** | Stellarator 3D Geometry, Vacuum Potential, GVEC Import & Energy Integrals (`models/`, `diagnostics/`, `communication/`) |
| **Affected File(s)** | [models/mod_chi.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_chi.f90#L605-L616); [diagnostics/mod_energy3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_energy3D.f90#L64-L85); [models/mod_poiss.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L532-L543); [communication/mod_import_gvec.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_gvec.f90#L470-L491) |
| **Affected Models** | `model180`, `model183` (and any 3D stellarator `Poisson` / `energy3D` / GVEC workflow) compiled with `N_ORDER=5` (`n_degrees = 9`) or `N_ORDER=7` (`n_degrees = 16`) |
| **Trigger Conditions** | Any bi-quintic (`n_order = 5`) or higher-order (`n_order >= 5`) stellarator simulation (`init_chi_elements` runs on every `model180`/`183` startup; `energy3D` runs per step; `mod_poiss` runs whenever `chi_correction` is solved with `bc_natural_open`; `mod_import_gvec` runs on every GVEC equilibrium import). |
| **Git Provenance** | [`f8249b3891`](https://github.com/iterorganization/JOREK/commit/f8249b3891c34818873ebec63f6f76ce18ab21aa) (2021-07-01, `mod_energy3D`), [`9e006f5e36`](https://github.com/iterorganization/JOREK/commit/9e006f5e364f0fb32ccbdbfcf17121f885cb1c16) (2023-03-30, `mod_chi`/`mod_poiss`), [`590bf6ad06`](https://github.com/iterorganization/JOREK/commit/590bf6ad069e01317347fdab858b25a34e154c90) (2026-06-10, `mod_import_gvec`) |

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
