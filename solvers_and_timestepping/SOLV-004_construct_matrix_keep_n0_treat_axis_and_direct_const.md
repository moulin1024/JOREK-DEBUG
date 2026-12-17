# SOLV-004: `construct_matrix_mod` `keep_n0_const` Corrupting All $n>0$ Harmonic Preconditioners & `#ifdef JECCD` Loop Bug, `treat_axis` Heap Overflow, Free-Boundary `DIRECT_CONSTRUCTION` Segfault, & `mod_poiss` / `update_values` Axis Bugs

| Field | Value |
|---|---|
| **Bug ID** | `SOLV-004` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **Critical — Tier 1 (Heap Buffer Overflow, Null-Pointer Segfault, Destroyed $n>0$ Harmonic Preconditioners, Singular Free-Boundary Axis GS, & Compounded Axis Corruption)** |
| **Category** | Matrix Assembly & Axis Treatment (`matrix/construct_matrix_mod.f90`, `matrix/mod_direct_construction.f90`, `models/mod_poiss.f90`, `communication/update_values.f90`) |
| **Affected File(s)** | [matrix/construct_matrix_mod.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/construct_matrix_mod.f90#L195-L206), [L480-L482](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/construct_matrix_mod.f90#L480-L482), [L519-L528](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/construct_matrix_mod.f90#L519-L528); [matrix/mod_direct_construction.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/mod_direct_construction.f90#L62-L67); [models/mod_poiss.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_poiss.f90#L327-L336), [L394-L440](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_poiss.f90#L394-L440), [L468-L471](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_poiss.f90#L468-L471), [L624-L642](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_poiss.f90#L624-L642); [communication/update_values.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/communication/update_values.f90#L32-L60), [L104-L115](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/communication/update_values.f90#L104-L115); [matrix/mod_ch_nod_rhs_elm.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/matrix/mod_ch_nod_rhs_elm.f90#L170-L183) |
| **Affected Models** | **All JOREK models** (shared FEM matrix assembly, preconditioner construction, Poisson/GS solver, & DOF updater) |
| **Trigger Conditions** | **Live Opt-In:** `keep_n0_const = .true.` + `DIRECT_CONSTRUCTION` or `#ifdef JECCD` (Bug 1); `treat_axis = .true.` + `DIRECT_CONSTRUCTION` (Bug 2); `freeboundary = .true.` + `DIRECT_CONSTRUCTION` (Bug 3); `treat_axis = .true.` + `newton_method_GS` / `freeboundary_equil` / `keep_n0_const` (Bugs 4–5) |
| **Git Provenance** | Shared `matrix/` assembly, `DIRECT_CONSTRUCTION`, & `treat_axis` infrastructure ([`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **`keep_n0_const` Destroys All $n > 0$ Harmonic Preconditioners & Breaks `#ifdef JECCD` (`matrix/construct_matrix_mod.f90:195-206`):**
   ```fortran
   if ( keep_n0_const ) then
     i_max =  n_degrees*n_vertex_max*n_var*n_tor_local
   #ifdef JECCD
     i_max = n_degrees*n_vertex_max*(n_var-1)*n_tor_local
   #endif
     do i = 1, i_max, n_tor_local
       thread_struct(omp_tid)%ELM(i,i) = 1.d15
     enddo
   endif
   ```
   - **Missing `i_tor_min == 1` guard:** Under `DIRECT_CONSTRUCTION`, every $n \ge 1$ harmonic preconditioner has `i_tor_min = 2n > 1, n_tor_local = 2`; striding `1, 3, 5, ...` overwrites **every cosine diagonal of every $n > 0$ harmonic** with `1.d15`, destroying the preconditioner!
   - **Wrong `#ifdef JECCD` index hierarchy:** Element matrix indexing is `(ivertex, iorder, ivar, itor)` with `ivertex` outermost, NOT `ivar`. Truncating `i_max` by `1/n_var` still freezes `ivar = n_var` (ECCD) on vertices `1..3` and vertex 4 DOFs `1..2`, while failing to freeze **any** MHD variable (`1..n_var-1`) on vertex 4 DOFs `3..4`!
2. **`treat_axis` + Harmonic Preconditioner Heap Buffer Overflow (`matrix/construct_matrix_mod.f90:519-528`):**
   Allocates `i_harm(1:n_tor_local)` (`n_tor_local = 2` for $n \ge 1$), then writes `do i = a_mat%i_tor_min, a_mat%i_tor_max; i_harm(i) = i`. For every $n \ge 1$ (`i_tor_min = 2n >= 2`), this **overflows `i_harm(1:2)` on the heap**, leaves `i_harm(1)` uninitialized, and causes `transform_basis_for_axis_element` to index wildly outside `ELM` and `RHS`!
3. **Free-Boundary `DIRECT_CONSTRUCTION` Guaranteed Null-Pointer Segfault & Wrong `i_tor` Bounds (`mod_direct_construction.f90:62-67`, `construct_matrix_mod.f90:480-482`):**
   `mod_direct_construction.f90:66` calls `global_matrix_structure_vacuum(..., pc%mat, ...)` *before* `pc%mat%irn`/`jcn` are allocated (allocated inside `construct_matrix:465-466`) $\to$ **guaranteed SIGSEGV**; and `construct_matrix_mod.f90:481` hardcodes `i_tor_min=1, i_tor_max=n_tor`, mismatching `a_mat%block_size = n_tor_local * n_var` by factor `n_tor / n_tor_local` (OOB write).
4. **`mod_poiss.f90` `treat_axis` Untransformed Newton Blocks & Singular Free-Boundary GS (`L327-336, L394-440, L468-471, L624-642`):**
   Under `newton_method_GS = .true.`, `ELM_axis` and `ELM_bnd` are never transformed by `Ptrans`/`Pmat`. Under `freeboundary_equil = .true.`, `L468` calls `vacuum_equil` and **skips** `L624-642`, leaving the zeroed 4th axis DOF (`node%index(4)`) completely unpenalized $\to$ **singular GS matrix**!
5. **`update_values.f90` Compounded $P(m)\cdots P(1)$ Axis Corruption (`L32-60, L104-115`):**
   Overwrites shared `rhs_vec%val` for `in = 1..n_tor`, but recovery at `L106` starts at `i_tor_min = 2` when `keep_n0_const = .true.`, leaving `in = 1` permanently mutated and multiplying axis node $m$ by $P(m)P(m-1)\cdots P(1)$ under `#ifdef JECCD`! *(Note: in legacy/disabled `refinement`, `matrix/mod_ch_nod_rhs_elm.f90:170-183` also uses a transposed stride hardcoding 6 variables and `c(2,4)` overflows for `n_order >= 5`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_solv_004`).

---

## 3. Fix Proposals

1. In `construct_matrix_mod.f90`: guard `keep_n0_const` with `.and. (i_tor_min .eq. 1)` and loop explicitly over `(iv, io, ivar = 1..n_var_freeze)`; index `i_harm(i - a_mat%i_tor_min + 1) = i` at `L526`; pass `i_tor_min=a_mat%i_tor_min, i_tor_max=a_mat%i_tor_max` at `L481`.
2. Remove the premature `global_matrix_structure_vacuum` call at `mod_direct_construction.f90:65-67`.
3. Transform `ELM_axis`/`ELM_bnd` and penalize axis DOFs after `vacuum_equil` in `mod_poiss.f90`; restore `do in = 1, n_tor` at `update_values.f90:106`.
