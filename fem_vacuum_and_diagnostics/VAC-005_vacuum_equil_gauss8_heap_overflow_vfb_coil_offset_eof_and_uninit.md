# VAC-005: `vacuum_equilibrium.f90` 2× Heap Buffer Overflow Under `GAUSS_ORDER=8`, Unoffset `equilibrium_VFB` PF Coil Writes, Missing `close(60)` EOF Crash, & Uninitialized Worker-Rank Reads

| Field | Value |
|---|---|
| **Bug ID** | `VAC-005` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE OPT-IN` Free-Boundary Equilibrium: 2× Heap Overflow Under `GAUSS_ORDER=8`, Silent No-Op / Wrong-Coil PF Feedback in `equilibrium_VFB`, Deterministic EOF Crash Under `vacuum_min`/`CARIDDI_mode`, & Uninitialized Non-Root MPI Reads)** |
| **Category** | Free-Boundary Equilibrium & STARWALL/CARIDDI Coupling (`vacuum/vacuum_equilibrium.f90`, `core/mod_startup_teardown.f90`) |
| **Affected File(s)** | [vacuum/vacuum_equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L28), [L53-L75](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L53-L75), [L243-L331](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L243-L331), [L354-L367](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L354-L367); [core/mod_startup_teardown.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L189-L197) |
| **Affected Models** | **All free-boundary tokamak models** (`freeboundary_equil = .true.`) |
| **Trigger Conditions** | **Bug 1:** `freeboundary_equil=.true.` with `-DGAUSS_ORDER=8` (or `n_order >= 5` + `freeboundary=.false.`). **Bug 2:** STARWALL coils with `sr%ind_start_pol_coils > 1` + `vert_FB_amp`/`rad_FB_amp`. **Bug 3:** `COIL_FIELD` (`sr%ncoil == 0`) + `vacuum_min=.true.` or `CARIDDI_mode=.true.`. **Bug 4:** Any multi-rank (`n_mpi >= 2`) `freeboundary_equil=.true.` run |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 2× Heap Buffer Overflow Under `GAUSS_ORDER=8` + Missing `freeboundary_equil` Guard (`L263-L331`, `mod_startup_teardown.f90:L189-L197`)
Unlike `vacuum_response.f90:2073-2097` (which sums `common_prefactor` over `ms = 1..n_gauss` before inserting COO triplets), `vacuum_equil` nests the dense `j_node_bnd`/`j_dof` COO-insertion loop **inside** `do ms = 1, n_gauss` (`L263-L331`), emitting:
$$N_{\text{bnd,emitted}} = n_{\text{bnd\_elements}} \cdot 2 \cdot 2 \cdot n_{\text{gauss}} \cdot 2 \cdot 2 \cdot n_{\text{bnd\_nodes}} \cdot 2 = 32\,n_{\text{gauss}}\,n_{\text{bnd\_elements}}\,n_{\text{bnd\_nodes}}$$
entries into `a_mat%irn`, `a_mat%jcn`, and `a_mat%val`. Meanwhile, [models/mod_poiss.f90:L188](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L188) hardcodes `nz_AA = nz_AA + 128 * bnd_node_list%n_bnd_nodes**2` (exact only for `n_gauss = 4`). Under `-DGAUSS_ORDER=8` (`n_gauss = 8`, enabled explicitly or automatically by `defaults.mk:233-236` whenever `n_order >= 5`), `vacuum_equil` emits $256\,n_{\text{bnd}}^2$ entries — **2× the allocated boundary capacity** (`1,280,000` entries / `10.24 MB` past `a_mat%val` on a 100-boundary-node mesh!). Moreover, `sanity_checks` ([core/mod_startup_teardown.f90:L189](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L189)) guards `freeboundary .and. (n_order .gt. 3)` but **omits `freeboundary_equil`**.

### 1.2 `equilibrium_VFB` Writes PF Feedback to `I_coils(i)` Instead of `I_coils(sr%ind_start_pol_coils + i - 1)` (`L354-L367`)
In STARWALL mode (`starwall_equil_coils = .true.`), `I_coils(1:sr%ncoil)` packs diagnostic, PF, RMP, and voltage coils at offsets (`sr%ind_start_pol_coils`), which lines `157-159` and `225-231` properly slice. Yet `equilibrium_VFB` (`L356, L360`) writes directly to `I_coils(i)`. Whenever diagnostic/RMP coils precede PF coils (`sr%ind_start_pol_coils > 1`, e.g. `10` diagnostic coils $\implies$ `ind_start_pol_coils = 11`), `equilibrium_VFB` overwrites diagnostic coil slots `I_coils(1..n_pf_coils)` while leaving PF coils `I_coils(11..16)` **completely unchanged** (zero vertical/radial feedback!) or corrupts the wrong PF coil when offsets partially overlap.

### 1.3 Missing `close(filehandle)` Causes Deterministic EOF Crash Under `vacuum_min` / `CARIDDI_mode` (`L28, L53-L75`)
`import_external_fields` opens Fortran unit `60` on `'coil_field.dat'` and reads to EOF without ever executing `close(filehandle)`. On any fresh `COIL_FIELD` run (`restart=.false., freeboundary_equil=.true., freeboundary=.true., sr%ncoil==0`), `jorek2_main.f90` calls `import_external_fields` **twice** (`L403/448` and `L507`). Under `vacuum_min=.true.` or `CARIDDI_mode=.true.`, `write_wall_vtk(0)` (which coincidentally closed unit `60`) is skipped; per ISO Fortran §9.5.6.1, re-opening an already connected unit to the same file leaves position at **EOF**, so `L58` aborts with `End of file`.

### 1.4 Uninitialized Worker-Rank Reads of `node_list` & `a_mat%nnz` (`L243-L295`)
Before equilibrium completes, `node_list` and `a_mat` are populated **only on `my_id == 0`** (`broadcast_nodes` runs only at `equilibrium.f90:761`). Yet `vacuum_equil` executes `ilarge = a_mat%nnz`, `det_coord_bnd(bndelem_m, node_list, ...)`, `sqrt(x_s**2 + y_s**2)`, and `node_list%node(...)%index` on **all MPI ranks**, performing floating-point arithmetic on uninitialized heap bytes on every rank `my_id /= 0` (`SIGFPE` under `-ffpe-trap=invalid,zero,overflow,denormal`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_vac_005`).

---

## 3. Patch Proposals

```diff
--- a/vacuum/vacuum_equilibrium.f90
+++ b/vacuum/vacuum_equilibrium.f90
@@ -72,6 +72,7 @@
         call read_array(filehandle, 'B_t', dim, float2d=bext_tan)
         call read_array(filehandle, 'B_n', dim, float2d=bext_nor)
         call read_array(filehandle, 'Psi', dim, float2d=bext_psi)
+        close(filehandle)
@@ -260,11 +261,15 @@
-          do ms = 1, n_gauss
-            testfunc_l = H1(l_vertex,l_dof,ms) * size_l
-            dA         = sqrt(x_s(ms)**2 + y_s(ms)**2)
-            do i_vertex = 1, 2
-              do i_dof = 1, 2
+          do i_vertex = 1, 2
+            do i_dof = 1, 2
+              common_prefactor = 0.d0
+              if (my_id == 0) then
+                do ms = 1, n_gauss
+                  testfunc_l = H1(l_vertex,l_dof,ms) * size_l
+                  dA         = sqrt(x_s(ms)**2 + y_s(ms)**2)
+                  basfunc_i  = H1(i_vertex,i_dof,ms) * size_i
+                  common_prefactor = common_prefactor + wgauss(ms) * dA * testfunc_l * basfunc_i
+                end do
+              end if
               ! Emit COO triplets once per (l, i, j) -> 32*n_bnd_elements*n_bnd_nodes (independent of n_gauss)
@@ -354,10 +359,12 @@
    do i=1, n_pf_coils
+     i_coil = merge(sr%ind_start_pol_coils + i - 1, i, starwall_equil_coils)
      if( abs(vert_FB_amp(i)) .gt. 1.d-6 ) then
-       I_coils(i) =  pf_coils(i)%current * (1 + vert_FB_amp(i) * vertical_FB )
+       I_coils(i_coil) =  pf_coils(i)%current * (1.d0 + vert_FB_amp(i) * vertical_FB )
      endif
      if( abs(rad_FB_amp(i)) .gt. 1.d-6 ) then
-       I_coils(i) =  pf_coils(i)%current * (1 + rad_FB_amp(i) * radial_FB )
+       I_coils(i_coil) =  pf_coils(i)%current * (1.d0 + rad_FB_amp(i) * radial_FB )
      endif
```
And in `core/mod_startup_teardown.f90:L189`: change `if(freeboundary .and. (n_order .gt. 3))` to `if((freeboundary .or. freeboundary_equil) .and. (n_order .gt. 3))`; pre-reduce `B_tan_coil(1:2*n_bnd_nodes)` before entering `if (my_id == 0)` for the `m_bndelem` loop in `vacuum_equil`.
