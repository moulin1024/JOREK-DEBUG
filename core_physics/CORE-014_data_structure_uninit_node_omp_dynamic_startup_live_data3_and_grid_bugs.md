# CORE-014: Uninitialized `type_node` Fields (`constrained`/`axis_node`), Misplaced `omp_set_dynamic` in `init_threads`, Wrong MPI Thread-Level Abort, `live_data3` `log(0)` `SIGFPE`, & Stale `flux_grid` Plot

| Field | Value |
|---|---|
| **Bug ID** | `CORE-014` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE DEFAULT` Uninitialized `constrained`/`axis_node` Heap Branches on `n_flux=0` Grids, OpenMP `thread_struct` OOB Under `OMP_DYNAMIC=true`, False `-DFUNNELED` MPI Abort, `-DJECCD` Step-2 `log(0)` Crash, & Stale `flux_grid` Boundary Overlay)** |
| **Category** | Core Startup, Datatypes, Grid Driver, & Live Data (`datatypes/data_structure.f90`, `core/mod_{startup_teardown,flux_grid,initial_grid}.f90`, `communication/live_data3.f90`) |
| **Affected File(s)** | [datatypes/data_structure.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/data_structure.f90#L38-L50), [L225-L236](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/data_structure.f90#L225-L236), [L313-L326](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/data_structure.f90#L313-L326); [core/mod_startup_teardown.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L88-L100), [L323-L326](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L323-L326), [L454-L455](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L454-L455); [communication/live_data3.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/live_data3.f90#L131-L142); [core/mod_flux_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_flux_grid.f90#L68-L93); [core/mod_initial_grid.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_initial_grid.f90#L48-L50) |
| **Affected Models** | **All JOREK models** |
| **Trigger Conditions** | **Live Default:** `n_flux = 0` runs using `grid_bezier_square*`/`grid_inside_wall` (Bug 1); `n_flux > 1` with default `write_ps = .true.` (Bug 5). **Live Opt-In:** `OMP_DYNAMIC=true` (Bug 2); `-DFUNNELED`/`-DSTAN_FLAG` with MPI returning `MULTIPLE` (Bug 3); `-DJECCD` at step 2 (Bug 4); `RZ_grid_inside_wall = .true.` (Bug 6) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`LIVE DEFAULT` Uninitialized `type_node` Fields (`datatypes/data_structure.f90:L38-L50, L225-L236`):** `init_node()` allocates `values`/`deltas` but leaves **all** scalar/fixed components (`x`, `index`, `boundary`, `boundary_index`, `axis_node`, `axis_dof`, `parents`, `parent_elem`, `constrained`) uninitialized. `grid_bezier_square`, `grid_bezier_square_polar`, and `grid_inside_wall` never set `constrained = .false.` (and `grid_inside_wall` never sets `axis_node = .false.`), so on `n_flux = 0` runs any nonzero heap byte sends `distribute_nodes_elements:108` and `update_values:123` indexing `element(parent_elem)`/`node(parents)` with uninitialized integers (immediate OOB crash).
2. **`omp_set_dynamic(.false.)` Inside `!$OMP PARALLEL` (`datatypes/data_structure.f90:L313-L326`):** Per OpenMP 3.0–5.2 §2.3, `dyn-var` is **task-scoped**: calling `omp_set_dynamic(.false.)` inside `!$OMP PARALLEL` / `!$OMP master` neither affects the current parallel region nor persists after `!$OMP end PARALLEL`. Under `OMP_DYNAMIC=true`, if the probe spawns 2 threads (`thread_struct(1:2)`) and `construct_matrix_mod:495,513` later spawns 8 threads without `num_threads(nbthreads)`, threads `2..7` write **6 slots past `thread_struct`** (heap corruption / `SIGSEGV`).
3. **False MPI Thread-Level Abort (`core/mod_startup_teardown.f90:L323-L326`, `L88-L92`):** Tests `mpi_required .ne. mpi_provided` instead of `mpi_provided .lt. mpi_required`! Per MPI-3.1 §12.4.3, runtimes may legally return `MPI_THREAD_MULTIPLE (3) > MPI_THREAD_FUNNELED (1)`, falsely aborting compliant `-DFUNNELED`/`-DSTAN_FLAG` runs with exit code 2. *(Latent `finalize()` at `L455` also dereferences NULL `aux_node_list%node` without `associated()`, and `initialise()` at `L100` calls `initialise_reference_parameters()` before presets $\implies$ `/0` `SIGFPE`.)*
4. **Unguarded `log(e1) - log(e2)` in `live_data3` (`communication/live_data3.f90:L131-L142`):** `energies3(:,1:2,index)` stores **signed** current integrals `A_jen` and `A_jec` (identically `0.d0` outside models 305/306 and before ECCD turn-on, and negative for $n\ge 1$ modes). At `index = 2`, `log(0.d0) - log(0.d0)` evaluates **`(-Inf) - (-Inf) = NaN`** (`SIGFPE` under `DEBUG=1`).
5. **Stale `plot_grid` Overlay (`core/mod_flux_grid.f90:L68, L75, L93`) & Type Mismatch (`core/mod_initial_grid.f90:L48-L50`):** `flux_grid` calls `plot_grid` (`write_ps = .true.` default) with the old initial-grid `bnd_elm_list` **before** `boundary_from_grid` (`L93`) rebuilds it; `mod_initial_grid:50` passes `real*8` array `fbnd` to scalar `logical` dummy `boundary` of `grid_inside_wall`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_014`).

---

## 3. Patch Proposals

```diff
--- a/datatypes/data_structure.f90
+++ b/datatypes/data_structure.f90
@@ -38,11 +38,11 @@
-  integer    :: index(n_degrees)
-  integer    :: boundary
-  integer    :: boundary_index
-  logical    :: axis_node
-  integer    :: axis_dof
-  integer    :: parents(2)
-  integer    :: parent_elem
-  real*8     :: ref_lambda, ref_mu
-  logical    :: constrained
+  integer    :: index(n_degrees) = 0
+  integer    :: boundary         = 0
+  integer    :: boundary_index   = 0
+  logical    :: axis_node        = .false.
+  integer    :: axis_dof         = 0
+  integer    :: parents(2)       = 0
+  integer    :: parent_elem      = 0
+  real*8     :: ref_lambda = 0.d0, ref_mu = 0.d0
+  logical    :: constrained      = .false.
@@ -315,6 +315,7 @@
 #ifdef _OPENMP
     use omp_lib
+    call omp_set_dynamic(.false.)
     !$OMP PARALLEL shared(nbthreads)
     !$OMP master
-    call omp_set_dynamic(.false.)
     nbthreads = omp_get_num_threads()
--- a/core/mod_startup_teardown.f90
+++ b/core/mod_startup_teardown.f90
@@ -323,1 +323,1 @@
-  else if (mpi_required .ne. mpi_provided) then
+  else if (mpi_provided .lt. mpi_required) then
@@ -454,2 +454,4 @@
   if (allocated(node_list%node)) call dealloc_node_list(node_list)
-  if (allocated(aux_node_list%node)) call dealloc_node_list(aux_node_list)
+  if (associated(aux_node_list)) then
+    if (allocated(aux_node_list%node)) call dealloc_node_list(aux_node_list)
+  end if
--- a/communication/live_data3.f90
+++ b/communication/live_data3.f90
@@ -137,1 +137,5 @@
-          growth_rate = 0.5d0 * ( log(e1) - log(e2) ) / (xtime(index)-xtime(index-1))
+          if ((e1 > 0.d0) .and. (e2 > 0.d0) .and. (xtime(index) > xtime(index-1))) then
+            growth_rate = 0.5d0 * ( log(e1) - log(e2) ) / (xtime(index)-xtime(index-1))
+          else
+            growth_rate = 0.d0
+          end if
```
Also move `call plot_grid(...)` after `call boundary_from_grid(...)` (guarded by `.not. bench_without_plot`) in `core/mod_flux_grid.f90`, and pass `.true.` instead of `fbnd` in `core/mod_initial_grid.f90:50`.
