# STEL-005: `model183` `mod_boundary_ndotB` MPI-Rank-Skewed Sheath Averaging & `0/0 = NaN`, `model180` Tree Build Break & Multi-Step `zj` Divergence, & `model183` 2T Namelist Omissions

| Field | Value |
|---|---|
| **Bug ID** | `STEL-005` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE OPT-IN` Stellarator Sheath BCs & Multi-Step `model180`: `n_mpi`-Dependent Skewed `b.n/|B|` & `|B|` Averaging Across MPI Cuts + Wrong `MPI_COMM_WORLD` Under `DIRECT_CONSTRUCTION`, Unconditional `sbc_factor(0/0)=NaN`/`SIGFPE`, `USE_NO_TREE`/`USE_QUADTREE` Build Break, Missing `-v*Bv2*zj0` Diverging `zj` as `k * j_tgt`, & Omitted 2T `model183` Namelist Params)** |
| **Category** | Stellarator Sheath Boundary Conditions, Equilibrium Init & Namelists (`models/model183/mod_boundary_ndotB.f90`, `models/model183/initialise_parameters.f90`, `models/model180/initialise_equilibrium.f90`, `models/model180/mod_equations.f90`) |
| **Affected File(s)** | [models/model183/mod_boundary_ndotB.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_ndotB.f90#L60-L79), [L109-L151](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_ndotB.f90#L109-L151), [L202-L205](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_ndotB.f90#L202-L205), [L275-L279](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_ndotB.f90#L275-L279), [L317-L365](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_ndotB.f90#L317-L365); [models/model180/initialise_equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/initialise_equilibrium.f90#L13-L19), [L59](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/initialise_equilibrium.f90#L59); [models/model180/mod_equations.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_equations.f90#L84-L97); [models/model183/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/initialise_parameters.f90#L71), [L91-L99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/initialise_parameters.f90#L91-L99) |
| **Affected Models** | `model183`, `model180` *(strictly distinct from [STEL-001](STEL-001_semianalytical_gencode_precedence_drops_Bv2.md)–[STEL-004](STEL-004_biquintic_elm_stride_scramble_openbc_side_chi_ohmic_jacobian_and_semianalytical_div.md))* |
| **Trigger Conditions** | **Bug 1:** Multi-rank (`n_mpi > 1`) `model183` run with `bc_natural_open=.true., with_vpar=.true., bcs(2)%mach1=.true.` (e.g., `w7a_sbc_localT_dT_183`) or `-DDIRECT_CONSTRUCTION`. **Bug 2:** `model183` with `vpar_smoothing_coef(1) == 0` when `.not. (with_vpar .and. bcs%mach1)`, or negative raw wall `T`. **Bug 3:** `model180` built with `USE_NO_TREE=1` or `USE_QUADTREE=1`. **Bug 4:** `model180` with `nstep > 1` or `restart = .true.`. **Bug 5:** 2T `model183` configuring tanh heat sources or `ZK_{i,e}_perp_file` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `model183` `mod_boundary_ndotB.f90`: MPI-Rank-Count-Dependent Skewed Averaging & Wrong Communicator (`L60-L79, L109-L151`)
- `distribute_nodes_elements.f90:91-129` includes an element in `local_elms` on **every** MPI rank owning at least one vertex DOF of that element. Therefore, boundary elements straddling an MPI partition cut appear on $k \in \{2, 3, 4\}$ ranks simultaneously, whereas interior-to-rank elements appear on only $1$ rank.
- Unlike matrix assembly (`construct_matrix_mod.f90:707`), `accumulate_ndotB_at_node_plane` (`L60-L79`) performs **no ownership filter or deduplication**, and `finalize_boundary_ndotB` reduces via `MPI_Allreduce(..., MPI_SUM, MPI_COMM_WORLD)` (`L116-L121`) before dividing `ndotB_plane_global / count_plane_global` and `Bmag_plane_global / count_plane_global` (`L141-L142`).
- **Concrete W7-A counterexample (`n_flux = 20, n_tht = 24`, 480 nodes / 1,920 DOFs, `n_mpi = 16`):** Rank 14 owns nodes `421..450` and rank 15 owns `451..480`. At boundary node `475`, element $E_{18}$ (`450, 451, 475, 474`) lies in `local_elms` of **both** ranks 14 and 15 ($k_1 = 2$), whereas $E_{19}$ (`451, 452, 476, 475`) lies on rank 15 only ($k_2 = 1$). `finalize_boundary_ndotB` computes
  $$\frac{2 E_{18} + 1 E_{19}}{3} \quad \text{instead of} \quad \frac{E_{18} + E_{19}}{2},$$
  silently making the Mach-1 $v_\parallel$ sheath BC depend on `n_mpi`!
- Additionally, `L109-L121` hardcode `MPI_COMM_WORLD` instead of `a_mat%comm`, breaking `-DDIRECT_CONSTRUCTION` mode-family communicators (`pc%MPI_COMM_N`).

### 1.2 `model183` `mod_boundary_ndotB.f90`: Unconditional `sbc_factor(0/0) = NaN` & Unguarded `sqrt(GAMMA*Tw_max)` (`L202-L205, L275-L279, L317-L365`)
- `check_sbc_settings` (`L317-L328`) checks `vpar_smoothing_coef(1) <= 0.d0` **only** inside `if (bcs(t)%mach1 .and. with_vpar)`. Yet `finalize_boundary_ndotB` runs unconditionally on every timestep (`construct_matrix_mod.f90:779`) and calls `sbc_factor(0.d0)` $\to$ `tanh(0.d0 / 0.d0) = NaN` (`SIGFPE` under `DEBUG=1`) whenever `vpar_smoothing_coef(1) == 0.d0` with `with_vpar = .false.` (the default build!) or `bcs(2)%mach1 = .false.`.
- At `L277`, `sqrt(GAMMA * max(Tw_min, 0.d0))` guards `Tw_min`, but `sqrt(GAMMA * Tw_max)` omits `max(..., 0.d0)` $\implies$ `NaN`/`SIGFPE` if all wall nodes have negative raw $T$.

### 1.3 `model180` `initialise_equilibrium.f90` Build Break & `mod_equations.f90` Multi-Step `zj` Divergence (`L13-L19, L59`; `L84-L97`)
1. **`models/model180/initialise_equilibrium.f90:L13-L19, L59`**: Guards `use mod_no_tree` / `use mod_quadtree` / `use mod_element_rtree` with `#ifdef`, then unconditionally calls `populate_element_rtree` at `L59`, breaking `USE_NO_TREE=1` and `USE_QUADTREE=1` builds.
2. **`models/model180/mod_equations.f90:L84-L97`**: With `amat(var_Psi, var_zj) = v*Bv2*zj` and `amat(var_zj, var_zj) = v*Bv2*zj`, exact incremental form $A\,\delta u = \text{RHS}$ requires subtracting `v*Bv2*zj0` from both `rhs(var_Psi)` (`L84`) and `rhs(var_zj)` (`L92-L95`) (compare `model183/mod_equations.f90:332-333`). Without `-v*Bv2*zj0`, step $k \ge 2$ (or restart) re-solves $\delta z_j^{(k)} = j_{\text{tgt}}$, so $z_j^{(k)} = k\,j_{\text{tgt}}$ **diverges linearly with step count** while $\delta\Psi^{(k)} = 0$, breaking $\nabla\cdot(B_v^2\nabla_\perp\Psi) = B_v^2 z_j$ by a factor of `nstep`!

### 1.4 `model183` `initialise_parameters.f90`: Active 2T Heat-Source & Conductivity-Profile Parameters Omitted from `/in1/` (`L71, L91-L99`)
`models/model183/mod_sources.f90:92,94` and `models/model183/mod_elt_matrix_fft.f90:426-427` actively consume `heatsource_i_psin`, `heatsource_e_psin`, `heatsource_i_sig`, `heatsource_e_sig`, `ZK_i_perp_file`, and `ZK_e_perp_file` when `with_TiTe = .true.`, yet all 6 are missing from `namelist /in1/` (aborting namelist read if set).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_005`).

---

## 3. Patch Proposals

```diff
--- a/models/model183/mod_boundary_ndotB.f90
+++ b/models/model183/mod_boundary_ndotB.f90
@@ -60,11 +60,13 @@
-subroutine accumulate_ndotB_at_node_plane(inode, mp, ndotB_value, Bmag_value)
+subroutine accumulate_ndotB_at_node_plane(inode, mp, ndotB_value, Bmag_value, my_ind_min, my_ind_max)
+  use nodes_elements, only: node_list
   implicit none
-  integer, intent(in) :: inode, mp
+  integer, intent(in) :: inode, mp, my_ind_min, my_ind_max
   real*8, intent(in) :: ndotB_value, Bmag_value
+  integer :: idx1
   if (.not. allocated(ndotB_per_node_plane)) return
   if (inode < 1 .or. inode > ubound(ndotB_per_node_plane,1)) return
   if (mp    < 1 .or. mp    > ubound(ndotB_per_node_plane,2)) return
+  idx1 = node_list%node(inode)%index(1)
+  if (idx1 < my_ind_min .or. idx1 > my_ind_max) return
@@ -277,1 +279,1 @@
-        sqrt(GAMMA*max(Tw_min,0.d0)), sqrt(GAMMA*Tw_max)
+        sqrt(GAMMA*max(Tw_min,0.d0)), sqrt(GAMMA*max(Tw_max,0.d0))
@@ -362,2 +364,6 @@
-    f = tanh(bn / c1)
+    if (c1 > 0.d0) then
+      f = tanh(bn / c1)
+    else
+      f = 0.d0
+    end if
```
*(Pass `comm = a_mat%comm` into `finalize_boundary_ndotB(comm)` for `MPI_Allreduce`/`MPI_Comm_rank`; wrap `model180/initialise_equilibrium.f90:59` in `#ifdef USE_NO_TREE / #elif USE_QUADTREE / #else`; subtract `v*Bv2*zj0` in `model180/mod_equations.f90:84,92-95`; and add the 6 missing 2T parameters to `models/model183/initialise_parameters.f90:71,91`.)*
