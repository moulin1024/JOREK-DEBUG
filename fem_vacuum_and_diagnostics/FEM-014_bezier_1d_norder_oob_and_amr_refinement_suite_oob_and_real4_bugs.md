# FEM-014: `Bezier_1d` `n_order` Truncation & Caller Mismatch OOB + Complete AMR `refinement/` Suite OOB, Uninitialized State, & `real*4` $C^1$-Breaking Defects

| Field | Value |
|---|---|
| **Bug ID** | `FEM-014` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`LIVE OPT-IN` Higher-Order Elements & AMR Grid Refinement: `Bezier_1d` Truncation/OOB for `n_order /= 3` & Caller Dimension Mismatch, Immediate Uninitialized Read / `SIGSEGV` in `Ref_Update_Index` Under `refinement=.true.`, Stack/Heap OOB in `Refine_Elem_List` / `Ref_Add_Node` / `Ref_boundary_node` / `chgmt_node`, & `real*4` `(1./3.)` Breaking Bicubic $C^1$ Continuity by $10^7\times$)** |
| **Category** | Finite Elements & Adaptive Mesh Refinement (`elements/bezier_1d.f90`, `refinement/Ref_*.f90`, `refinement/Refine_Elem_List.f90`, `models/chgmt_node.f90`) |
| **Affected File(s)** | [elements/bezier_1d.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/bezier_1d.f90#L8), [L16-L26](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/bezier_1d.f90#L16-L26); [refinement/Ref_Update_Index.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Update_Index.f90#L43-L186); [refinement/Refine_Elem_List.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Refine_Elem_List.f90#L22), [L37-L88](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Refine_Elem_List.f90#L37-L88); [refinement/Ref_Add_Node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Add_Node.f90#L38-L264); [refinement/Ref_boundary_node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_boundary_node.f90#L97-L187); [refinement/Ref_Find_Constrained_Node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Find_Constrained_Node.f90#L23-L54); [refinement/Ref_Check_Neighb_Stat.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Check_Neighb_Stat.f90#L19), [L34-L58](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Check_Neighb_Stat.f90#L34-L58); [refinement/Ref_Update_Neighbours.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/refinement/Ref_Update_Neighbours.f90#L106-L130); [models/chgmt_node.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/chgmt_node.f90#L24), [L111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/chgmt_node.f90#L111), [L140-L146](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/chgmt_node.f90#L140-L146) |
| **Affected Models** | **All physics models** built with `n_order /= 3` (`Bezier_1d`, `chgmt_node`) or running adaptive mesh refinement (`refinement = .true.`) |
| **Trigger Conditions** | **Bug 1:** Calling `Bezier_1d` (`plot_grid.f90`, `plot_grid_3d.f90`, `mod_quadtree.f90`) with `n_order = 1`, `n_order = 5`, or `n_order >= 7`. **Bug 2:** Enabling `refinement = .true.` (calls `Ref_Update_Index` immediately from `grid/mod_flux_grid.f90:81` and invokes `Refine_Elem_List` / `Ref_Add_Node` / `Ref_boundary_node` / `Ref_Find_Constrained_Node` / `Ref_Check_Neighb_Stat` / `Ref_Update_Neighbours`) |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `elements/bezier_1d.f90`: Hardcoded Degree-3/5 Branch, `n_order >= 7` Truncation, `n_order == 1` OOB, & Caller Dimension Mismatches (`L8, L16-L26`)
`Bezier_1d(n, s, xx, xout)` declares `real*8 :: xx(n_order+1, n)` (`L8`) and evaluates:
- For `n_order == 3` (`L16-L18`): cubic Bernstein polynomial over `xx(1:4, 1:n)`.
- For **every other `n_order`** (`else`, `L19-L26`): hardcoded **degree-5** Bernstein polynomial over `xx(1:6, 1:n)` using **single-precision** literals `(1.-s)**5`, `5.`, `10.`!

This breaks in three distinct ways:
1. **`n_order >= 7` (`L19-L26`)**: Silently ignores control points `xx(7:n_order+1, :)`! At endpoint $s = 1$, a true degree-$p$ Bézier curve must return $x_{\text{out}}(1) = \mathbf{P}_{p+1}$, yet `Bezier_1d` returns `xx(6, :)` instead of `xx(8, :)` (a gross geometric discontinuity on every higher-order curve).
2. **`n_order == 1` (`L19-L26`)**: `xx` has only `2` rows (`xx(1:2, 1:n)`), so `L22-L25` read **`xx(3:6, 1:n)` out of bounds** (4 rows past the allocated control-point array).
3. **All 3 live callers mismatch `xx(n_order+1, n)` at `n_order = 5`**: `plot_grid.f90` passes `xb(9,2)`, `plot_grid_3d.f90` passes `xb(4,2)`, and `mod_quadtree.f90` passes `xb(4,5)` — none of which has leading dimension `n_order + 1 = 6`, causing stride misalignment and stack OOB reads in `Bezier_1d` whenever compiled with `n_order = 5`!

### 1.2 Complete AMR `refinement/` Suite & `models/chgmt_node.f90` Defects *(Complementing `FEM-002` & `SOLV-011`)*
1. **`refinement/Ref_Update_Index.f90:L43-L186`**: Executed **immediately** on `refinement = .true.` (`grid/mod_flux_grid.f90:81`), reading uninitialized `element%n_gen` and `element%contain_node(1:5)` (`SIGSEGV` under `DEBUG=1` where uninitialized indices are garbage), hardcoding a 5-generation nested loop (silently dropping active nodes at refinement depth $\ge 6$), and leaving constrained-node `index` entries and `node_list%n_dof` stale.
2. **`refinement/Refine_Elem_List.f90:L22, L37-L88`**: Declares `list_to_be_refined(n_ref_list)` (`n_ref_list = 10` in `mod_parameters.f90`) while checking against `nref_max` (`100`) and pushing up to `n_out = 4` prerequisites per iteration (`L62-L88`) — **stack buffer overflow** past element 10 (up to index `14` on a single cascade!). Additionally, `L53` unconditionally overwrites `idir = abs(element%nref)` with `idir = 3` (destroying anisotropic 1D refinement), and the `else` fallback at `L85` decrements `n_to_be_refined` inside the `do i = 1, n_out` loop, popping unrelated queued elements.
3. **`refinement/Ref_Add_Node.f90:L38-L264` & `refinement/Ref_boundary_node.f90:L97-L187`**:
   - Unchecked `inew = node_list%n_nodes + 1` writes directly to `node_list%node(inew)` and `contain_node(counter)` without verifying capacity (`n_nodes_max` / `5`) $\implies$ heap OOB write.
   - Computes cubic Bézier / Hermite control scaling with **single-precision `real*4` `(1./3.)`** (`0.3333333432674408d0` instead of `1.d0/3.d0 = 0.3333333333333333d0`), breaking $C^1$ tangent continuity across refined elements by $\sim 10^{-8}$ — **`> 10^7\times` larger** than machine precision (`3.33e-16`)!
   - Leaves `axis_node`, `axis_dof`, and `boundary_index` uninitialized on newly created nodes.
4. **`refinement/Ref_Find_Constrained_Node.f90:L23-L54`**: When no matching constrained node is found, exits without setting `inode`, returning an **uninitialized `inode`** that `Refine_Element` immediately uses as an array subscript (`node_list%node(inode)` OOB).
5. **`refinement/Ref_Check_Neighb_Stat.f90:L19, L34-L58`**: Contains an illegal duplicate array-spec declaration (`L19`) and silently falls through without initializing output status/side indices when a neighbor relation is unrecognized, causing downstream negative-index OOB accesses.
6. **`refinement/Ref_Update_Neighbours.f90:L106-L130`**: When a refined child sits on a domain boundary (`inb == 0`), skips initializing the child's `neighbours` entry, leaving stale/uninitialized neighbor IDs.
7. **`models/chgmt_node.f90:L24, L111, L140-L146`**: Uses uninitialized `pr` on constrained-node branches and indexes fixed size-4 buffers up to `n_degrees` (`9` at `n_order = 5`), causing **stack buffer overflow** under `n_order >= 5`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_014`).

---

## 3. Patch Proposals

```diff
--- a/elements/bezier_1d.f90
+++ b/elements/bezier_1d.f90
@@ -1,29 +1,26 @@
-subroutine Bezier_1d(n,s,xx,xout)
+subroutine Bezier_1d(n, s, xx, xout, deg_opt)
 !--------------------------------------------------------------
-! defined on the interval ( 0 < s < 1 )
+! Exact arbitrary-degree 1D Bezier evaluation on [0, 1] via de Casteljau
 !--------------------------------------------------------------
 use mod_parameters, only: n_order
 implicit none
-integer :: n
-real*8  :: xx(n_order+1,n)
-real*8  :: xout(n),s
-
-if (n_order .eq. 3) then
-  xout(1:n)  =  (1.d0 - s)**2  * (      (1.d0 - s) * xx(1,1:n)  + 3.d0 * s  * xx(2,1:n) ) &
-             +   s**2          * ( 3.d0*(1.d0 - s) * xx(3,1:n)  +        s  * xx(4,1:n) )
-else
-  xout(1:n)  =              (1.-s)**5 * xx(1,1:n) &
-             + 5.  * s**1 * (1.-s)**4 * xx(2,1:n) &
-             + 10. * s**2 * (1.-s)**3 * xx(3,1:n) &
-             + 10. * s**3 * (1.-s)**2 * xx(4,1:n) &
-             + 5.  * s**4 * (1.-s)**1 * xx(5,1:n) &
-             +       s**5             * xx(6,1:n)
-endif
+integer, intent(in)           :: n
+real*8,  intent(in)           :: s
+real*8,  intent(in)           :: xx(:,:)
+real*8,  intent(out)          :: xout(n)
+integer, intent(in), optional :: deg_opt
+integer                       :: p, r, i
+real*8                        :: work(size(xx,1), n), omt
+p = n_order
+if (present(deg_opt)) p = deg_opt
+if (size(xx,1) < p + 1) error stop 'Bezier_1d: size(xx,1) < degree+1'
+work(1:p+1, 1:n) = xx(1:p+1, 1:n)
+omt = 1.d0 - s
+do r = 1, p
+  do i = 1, p + 1 - r
+    work(i, 1:n) = omt * work(i, 1:n) + s * work(i+1, 1:n)
+  end do
+end do
+xout(1:n) = work(1, 1:n)
 return
 end
```

```diff
--- a/refinement/Refine_Elem_List.f90
+++ b/refinement/Refine_Elem_List.f90
@@ -37,7 +37,7 @@
-       if (n_to_be_refined .gt. nref_max ) then
+       if (n_to_be_refined .gt. min(nref_max, n_ref_list) ) then
@@ -51,3 +51,2 @@
             idir = abs(element_list%element(iref)%nref)
-            idir = 3
+            if (idir .eq. 0) idir = 3
@@ -68,6 +67,7 @@
+                           if (n_to_be_refined + 1 .gt. n_ref_list) stop 'Refine_Elem_List: list_to_be_refined overflow'
                            n_to_be_refined = n_to_be_refined + 1
```
*(In `refinement/Ref_Add_Node.f90` & `Ref_boundary_node.f90`, replace all single-precision `1./3.` / `0.` literals with `1.d0/3.d0` / `0.d0`, guard `inew > size(node_list%node)` and `counter > 5`, and zero-initialize `axis_node`/`axis_dof`/`boundary_index`; in `Ref_Update_Index.f90`, replace the 5-level hardcoded loop with an iterative/recursive traversal and initialize `n_gen = 0`, `contain_node = 0` at element creation; in `Ref_Find_Constrained_Node.f90`, initialize `inode = 0` and verify callers check `inode > 0`; in `models/chgmt_node.f90`, allocate/size local DOF buffers by `n_degrees` and initialize `pr`.)*
