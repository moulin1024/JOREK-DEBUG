# FEM-017: AMR `Ch_node_struct` Stack Buffer Overflow (`n_constrained >= 3`), 3D Stellarator R-Tree Multi-Slice Buffer Overflow & Uninitialized `PickSeeds` `SIGSEGV`, and `RFT2.f` 32-Bit `k*j` Overflow

| Field | Value |
|---|---|
| **Bug ID** | `FEM-017` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`Ch_node_struct` Overflows Stack `parent(2,2)`/`pos_parent(2,2)` on Any Quad With $\ge 3$ Hanging Vertices; 3D Stellarator `element_rtree.cpp` Emits Multi-Slice Duplicate Element IDs Overflowing `nelm`-Sized Caller Buffers while `RTree::PickSeeds` Dereferences Uninitialized `seed0`/`seed1` on `NaN`/`Inf`; & `RFT2.f` Overflows 32-Bit `k * j` for $N \ge 46{,}342$ and Reads `work(0)` OOB at `NR <= 0`)** |
| **Category** | AMR Sparsity Assembly, C++ Spatial R-Tree, & Fallback Grid DFT (`matrix/mod_ch_node_struct.f90`, `tools/element_rtree.cpp`, `tools/RTree.h`, `grids/grid_utils/RFT2.f`) |
| **Affected File(s)** | [matrix/mod_ch_node_struct.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_ch_node_struct.f90#L14), [L28-L62](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_ch_node_struct.f90#L28-L62); [tools/element_rtree.cpp](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/element_rtree.cpp#L24-L56); [tools/RTree.h](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/RTree.h#L1355-L1384), [L1523-L1531](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/RTree.h#L1523-L1531), [L1575-L1597](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/RTree.h#L1575-L1597); [grids/grid_utils/RFT2.f](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/RFT2.f#L32-L45), [L111-L120](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/RFT2.f#L111-L120) |
| **Affected Models** | All models (`Ch_node_struct`, `RTree.h`, `RFT2.f`); `STELLARATOR_MODEL` (`element_rtree.cpp` 3D multi-slice R-tree) |
| **Trigger Conditions** | **Bug 1:** AMR element with 3–4 constrained vertices or multi-generation face-center constrained node. **Bug 2:** 3D stellarator `ElementsInRect` spanning $\ge 2$ toroidal slices or `NaN`/`Inf` R-tree bounding box. **Bug 3:** Non-power-of-2 `RFT2` with `N >= 46,342` or `NR <= 0` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

*(Strictly distinct from [FEM-004](FEM-004_rz_minmax_root_and_element_rtree_bugs.md) [`mod_element_rtree.f90` Fortran wrapper `phi=0` & unwrapped query `phi`] and [FEM-014](FEM-014_bezier_1d_norder_oob_and_amr_refinement_suite_oob_and_real4_bugs.md) [`refinement/Ref_*.f90`].)*

1. **Guaranteed Stack Buffer Overflow in `Ch_node_struct` at `n_constrained >= 3` ([matrix/mod_ch_node_struct.f90:L14, L41-L60](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/mod_ch_node_struct.f90#L28-L62)):**
   Called on every element from `mod_global_matrix_structure.f90:86`, `Ch_node_struct` declares `integer, dimension(2,2) :: pos_parent, parent` (`L14`) while looping `j = 1, n_vertex_max` (`4`) and incrementing `n_constrained` up to `4`. Any quad element with 3 or 4 hanging vertices writes `parent(3..4, 1:2)` and `pos_parent(3..4, 1:2)` **out of bounds on the stack**, and if neither parent is an immediate element vertex, `pos_parent` stays uninitialized.
2. **3D R-Tree Multi-Slice Duplicate IDs Overflowing `nelm` Contract & Uninitialized `PickSeeds` Stack OOB ([tools/element_rtree.cpp:L28-L56](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/element_rtree.cpp#L24-L56), [tools/RTree.h:L1357-L1383](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/RTree.h#L1355-L1384)):**
   - For `ND == 3`, `PopulateTree` inserts the same element ID `i + 1` once per toroidal slice `[phi_planes(j), phi_planes(j+1)]` with inclusive `RTree::Overlap` (`RTree.h:1525`). Queries on shared slice planes or boxes spanning $K$ slices emit duplicate `[i, i, ...]` without deduplication or `max_out` bounds, overflowing any `nelm`-sized output buffer (`element_rtree.cpp:52` contract: `// i_elm must be allocated by the caller to size at least nelm`) by up to $K\times$.
   - In `RTree::PickSeeds` (`RTree.h:1357-1383`), `int seed0, seed1;` are uninitialized; if any bounding coordinate is `NaN`/`±Inf`, `waste > worst` is false for all pairs and `Classify(seed0, 0, a_parVars)` writes `m_partition[seed0]` at a garbage stack offset (`SIGSEGV`).
3. **`RFT2.f` 32-Bit Signed `k * j` Integer Overflow & `NR <= 0` OOB ([grids/grid_utils/RFT2.f:L32-L45, L115](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/RFT2.f#L111-L120)):**
   `RFT2_DFT` evaluates `mod(k * j, N)` in 32-bit signed `INTEGER`, overflowing to negative phase angles for any non-power-of-2 DFT with $N \ge 46{,}342$ ($46341^2 = 2{,}147{,}488{,}281 > 2^{31}-1$); and for `NR <= 0`, `do k = 0, n/2` (`k = 0`) reads zero-sized `work(0)` out of bounds at `L42-L43`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_017`).

---

## 3. Fix Proposals

1. Dimension `pos_parent(n_vertex_max, 2), parent(n_vertex_max, 2)` and initialize `pos_parent = 0` in `matrix/mod_ch_node_struct.f90:14`.
2. Initialize `seed0 = 0, seed1 = 1` in `RTree::PickSeeds` (`chosen = 0, betterGroup = 0` in `ChoosePartition`), and deduplicate element IDs (with an explicit `max_out` capacity) in `ElementsInRect` / `NumElementsInRect`.
3. Add `if (NR <= 0) return` at `RFT2.f:32` and compute `mod(int(k, 8) * int(j, 8), int(N, 8))` at `RFT2.f:115`.
