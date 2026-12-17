# DIAG-013: `jorek2_fields_xyz_stel` Deterministic `SIGSEGV`, `jorek2_fieldlines_vtk*`/`find_axis3D` Domain-Exit OOBs & OMP Race, & `jorek2_psi_at_RZ`/`find_Icoils` Missing `det_modes()` & `n_turns` Bug

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC` Field-Line, 3D Axis, & Free-Boundary Coil Postprocessors: 100% Deterministic `SIGSEGV` in `jorek2_fields_xyz_stel` + Multi-Rank `fort.87` Race; Guaranteed `element(0)` OOB Crash on Domain Exit in `jorek2_fieldlines_vtk`, `jorek2_fieldlines_vtk_newdiag`, & `find_axis3D` + Polar-Axis OpenMP Race; `10x`–`710x` Underestimated Coil Flux in `jorek2_psi_at_RZ` & Missing `det_modes()` OOB/Zero-Field in `jorek2_psi_at_RZ`/`jorek2_find_Icoils`)** |
| **Category** | Field-Line, 3D Axis, & Magnetic-Field Postprocessors (`diagnostics/jorek2_fieldlines_vtk*.f90`, `find_axis3D.f90`, `jorek2_fields_xyz*.f90`, `jorek2_psi_at_RZ.f90`, `jorek2_find_Icoils.f90`, `jorek2_*extension_patch*.f90`) |
| **Affected File(s)** | [diagnostics/jorek2_fields_xyz_stel.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fields_xyz_stel.f90#L105), [L133-L192](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fields_xyz_stel.f90#L133-L192); [diagnostics/jorek2_fields_xyz.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fields_xyz.f90#L146-L272); [diagnostics/jorek2_fieldlines_vtk.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fieldlines_vtk.f90#L131-L143), [L201-L233](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fieldlines_vtk.f90#L201-L233), [L302-L484](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fieldlines_vtk.f90#L302-L484); [diagnostics/jorek2_fieldlines_vtk_newdiag.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_fieldlines_vtk_newdiag.f90#L406-L619); [diagnostics/find_axis3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_axis3D.f90#L79-L92), [L126-L283](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_axis3D.f90#L126-L283); [diagnostics/jorek2_psi_at_RZ.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_psi_at_RZ.f90#L44-L80); [diagnostics/jorek2_find_Icoils.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_find_Icoils.f90#L41-L47); [diagnostics/jorek2_get_new_extension_patch_connections.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_get_new_extension_patch_connections.f90#L74-L80); [diagnostics/jorek2_extension_patches_to_vtk.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/jorek2_extension_patches_to_vtk.f90#L32-L60) |
| **Affected Models** | All tokamak & stellarator postprocessing workflows (`make most` includes `jorek2_fieldlines_vtk`) |
| **Trigger Conditions** | Running `jorek2_fields_xyz_stel` (100% crash), `jorek2_fields_xyz` on missing restart / `n_mpi > 1` / `freeboundary=.false.`, `jorek2_fieldlines_vtk*` on any open field line or odd `n_lines` / `n_scalars >= 9`, `find_axis3D` exiting side 2 or crossing polar axis, or `jorek2_psi_at_RZ` / `jorek2_find_Icoils` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `jorek2_fields_xyz_stel.f90` Deterministic `SIGSEGV` & `jorek2_fields_xyz.f90` MPI/OOB Bugs
1. **100% deterministic `SIGSEGV` (`jorek2_fields_xyz_stel.f90:L105`)**: Calls external `initialise_and_broadcast_parameters(my_id, "__NO_FILENAME__")` omitting non-optional 3rd argument `logical, intent(in) :: init_particles`. Under Fortran ABI, hidden string length `15` (`0xf`) is passed as pointer `&init_particles`, so `if (init_particles)` dereferences address `0xf` $\implies$ immediate `SIGSEGV`! (Also ignores broadcast `ierr` from `import_restart` at `L161`.)
2. **Multi-rank unopened unit `87` race (`jorek2_fields_xyz_stel.f90:L189-L192`, `jorek2_fields_xyz.f90:L267-L272`)**: Unit `87` is opened only on `my_id == 0`, yet `write(87,*) ' '` and `close(87)` run on ALL ranks (creating concurrent `fort.87` races).
3. **`jorek2_fields_xyz.f90:L179-L196`**: Unchecked `i_fmt = -1` indexes `rst_file_ind_fmt(-1)` OOB; `if (.not. freeboundary) stop` contradicts docstring, dead-codes `L242-L251`, and aborts without `MPI_Finalize`; `I5.5` overflows for 6-digit steps.

### 1.2 `jorek2_fieldlines_vtk.f90` & `jorek2_fieldlines_vtk_newdiag.f90`: Guaranteed Domain-Exit OOBs, Zeroed `C_all`, Midpoint Desync, & Format Crash
1. **Guaranteed `i_elm == 0` OOB crash on domain exit (`vtk:L352-L368, L461-L465`; `newdiag:L456-L472, L569-L575`)**: Both invoke `var_value`/`create_pol_pos` **before** `if (i_elm .eq. 0) exit`, and on side 4 test `if (i_elm .ne. 0)` **before** `i_elm = element_neighbours(4, i_elm_prev)`, indexing `element_list%element(0)` on every open field line hitting a boundary!
2. **Zeroed `+1`-direction connection lengths & odd-`n_lines` OOB (`vtk:L141, L201-L208, L480-L484`)**: `C_all` starts at `0.d0`, `i_line` increments per `i_dir = -1, +1`, so `C_all(i_line) = min(0.d0, total_length) = 0.d0` on every even line; odd `n_lines` overflows all 8 arrays at `i_line = n_lines + 1`.
3. **Midpoint `step()` overwrite, `Nfield` off-by-one, `dl2` error, & `n_scalars >= 9` crash**: Overwriting `delta_s, delta_t` without recomputing `small_delta` leaves `s_line, t_line, p_line` frozen/stale while advancing `total_phi`; `Nfield(i_line) = 0` drops the final strike point of every line; clipped `dl2` multiplies by `small_delta` instead of `small_delta**2` (`10×` overestimate at `0.01`) and omits $2(R_s R_t + Z_s Z_t)\Delta s\Delta t$; `vtk` hardcodes `i_var = 6` (OOB for `n_var < 6` / `u_phi` in Full-MHD); `newdiag:L619` `'(i16,12e16.8)'` crashes with a Fortran type-mismatch I/O error whenever `n_scalars >= 9`!

### 1.3 `find_axis3D.f90`: Side-2 Radial Exit OOB, Polar-Axis OpenMP Race & Teleportation, & Poincaré Plane Lag (`L79-L92, L126-L283`)
- Missing `if (ielm .eq. 0)` after `ielm = element_neighbours(2, ielm_prev)` (`L165`, outer radial boundary!) $\implies$ immediate `element(0)` OOB crash.
- Polar-axis `neighbours()` pairs every inner-ring element on side 4, causing an **OpenMP write race** (`L87`) and setting `s_line = 1.d0` (`L195`) when crossing side 4 (`s=0`), teleporting axis-crossing rays out to $r = \Delta r$!
- Midpoint `step()` overwrite + silent `i_steps == 10` cap desynchronize `p_line` from `P_start + i_turn * 2*pi/n_period`; deferred-length `filename`/`outfile` silently truncate namelist paths `> 13`/`17` chars.

### 1.4 `jorek2_psi_at_RZ.f90` & `jorek2_find_Icoils.f90`: Missing `det_modes()` & `10x–710x` Coil Flux Error (`L44-L80`, `L41-L47`)
1. **Missing `det_modes()` (both files)**: Leaves `mode(:)` uninitialized (`0` in release $\implies$ `import_restart` reads **OOB `values_tmp(0,:,:)`** for `n_tor > 1` & `HZ(2*i, mp) = cos(0) = 1`; `12345678` under `DEBUG=1` $\implies$ **zero plasma field**!).
2. **Missing `n_turns` scaling (`jorek2_psi_at_RZ.f90:L75`)**: Calls `psi_coils(coils, R, Z, psi_c)` omitting `current_in = pf_coils(:)%current * coils(:)%n_turns`, underestimating $\psi_c$ by **`coils(i)%n_turns` (`10×–710×`)** for every multi-turn PF coil!
3. *(Minor: `jorek2_get_new_extension_patch_connections.f90:L74-L80` uses `i1` for counts up to `20` and `sp,f7.4` overflowing at $|R|,|Z| \ge 10\text{ m}$; `jorek2_extension_patches_to_vtk.f90:L32-L60` writes invalid `POINTS 0` VTK when `n_limiter == 0`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_013`).

---

## 3. Patch Proposals

```diff
--- a/diagnostics/jorek2_fields_xyz_stel.f90
+++ b/diagnostics/jorek2_fields_xyz_stel.f90
@@ -105,1 +105,1 @@
-  call initialise_and_broadcast_parameters(my_id, "__NO_FILENAME__")
+  call initialise_and_broadcast_parameters(my_id, "__NO_FILENAME__", .false.)
@@ -189,4 +189,6 @@
+  if (my_id == 0) then
     write(87,*) ' '
     write(87,*) ' '
     close(87)
+  end if
--- a/diagnostics/jorek2_psi_at_RZ.f90
+++ b/diagnostics/jorek2_psi_at_RZ.f90
@@ -44,6 +44,7 @@
+  call det_modes()
   call import_restart(node_list, element_list, filein, rst_format, ierr, .true.)
@@ -75,1 +76,1 @@
-    call psi_coils(coils, R, Z, psi_c)
+    call psi_coils(coils, R, Z, psi_c, current_in=pf_coils(1:size(coils))%current * coils(:)%n_turns)
--- a/diagnostics/find_axis3D.f90
+++ b/diagnostics/find_axis3D.f90
@@ -165,2 +165,3 @@
        ielm = element_neighbours(2,ielm_prev)
+       if (ielm .eq. 0) exit
```
*(Add `call det_modes()` to `jorek2_find_Icoils.f90`; guard `i_fmt < 0` and `my_id == 0` unit `87` in `jorek2_fields_xyz.f90`; fix side-4 and loop-end `i_elm == 0` guards, `C_all`, odd `n_lines`, `Nfield = 1`, `dl2 * small_delta**2`, `var_T`, and `'(i16,*(e16.8))'` in `jorek2_fieldlines_vtk*.f90`; use `update_neighbours` in `find_axis3D.f90`; widen formats in `jorek2_get_new_extension_patch_connections.f90`.)*
