# DIAG-012: `new_diag` `nTht=6`/`nphi=4` 100% Aliasing, 1-Char HDF5 Variable Truncation, `form='binary'` VTK Break, & `jorek2_postproc` Driver/Parser/Settings Bugs

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-012` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC` Flagship `jorek2_postproc` & `new_diag` Suite: Accidental `!###` Comment Hardcodes `nTht=6, nphi=4` Causing 100% DC Aliasing in `average_profiles`; `character(len=1)` Silently Truncates ALL HDF5 Variable Names to 1 Char + Duplicate `'index_now'` Dataset Error + `form='binary'` Breaks gfortran VTK; `int_along_pol_lineout` OOB Heap Write & 1st-Order Sum; `fourier_analysis` Optional NULL Deref; `'loop_units'` Typo, Inverted Unit Docs, Missing `MPI_Finalize`, & Space-Free Infinite-Loop OOB in `parse_commands`)** |
| **Category** | Postprocessor Engine & `new_diag` Framework (`diagnostics/new_diag/mod_{new_diag,diag_output}.f90`, `diagnostics/new_diag_demo.f90`, `diagnostics/postproc/{jorek2_postproc,parse_commands,settings,convert_character}.f90`) |
| **Affected File(s)** | [diagnostics/new_diag/mod_new_diag.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_new_diag.f90#L218-L219), [L327-L351](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_new_diag.f90#L327-L351), [L456-L481](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_new_diag.f90#L456-L481); [diagnostics/new_diag/mod_diag_output.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_diag_output.f90#L189-L338), [L399](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_diag_output.f90#L399), [L444-L519](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_diag_output.f90#L444-L519), [L551-L669](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag/mod_diag_output.f90#L551-L669); [diagnostics/postproc/jorek2_postproc.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/jorek2_postproc.f90#L40-L41), [L74](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/jorek2_postproc.f90#L74); [diagnostics/postproc/parse_commands.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/parse_commands.f90#L74-L96), [L130-L149](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/parse_commands.f90#L130-L149); [diagnostics/postproc/settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/settings.f90#L75-L144); [diagnostics/postproc/convert_character.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/postproc/convert_character.f90#L43-L88); [diagnostics/new_diag_demo.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/new_diag_demo.f90#L122-L123) |
| **Affected Models** | **All models** post-processed via `jorek2_postproc` / `new_diag` *(strictly distinct from [DIAG-001](DIAG-001_new_diag_curvature_machpol_and_integrals3D.md) and [DIAG-003](DIAG-003_diagno_missing_mpi_rank_powers_postproc_and_integrals.md))* |
| **Trigger Conditions** | Running `average`, `rectangle` / `rectangular_torus` HDF5 export, `write_vtk_2d` on gfortran, `int_along_pol_line` after resizing `expressions`, `fourier_analysis` omitting optional args, `for time ... do` without `for-*-units`, `RHS_terms_vtk` under MPI, or space-free / `>100`-arg command strings |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `mod_new_diag.f90`: `nTht=6`/`nphi=4` 100% Aliasing, `int_along_pol_lineout` OOB, & `fourier_analysis` NULL Deref (`L218-L219, L327-L351, L456-L481`)
1. **Catastrophic aliasing in `average_profiles` (`L218-L219`)**:
   ```fortran
   pol_pos_list = pol_pos(node_list, element_list, eq, nPsiN=nPsiN, nTht=6)!###*4*n_plane) !###
   tor_pos_list = tor_pos(nphi=4)!###*n_plane) !###
   ```
   The accidental inline `!###` debug comment permanently fixes $N_\theta = 6, N_\phi = 4$: every toroidal harmonic with $n/n_{\text{period}} \in \{4, 8, 12, \dots\}$ (`n_tor >= 9`) aliases **100% of its amplitude directly into the $(0,0)$ DC flux-surface average** ($\frac{1}{4}\sum_{j=0}^3 \cos(4\cdot 2\pi j/4) = 1.0$), and every $m \in \{6, 12, \dots\}$ aliases into $m = 0$!
2. **`int_along_pol_lineout` (`L327-L351`)**: Never reallocates `sum` when `expr_list%n_expr` grows (OOB heap write on `exec_commands.f90:59`'s persistent `the_sum(:)`), omits endpoint `res1d(nPts, iexpr)` in a 1st-order asymmetric Riemann sum, and sets `'t'` from `res1d(nPts, iexpr)` (`= 0.0` whenever a chord ends outside the mesh!).
3. **`fourier_analysis` (`L456-L481`)**: Unconditionally dereferences all 5 `optional` arguments (`nsmallsteps, nmaxsteps, deltaphi, rad_range, nTht`) without `present(...)` guards (NULL deref / `SIGSEGV`) and omits `deallocate(cp)` before `perform_four_trafo`, causing repeated calls to silently emit stale data (`ierr = 100` ignored).

### 1.2 `mod_diag_output.f90`: 1-Char HDF5 Variable Names, Duplicate `'index_now'`, & gfortran `form='binary'` Break (`L189-L669`)
1. **1-character HDF5 variable truncation (`L551, L630`)**: `character(len=1), allocatable :: varnames(:)` truncates every 12-char expression name (`BR`/`BZ`/`Btor` $\to$ all `'B'`, `T_e`/`T_i` $\to$ all `'T'`) in `write_hdf5_2d` / `write_hdf5_3d`.
2. **Duplicate `'index_now'` HDF5 dataset error (`L578 & L590`, `L657 & L669`)**: Writes `'index_now'` unconditionally and then a second time under `include_time = .true.` (passed by both `rectangle` and `rectangular_torus`), causing `H5Dcreate_f` to fail (`dataset = -1`).
3. **Non-standard `form='binary'` (`L519`) + unchecked `ierr` (`L444`, `L189`, `L241`, `L291`) + non-short-circuit `present(x) .and. x` (`L336, L399, L464-L465`)**: Fails under gfortran, silently writes corrupt `fort.133`, resets `ierr = 0` in `close_file`, uses non-standard `access='append'`, and dereferences absent optional arguments.

### 1.3 `jorek2_postproc` Driver, Parser, Settings, & `convert_character` Bugs
- **`jorek2_postproc.f90:L40-L41, L74` + `settings.f90:L75-L144`**: Presets `'loop_units'` (plural) while `exec_commands.f90:597,4120,4140` reads `'loop_unit'` (singular), returning **uninitialized stack garbage** from `get_int_setting` on `for time ... do`; advertises inverted `(1=JOREK, 0=SI)` vs actual `0=JOREK, 1=SI`; exits via bare `stop` without `MPI_Finalize` after `RHS_terms_vtk`.
- **`parse_commands.f90:L74-L96, L130-L149`**: When a command line has no space (`INDEX == 0 -> iend = -1`), loops **infinitely** incrementing `command%n_args` past `MAX_ARGS = 100` (OOB `SIGSEGV`); no `MAX_ARGS` bounds check on `> 100` args; strips leading spaces inside quotes; nested `source` clobbers open unit `16`.
- **`convert_character.f90:L43-L88`**: `to_int`/`to_float`/`to_log` leave return values uninitialized on error AND on ISO Fortran list-directed `'/'` or `','` (returning `error = 0` with uninitialized garbage!); `real2str` crashes on formats wider than 15 chars. *(Also `new_diag_demo.f90:L122-L123` uses nonexistent `'B_R'`/`'B_Z'`/`'B_tor'` instead of `'BR'`/`'BZ'`/`'Btor'`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_012`).

---

## 3. Patch Proposals

```diff
--- a/diagnostics/new_diag/mod_new_diag.f90
+++ b/diagnostics/new_diag/mod_new_diag.f90
@@ -218,2 +218,2 @@
-    pol_pos_list = pol_pos(node_list, element_list, eq, nPsiN=nPsiN, nTht=6)!###*4*n_plane) !###
-    tor_pos_list = tor_pos(nphi=4)!###*n_plane) !###
+    pol_pos_list = pol_pos(node_list, element_list, eq, nPsiN=nPsiN, nTht=6*4*n_plane)
+    tor_pos_list = tor_pos(nphi=4*n_plane)
--- a/diagnostics/new_diag/mod_diag_output.f90
+++ b/diagnostics/new_diag/mod_diag_output.f90
@@ -519,1 +519,1 @@
-    open(unit=i_file, file=trim(filename), status='replace', form='binary', iostat=ierr)
+    open(unit=i_file, file=trim(filename), status='replace', form='unformatted', access='stream', convert='BIG_ENDIAN', iostat=ierr)
@@ -551,1 +551,1 @@
-    character(len=1), allocatable :: varnames(:)
+    character(len=len(expr_list%expr(1)%name)), allocatable :: varnames(:)
@@ -589,3 +589,2 @@
     if (present(include_time)) then
       if (include_time) then
-        call HDF5_integer_saving(i_file, index_now, 'index_now'//char(0))
         call HDF5_real_saving(i_file, t_now, 't_now'//char(0))
--- a/diagnostics/postproc/jorek2_postproc.f90
+++ b/diagnostics/postproc/jorek2_postproc.f90
@@ -40,2 +40,2 @@
-  call set_setting('units',      '0', 'Units for diagnostic output (1=JOREK, 0=SI)')
-  call set_setting('loop_units', '0', 'Units for time loops (1=JOREK, 0=SI)')
+  call set_setting('units',      '0', 'Units for diagnostic output (0=JOREK, 1=SI)')
+  call set_setting('loop_unit',  '0', 'Units for time loops (0=JOREK, 1=SI)')
--- a/diagnostics/postproc/parse_commands.f90
+++ b/diagnostics/postproc/parse_commands.f90
@@ -146,4 +146,7 @@
         iend = INDEX(todo_string, ' ') - 1
+        if (iend < 0) iend = LEN_TRIM(todo_string)
+        if (command%n_args >= MAX_ARGS) then; error = 2; return; end if
         command%n_args = command%n_args + 1
         command%args(command%n_args) = todo_string(1:iend)
-        todo_string = adjustl(todo_string(iend+2:LEN(todo_string)))
+        if (iend + 2 <= LEN(todo_string)) then; todo_string = adjustl(todo_string(iend+2:LEN(todo_string))); else; todo_string = ''; end if
```
*(Apply the identical `varnames` and duplicate `'index_now'` fixes in `write_hdf5_3d`, nest `present(...)` checks, reallocate `sum` + trapezoidal rule in `int_along_pol_lineout`, guard optional args + `deallocate(cp)` in `fourier_analysis`, initialize returns in `settings.f90`/`convert_character.f90`, and call `MPI_Finalize` when `MPI_Initialized` in `jorek2_postproc.f90`.)*
