# DIAG-032: Live Minimal-Engine Runtime Audit — `find_flux_surfaces` `xpoint=.false.` Uninit `psi_xpoint` `SIGILL` & `0==0` False `Xneigh=1` Contour Corruption, `export_helena` Uninit `psi_xpoint` `SIGILL` (All Live `jorek_model600`/`303` Reproduced), & `import_restart` Unchecked `ierr` `SIGSEGV`

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-032` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (Live `jorek_model600` & `jorek_model303` `DEBUG=1` Reproduced `SIGILL` [`rc = 132`] & `SIGSEGV` [`rc = 139`]: `LIVE DEFAULT` Before Step 0 on Every Circular/Limiter Tokamak Run [`xpoint = .false.`]: `find_flux_surfaces.f90:247-248` Evaluates Uninitialized `psi_xpoint(1:2)` Inside Non-Short-Circuiting Fortran `.and.` [`SIGILL`], and `L273-L327` Matches `neighbours(k) == 0 == ES%i_elm_xpoint(1)` to Set False `Xneigh = 1` — Trapping `SIGILL` Under `DEBUG=1` and Silently Destroying `atan2` Contour Sorting & Dropping/Duplicating Midplane $Z = 0$ Vertices Under `-O2`; `LIVE DEFAULT` End-of-Run `export_helena.f90:250,253` Evaluates `(PSgi - psi_axis) / (psi_xpoint - psi_axis)` Before Testing `xpoint` [`SIGILL` at `i = 2, k = 1, ig = 1`]; & `mod_import_restart.f90:64-68` Never Checks `ierr /= 0`, Crashing With `SIGSEGV` in `update_equil_state -> find_axis -> interp_2` Instead of Reaching `jorek2_main.f90:296`)** |
| **Category** | Live Equilibrium Flux-Surface Extraction, End-of-Run Helena Export, & Core Restart I/O (`diagnostics/find_flux_surfaces.f90`, `communication/export_helena.f90`, `communication/mod_import_restart.f90`) |
| **Affected File(s)** | [diagnostics/find_flux_surfaces.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L28), [L67-L75](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L67-L75), [L218-L248](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L218-L248), [L270-L327](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L270-L327), [L368-L372](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L368-L372); [models/equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L658-L670); [models/equil_info.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L60-L73), [L180-L198](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L180-L198); [communication/export_helena.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/export_helena.f90#L22), [L52-L69](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/export_helena.f90#L52-L69), [L249-L254](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/export_helena.f90#L249-L254); [communication/mod_import_restart.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L39-L72), [L151-L155](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L151-L155), [L1110-L1114](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1110-L1114); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L293-L296), [L1155-L1161](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L1155-L1161); [diagnostics/find_axis.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_axis.f90#L182-L190) |
| **Affected Models** | **All tokamak JOREK models** (`model303`–`model600`, Full-MHD `model710`–`model750` for Bugs 1 & 3; all non-`fullmhd` models for Bug 2 via unconditional `jorek2_main.f90:1160`) |
| **Trigger Conditions** | **Bug 1a & 1b (`LIVE DEFAULT`):** Every circular/limiter equilibrium (`xpoint = .false.`) encountering a 4-crossing element (`ifound == 4`) during `equilibrium.f90:662,669` or `export_helena.f90:198` (also single-null `LOWER_XPOINT` / `UPPER_XPOINT` reading the inactive `psi_xpoint(2)`/`(1)` slot at `L247-L248`). **Bug 2 (`LIVE DEFAULT`):** Every non-`fullmhd` circular/limiter run (`xpoint = .false.`) or failed-`find_xpoint` run (`ifail == 1`) reaching end-of-run `export_helena`. **Bug 3 (`LIVE`):** Any `restart = .true.` run where the binary (`.rst`) or HDF5 (`.h5`) restart file is missing, unreadable, or has an unsupported version |
| **Git Provenance** | Confirmed live during minimal-engine 3D runtime audit on pristine `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) (`jorek_model600` & `jorek_model303`, `gfortran-15` `-O0 -g -fcheck=all -finit-real=snan -finit-integer=-12345678 -finit-logical=true -ffpe-trap=invalid,zero,overflow`) |

---

## 1. Detailed Bug Cluster & Live Runtime Proofs

*(Discovered during the live 5-suite runtime audit of JOREK's minimal 1T 3D `model600`/`model303` engine. Strictly distinct from [DIAG-020](DIAG-020_live_flux_surface_add_line_sigfpe_find_flux_surfaces_snan_cocos_and_find_axis_saddle.md) [`find_flux_surfaces` `ifound == 3` uninit `tht` & `L337` COCOS-8], [DIAG-011](DIAG-011_live_psi_minmax_integral_current_flux_surface_add_point_and_jorek2help_bugs.md) [`flux_surface_add_point` `ifound > 4`], [FEM-012](FEM-012_gvec_eqdsk_helena_nemec_and_perturbation_importer_exporter_bugs.md) [`export_helena` `var_rho=5`, `psi_bnd=0`, `q` sign, & `L282` `/grad_psi`], [FEM-018](FEM-018_regrid_from_rz_and_regrid_flux_grid_node_list_heap_overflow_and_multirank_import_race.md) [`regrid_from_rz` OOB], and [SOLV-010](../solvers_and_timestepping/SOLV-010_restart_xtime_pei_overread_binary_segfault_hdf52bin_and_aux_overflow.md) [`import_binary_restart` internal overflows].)*

### 1.1 `LIVE DEFAULT` (`xpoint = .false.`): `diagnostics/find_flux_surfaces.f90` Uninitialized `psi_xpoint` `SIGILL` (`L247-L248`) & False `0 == 0` `Xneigh = 1` Contour Corruption (`L273-L327`)

During initial equilibrium setup before time step 0, [models/equilibrium.f90:L662,L669](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L658-L670) unconditionally calls `find_flux_surfaces(my_id, xpoint2, xcase2, node_list, element_list, surface_list)` for both X-point and circular/limiter (`xpoint = .false.`) equilibria. Two distinct unguarded X-point defects break the `ifound == 4` path:

1. **Sub-bug 1a — Uninitialized `psi_xpoint(1:2)` evaluated inside non-short-circuiting Fortran `.and.` (`L28, L67-L75, L247-L248`):**
   - `real*8 :: psi_xpoint(2)` (`L28`) is only assigned inside `if (xpoint) then ... endif` (`L67-L75`).
   - At [L247-L248](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_flux_surfaces.f90#L247-L248):
     ```fortran
     if ((xpoint) .and. (     ((i .eq. ES%i_elm_xpoint(1)) .and. (xcase .ne. UPPER_XPOINT) .and. (surface_list%psi_values(j) .eq. psi_xpoint(1)) )  &
                         .or. ((i .eq. ES%i_elm_xpoint(2)) .and. (xcase .ne. LOWER_XPOINT) .and. (surface_list%psi_values(j) .eq. psi_xpoint(2)) )  ) ) then
     ```
   - The Fortran standard does **not** mandate short-circuit evaluation of `.and.`/`.or.`. Under `gfortran -O0 -finit-real=snan -ffpe-trap=invalid` (standard `DEBUG=1`), the compiler evaluates `(surface_list%psi_values(j) .eq. psi_xpoint(1))` on uninitialized signaling `NaN` even when `xpoint == .false.` (and likewise reads the inactive `psi_xpoint(2)` or `psi_xpoint(1)` slot in single-null `LOWER_XPOINT`/`UPPER_XPOINT` runs where `find_xpoint` leaves the inactive slot unassigned).
   - **Live Binary Reproduction:** Running pristine `963d5790a` `jorek_model600` and `jorek_model303` (`DEBUG=1`) on a minimal circular equilibrium (`R_geo = 10, Z_geo = 0, amin = 1, xpoint = .f.`) crashes immediately with **`SIGILL` (`exit = 132`)** inside `find_flux_surfaces` before Step 0 on both models!

2. **Sub-bug 1b — Unguarded `else` branch matches `neighbours(k) == 0 == ES%i_elm_xpoint(1)`, falsely setting `Xneigh = 1` on boundary/axis elements (`L270-L327`):**
   - Even after initializing `psi_xpoint = 0.d0`, the `else` branch (`L270`) executes an X-point neighbour search **without any `if (xpoint)` guard**:
     ```fortran
     Xneigh = 0
     do k=1,4
       i_neigh = element_list%element(i)%neighbours(k)
       if( (xcase .ne. UPPER_XPOINT) .and. (i_neigh .eq. ES%i_elm_xpoint(1)) ) then
         Xneigh = 1
         exit
       endif
       if( (xcase .ne. LOWER_XPOINT) .and. (i_neigh .eq. ES%i_elm_xpoint(2)) ) then
         Xneigh = 2
         exit
       endif
     enddo
     ```
   - On every `xpoint = .false.` circular/limiter plasma, [models/equil_info.f90:L193-L198](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L180-L198) skips `find_xpoint`, leaving static module struct components `ES%i_elm_xpoint(1:2) = 0`, `ES%R_xpoint(1:2) = 0.0`, `ES%Z_xpoint(1:2) = 0.0` (under `-O2` `.bss` zero-initialization; or uninitialized under `DEBUG=1`).
   - Because every outer-boundary and polar-axis element has `neighbours(k) == 0` on its non-adjacent edge, `i_neigh .eq. ES%i_elm_xpoint(1)` evaluates **`0 == 0` $\to$ `.TRUE.`** (default `xcase = LOWER_XPOINT /= UPPER_XPOINT`), **falsely setting `Xneigh = 1` on every 4-crossing boundary/axis element!**
   - **Silent `-O2` Production Corruption (`L298-L326`):** Because tokamak $R > 0 = \text{ES\%R\_xpoint(1)}$, `L298` (`maxval(RRg) .gt. 0 .and. minval(RRg) .lt. 0`) is always `.FALSE.`, forcing execution into `L312-L326`:
     ```fortran
     icount = 0
     do k=1,4
       if(ZZg(k) .gt. ES%Z_xpoint(Xneigh)) then   ! ZZg(k) > 0.d0
         icount = icount + 1; itht(icount) = k
       endif
     enddo
     do k=1,4
       if(ZZg(k) .lt. ES%Z_xpoint(Xneigh)) then   ! ZZg(k) < 0.d0
         icount = icount + 1; itht(icount) = k
       endif
     enddo
     ```
     This **(i) completely overwrites and destroys the `atan2` angular sort computed at `L218-L244`** — reverting `itht` to raw edge-enumeration order `[1, 2, 3, 4]` for every element wholly in $Z > 0$ or $Z < 0$, scrambling which crossing pairs are connected at `L369-L372` (`itht(1:2)` and `itht(3:4)`); and **(ii) uses strict `.gt.` and `.lt.` (excluding `ZZg(k) == 0.d0`)**, so on any midplane-straddling element where a crossing lies on $Z = 0$ (e.g., standard symmetric $Z_{\text{geo}} = 0$ meshes), `icount` stops at `3`, leaving `itht(4)` holding its stale pre-loop value — **dropping the $Z = 0$ crossing and duplicating another vertex** (`len(set(itht)) == 3 < 4`), feeding a zero-length degenerate segment `(p, p)` into `flux_surface_add_line`!
   - **Live Differential Verification:** Patching both `psi_xpoint = 0.d0` and `if (xpoint) then ... endif` around `L273-L366` in `m600_dbg_deep` and `m303_dbg_deep` immediately eliminated the startup `SIGILL` and allowed full 3D circular equilibrium construction and time integration to run cleanly under all `DEBUG=1` traps.

---

### 1.2 `LIVE DEFAULT` (`xpoint = .false.`): `communication/export_helena.f90` Uninitialized `psi_xpoint(1:2)` Evaluated Before `xpoint` Check (`L22, L52-L69, L249-L254`)

At the end of every non-`fullmhd` JOREK simulation, [jorek2_main.f90:L1160](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L1155-L1161) unconditionally calls `export_helena(mhd_sim%node_list, mhd_sim%element_list, bnd_elm_list)`.

- At [L22](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/export_helena.f90#L22) and [L52-L69](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/export_helena.f90#L52-L69), `export_helena` initializes `psi_bnd = 0.d0`, `Z_xpoint(1) = -99.d0`, and `Z_xpoint(2) = +99.d0`, but **never initializes `psi_xpoint(1:2)`** when `xpoint = .false.` (nor when `xpoint = .true.` and `find_xpoint` fails with `ifail == 1`!).
- Inside the flux-surface quadrature loop at [L249-L254](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/export_helena.f90#L249-L254):
  ```fortran
  if (xcase .ne. UPPER_XPOINT) then 
    if ( xpoint .and. ((PSgi-psi_axis)/(psi_xpoint(1)-psi_axis) < 1.d0) .and. (ZZgi < z_xpoint(1))) cycle
  endif
  if (xcase .ne. LOWER_XPOINT) then
    if ( xpoint .and. ((PSgi-psi_axis)/(psi_xpoint(2)-psi_axis) < 1.d0) .and. (ZZgi > z_xpoint(2))) cycle
  endif
  ```
- **Live Binary & Disassembly Proof (`jorek_model600` & `jorek_model303`, `gfortran-15`):** Because Fortran `.and.` is non-short-circuiting, `gfortran` compiles `L250` to load `psi_xpoint(1)` (`[x29, #1184]`), subtract `psi_axis` (`fsub d31, d30, d31`), and divide `(PSgi - psi_axis) / (psi_xpoint(1) - psi_axis)` **before even loading `xpoint`**!
  - On live circular `jorek_model600` (both CN & Gears) and `jorek_model303` (`DEBUG=1`), `export_helena` crashes with **`SIGILL` (`rc = 132`)** on the **very first surface, segment, and quadrature point (`i = 2, k = 1, ig = 1`)** at `L250`, leaving a 0-byte `equilibrium.txt`! *(Confirmed both via unbuffered probe `PROBE_BEFORE_L250 i=2 k=1 ig=1 -> SIGILL` and ARM64 disassembly of `.obj/export_helena.o`; standalone `gfortran-15 -O0 -finit-real=snan -ffpe-trap=invalid,zero` reproduces `rc = 132` directly.)*
  - Even under optimizing compilers that happen to short-circuit `xpoint = .false.`, whenever `xpoint = .true.` and `find_xpoint` returns `ifail == 1` (`L65-L68`), `xpoint` stays `.true.` while `psi_xpoint(1:2)` remains uninitialized — executing `(PSgi - psi_axis) / (psi_xpoint(1) - psi_axis)` unconditionally (triggering `sNaN` or `/0` when `psi_xpoint(1) == psi_axis`).

---

### 1.3 `LIVE` Restart Crash: `communication/mod_import_restart.f90` Ignores `ierr /= 0` and Dereferences Empty 0-Element Grid (`L39-L72`)

In [jorek2_main.f90:L293-L296](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L293-L296), the caller explicitly checks `ierr` immediately after `import_restart`:
```fortran
if ( restart .and. (my_id == 0) ) then
  call import_restart(node_list, element_list, 'jorek_restart', rst_format, ierr)
  if ( ierr /= 0 ) stop
```
However, inside [communication/mod_import_restart.f90:L39-L72](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L39-L72):
- Both `import_binary_restart` ([L151-L155](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L151-L155)) and `import_hdf5_restart` ([L1110-L1114](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1110-L1114)) cleanly set `error /= 0`, print `'...failed!'`, and `return` when the restart file is missing or cannot be opened.
- `import_restart` **never checks `if (ierr /= 0) return`** after `L63` (and also leaves `ierr` uninitialized if `rst_hdf5` is neither `0` nor `1`!), falling straight into `L66-L68`:
  ```fortran
  call initialise_basis
  call boundary_from_grid(node_list, element_list, bnd_node_list, bnd_elm_list, .false.)
  call update_equil_state(0,node_list, element_list, bnd_elm_list, xpoint, xcase)
  ```
- **Live Binary Reproduction (`jorek_model600`, `restart = .true.`, missing `jorek_restart.h5`):** Execution never reaches `jorek2_main.f90:296`; instead `update_equil_state` ([models/equil_info.f90:L180-L181](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L180-L198)) invokes `find_axis` ([diagnostics/find_axis.f90:L188](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/find_axis.f90#L182-L190)) $\to$ `interp_2` (`elements/mod_interp.f90:725`) on the unallocated/0-element `element_list`, crashing with **`SIGSEGV` (`exit = 139`)**:
  ```text
  Importing HDF5 restart file "jorek_restart.h5".
  ...failed!
  Program received signal SIGSEGV: Segmentation fault - invalid memory reference.
  #3 __mod_interp_MOD_interp_2 at elements/mod_interp.f90:725
  #4 find_axis_ at diagnostics/find_axis.f90:188
  #5 __equil_info_MOD_update_equil_state at models/equil_info.f90:181
  #6 __mod_import_restart_MOD_import_restart at communication/mod_import_restart.f90:68
  #7 jorek2 at jorek2_main.f90:293
  ```
- *(Secondary multi-rank MPI note: once `import_restart` properly returns `ierr /= 0`, `jorek2_main.f90:296` executes a rank-0-only `stop` inside `if (restart .and. (my_id == 0))` before `MPI_Bcast`, which will deadlock worker ranks unless replaced by `MPI_Abort` or broadcast `ierr`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_032`).

---

## 3. Fix Proposals

1. **`diagnostics/find_flux_surfaces.f90`:**
   - Initialize `psi_xpoint = 0.d0` before `L67`, and nest `if (xpoint) then` cleanly around `L247-L248` (and separately guard each `(1)`/`(2)` slot by `if (xcase .ne. UPPER_XPOINT)` / `if (xcase .ne. LOWER_XPOINT)` before reading `psi_xpoint(1)`/`(2)`).
   - Guard the entire X-point neighbour & X-point-element reordering block (`L273-L366`) with `if (xpoint) then ... endif`, and replace strict `.lt.` with `.le.` (or `.ge.` / `.lt.`) in `L307, L321, L346, L360` so crossings at exact $R = R_X$ or $Z = Z_X$ are never dropped (ensuring `icount == 4` and a valid permutation `itht(1:4)`).
   - In `models/equil_info.f90`, zero-initialize `ES%i_elm_xpoint = 0`, `ES%R_xpoint = 0.d0`, `ES%Z_xpoint = 0.d0`, `ES%Psi_xpoint = 0.d0` when `xpoint = .false.`.
2. **`communication/export_helena.f90`:**
   - Initialize `psi_xpoint = 0.d0` alongside `Z_xpoint` at `L52-L54`, and nest `if (xpoint .and. ifail .ne. 1) then` **outside** the `L249-L254` `if` statements (also guarding `abs(psi_xpoint(k) - psi_axis) > 0.d0`).
3. **`communication/mod_import_restart.f90` & `jorek2_main.f90`:**
   - Initialize `ierr = 1` before `L39` (with an `else` branch reporting invalid `rst_hdf5`), and add `if ( ierr /= 0 ) return` immediately after `end if` (`L63`) before calling `initialise_basis` / `boundary_from_grid` / `update_equil_state`.
   - In `jorek2_main.f90:296`, call `MPI_Abort` (or broadcast `ierr` to all ranks and terminate cleanly) instead of rank-0-only `stop`.
