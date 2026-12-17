# DIAG-016: `util/data_extractor` Unconditional `i_elm=0` OOB, 8× `Yindex3D(j)` 3D Collapse, `G_tt` Toroidal Derivative, Single-Null Core `psi_norm` Inversion, Flipped Helicity, & `-mode`/`D_alpha`/`HDF5` Bugs

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-016` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`POSTPROC` Flagship Standalone HDF5 Data Extractor: Guaranteed `interp_RZ(i_elm=0)` OOB Crash on Every Outside-Mesh Pixel; 8× `Yindex3D(j)` Collapses 100% of 3D HDF5 Outputs to a Single Y-Plane; `interp`/`interp_fourier` Computes $\partial_\phi P$ with `G_tt` Instead of `G`; `psi_norm` Inverts Entire Upper/Lower Core Plasma to `2 - psi_norm` on ALL Single-Null Tokamaks; `atan2(+y, x)` Reverses 3D Helicity; `-mode 0` OOB & `-mode n` Compounds `2*i_tor/n_period` Every File; `D_alpha` OOB `i_var=9` on `model500` & Halved `Te` on `model545`; `H5close_f` Breaks Multi-File HDF5 Reads; Hardcoded `n_degrees=4` Heap Overflow on Quintic/3D Restarts)** |
| **Category** | Standalone HDF5 Data Extractor (`util/data_extractor/fortran_process_jorek.f90`, `Makefile`, & symlinked `hdf5_io_module.f90`) |
| **Affected File(s)** | [util/data_extractor/fortran_process_jorek.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/fortran_process_jorek.f90#L601-L640), [L978-L1050](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/fortran_process_jorek.f90#L978-L1050), [L1084-L1177](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/fortran_process_jorek.f90#L1084-L1177), [L1347-L1542](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/fortran_process_jorek.f90#L1347-L1542), [L2030-L2099](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/fortran_process_jorek.f90#L2030-L2099), [L2190-L2265](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/fortran_process_jorek.f90#L2190-L2265), [L2468-L2512](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/fortran_process_jorek.f90#L2468-L2512); [util/data_extractor/Makefile](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/data_extractor/Makefile#L6-L23) *(note `util/data_extractor/hdf5_io_module.f90` is a symlink to `diagnostics/hdf5_io_module.f90`, inheriting all `DIAG-010` bugs)* |
| **Affected Models** | All JOREK models post-processed via `util/data_extractor` (and silently corrupts Full-MHD `model710–750` / `model600` / `model501–502` / `model003` variable mappings) |
| **Trigger Conditions** | Unconditional on any 2D/3D rectangular extraction around a tokamak, any `-3D_grid` HDF5 output, any lower/upper single-null `psi_norm`, any 3D/non-axisymmetric `Ep`/`Epar`, any `-mode` extraction, any multi-file HDF5 run, any `D_alpha` extraction, or any `n_order >= 5` / `n_coord_tor > 1` restart file |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 Memory Corruption, Crashes, & 3D Output Destruction (`fortran_process_jorek.f90`)
1. **Unconditional `interp_RZ(..., i_elm=0)` OOB crash (`L978-L993, L1006-L1021, L1047-L1050, L2307-L2315`)**: Every rectangular grid (especially with default `limit_buffer = 0.03`) has pixels outside the FEM mesh where `find_RZ` returns `i_elm = 0, ifail = 99` (leaving `s_out, t_out` undefined). All 4 branches call `interp_RZ` **before** testing `ifail == 0` / `i_elm == 0`, reading `elm_vertex(0, kv)` and `elm_size(0, kv, kf)` out of bounds and indexing `RZ_nodes(iv, kf, 1:2)` with arbitrary heap metadata.
2. **8× `Yindex3D(j)` instead of `Yindex3D(i)` destroys 100% of 3D HDF5 outputs (`L1361, L1409, L1413, L1417, L1500, L1504, L1508, L1513`)**: Inside `do i = 1, ny_pix` with NO enclosing `do j` loop (`j` holds stale loop-exit `n_mpi` or `ny_3D + 1`), all 8 assignments write to `my_var3D*(Xindex3D(i), Yindex3D(j), Zindex3D(i), ...)`, collapsing every 3D point onto a **single Y-plane** while leaving the remaining `ny_3D - 1` slices uninitialized garbage (and OOB when `j > ny_pix`).
3. **Hardcoded `n_degrees = 4` & 3D `'x'` heap overflow (`L631-L640`)**: Never reads `n_order`, `n_degrees`, or `n_coord_tor`. Any quintic (`n_order = 5`, `n_degrees = 9`) restart overflows all 4 heap buffers by **$9/4 = 2.25\times$** via `H5Dread_f(..., H5S_ALL)`; any `n_coord_tor > 1` restart overflows `RZ_nodes` by $n_{\text{coord\_tor}}\times$.
4. **`HDF5_close` calls `H5close_f` inside multi-file loop (`L243, L591, L1542, L1905`)**: On rank 0, `HDF5_close(data_id)` invokes `H5close_f`, invalidating predefined HDF5 types (`H5T_NATIVE_INTEGER`, `H5T_NATIVE_DOUBLE`) before timestep 2 calls raw `h5fopen_f` without `h5open_f`.
5. **Uninitialized `i_var(2:100)` OOB, `-h` crash without `jorek_restart.h5`, MPI rank-0 `stop` deadlock, & `F14.6` CLI scaling (`L145, L218-L227, L265-L294, L462-L519, L1393, L1484`)**: Any unrecognized `-variable` leaves `i_var(k)` uninitialized (OOB segfault); `./fortran_process -h` aborts on missing `jorek_restart.h5` before parsing `-h`; rank-0-only `stop` deadlocks ranks `1..n_mpi-1` at `MPI_Barrier`; `read(..., '(f14.6)')` parses integer `-phi 1` as `1.0d-6`.

### 1.2 Severe Physics, Geometry, & Fourier Extraction Bugs
1. **`P_p` ($\partial P/\partial\phi$) uses `G_tt` instead of `G` (`L2205, L2265`, consumed in `Ep` `L1116` & `Epar` `L1124-L1125`)**: Copy-paste from `P_tt` computes $\partial^3 P/(\partial t^2\partial\phi)$ in `interp` and $\partial^2 P/\partial t^2$ in `interp_fourier` (nonzero even for $n = 0$!), completely corrupting electrostatic toroidal `Ep` and `Epar`.
2. **Single-null `psi_norm` inverts the entire upper/lower core plasma (`L674, L1128-L1132`)**: Unconditionally applies both `Z_out < Z_xpoint(1)` and `Z_out > Z_xpoint(2)` PFR reflections without checking `xcase`. Because `Z_xpoint_t(index_now, 2) == 0.d0` in every lower single-null tokamak (ITER, JET, AUG, DIII-D), the **entire upper half of the core plasma ($Z > 0$, $\psi_N < 1$) is reflected to `2.0 - psi_norm` $\in [1, 2]$** (discontinuous jump from `0.0` to `2.0` across $Z = 0$!).
3. **Reversed 3D toroidal helicity (`L990, L1004`)**: Computes `phi_angle = atan2(+y_tmp3D, x_tmp3D)` instead of JOREK's right-handed `(R, Z, phi)` `atan2(-y_tmp3D, x_tmp3D)` (`docs/physics/coordinates.md`), mirroring $\phi \to -\phi$ and flipping $q \to -q$ in every 3D output.
4. **`-mode 0` OOB & compounding `-mode n` (`L601-L604, L2190-L2198`)**: `-mode 0` sets `i_tor = 0` and loops `k_tor = 0, 1`, reading `values(:,0,:,:)` and `HZ(0)` OOB. For `-mode n > 0` across $k$ files, `i_tor = 2 * i_tor / n_period` mutates `i_tor` **inside** the file loop, yielding $(2/n_{\text{period}})^k n$ (file 1 $\to n=1$, file 2 $\to n=2$, file 3 $\to n=4$, quickly overflowing `n_tor`!).
5. **`D_alpha` OOB & halved 2T `Te` (`L723, L1133-L1177`)**: On `model500` (`n_var = 8, var_rhon = 8`), reads `i_var = 9` OOB for `rho_n` and treats `rho_n` (`8`) as `Te`; on 2T `model545`, divides `Te` by `2.0` (`2×` too cold); whenever `rho >= PEC_dens(end)` or `Te >= PEC_temp(end)` (core keV plasmas), `PEC_index_Ne`/`PEC_index_Te` stay uninitialized (OOB or stale pixel reuse).
6. **`RZ_minmax` wrong `PSIPR` sign & vertex `iv` vs `im` (`L2468-L2488, L2504-L2512, L2402`)**: Omits minus sign on `PSIPR` and uses `elm_size(i_elm, iv, ...)` instead of `elm_size(i_elm, im, ...)` for endpoint `n2`, corrupting element bounding boxes; drops 2nd S-cubic root; `exit L_ST` aborts remaining `find_RZ` initial guesses.
7. **SI conversion, `-fourier`, & model-mapping bugs (`L691-L693, L1084-L1132, L1347-L1535, L1736, L1822-L1838, L2030-L2099`)**:
   - `Phi` has wrong sign (`-F0*u/t_norm` vs `+F0*u/t_norm`); `dpsi_dt` computes `-delta_psi/delta_t/R_out/t_norm` ($E_\phi^{\text{ind}}$ in V/m instead of $\partial_t\psi$ in Wb/s); `rho_0 = 3.32d-27*central_density` ignores `central_mass` ($+41.4\%$ H / $-29.3\%$ He error in `t_norm`).
   - `-fourier` / `-mode n>0` applies `max(0, ...)` clipping (destroying negative half of perturbations) and adds $F_0/R$ to `Bp` on every $n > 0$ mode; non-compact `-fourier` HDF5 writes `n_tor_max - n_tor_min` (missing `+ 1`, dropping last sine mode).
   - `define_jorek_variable_names`: clears `variable_names(1)` 20 times; `model003` overwrites `variable_names(3) = 'rho'` with `'T'`; **all Full-MHD (`710–750`), `model600`, `model501/502`** silently fall into 6-var RMHD mapping!
   - `-hdf5_compact` checks `filename_index == filename_max` (silently writes **no file** when `mod(max-min, step) /= 0`); `-save_image` clobbers `filename_data`; `-r_theta` `i=1` divides by `xjac == 0`; `-jorek_path` prepended twice in single-file mode; 3D `nx_3D = 2*nx_pix` ignores central hole (`1.5×–3×` coarser X/Y spacing than Z).

### 1.3 `util/data_extractor/Makefile` Build Bugs (`L6-L23`)
1. `#FCOMP = mpif90` omits `-cpp` AND symlinking `diagnostics/hdf5_io_module.f90` requires `use mpi_mod` (uncompiled) under gfortran and fails under serial HDF5 (missing `-DNO_HDF5_PARALLEL`).
2. Uncommenting `#FCOMP = $(FCOMP) ...` (`L10`) triggers immediate GNU Make `Recursive variable 'FCOMP' references itself` error; unset `SZIP_LIB` expands `$(SZIP_LIB)/libsz.a` to `/libsz.a`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_016`).

---

## 3. Fix Proposals

1. Guard every `interp_RZ` call with `if (ifail == 0 .and. i_elm > 0)` (and skip `xjac == 0` with tolerance).
2. Replace all 8 `Yindex3D(j)` with `Yindex3D(i)` at `L1361, L1409, L1413, L1417, L1500, L1504, L1508, L1513`.
3. Replace `G_tt(kv,kf)` with `G(kv,kf)` at `L2205` (and compute proper Fourier toroidal derivative at `L2265`).
4. Gate single-null PFR reflection on `xcase` (or `Z_xpoint(1)/Z_xpoint(2)` active flags), change `atan2(y, x)` to `atan2(-y, x)`, keep immutable `i_mode_req` outside the file loop and handle `i_mode_req == 0` (`n_tor_min = n_tor_max = 1`), fix `n_degrees`/`n_coord_tor` dynamic reads, fix `PSIPR` sign and `im` vertex in `RZ_minmax`, fix `D_alpha` indices/clamping, add `+ 1` on `L1534`, check `i_times == n_times` on `L1387`, avoid calling `H5close_f` inside the file loop, and fix `Makefile` `FCOMP +=` / `-cpp` / optional `SZIP_LIB`.
