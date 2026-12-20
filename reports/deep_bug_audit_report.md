# Deep Bug Audit of JOREK (`/home/moulin/Workspace/JOREK`)

> **Partial review · 20 December 2026.** The [T1 review report](./t1_review.md) covers **100 of the original 104 T1 records, with 4 pending**. RMHD-014 moved to T2. The other 22 proposed grade changes await decisions. The original scan below used an earlier JOREK revision and its own tier definitions.

Audit date: 2026-12-17 (based on `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)).  
Excludes the 7 bugs already fixed/branched (`mod_runge_kutta.f90` [PR #87 merged], `mod_pcg32*.f90` [PR #90], `mod_quicksort.f90`, `L2Dinterp` in `mod_interp_splinear.f90` + SOFT bilinear, `mod_eqdsk_tools.f90`, `vacuum_response.f90` `matrix_multiplication` row offset, and `my_fft`).

---

## Tier 1 — Guaranteed Crashes, Memory Corruption, MPI Deadlocks & Silent Physics Failures (Core / High Traffic)

### 1.1 Unallocated `response_m_e` & `response_m_j` in ideal-wall free-boundary mode (possible startup failure with retained harmonics)
- **Location:** `vacuum/vacuum_response.f90:2935-2944, 2984-3001` (`update_response`)
- **Bug:** `response_m_e` and `response_m_j` are allocated *only* inside `matrix_multiplication` (`L991`), which is called solely in the `if (resistive_wall)` branch (`L2965, 2977`). In the `else ! (Ideal wall)` branch (`L2990-2999`), both unallocated allocatables are assigned, sliced, and passed to `MPI_Allreduce`.
- **Impact:** With retained response harmonics, an initial ideal-wall update can fail on the scalar assignment to unallocated storage. The failure signal varies. See VAC-001 for the checked example.

### 1.2 Coil current limit clamping flips sign and violates `I_coils_max`
- **Location:** `vacuum/vacuum_response.f90:2492-2497` (`coil_current_source`)
- **Bug:** `delta_Icoils_0(i) = sign(I_new)*I_coils_max(i) - (I_coils(i) + delta_Icoils_0(i))` followed by `I_coils(i) = I_coils(i) + delta_Icoils_0(i)` yields `sign(I_new)*I_max - delta_old` instead of `sign(I_new)*I_max`.
- **Impact:** A saturated coil with a nonzero offset can reverse sign and exceed `I_coils_max` (e.g., `I=0, delta=5000, I_max=1200` gives `-3800`).

### 1.3 MPI datatype width mismatches in `vacuum/`
- **Locations:**
  - `vacuum/vacuum_response.f90:369, 432`: broadcasts 64-bit `MPI_OFFSET_KIND` `disp` as 32-bit `MPI_INTEGER`, potentially leaving the high word stale for large offsets in STARWALL response files.
  - `vacuum/vacuum.f90:180, 402`: broadcasts 4-byte `integer :: axis_position_ts%len` as 8-byte `MPI_DOUBLE_PRECISION`, reading/writing 4 bytes out-of-bounds.
  - `vacuum/mod_vacuum_fields.f90:700-709`: uses `node%x(1, i_bas, 1:2)` instead of `direction(i_vertex, i_bas)` when constructing boundary triangles.
  - `vacuum/vacuum_response.f90:1939, 1999, 2090`: under `__GFORTRAN__`, `wgauss_copy(4)` is hardcoded to length 4 and cannot serve a custom eight-point cubic build. Startup rejects free boundary above cubic order. See VAC-006.

### 1.4 Inverted signs & copy-paste derivative bugs in core FEM interpolation (`elements/mod_interp.f90` & `basis_at_gaussian.f90`)
- **Locations:**
  - `elements/mod_interp.f90:221-223` (`interp_PRZ_2`) and `484-490` (`interp_PRZP_2`): `ddHZ(i) = HZ(i)*(n_period*(i/2))**2` and `ddHZ_coord(i) = HZ_coord(i)*(n_coord_period*(i/2))**2` **omit the minus sign** (`d²/dφ²[cos/sin(kφ)] = -k² cos/sin(kφ)`), returning `-P_phiphi`, `-R_phiphi`, `-Z_phiphi` for all `n > 0`.
  - `elements/mod_interp.f90:553-554, 569-570` (`interp_PRZP_2`): `R_tphi` and `Z_tphi` use `H_s(kf,kv)` instead of `H_t(kf,kv)` (making `R_tphi == R_sphi` and `Z_tphi == Z_sphi`).
  - `elements/mod_interp.f90:639-646` (`sincosperiod_moivre_ncoord`): uses `phase = -k*phi` (`HZ_coord(2i+1) = -sin(k*phi)`), but copy-pasted the `+k*phi` derivative signs, negating all `dHZ_coord` (`R_phi`, `Z_phi`, `R_sphi`, `Z_sphi`, `R_tphi`, `Z_tphi`) in stellarator runs.
  - `elements/basis_at_gaussian.f90:78-82`: `HZ_coord_pp(1,k) = 0.d0` is never initialized (unlike `HZ_pp(1,k) = 0.d0`), leaving uninitialized memory/sNaN read in stellarator assembly (`model180`, `model183`, `mod_chi`).

### 1.5 MPI collective race / deadlock on `REDO_LU` control file
- **Location:** `jorek2_main.f90:942-953`
- **Bug:** All MPI ranks independently `inquire(file='REDO_LU')` while rank 0 immediately deletes `REDO_LU`. Ranks checking after deletion skip setting `solver%iter_prev = solver%iter_precon + 1`, causing a collective MPI deadlock on the next preconditioner refactorization.

### 1.6 Uninitialized MUMPS solver config, broken PaStiX 6 preconditioner/wrapper, STRUMPACK 64-bit ABI & matrix bugs, GMRES/BiCGSTAB convergence flags
- **Locations:**
  - `solvers/mod_mumps.f90:17-19, 28-59, 79, 84-87`: `mumps_initialize` imports `mumps_ordering`, `epsilon_BLR`, `use_BLR_compression` from `phys_module` but never assigns `mmss%*`; `mumps_analyze` reads uninitialized struct fields on every non-projection MUMPS run.
  - `solvers/mod_gmres2.f90:175-177, 206-209` & `solvers/mod_bicgstab.f90:225-227, 250-253`: check only `#ifdef USE_PASTIX` (omitting `USE_PASTIX6`), silently skipping `pastix_solve` (unpreconditioned $M = I$) when built with PaStiX 6.
  - `solvers/mod_preconditioner.f90:132-135`: `pc%row_factor = weights_per_family(i)` inside `do i = 1, pc%n_mode_families` overwrites `pc%row_factor` with the last family's weight on every rank instead of `weights_per_family(pc%family_id)`.
  - `solvers/mod_gmres2.f90:76-81` & `solvers/mod_bicgstab.f90:98, 131, 139, 144`: GMRES early convergence exits without setting `solver%iter_gmres` (flagged as failure in `mod_sparse.f90:201`) + `0/0` NaN at `rho == 0`; BiCGSTAB breakdown (`rho == 0` or `omega == 0`) at `iter < iter_max` sets `solver%iter_gmres = iter < iter_max` (flagged as `step_success = .true.`!) + `0/0` NaN if `s == 0`.
  - `solvers/spk.cpp:289-295`: `spk_delete_factors` uses `StrumpackSparseSolverMPIDist<double,int>**` instead of `<double,int_all>**` (C++ ABI mismatch / UB under `INTSIZE64`).
  - `solvers/mod_strumpack.f90:189, 196-200, 234-238, 253-258, 268, 311-315, 331`: overwrites global `a_mat%ng = n_d` while `jcn` remains global (corrupting `remove_duplicates` and MKL CSR conversion); uses 32-bit `MPI_INTEGER` on 64-bit `C_INT_ALL` buffers under `INTSIZE64`.
  - `solvers/ptx.cpp:34, 84-86, 149-165, 242` & `solvers/mod_pastix.f90:236, 266, 273-280`: `ptx_analyze` reassigns local `spm = &spm2` (stack pointer, leaving freed `*spm_p` dangling); `ptx_finalize` runs `delete[](spm)` on scalar `new spmatrix_t`; `pastix_analyze` never sets `ptss%analyzed = .true.`; 32-bit `MPI_INTEGER` on 64-bit `glob2loc`.
  - `solvers/wsmp_module.f90:186-187`: `PWGSMP__matrix%ldb = PWGSMP__matrix%n` runs one line *before* `PWGSMP__matrix%n = PWGSMP__matrix%rank`.

### 1.7 Critical MPI broadcast & restart typos (`communication/` & `matrix/`)
- **Locations:**
  - `communication/broadcast_num_profiles.f90:48-62` + `models/derive_num_profiles.f90:13-60`: broadcasts `num_rho_len` instead of `num_rhon_len`, and `derive_num_profiles` completely omits `num_rhon`, so `num_rhon_y1/y2/y3` are unallocated on rank 0 -> guaranteed crash whenever `rhon_file /= 'none'`.
  - `communication/broadcast_phys.f90:679-680` vs `1698-1699`: packs `Z_jropes` then `w_jropes`, but unpacks `Z_jropes` **twice**, overwriting `Z_jropes` and leaving `w_jropes` un-broadcast on ranks `> 0`.
  - `communication/mod_export_restart.f90:479, 483, 488`: under `-DJECCD`, `t_energies2(:,:,:) = t_energies2(:,:,1:index_now)` (and `3`, `4`) self-assigns zeroed temporaries instead of `energies2/3/4`.
  - `communication/matrix_split_bcast.f90:14, 41-42, 49, 56-58` & `matrix_split_reduce.f90:19, 101, 113-132` & `matrix/global_distributed_matrix.f90:73, 88-89, 156`: 32-bit integer overflows (`i*buff_max`, `ij_sparse_block`, `sparsepos`, `index_target`) whenever `nnz > 2^31 - 1` under `INTSIZE64`.
  - `matrix/construct_matrix_mod.f90:524-527, 540-563, 480-482, 197-206`: `if (refinement .and. .not. harmonic_matrix)` skips copying `nodes`/`aux_nodes` (SIGSEGV); `i_harm(a_mat%i_tor_min:a_mat%i_tor_max)` writes OOB on `i_harm(1:n_tor_local)` when `i_tor_min > 1`; `freeboundary` hardcodes `i_tor_min=1, i_tor_max=n_tor`.

### 1.8 Relativistic particle pushers, collisions, restarts & wall interaction (`particles/`)
- **Locations:**
  - `particles/pushers/mod_ccoll_relativistic.f90:179, 262-271, 291, 332, 339`: (1) array-shape mismatch assigning size-11/19 `Iconst_Ne/Ar` into `2:10` (size 9) / `2:18` (size 17); (2) unconditional `allocate(dat%Ii(1), dat%ai(1))` at L291 causes guaranteed double-allocation crash with impurities; (3) L179 checks `allocated(dat%Ii)` then deallocates `dat%ai`; (4) `ccoll_clog` omits `abs(...)` on `qa * EL_CHG` & `qa * qi(i)` so for electrons (`qa < 0`), `bcl < 0` and `max(bcl, bqm)` always ignores classical impact parameter.
  - `particles/mod_particle_types.f90:683-686`: `allocate(character(len=23)::particle_type_str); particle_type_str = "particle_gc_relativistic"` truncates 24-char name to 23 chars (`"particle_gc_relativisti"`), breaking 100% of relativistic GC HDF5 restarts.
  - `particles/pushers/mod_kinetic_relativistic.f90:345-350`: passes `[particle%i_elm, int(particle%p)]` (3D momentum vector!) instead of `[particle%i_elm, int(particle%q)]` (charge!) into `runge_kutta_fixed_dt`.
  - `particles/pushers/mod_gc_relativistic.f90:180, 220-223`: gyroperiod floor in `adapt_time_step_gradB_curlb_dbdt` omits `EL_CHG` (off by $1.602\times 10^{-19}$).
  - `particles/mod_particle_wall_interaction.f90:1823-1830, 1861-1863`: `q = min(abs(this%fluid_Z), 4)` treats Deuterium (`Z=-2`) as `q=2` and Tritium (`Z=-3`) as `q=3`, inflating sheath energy $3qT_e$ to $6T_e/9T_e$ and sputtering yields by orders of magnitude.
  - `particles/mod_particle_evolution.f90:112, 366, 578, 670`: impurity radiated power divided by `tstep_part_adj` at L670 (`[W]`) and divided by `sim%tstep_fluid_si` again at L112 (off by $1/\Delta t_{\text{part}} \sim 10^6\text{–}10^9\times$); `i_rng` uninitialized in non-OpenMP builds (also `mod_particle_recomb.f90:137`).
  - `particles/mod_wall_collision.f90:129, 169-186, 215, 223`: 0-indexed `particles_per_proc(0:n_mpi-1)` summed over `1:i` instead of `0:i-1` in `MPI_Gatherv` (corrupting/overflowing buffer on uneven splits) + missing deallocations causing guaranteed crash on `> 1` particle group.
  - `particles/mod_fields_linear.f90:363, 462`: `write(restart_file,'(A,A)') tmp_name, '.h5'` without `trim(tmp_name)` writes 83 chars into 80-char buffer -> guaranteed runtime crash.
  - `particles/mod_fields_hermite_birkhoff.f90:233-234, 270`: transposed `values(:,4,3)` instead of `values(:,3,4)` corrupts `P_ttime` ($\partial_t\mathbf{b}$); unguarded optional `if (i .eq. -1)` SIGSEGV.
  - `particles/mod_neutral_collision.f90:395, 721`: `Theta = PI - 2*asin(RN(4))` missing `sqrt(RN(4))` biases VHS scattering backward (+33.3% momentum-transfer cross-section error); L721 checks `abs(dp(1))` three times instead of `dp(1), dp(2), dp(3)`.
  - `particles/initialisers/mod_initialiser_functions.f90:411, 1532, 1672`: missing `**2` on `norm2(pa%v)` in kinetic energy `H`; `allocated(int_samp_to_part_param)` missing `_in` (never allocates); `vars(n_geom:n_geom+n_mhd)` off-by-one OOB slice.
  - `particles/diagnostics/mod_project_particles.f90:93-115` & `mod_uncoupled_projection.f90:246-262, 1049`: MPI rank/buffer OOB when `n_mpi` not divisible by `(n_tor+1)/2`; unprotected OpenMP data race on `integral_weights(index_rhs)`.
  - `particles/diagnostics/mod_count_particles.f90:250-255`: `n_tor*(i-1)+j+1` / `j+2` instead of `2*j` / `2*j+1` overwrites previous `_sin` VTK scalar names and leaves upper half uninitialized.

---

## Tier 2 — Core Math/Sampling/RNG Tools, MHD Physics & Jacobians (`tools/`, `models/`, `grids/`)

### 2.1 Math, Sampling, RNG & Edge-Element Tools (`tools/`)
- `tools/mod_interp_splinear.f90:180-183` (`L2D2interp_grad`, `dim=2`): adds `+ f(ix1,iy2,:)` instead of `+ f(ix2,iy1,:)`, corrupting coronal (`mod_coronal.f90:291`) and ADAS (`mod_openadas.f90:220`) density gradients (returns 0 for any `f(x)`).
- `tools/mod_sampling.f90:390-405` (`sample_discrete`): binary search never checks `split <= c(1)`, making index `1` permanently unreachable for `size(p) >= 3` (all probability mass `p(1)` silently shifted to bin `2`; makes `q=0` unreachable in `q_coronal`).
- `tools/mod_rng.f90:52, 63`: `MPI_Bcast` writes into `intent(in) :: seed` on non-root ranks.
- `tools/mod_sobseq_rng.f90:85-91, 136-145` & `tools/mod_mix_rng.f90:52-56, 61-72`: `MPI_ABORT` passed absent optional `ierr` (same bug as PCG32); `jump_ahead_sobseq_rng` advances by `delta` instead of `delta * n_streams` on strided streams; `mix_rng%init_all` overwrites `ierr` from `rng_a` with `rng_b`.
- `tools/mod_event_timestep.f90:183-196` (`fix_event_timestep`): unpack loops iterate over compressed counts and mix up `i`/`j`, hanging on `event_start(j) == 0` and overwriting `huge` one-shot entries in `event_step`.
- `tools/mod_edge_elements.f90:262, 266, 324, 345-347, 381`: `s_edge*direction` goes negative when `direction == -1` (instead of `1 - s_edge`); `phi == 0` wraps to `n_phi + 1`; multi-patch `write_vtk_projection` has shape mismatch on `scalars` and OOB segfault reading local `patch(i)%xyz(:, j)` with global `j`.
- `tools/mod_mpi_stats.f90:40-45`: `num_values` reduced only to rank 0, then divided by on all ranks (uninitialized/SIGFPE on non-root ranks).
- `tools/mod_coronal.f90:375`: checks `present(p_Ne_out)` instead of `present(z_Ne_out)`.
- `tools/mod_mpi_tools.f90:52-55`: checks `my_id == 0` *before* `MPI_Comm_rank` initializes `intent(out) :: my_id`.

### 2.2 MHD Models & Physics (`models/`)
- `models/mod_plasma_functions.f90:117, 121, 199-211, 218-230`: `resistivity` overwrites `eta_T` and `deta_dT` *before* using them in the product-rule derivatives (both `with_impurities` and `eta_coul_log_dep`), corrupting resistivity Jacobians in flagship `model600` & `model750`; `coulomb_log_ei` omits `**2` on `dTe_corr_eV_dT` in `d2lnA_dT2`.
- `models/pellet_module.f90:35, 66, 68, 83, 95, 99, 893-895`: `pellet_source2` mutates caller's `phi` in place (`if (phi > PI) phi = 2*PI - phi`), corrupting subsequent MGI/SPI sources in `model500/600/712/750`; writes module globals inside OpenMP parallel loop; SPI shard rotation matrix sign error (`- cos(spi_rotation_02)` instead of `+`).
- `models/model750/mod_elt_matrix_fft.f90:5585, 5753-5754, 5763`: VMS stabilization writes OOB to index `0` (`var_Te = 0` when `.not. with_TiTe .and. with_impurities`), overwrites `res(var_rho)` instead of `res(var_rhon)`, and uses uninitialized/stale trial derivatives `rhon_R/RR/ZZ` in test-function RHS loop.
- `models/model600/mod_boundary_matrix_open.f90:232-235, 343, 419-480`: OOB index-0 read/write (`var_rho = 0`) when built with `with_rho = .false.`.
- `models/model711/712/750/mod_boundary_matrix_open.f90`: all 12 two-temperature sheath Jacobian entries use single-fluid `gamma_sheath - 1` (`+3.5`) instead of `gamma_sheath_i - 1` (`-1.111`, opposite sign!) and `gamma_sheath_e - 1` (`+2.0`); `model712/750` neutral/impurity reflection Jacobians divide by `sqrt(BB2)**1.5` instead of `BB2**1.5`.
- `models/model600/mod_elt_matrix_fft.f90:2346, 3140-3188, 5763, 5806`: omits toroidal `Bgrad_vpar_vpar_n` from `amat_n`/`amat_kn` (leaving 95–99% of `visco_par_par` explicit for $n>0$); zeroes `dLrad_imp_bg_dT` when `with_TiTe = .true.` (`* dT0_corr_dT` where `dT0_corr_dT = 0`); double-divides `dLrad_dT` by 2 when `with_TiTe = .false.`.
- `models/mod_chi.f90:486-496, 531` & `models/model183/mod_boundary_matrix_open.f90:348-349, 469-470` & `models/model183/mod_equations.f90:290-293, 304-306, 458, 465`: `get_chi_corr_ext(0,1,1) = B_p(3)` instead of `B_p(2)` + uninitialized `B_st`; missing `1/BigR` factor in `model183` boundary operator; inverted sign on `nu_phi_source` Jacobian.
- `models/neutral_density.f90:152-156` & `models/mod_F_profile.f90:275-287`: stray `prof1 +` in all $Z$-derivatives of neutral density; in-place overwrite of `F_prof`/`dF_dpsi`/`FFprime_prof`/`dFF_dpsi` before computing $Z$-derivatives.
- `models/model501/502`: unassembled `amat_58_k`/`amat_58_n`, wrong `/BigR` instead of `/BigR**2` in non-FFT toroidal neutral diffusion, and Fortran integer division `(GAMMA*T0)**(3/2)` (`= 1`) in `model501/mod_boundary_conditions.f90:452, 639`.
- `models/model305/initial_conditions.f90:240-258` & `models/model306/initial_conditions.f90:264-282`: write boundary Mach-1 `v_par` into `n_var` (`jec`/`jec2`) instead of `var_Vpar = 7`, and divide by `T0 = 0` for `in >= 2`.
- `models/mod_injection_source.f90:243, 418` & `models/mod_neutral_source.f90:140`: `exp(-dt_open/(2*gam))` instead of `exp(-dt_open*gam/2.d0)` (dimensionally wrong, discontinuous); uninitialized `spi_vol_tmp_drift`.
- `models/domains.f90:78-86`: `UPPER_XPOINT` checks `psi_xpoint(1)`/`Z_xpoint(1)` instead of `(2)`.
- `models/mod_poloidal_currents.f90:87-88`: hardcodes harmonic `1` instead of `i_tor` in `with_TiTe` branch.
- `models/model712/initialise_parameters.f90:246`: compile error `eta_ARAZ_on == .true.` (should be `.eqv.`).
- `models/mod_impurity.f90:171-172`: `if (present(dLrad_dNe)) dLrad_dTe = ...` writes to wrong argument.

### 2.3 Grid & Boundary Utilities (`grids/`)
- `grids/grid_utils/mod_find_rz_nearby.f90:120-156`: fallback `find_RZ`/`find_RZP` on magnetic-axis/degenerate edge crossing never updates `st_new = [s_new, t_new]`, immediately clobbering `(s_new, t_new)` and deleting particles in `DEBUG` builds.
- `grids/mod_boundary.f90:451-479` (`reverse_elem`): copies reversed fields into local `reversed_elem` without copying `%element` or `%side`, then clobbers `bnd_elem = reversed_elem` with uninitialized stack memory.
- `grids/grid_utils/finish_grid.f90:145-147, 251, 268-273, 565` (and siblings `define_final_grid.f90:1190`, `grid_xpoint_wall.f90:1898`, `grid_upper_xpoint_wall.f90:1823`): passes `logical :: include_xpoint` to implicit-interface `integer :: across_xpoint`; loops `1:node_list%n_nodes` on `newnode_list` (OOB/omitted DOFs for `n_order >= 5`); wipes `5:n_degrees = 0` right after `align_2nd_derivatives`.
- `grids/grid_flux_surface.f90:127, 274-278, 583-585`: inverted signs on `DR_dtt`/`DZ_dtt`, missing product-rule term in `dpsi_dss`, OOB element writes on `i = nrnew`.
- `grids/grid_utils/reorder_and_clean_flux_surfaces.f90:723-739, 994-1010`: `clean_surfaces` compacts pieces into `1..count` without updating `n_pieces = count`.
- `grids/grid_bezier_square_polar.f90:254, 269, 310, 348, 353, 358`: negative/zero element index OOB crash whenever `nZ > nR`.
- `grids/grid_xpoint_wall.f90:368-371, 382-384`: passes `Rw` instead of `Zw` to `find_Z_surface` on horizontal wall segments + drops horizontal wall hits under roundoff.
- `grids/grid_utils/find_theta_psi.f90:155-160`: missing `(u2 - u1)` chain-rule factor in cubic Hermite interpolation (`dpsi/dv = (u2 - u1) * dpsi/du`).

---

## Tier 3 — Diagnostics, Postprocessing & Utilities (`diagnostics/`, `util/`)

- `diagnostics/mod_integrals3D.f90`: 8 shared accumulators missing from OpenMP `reduction(+:...)` (`SAW_tot`, `momentum_x`, `momentum_y`, `local_Prb_cooling`, `local_pn_e`, `local_pn_i`, `local_radiation_cooling`, `local_radiation_cooling_phi`); `Bnorm` swaps `dpsidx`/`dpsidy` and omits normalization by `sqrt(x_s^2 + y_s^2)`; `dA` hardcodes `(R_t, Z_t)` on all 4 sides; `R_c`/`Z_c` hardcodes `x(1,j,:)`.
- `diagnostics/mod_energy3D.f90:99`: passes exhausted vertex loop counter `i = 5` instead of `ife` as `i_elm` to `get_chi`.
- `diagnostics/RZ_minmax.f90:16, 26-28`: declares input angle `phi` as `intent(out)` (clobbered with sNaN under `DEBUG=1`).
- `diagnostics/hdf5_io_module.f90:308` (and `util/data_extractor/hdf5_io_module.f90:308`): calls `MPI_Abort(mpi_comm_in, -1, ierr)` without checking `present(mpi_comm_in)` / `present(ierr)`.
- `diagnostics/new_diag/mod_expression.f90:788-797, 1297-1302, 1336-1337, 1494-1497`: `HZ_pp(1)` uninitialized (SIGFPE under `DEBUG=1`); `B_R`/`B_Z` omit `BR*`/`BZ*`/`Btor*` and read `Btot` before computed in `fullmhd`; `Mach_pol = Vtheta/Vsound` runs 1 line before `Vtheta` is computed (always `0.0`).
- `diagnostics/new_diag/mod_straight_field_line.f90:431-476`: `rn, zn` never updated to `rp, zp` inside `FL_SMALLSTEPS`.
- `diagnostics/new_diag/mod_four_filter.f90:319-332`: all 3 `mabs_start`/`mabs_end` branches pass wrong endpoints.
- `diagnostics/new_diag/mod_position.f90:327-336, 371-374`: reads uninitialized `pos(nTht,i)` on `j=1`; omits `nTht` in recursive call; uses `.and.` instead of `.or.` for `[0, 1]` check.
- `diagnostics/jorek2vtk.f90:532-540, 707, 1300, 1483, 1492, 1684` & `jorek2vtk_3d.f90:129, 224, 232`: uninitialized `i` in `HZ_pp(i+1,1)` + OOB `mode(2*i_tor)`; stale `BigR**2` in Ohmic heating; uninitialized `HZ_p` in `jorek2vtk_3d`.
- `diagnostics/postproc/exec_commands.f90:1926-1930`: uninitialized `Z_av` (instead of `zz`) and `phi_av = -atan2(yy,xx)/atoms_left`.
- `diagnostics/jorek2_SOLcurrent.f90:271-276`: `cycle` instead of `exit` on max steps -> infinite loop.
- `util/data_extractor/fortran_process_jorek.f90:2030-2045`: `variable_names(1) = ''` in `do i=1,20` loop + `variable_names(3) = 'T'` overwriting `'rho'`.

---

## Publication Impact Assessment (Forensic Timeline & Reachability Analysis)

> **Methodology & Scientific Caveat:** A bug in a codebase does **not** automatically invalidate a paper that cites JOREK. Below, every high-severity bug is cross-checked against (1) its exact `git blame` / `git log -S` introduction date, (2) whether its code path is actually reachable and active in production runs, and (3) whether it alters **converged physical quantities** vs. only **diagnostics**, **Newton Jacobians**, or **loud crashes**. Whether any specific publication below was materially affected depends on the exact namelist options, compiler flags, and commit hash used in that study.

---

### Category A — Bugs Capable of Silently Altering Converged Physics Results

#### A1. PCG32 MPI Superblock `jump_ahead` Overlap (`tools/mod_pcg32.f90`, `mod_pcg32_rng.f90`, PR #90) + `find_theta_psi` Missing `(u2 - u1)`
- **Introduced:** `2018-04-17` ([`11f59184c`](https://github.com/iterorganization/JOREK/commit/11f59184c0bfa4250548b8e43947c4490cc78e07)); `tae_loop.f90` using `pcg32_rng()` merged `2020-10-08` ([`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6)); `pcg32_rng()` currently hardcoded for `'maxwell'` and `'experimental'` in `particles/initialisers/mod_particle_group_init.f90:132,149`; `find_theta_psi` bug introduced `2016-12-15` ([`6ba660980`](https://github.com/iterorganization/JOREK/commit/6ba6609804eb02c92b446290bf8edf04d3729b05)).
- **Physical effect:** In multi-MPI kinetic/hybrid particle initialization with `pcg32_rng()`, ranks share ~78%+ exact duplicate scalar draws (~48.6% bit-for-bit duplicate 8D particle-trial vectors on 4 ranks), collapsing effective Monte Carlo marker statistics across MPI ranks (higher statistical noise / duplicated initial phase-space markers; linear growth rates may still agree if per-rank marker count was sufficiently large).
- **Potentially affected publications (`2020–2026`, multi-MPI hybrid kinetic-MHD / EP runs using `pcg32_rng()`):**
  - T. J. Bogaarts et al., *"Development and application of a hybrid MHD-kinetic model in JOREK"*, *Phys. Plasmas* **29** (2022) — ITPA TAE hybrid kinetic-MHD benchmarks (`particles/examples/tae_loop.f90_dep` and `tae_phase_space_project.f90_dep` directly call `initialise_particles_maxwell*` with `pcg32_rng()`).
  - Subsequent multi-MPI energetic-particle / experimental-distribution JOREK studies (`2022–2026`, including overview results in M. Hoelzl et al., *Nucl. Fusion* **64**, 112016 (2024) and *Nucl. Fusion* (2026)).
  - *Not affected:* Studies initialized with `sobseq_rng()` (e.g., D. C. van Vugt et al., *Phys. Plasmas* **26** (2019), `W_example.f90_dep`) or time-evolution RNGs via `setup_shared_rngs`.

#### A2. ASDEX Upgrade DMV MGI Time-Evolution Formula `exp(-dt_open/(2*gam))` (`models/mod_injection_source.f90:243`, `models/mod_neutral_source.f90:140`)
- **Introduced:** `2015-03-18` ([`08043628c`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd)) and propagated into `model500`, `model501`, `model502`, `model401`, `model600`, `model712`, `model750`.
- **Trigger condition:** Only active when `ASDEX_MGI = .true.` (does **not** affect `JET_MGI` or constant-rate `ns_amplitude`).
- **Physical effect:** At `t = dt_open` (`1.0 ms` in `mod_injection_source.f90`, `1.5 ms` in `mod_neutral_source.f90`), replacing `exp(-dt_open * gam / 2)` with `exp(-dt_open / (2 * gam))` causes an unphysical upward discontinuity of **+20% to +83%** in gas injection rate and violates DMV reservoir particle conservation by the same factor.
- **Potentially affected publications (`2015–2026`, ASDEX Upgrade MGI studies using `ASDEX_MGI = .true.`):**
  - ASDEX Upgrade MGI modeling results in A. Fil's PhD thesis (2015), E. Nardon et al., *"Progress in understanding disruptions triggered by massive gas injection via 3D non-linear MHD modelling with JOREK"*, *Plasma Phys. Control. Fusion* **59** (2017), and AUG MGI sections of M. Hoelzl et al., *Nucl. Fusion* **61**, 065001 (2021) & *Nucl. Fusion* **64**, 112016 (2024) — **if** they used the `ASDEX_MGI = .true.` valve profile rather than prescribed `ns_amplitude`.
  - *Not affected:* JET MGI studies (e.g., A. Fil et al., *Phys. Plasmas* **22** (2015)) using `JET_MGI`.

#### A3. Shattered Pellet Injection (SPI) Velocity Rotation Sign Error (`models/pellet_module.f90:893-895`) & `pellet_source2` Mutating `phi` (`L68, 83`)
- **Introduced:** `2019-08-24` ([`fad2d5949`](https://github.com/iterorganization/JOREK/commit/fad2d5949292807556b73b53754d17a7f97cece5)) for SPI rotation; `2020-04-09` ([`0a65531be`](https://github.com/iterorganization/JOREK/commit/0a65531be458b097af976b7ca0c248a3660144f3)) for `pellet_source2`.
- **Trigger condition:**
  - `spi_Vel_RxZ_tmp` (`- cos(spi_rotation_02)` instead of `+`): **unaffected** for purely radial SPI (`spi_Vel_RxZref == 0`, where `cos(spi_rotation_02) = 0`), but **flips the sign of toroidal shard velocity** and breaks velocity-magnitude conservation whenever an injector has a non-zero toroidal inclination (`spi_Vel_RxZref /= 0`).
  - `pellet_source2` mutating `phi`: **only** triggered when `use_pellet = .true.` is combined with MGI/SPI in the same run (`model500/600/712/750`), mirroring $\phi \in (\pi, 2\pi)$ to $2\pi - \phi$.
- **Potentially affected publications (`2019–2026`, ONLY if toroidally inclined SPI `spi_Vel_RxZref /= 0` or combined pellet+MGI/SPI was used):**
  - M. Hoelzl et al., *"First predictive simulations for deuterium shattered pellet injection in ASDEX Upgrade"*, *Phys. Plasmas* **27**, 022510 (2020).
  - D. Hu et al., *"Radiation asymmetry and MHD destabilization during the thermal quench after impurity shattered pellet injection"*, *Nucl. Fusion* **61** (2021).
  - Subsequent AUG / JET / ITER / KSTAR SPI studies (`2021–2026`, D. Hu, M. Kong, S.-J. Lee, E. Nardon, M. Hoelzl et al.) and SPI sections of M. Hoelzl et al., *Nucl. Fusion* **64**, 112016 (2024) — wherever angled toroidal SPI injection was configured.

#### A4. Kinetic Neutral VHS Collisions (+33.3% Momentum Transfer), Fluid D/T Sputtering ($q=2,3$), Kinetic Impurity `imp_P_rad`, & `sample_discrete` Bin-1 Bug
- **Introduced:**
  - `particles/mod_neutral_collision.f90:395` (`Theta = PI - 2*asin(RN(4))` missing `sqrt`): `2025-05-27` ([`24e5d8aef`](https://github.com/iterorganization/JOREK/commit/24e5d8aef12d31b03191cf9deda1a802c95d577f)).
  - `particles/mod_particle_wall_interaction.f90:1825` (`q = min(abs(this%fluid_Z), 4)` turning D `Z=-2` into $q=2$ and T `Z=-3` into $q=3$): `2025-02-25` ([`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3)).
  - `particles/mod_particle_evolution.f90:112,670` (`imp_P_rad` divided by timestep twice, off by $1/\Delta t_{\text{part}}$): `2025-03-07` ([`521ee734a`](https://github.com/iterorganization/JOREK/commit/521ee734aee5bed6c1a20051c589266800b9a452)).
  - `tools/mod_sampling.f90:390-405` (`sample_discrete` bin 1 unreachable, breaking `q_coronal` for $q=0$): `2020-10-08` ([`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6)).
- **Physical effect:** +33.3% bias in neutral-neutral momentum-transfer cross section (and -20% in viscosity cross section); orders-of-magnitude overestimate of near-threshold D/T-on-W sputtering yields and +60–120% overestimate of diagnostic incident wall heat flux; $10^6\text{–}10^9\times$ error in `ics` projected impurity radiation diagnostic; inability to sample neutral/lowest charge state $q=0$ in `q_coronal`.
- **Potentially affected publications:**
  - **2025–2026 studies & preprints (NOT older 2019–2024 papers like van Vugt 2019 or Korving 2023/2024!):**
    - D. Maris et al. (2026), *"JOREK transient detachment simulations with kinetic neutral collisions: initial results for ASDEX Upgrade"* (directly uses VHS neutral-neutral collisions).
    - M. Hoelzl et al. (2026), *"Advances in 3D transient plasma dynamics and control through MHD and hybrid fluid-kinetic simulations with JOREK"*, *Nucl. Fusion* (2026) (co-authored by D. Maris, S. Korving, G. Su — covers kinetic neutral collisions, fluid sputtering, and kinetic impurity coupling).
    - Y.-C. Liang et al. (2026), *"JOREK simulations of the X-point radiator formation and its movement in ASDEX Upgrade"*, *Phys. Plasmas* (2026) (if kinetic neutral collisions or `ics` were enabled).
    - Any `2020–2026` kinetic impurity simulation initializing charge states via `q_coronal` (`sample_discrete`).

#### A5. Stellarator JOREK3D Open-Boundary `zj` BC, Particle-Tracing Coordinate Derivatives, & `energy3d` Mode Energies
- **Introduced:**
  - `models/model183/mod_boundary_matrix_open.f90:348-349` (missing `/BigR`): `2021-09-22` ([`15a2469ea`](https://github.com/iterorganization/JOREK/commit/15a2469ea54be3387c2b5281a27e4c143bfae52f)).
  - `diagnostics/mod_energy3D.f90:99` (`get_chi(..., i=5)`): `2021-07-01` ([`f8249b389`](https://github.com/iterorganization/JOREK/commit/f8249b38915019d415149efcd6ef938647f84d01)).
  - `elements/mod_interp.f90:554,570,644-645` (`dHZ_coord` inverted sign, `R_tphi`/`Z_tphi` using `H_s`): `2024-09-28` / `2024-10-09` ([`bbcfb5617`](https://github.com/iterorganization/JOREK/commit/bbcfb56176152adc7d2b0732f2d419b54d3d76bb), [`e3dae8e85`](https://github.com/iterorganization/JOREK/commit/e3dae8e85c1b9e76b409987bdecdcb80b34fc110)).
  - `models/mod_chi.f90:531` (`get_chi_corr_ext(0,1,1) = B_p(3)`): `2026-05-07` ([`192b82eec`](https://github.com/iterorganization/JOREK/commit/192b82eec26a7ef423d2acbc4b46f4496387ce8d)).
- **Potentially affected publications:**
  - R. Ramasamy et al., *"Nonlinear MHD modeling of soft $\beta$ limits in W7-AS"*, *Nucl. Fusion* **64**, 086030 (2024) and R. Ramasamy et al., *"A comparison of low-n Mercier unstable Wendelstein stellarators and quasi-interchange modes in tokamaks"*, *J. Plasma Phys.* **91**, E119 (2025) — **specifically** `energy3d` (`W_mag`/`W_kin`) mode-family diagnostics **if** compiled without `USE_DOMM` (i.e., using GVEC `get_chi_corr`), and any post-Oct-2024 stellarator particle tracing using `interp_PRZP_1`/`2`.
  - Any open-boundary (`bc_natural_open = .true.`) stellarator divertor simulation using `model183` (`2022–2026`).
  - *Not affected:* Fixed-boundary Dirichlet Dommaschk-potential (`USE_DOMM`) benchmarks such as W7-A in N. Nikulsin et al., *Phys. Plasmas* **29**, 063901 (2022).

#### A6. Free-Boundary Active PF Coil Clamping (`vacuum/vacuum_response.f90:2492-2497`) & Vacuum Field Postprocessing (`vacuum/mod_vacuum_fields.f90:706-707`)
- **Introduced:** `2020-11-18` ([`9059e01c8`](https://github.com/iterorganization/JOREK/commit/9059e01c87d8287f3ab78ad3ac34245e199ad896)) for coil clamping; `2024-08-14` ([`990f95de0`](https://github.com/iterorganization/JOREK/commit/990f95de02b504b9a883b430d80e01b342a3d4a0)) for `vacuum_plasma_fields`.
- **Potentially affected publications:** Free-boundary active vertical-position control / VDE mitigation studies (e.g., M. Hoelzl et al., *Nucl. Fusion* **61**, 065001 (2021); N. Schwarz et al., *Nucl. Fusion* **63**, 126016 (2023); F. J. Artola et al., *Plasma Phys. Control. Fusion* **66**, 055015 (2024)) **only if** active coil current limits `I_coils_max` were actually hit during a run (otherwise the branch never executes), plus any post-Aug-2024 vacuum-region synthetic magnetic diagnostics computed via `vacuum_plasma_fields`.

#### A7. Hermite–Birkhoff Field Time-Derivative Bug (`particles/mod_fields_hermite_birkhoff.f90:234`) & Relativistic GC Gyroperiod Floor (`mod_gc_relativistic.f90:220`)
- **Introduced:** `2020-02-21` ([`582c11a72`](https://github.com/iterorganization/JOREK/commit/582c11a726a7de2df010fe0022609a0ccb3e24d2)) for gyroperiod floor; `mod_fields_hermite_birkhoff.f90` for `P_ttime`.
- **Potentially affected publications:** Relativistic guiding-center runaway-electron studies (`2020–2026`, e.g., K. Särkimäki et al., *Nucl. Fusion* **62** (2022) and follow-up RE studies) **only if** Hermite–Birkhoff time interpolation (`P_ttime` → $\partial_t\mathbf{b}$) was enabled rather than linear field interpolation. *(Note: `mod_ccoll_relativistic.f90` is only invoked by `test_bump.f90` and `ccoll_generate_L0L1.f90`, not production RE pushers; C. Sommariva et al., *Nucl. Fusion* **58** (2018) used the volume-preserving full-orbit pusher, not `runge_kutta_fixed_dt`.)*

---

### Category B — Published Diagnostic Plots / Derived Quantities Potentially Affected (Underlying MHD State Unaffected)

- **Curvature / interchange drive (`curvat_*`, `gradPdotCurv`) & `Mach_pol` in `new_diag` (`diagnostics/new_diag/mod_expression.f90:1297,1336,1494`, introduced `2020-09-15` / `2014-02-17`):** Affects any `2020–2026` publication plotting magnetic field curvature or `gradPdotCurv` via `jorek2_postproc` / `new_diag` (e.g., ELM / ballooning / interchange drive analyses such as A. Cathey et al., *Nucl. Fusion* **60**, 124007 (2020) and follow-up ELM/interchange studies), and makes `'Mach_pol'` identically zero everywhere since 2014.
- **3D integral diagnostics (`diagnostics/mod_integrals3D.f90:1981` [2019-05-09] & 8 missing OpenMP reductions):** Affects `int_B_norm` (swapped/unnormalized `Bnorm`) and OpenMP-parallel values of `SAW_tot`, `momentum_x/y`, and radiative cooling (`2019–2026`).
- **Upper-single-null domain integrals (`models/domains.f90:78-86`, introduced `2011-11-23`):** Affects core vs. SOL vs. private-flux integral separation in any `UPPER_XPOINT` study using `integrals.f90` / `integrals_3D.f90`.
- **VTK Ohmic heating (`diagnostics/jorek2vtk.f90:1492,1684`):** Divides neutral/impurity Ohmic heating VTK fields by stale `BigR**2` of the last grid node.

---

### Category C — Severe Bugs That Do NOT Invalidate Converged Published Physics

- **Jacobian-only bugs** (`models/mod_plasma_functions.f90` `resistivity`/`coulomb_log_ei`, `models/model711/712/750/mod_boundary_matrix_open.f90` 2T sheath Jacobian, `models/model600/mod_elt_matrix_fft.f90` `visco_par_par` & `dLrad_imp_bg_dT`, `tools/mod_interp_splinear.f90` `L2D2interp_grad` in Jacobians, and `solvers/mod_preconditioner.f90` `pc%row_factor`): degrade linear/Newton convergence or cause step rejections, but do **not** bias a converged nonlinear solution once Newton converges to tolerance. (Similarly, PR #87 in `mod_runge_kutta.f90` caused massive over-stepping, not wrong converged trajectories.)
- **Loud crashes / masked or unwired bugs:** Ideal-wall `vacuum_response.f90` SIGSEGV, `particle_gc_relativistic` `len=23` restart abort, `mod_fields_linear.f90` 83-char overflow, `broadcast_num_profiles.f90` `num_rhon` crash, `mod_ccoll_relativistic.f90` (unwired from main pushers), `ddHZ` in `mod_interp.f90:222` (`P_phiphi` currently discarded by `mod_fields_linear.f90`), and `vacuum_response.f90` `matrix_multiplication` (masked in existing callers because `mat1%dim(1) == mat2%dim(2) == n_dof_starwall`).
