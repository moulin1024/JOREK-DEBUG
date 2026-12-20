# PART-020: Field-Line Tracer Uninitialized `B` & Wrong Stellarator $\phi$, Phase-Space `real*4` Stride OOB, Kinetic-Energy Unit/OOB Bugs, & Particle Diagnostic Defects

| Field | Value |
|---|---|
| **Bug ID** | `PART-020` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-19)*. No item touches `kinetic_main`, `model183` runs or the particle→fluid coupling. The item that sets the grade: the field-line tracer normalises an unset `B` when it leaves the grid and uses a wrong φ in stellarator builds, but it is reached only from the standalone `poincare` postprocessor (`diagnostics/poincare.f90` L197) and two examples (`particle_tracer.f90` imports the module without calling it). The kinetic-energy printout is example-only, and the phase-space, `proj_mu`/`proj_min_rad` and `count_particles` items have no compiled callers. |
| **Category** | Particle Pushers & Diagnostics (`particles/pushers/mod_fieldline_euler.f90`, `particles/diagnostics/mod_phase_space_project.f90`, `mod_diag_print_kinetic_energy.f90`, `mod_rhs_projections.f90`, `mod_count_particles.f90`) |
| **Affected File(s)** | [particles/pushers/mod_fieldline_euler.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_fieldline_euler.f90#L113-L131), [L153-L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/pushers/mod_fieldline_euler.f90#L153-L168); [particles/diagnostics/mod_phase_space_project.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_phase_space_project.f90#L280-L300), [L363-L368](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_phase_space_project.f90#L363-L368), [L546](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_phase_space_project.f90#L546); [particles/diagnostics/mod_diag_print_kinetic_energy.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_diag_print_kinetic_energy.f90#L28-L58), [L115](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_diag_print_kinetic_energy.f90#L115); [particles/diagnostics/mod_rhs_projections.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_rhs_projections.f90#L69), [L112](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_rhs_projections.f90#L112); [particles/diagnostics/mod_count_particles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_count_particles.f90#L111-L154), [L251-L254](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_count_particles.f90#L251-L254), [L305-L308](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_count_particles.f90#L305-L308) |
| **Affected Models** | No production path. The field-line tracer serves the `poincare` postprocessor and the `phi_zero`/`phi_zero_write` examples; `mod_diag_print_kinetic_energy` serves `particles/examples/ex3`–`ex9` and `test_convert_particles`; `mod_phase_space_project` is used only by the unbuilt `tae_phase_space_project.f90_dep`; `proj_mu`/`proj_min_rad` and `count_particles` have no callers (the `kinetic_main` feedback uses `mod_projection_functions`). No regression test builds any of them. |
| **Trigger Conditions** | **Bug 1:** the field-line Cash–Karp tracer (`poincare` postprocessor, examples) exits the FEM mesh (`i_elm_new <= 0`) or traces inside `STELLARATOR_MODEL`. **Bug 2:** Phase-space grid with total cells $> 2^{24}$ (e.g., the module's own `[90, 95, 50, 75]` $= 3.2\times 10^7$ grid), mismatched projection/grid groups, or lost particle (`i_elm <= 0`). **Bug 3:** Printing kinetic energy for `particle_kinetic_leapfrog`, `particle_gc_relativistic` with lost particle, or multi-group mixed particle types. **Bug 4:** `proj_mu` on group $\ge 2$ or `proj_min_rad` with $Z_{\text{axis}} \ne 0$. **Bug 5:** Calling `count_particles` / `write_particle_counts_to_vtk` |
| **Git Provenance** | **Field-line tracer:** unset `B` from [`3a31259b0`](https://github.com/iterorganization/JOREK/commit/3a31259b03bf6d9c18103b9c9e915cbc3253b015) (2021-08-04, `mod_fieldline_runge_kutta.f90`), moved here by [`8c17cbdfc`](https://github.com/iterorganization/JOREK/commit/8c17cbdfcf6bce0ca3f6b621a454cae2d581029f) (2022-01-31), with the `ifail = 0`-without-return form from [`d9feea2f5`](https://github.com/iterorganization/JOREK/commit/d9feea2f5891509496fb87befa767839e3b6af78) (2022-11-28); stellarator φ from [`b6c979db8`](https://github.com/iterorganization/JOREK/commit/b6c979db8c377d915bf8e1979203f8aff973b80c) (2024-10-06; before it, stellarator builds stopped here). **Phase space:** `real*4` stride [`b0771b29c`](https://github.com/iterorganization/JOREK/commit/b0771b29cbdfde037da3d6896cfe7d4c32835cb9) (2022-01-07); dead group check and dropped `i_elm` guard [`a9b017795`](https://github.com/iterorganization/JOREK/commit/a9b017795a7eacf099ad4f54116e09a9becbd218) (2022-03-29). **Kinetic energy:** $v^2$ [`fed16cef2`](https://github.com/iterorganization/JOREK/commit/fed16cef214090bca5f32bc4e210ba282d22665e) (2016-09-22); unguarded GC call [`028becd6b`](https://github.com/iterorganization/JOREK/commit/028becd6bd023c664fd3cc2d929c8f05bc0eb435) (2020-02-10). **`proj_mu`/`proj_min_rad`:** [`b0771b29c`](https://github.com/iterorganization/JOREK/commit/b0771b29cbdfde037da3d6896cfe7d4c32835cb9), moved by [`996d2197b`](https://github.com/iterorganization/JOREK/commit/996d2197bed1885ddb38c88c21a4e1b078591999) (2025-06-11). **`count_particles`:** [`127174e9c`](https://github.com/iterorganization/JOREK/commit/127174e9c9dba192bc702e4cb28091df45c29c67) (2017-04-10); the $N\times N$ allocation [`a3dbe5d48`](https://github.com/iterorganization/JOREK/commit/a3dbe5d48729011c0d4969a293683b83a79e1b7c) (2018-05-31). The record previously cited only the baseline `963d5790a`. |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `mod_fieldline_euler.f90`: Uninitialized `B` on Domain Exit & Wrong Stellarator $\phi$ (`L113-L131, L153-L168`)
1. **Fall-through onto uninitialized `B` (`L119-L130`)**: When a field line exits the mesh (`i_elm_new <= 0`), `compute_field_line_rhs` sets `ifail = 0` without returning or zeroing `derivatives`, and immediately executes `B = B / norm2(B)` on **uninitialized stack variable `B(3)`** (`0/0 = NaN` or stale stack garbage). The integrator is the 6-stage Cash–Karp scheme, and its loop exits at the failing stage (`tools/mod_runge_kutta.f90` L437), so the garbage derivative only spoils the last step before exit (`L153-L155`). Furthermore, `field_line_runge_kutta_fixed_dt_push_jorek` ignores `ifail` from `runge_kutta_fixed_dt` and immediately passes the potentially `NaN` `solution_new` into `find_rz_nearby` (`L158-L162`). The callers are the `poincare` postprocessor (which checks `i_elm > 0`, L194, L334) and two examples, so the effect is a silently truncated or corrupted last point of a traced field line.
2. **Wrong toroidal angle in `STELLARATOR_MODEL` (`L116`)**: `compute_field_line_rhs` passes `solution_old(3)` instead of the current RK stage angle `solution(3)` as the final `phi` argument to `find_RZ_nearby`. In non-axisymmetric stellarator geometry, intermediate stages 2–6 of the Cash–Karp scheme look up the element in the wrong toroidal cross-section $\phi_n$ instead of $\phi_n + c_i \Delta t \, B_\phi/R$. This only affects accuracy in tools; whether `poincare` (which starts from the axisymmetric `find_RZ`, L256) works with `model183` was not verified.

### 1.2 `mod_phase_space_project.f90`: `real*4` Stride Rounding OOB Above $2^{24}$, Copy-Paste Group Check, & Missing `i_elm <= 0` Guard (`L280-L300, L363-L368, L546`)
*(Cross-reference: `PART-013` already noted the rank-7 `RESHAPE` issue in `output_phase_project`; the three distinct runtime bugs below were uncovered in Round 10.)*
1. **Single-precision `real()` OOB index overflow (`L546`)**: `calc_reverse_index_phase_proj` computes integer division via **32-bit `real`**:
   ```fortran
   tmp = floor(real(index_tmp) / real(this%mult_index(it)))
   ```
   Because IEEE-754 binary32 has only 24 significand bits ($2^{24} = 16{,}777{,}216$), exact integers near the upper boundary round **upward**! On the module's own documented 4D grid `[90, 95, 50, 75]` (`32,062,500` cells, `mult_index(1) = 95*50*75 = 356,250`), for the final cell `index_values = 32,062,500` (`index_tmp = 32,062,499`):
   $$\text{fl}_{32}(32{,}062{,}499) = 32{,}062{,}500.0 \implies \lfloor 32{,}062{,}500.0 / 356{,}250.0 \rfloor = 90 \implies \text{index\_arr}(1) = 91 > 90\text{ (OOB!)}$$
   **Correction (2026-12-19):** 22 of the 32,062,500 cells get dimension-1 index +1; the last cell reads `grids(91)`, which is still inside the 310-element array (dimension 2's first point), so the result is a wrong `mgrid_1` coordinate in optional output (`output_grids`, L382), not a memory out-of-bounds access. The module has no compiled callers (only the unbuilt `particles/examples/tae_phase_space_project.f90_dep`).
   Exact integer division `index_tmp / this%mult_index(it)` completely eliminates this bug.
2. **Copy-pasted group mismatch check (`L280-L285`)**: Sets both `i_group_proj = this%f_proj%group` and `i_group_grids = this%f_proj%group` (instead of `this%f_grids%group`), making the subsequent `if (i_group_proj .ne. i_group_grids)` abort check unconditionally dead!
3. **Missing `i_elm <= 0` guard (`L296-L300`)**: Iterates over all `sim%groups(i_group_proj)%particles(i)` without checking `particles(i)%i_elm <= 0`, *(Correction: `project_phase_space` never calls `calc_EBpsiU` itself, so whether this crashes depends on the user-supplied projection functions; latent.)*

### 1.3 `mod_diag_print_kinetic_energy.f90`: Lost-Particle OOB Crash, $v^2$-Instead-of-eV Units, & Early `return` / Uninitialized MPI Print (`L28-L58, L115`)
1. **Lost-particle OOB crash (`L115`)**: `gc_relativistic_kinetic_energy` calls `fields%calc_EBpsiU(time, particle%i_elm, ...)` without guarding `particle%i_elm <= 0` (and `mod_fields.f90` L90 has no guard either). *(The whole module is example-only: its callers are `particles/examples/ex3`–`ex9` and `test_convert_particles`.)*
2. **Wrong units & missing $\frac{1}{2}m/e$ (`L54-L58`)**: While `particle_relativistic_kinetic_energy` and `gc_relativistic_kinetic_energy` return kinetic energy in **eV**, `boris_kinetic_energy` returns raw $v^2 = \mathbf{v}\cdot\mathbf{v}$ [$\text{m}^2/\text{s}^2$] — missing the factor $\frac{1}{2} m \, \text{ATOMIC\_MASS\_UNIT} / \text{EL\_CHG}$ (for deuterium, off by a factor of $1.044\times 10^{-8}$ and wrong dimension!).
3. **Early `return` & non-root uninitialized print (`L36-L42`)**: `class default` executes `return` instead of `cycle` (aborting diagnostics for all subsequent particle groups), and `L41` prints `mpi_stats_list(tmp)` on **all** MPI ranks even though `mpi_stats_list` populates its result via `MPI_Reduce(..., root=0)` only on rank 0.

### 1.4 `mod_rhs_projections.f90`: Hardcoded `groups(1)%mass` & Missing `- ES%Z_axis` (`L69, L112`)
*(Latent: neither function has a caller anywhere in the tree. The `kinetic_main` feedback uses `mod_projection_functions`; `mod_rhs_projections` only supplies the `proj_f` wrapper to `mod_project_particles.f90` L59.)*
- `proj_mu` (`L112`): hardcodes `mass = sim%groups(1)%mass` instead of `sim%groups(group)%mass`, producing wrong magnetic moment $\mu \propto m v_\perp^2 / (2B)$ for every species with `group >= 2` (e.g., tungsten/argon impurities alongside deuterium).
- `proj_min_rad` (`L69`): computes `sqrt((p%x(1) - ES%R_axis)**2 + p%x(2)**2)` instead of `sqrt((p%x(1) - ES%R_axis)**2 + (p%x(2) - ES%Z_axis)**2)`, miscomputing minor radius $r$ on any vertically shifted tokamak equilibrium ($Z_{\text{axis}} \ne 0$).

### 1.5 Latent Library `mod_count_particles.f90`: Quadratic OOM, Unzeroed `intent(out)`, Dropped $n=1$ Mode, `ceiling(0)=0` OOB, & 16× Area Error (`L111-L154, L251-L254, L305-L308`)
*(Currently 0 external callers in `963d5790a`, compiled into particle diagnostics library.)*
1. **Quadratic $(N \times N)$ OOM + non-conforming array overwrite (`L147-L151`)**: `allocate(sum_counts(size(counts,1), size(counts,1)), mold=counts)` uses `size(counts,1)` twice instead of `size(counts,2)`! For $N = 10{,}000 \times 4^2 = 1.6\times 10^5$ sub-elements, this attempts a **`102.4 GB`** allocation and then assigns an $(N\times N)$ array to `(N, n_tor)` (`L151`).
2. **Unzeroed `intent(out) :: counts` (`L111, L143`)**: Accumulates `counts(i, i_tor) = counts(i, i_tor) + ...` without initializing `counts = 0.0`. *(Moot: the only caller zeroes `counts` first, L76.)*
3. **Dropped fundamental $n=1$ harmonic (`L133`)**: `if (mode(i_tor) .gt. 1)` excludes `mode = 1` (`n = 1`), treating $n=1$ as axisymmetric $n=0$ (`1/(2*pi)`) instead of `cos(phi)/pi` and `sin(phi)/pi` (only when `n_period = 1`; `det_modes.f90` L13).
4. **`ceiling(0.0) = 0` OOB (`L130-L132`)**: Any particle with `st(1) == 0` or `st(2) == 0` yields `i_s = 0` or `i_t = 0` $\implies$ out-of-bounds `counts(i, i_tor)` (`i <= 0` for `i_elm = 1`).
5. **16× density underestimate & `scalar_names` overwrite (`L251-L254, L305-L308`)**: Divides sub-element counts by the **full element** area instead of `area / nsub**2` (factor `nsub**2 = 16` too small for `nsub = 4`), and overwrites `scalar_names` indices for `n_tor >= 5`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_020`).

---

## 3. Patch Proposals

```diff
--- a/particles/pushers/mod_fieldline_euler.f90
+++ b/particles/pushers/mod_fieldline_euler.f90
@@ -113,18 +113,20 @@
   call find_RZ_nearby(fields%node_list,fields%element_list,solution_old(1), &
        solution_old(2),real_parameters(1),real_parameters(2),                  &
        int_parameters(1),solution(1),solution(2),st_new(1),                    &
-       st_new(2),i_elm_new,ifail,solution_old(3))
+       st_new(2),i_elm_new,ifail,solution(3))
 
   !> compute required fields
   if(i_elm_new .gt. 0) then
      ifail = 1
      call fields%calc_EBpsiU(t, i_elm_new, st_new, solution(3), E, B, psi, U)
   else
      ifail = 0
+     derivatives = 0.d0
+     return
   end if
@@ -156,6 +158,10 @@
        [particle%i_elm],[particle%st(1),particle%st(2)], solution_new, ifail)
+  if (ifail == 0) then
+    particle%i_elm = 0
+    return
+  end if
```

```diff
--- a/particles/diagnostics/mod_phase_space_project.f90
+++ b/particles/diagnostics/mod_phase_space_project.f90
@@ -280,7 +280,7 @@
   i_group_proj  = this%f_proj%group
-  i_group_grids = this%f_proj%group
+  i_group_grids = this%f_grids%group
@@ -296,6 +296,7 @@
     do i=1,size(sim%groups(i_group_proj)%particles,1)
+      if (sim%groups(i_group_proj)%particles(i)%i_elm .le. 0) cycle
       proj_value = this%f_proj%f(sim,i_group_proj,sim%groups(i_group_proj)%particles(i))
@@ -544,7 +545,7 @@
   index_tmp=index_values-1
   do it=1,this%ndim
-    tmp = floor(real(index_tmp)/real(this%mult_index(it)))
+    tmp = index_tmp / this%mult_index(it)
     tmp2 = modulo(index_tmp, this%mult_index(it))
```

```diff
--- a/particles/diagnostics/mod_diag_print_kinetic_energy.f90
+++ b/particles/diagnostics/mod_diag_print_kinetic_energy.f90
@@ -30,17 +30,18 @@
     type is (particle_kinetic_leapfrog)
-      tmp = boris_kinetic_energy(p)
+      tmp = boris_kinetic_energy(p, sim%groups(i)%mass)
     ...
     class default
       write(*,*) "do_print_kinetic_energy not implemented for this particle type"
-      return
+      cycle
     end select
 
-    write(*,"(f14.7,A,i3,A,5g14.7)") sim%time, "Group", i, " kinetic energy min/mean/max/stddev/sum ", mpi_stats_list(tmp)
+    stats = mpi_stats_list(tmp)
+    if (sim%my_id == 0) write(*,"(f14.7,A,i3,A,5g14.7)") sim%time, "Group", i, " kinetic energy min/mean/max/stddev/sum ", stats
@@ -54,5 +55,6 @@
-impure elemental function boris_kinetic_energy(particle) result(energy)
+impure elemental function boris_kinetic_energy(particle, mass) result(energy)
+  use constants, only: ATOMIC_MASS_UNIT, EL_CHG
   class(particle_kinetic_leapfrog), intent(in) :: particle
-  real*8 :: energy
-  energy = dot_product(particle%v, particle%v)
+  real(kind=8), intent(in) :: mass
+  real*8 :: energy
+  energy = 0.5d0 * mass * ATOMIC_MASS_UNIT * dot_product(particle%v, particle%v) / EL_CHG
@@ -114,6 +116,7 @@
+  if (particle%i_elm .le. 0) then; energy = 0.d0; return; end if
   call fields%calc_EBpsiU(time, particle%i_elm, particle%st, particle%x(3), E, B, psi, U)
```

```diff
--- a/particles/diagnostics/mod_rhs_projections.f90
+++ b/particles/diagnostics/mod_rhs_projections.f90
@@ -69 +69 @@
-        proj_min_rad = sqrt((p%x(1)-ES%R_axis)**2+p%x(2)**2) !Small r 
+        proj_min_rad = sqrt((p%x(1)-ES%R_axis)**2 + (p%x(2)-ES%Z_axis)**2) !Small r
@@ -112 +112 @@
-    mass=sim%groups(1)%mass
+    mass=sim%groups(group)%mass
```

```diff
--- a/particles/diagnostics/mod_count_particles.f90
+++ b/particles/diagnostics/mod_count_particles.f90
@@ -119,6 +119,7 @@
 call MPI_COMM_RANK(MPI_COMM_WORLD, my_id, ierr)
+counts = 0.0
@@ -130,5 +131,5 @@
-    i_s = ceiling(particles(m)%st(1)*real(nsub))
-    i_t = ceiling(particles(m)%st(2)*real(nsub))
+    i_s = max(1, min(nsub, ceiling(particles(m)%st(1)*real(nsub))))
+    i_t = max(1, min(nsub, ceiling(particles(m)%st(2)*real(nsub))))
     i = (particles(m)%i_elm-1)*nsub**2 + (i_t-1)*nsub + i_s
-    if (mode(i_tor) .gt. 1) then ! mode(1) = 0, mode(2) -> cos, mode(3) -> sin
+    if (mode(i_tor) .gt. 0) then ! mode(1) = 0, mode(2) -> cos, mode(3) -> sin
@@ -147 +148 @@
-allocate(sum_counts(size(counts,1),size(counts,1)), mold=counts)
+allocate(sum_counts(size(counts,1),size(counts,2)), mold=counts)
```
*(In `mod_count_particles.f90:L251-L254, L305-L308`, also scale sub-element area by `1.0 / real(nsub**2)` and index `scalar_names(i_tor)` monotonically instead of colliding on `i_tor >= 5`.)*
