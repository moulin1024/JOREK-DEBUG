# PART-030: Coupled Kinetic–Fluid Bi-Quintic (`n_order >= 5`) `n_order + 1` vs `n_degrees` Heap Over-Read & `HH(4,4)` Stack Buffer Overflow

| Field | Value |
|---|---|
| **Bug ID** | `PART-030` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1 (Heap Out-of-Bounds Over-Read `this%rhs(7..9, ...)` Past `n_order + 1 = 6` in `mod_uncoupled_projection`, Stack Buffer Overflow `HH(4,4)` in `evolve_epf_rep`, & Missing Mixed Hermite Feedback Deposition Across `particles/` Under Bi-Quintic `n_order >= 5`; Graded `T1` Per Strict Silent-Only `T0` Rubric Because `-fcheck=bounds` Throws a Runtime Bounds Error)** |
| **Category** | Coupled Kinetic–Fluid Projection & Higher-Order FEM Basis (`particles/`) |
| **Affected File(s)** | [particles/kinetic_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L243-L264); [particles/mod_particle_evolution.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L524-L535), [L658-L668](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L658-L668), [L742](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L742), [L805-L815](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L805-L815); [particles/diagnostics/mod_uncoupled_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L150-L167); [particles/diagnostics/mod_neutral_density.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_neutral_density.f90#L61-L67); [particles/diagnostics/mod_integrate_recomb.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L143-L152); [particles/mod_ionisation_recombination.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_ionisation_recombination.f90#L28) |
| **Affected Models** | `kinetic_main` and kinetic particle projections compiled with bi-quintic (`N_ORDER=5`, `n_degrees = 9`) or higher (`N_ORDER=7`, `n_degrees = 16`) finite elements |
| **Trigger Conditions** | Compiling JOREK with `N_ORDER=5` (e.g. `model600`, `model710`, `model750` bi-quintic builds) and running `kinetic_main` (`ncs`, `ics`, `rep`, `epf`, or neutral collisions). |
| **Git Provenance** | [`28b01c20f3`](https://github.com/iterorganization/JOREK/commit/28b01c20f340ce320f84d491642075126f6fd120) (2025-03-11) & legacy kinetic projection modules ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Memory-Layout Analysis

In JOREK (`datatypes/mod_parameters.f90`), the number of 2D tensor-product Hermite DOFs per element vertex is `n_degrees = ((n_order + 1) / 2)**2`:
- For bi-cubic `n_order = 3`: `n_degrees = 4` and `n_order + 1 = 4` (coincidentally equal).
- For bi-quintic `n_order = 5`: **`n_degrees = 9`**, whereas **`n_order + 1 = 6`**!
- For bi-septic `n_order = 7`: **`n_degrees = 16`**, whereas **`n_order + 1 = 8`**!

Across the coupled kinetic particle subsystem, six modules hardcode `n_order + 1` (or `4`) where `n_degrees` is required:

1. **Heap Out-of-Bounds Over-Read in Feedback Projection (`kinetic_main.f90:243, 263` vs `mod_uncoupled_projection.f90:154-166`):**
   ```fortran
   ! particles/kinetic_main.f90:243, 263 (allocates leading dimension n_order+1 = 6!)
   allocate(jorek_feedback%rhs(n_order+1, n_vertex_max, sim%fields%element_list%n_elements, n_tor, n_aux_var))
   ...
   allocate(neutral_density_proj%rhs(n_order+1, n_vertex_max, sim%fields%element_list%n_elements, n_tor, 1))

   ! particles/diagnostics/mod_uncoupled_projection.f90:154-166 (reads j = 1..n_degrees = 9!)
   do j=1,n_degrees
     index_large_i = 2 * (this%node_list%node(inode)%index(j)-1) + 1 + i_start
     my_rhs(index_large_i,1) = my_rhs(index_large_i,1) + this%rhs(j, i, i_elm, 1, i_rhs)
   ```
   When `n_order = 5`, `this%rhs` has shape `(6, 4, n_elements, n_tor, n_aux_var)`, yet `mod_uncoupled_projection.f90:158, 165-166` indexes `j = 7, 8, 9` (`7..9 > 6`)! Under `-fcheck=bounds`, Fortran immediately aborts with an out-of-bounds error; in optimized release builds without bounds checking, `this%rhs(7..9, i, ...)` reads adjacent vertex `i + 1` DOFs `1..3` (and for `i = 4`, adjacent element `i_elm + 1`!), scrambling kinetic feedback across neighboring vertices and elements!
2. **Guaranteed Stack Buffer Overflow `HH(4,4)` in `evolve_epf_rep` (`mod_particle_evolution.f90:742, 805, 811`):**
   ```fortran
   ! particles/mod_particle_evolution.f90:742, 805, 811
   real*8 :: HZ(n_tor), HH(4,4), HH_s(4,4), HH_t(4,4) !> BUG: 4x4 = 16 doubles instead of (4, n_degrees) = 36 doubles!
   ...
   call basisfunctions(particles(j)%st(1), particles(j)%st(2), HH, HH_s, HH_t)
   ...
   do m = 1,n_order+1
     v = HH(l,m) * sim%fields%element_list%element(i_elm)%size(l,m)
   ```
   `basisfunctions` (`elements/mod_basisfunctions.f90`) writes `HH(1:4, 1:9)`, `HH_s(1:4, 1:9)`, and `HH_t(1:4, 1:9)` (`36` `real*8` values = `288` bytes each), overflowing the 16-element (`128`-byte) stack arrays `HH`, `HH_s`, `HH_t` by **`160` bytes each (`480` bytes total)** on every particle step, and `m = 5, 6` at `L813` reads out of bounds of `HH(4,4)`.
3. **Incomplete `1..n_order+1` Basis Loops Across Particle Deposition & Recombination (`mod_particle_evolution.f90:525, 659, 811`; `mod_neutral_density.f90:62`; `mod_integrate_recomb.f90:144`; `mod_ionisation_recombination.f90:28`):**
   All six loops iterate `1..n_order+1` (`6`) instead of `1..n_degrees` (`9`), dropping `j = 7, 8, 9` ($\partial_{sst}, \partial_{stt}, \partial_{sstt}$).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_030`), which verifies for `n_order = 5` (`n_degrees = 9`, `n_order + 1 = 6`) the exact column-major heap over-read offset in `this%rhs(7..9, 4, n_elms, ...)` past the end of each `(6, 4)` element block and the `3 * (36 - 16) * 8 = 480`-byte stack buffer overflow in `HH(4,4), HH_s(4,4), HH_t(4,4)`.

---

## 3. Fix Proposals

1. Replace `n_order+1` with `n_degrees` in:
   - [particles/kinetic_main.f90:L243, L263](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L243-L264) (`allocate(jorek_feedback%rhs(n_degrees, ...))`, `allocate(neutral_density_proj%rhs(n_degrees, ...))`);
   - [particles/mod_particle_evolution.f90:L525, L659, L811](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L525);
   - [particles/diagnostics/mod_neutral_density.f90:L62](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_neutral_density.f90#L62);
   - [particles/diagnostics/mod_integrate_recomb.f90:L144](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L144);
   - [particles/mod_ionisation_recombination.f90:L28](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_ionisation_recombination.f90#L28).
2. In [particles/mod_particle_evolution.f90:L742](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L742), change `HH(4,4), HH_s(4,4), HH_t(4,4)` to `HH(n_vertex_max, n_degrees), HH_s(n_vertex_max, n_degrees), HH_t(n_vertex_max, n_degrees)`.
