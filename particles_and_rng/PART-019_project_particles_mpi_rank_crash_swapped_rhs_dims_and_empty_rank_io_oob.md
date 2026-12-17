# PART-019: `mod_project_particles.f90` `MPI_ERR_RANK` Crash & `recv_counts` Heap Overflow, Transposed `my_rhs(j, i)` Corruption for `n_order /= 3`, & Empty-Rank Particle I/O OOB Crash

| Field | Value |
|---|---|
| **Bug ID** | `PART-019` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE PRODUCTION` Particle-to-FEM Projection & HDF5 I/O: Fatal `MPI_ERR_RANK` Crash / `recv_counts` Heap Overflow for Non-Divisible MPI Ranks, Silent Column-Major Memory Aliasing in `my_rhs` for `n_order /= 3`, Empty-Rank OOB Crash in `particle_arrays_from_list`, & Missing `B_norm` Copy for `particle_gc_Qin`)** |
| **Category** | Particle Projection, MPI Communicators & Particle Serialization (`particles/diagnostics/mod_project_particles.f90`, `particles/diagnostics/mod_uncoupled_projection.f90`, `particles/mod_particle_types.f90`) |
| **Affected File(s)** | [particles/diagnostics/mod_project_particles.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L91-L125), [L319-L378](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L319-L378); [particles/diagnostics/mod_uncoupled_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L246-L254); [particles/mod_particle_types.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L250-L278), [L640-L687](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_types.f90#L640-L687) |
| **Affected Models** | **All kinetic particle simulations** using `projection_constructor` / `sample_rhs` (called from `particles/kinetic_main.f90:L235,L256`) or particle HDF5 restart/diagnostics (`particle_arrays_from_list`) |
| **Trigger Conditions** | **Bug 1:** Any non-stellarator particle projection where `n_mpi` is not a multiple of `n_masters = (n_tor + 1)/2` (e.g., `n_mpi = 1, n_tor = 3`; `n_mpi = 24/36/40, n_tor = 31`; `n_mpi = 3, n_tor = 3`). **Bug 2:** Any particle projection compiled with `n_order /= 3` (`n_degrees /= n_vertex_max`, e.g. `n_order = 5` where `n_vertex_max = 4, n_degrees = 9`). **Bug 3:** Any MPI rank with `size(particle_list) == 0` during HDF5 dump/serialization (`n_particles_tot < n_mpi` or depleted group). **Bug 4:** Copying any `particle_gc_Qin` object |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Ceiling-Division Rank Construction Causes `MPI_ERR_RANK` Crash & `recv_counts` Heap Overflow (`mod_project_particles.f90:L91-L125`, `mod_uncoupled_projection.f90:L246-L254`)
In `projection_constructor` (`particles/diagnostics/mod_project_particles.f90:L93-L114`), each toroidal Fourier pair is assigned to one of $M = (n_{\text{tor}} + 1)/2$ master groups via **ceiling division**:
$$m_{\text{mpi}} = \begin{cases} n_{\text{mpi}} / M, & M \mid n_{\text{mpi}} \\ \lfloor n_{\text{mpi}} / M \rfloor + 1, & M \nmid n_{\text{mpi}} \end{cases}$$
and then constructs master ranks `i_rank(i) = (i - 1) * m_mpi` for `i = 1..M`, passing all $M$ entries straight to `MPI_GROUP_INCL`. Whenever
$$(M - 1)\,m_{\text{mpi}} \ge n_{\text{mpi}},$$
`i_rank(M)` exceeds `n_mpi - 1`, triggering an **immediate fatal `MPI_ERR_RANK` crash** in `MPI_GROUP_INCL`. Concrete real-world failures:
- Single-rank run (`n_mpi = 1, n_tor = 3` $\implies M = 2, m_{\text{mpi}} = 1$): `i_rank = [0, 1]` $\ge 1$ $\implies$ crash.
- Typical HPC node counts with `n_tor = 31` ($M = 16$): for `n_mpi = 24, 36, 40`, $m_{\text{mpi}} = 2, 3, 3$ so `i_rank(16) = 30, 45, 45 >= n_mpi` $\implies$ crash!
- Even when $(M-1)\,m_{\text{mpi}} < n_{\text{mpi}}$ (e.g. `n_mpi = 3, M = 2, m_mpi = 2` $\implies$ `i_rank = [0, 2]`), the last master group owns only `1` rank instead of `m_mpi = 2`, and `mod_uncoupled_projection.f90:L246-L254` writes/gathers assuming balanced communicator sizes, causing rank count mismatch / `recv_counts` heap overflow in `MPI_Allgatherv`.

### 1.2 Swapped `(j, i)` Indexing into `(n_vertex_max, n_degrees, ...)` Corrupts `my_rhs` for `n_order /= 3` (`mod_project_particles.f90:L319, L330, L358-L370`)
`sample_rhs` allocates both `this%rhs_f` (`L319`) and `my_rhs` (`L330`) with leading dimensions `(n_vertex_max, n_degrees, n_elements, n_tor, ...)` — matching `(4, 4)` **only** for cubic $C^1$ elements (`n_order = 3`). Inside the particle deposition loop (`L358-L370`), however, the code indexes with the first two dimensions **transposed**:
```fortran
do i = 1, n_vertex_max
  do j = 1, n_degrees
    ...
    my_rhs(j, i, i_elm, i_tor, 1) = my_rhs(j, i, i_elm, i_tor, 1) + HP(i_tor) * v
  enddo
enddo
```
For any higher-order basis (`n_order = 5` $\implies$ `n_vertex_max = 4, n_degrees = 9`, or `n_order = 1` $\implies$ `n_vertex_max = 4, n_degrees = 1`):
- In Fortran column-major storage with extents `(4, 9)`, writing `my_rhs(j, i, ...)` for `j = 5..9` exceeds the first extent `4`, **silently aliasing** into subsequent columns of `my_rhs` (e.g., `(i=1, j=5)` has linear offset $0\cdot 4 + 4 = 4$, colliding identically with `(i=2, j=1)` at $1\cdot 4 + 0 = 4$!), and for `(i=4, j=5..9)` writes up to `5` `real*8` values **out of bounds into adjacent elements** (`i_elm + 1`) or past the end of the `my_rhs` heap buffer!
- Under `-fcheck=bounds`, this immediately aborts at the first particle when `n_order /= 3`. Note also that downstream consumers (`mod_uncoupled_projection.f90`) index `(i_deg, i_vert, ...)` or `(i_vert, i_deg, ...)` — both `this%rhs_f` / `my_rhs` allocation and its indexing must match consistently.

### 1.3 Empty-Rank OOB Crash in `particle_arrays_from_list` & Omitted `B_norm` in `copy_particle` (`mod_particle_types.f90:L250-L278, L640-L687`)
1. **`particle_arrays_from_list` (`L640-L687`)**: Unconditionally evaluates `particle_list(1)%x`, `particle_list(1)%st`, and `select type (p => particle_list(1))` **even when `n_particles = size(particle_list, 1) == 0`**. Whenever a rank holds zero particles (e.g., `n_particles_tot < n_mpi`, post-loss empty rank, or uneven domain distribution), indexing `particle_list(1)` performs an **out-of-bounds read / null-descriptor dereference** (`SIGSEGV` or `-fcheck=bounds` abort). *(Note: the `character(len=23)` vs 24-char `"particle_gc_relativistic"` allocation on `L685` was already documented in `PART-005` §3.1 as auto-reallocated under standard Fortran 2003 `realloc_lhs` and truncated only under `-fno-realloc-lhs`.)*
2. **`copy_particle` (`L250-L278`)**: In the `type is (particle_gc_Qin)` branch, every auxiliary field is copied except `p_out%B_norm = p_in%B_norm` (which IS copied for `particle_gc_vpar` right above it), leaving `p_out%B_norm` uninitialized/zero after any particle copy or MPI buffer transfer.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_019`).

---

## 3. Patch Proposals

```diff
--- a/particles/diagnostics/mod_project_particles.f90
+++ b/particles/diagnostics/mod_project_particles.f90
@@ -91,17 +91,26 @@
 #if !STELLARATOR_MODEL 
   ! in the tokamak case, we solve each uncoupled system indipendently and we therefore need indipendent communicators
   n_masters = (n_tor+1)/2
-  if (MOD(new%n_mpi, n_masters) == 0) then
-    new%m_mpi = new%n_mpi / (n_masters)
-  else
-    new%m_mpi = (new%n_mpi - MOD(new%n_mpi, n_masters))/n_masters +1
+  if (new%n_mpi < n_masters) then
+    write(*,*) 'FATAL projection_constructor: n_mpi < (n_tor+1)/2:', new%n_mpi, n_masters
+    call MPI_ABORT(new%mpi_comm_world, 1, ierr)
   end if
+  ! Balanced floor-plus-remainder partition: first rem groups get base+1 ranks, remaining get base ranks
+  new%m_mpi = new%n_mpi / n_masters
+  rem       = MOD(new%n_mpi, n_masters)
 
   if (allocated(i_tor)) call tr_deallocate(i_tor,"i_tor",CAT_UNKNOWN)
   call tr_allocate(i_tor,1,new%n_mpi,"i_tor",CAT_UNKNOWN)
 
-  do i=1,new%n_mpi
-    i_tor(i) = ((i-1) - MOD(i-1, new%m_mpi))/ new%m_mpi  + 1
-  enddo
+  do i = 1, n_masters
+    i_rank(i) = (i - 1) * new%m_mpi + min(i - 1, rem)
+  end do
+  do i = 1, new%n_mpi
+    if (i - 1 < rem * (new%m_mpi + 1)) then
+      i_tor(i) = (i - 1) / (new%m_mpi + 1) + 1
+    else
+      i_tor(i) = rem + (i - 1 - rem * (new%m_mpi + 1)) / new%m_mpi + 1
+    end if
+  end do
@@ -316,7 +325,7 @@
-    allocate(this%rhs_f(n_vertex_max,n_degrees,this%element_list%n_elements,n_tor,n_sample))
+    allocate(this%rhs_f(n_degrees,n_vertex_max,this%element_list%n_elements,n_tor,n_sample))
@@ -327,7 +336,7 @@
-  allocate(my_rhs(n_vertex_max,n_degrees,this%element_list%n_elements,n_tor,1))
+  allocate(my_rhs(n_degrees,n_vertex_max,this%element_list%n_elements,n_tor,1))
```

```diff
--- a/particles/mod_particle_types.f90
+++ b/particles/mod_particle_types.f90
@@ -264,6 +264,7 @@
       p_out%vpar = p_in%vpar
       p_out%mu   = p_in%mu
+      p_out%B_norm = p_in%B_norm
       p_out%q    = p_in%q
@@ -639,10 +640,12 @@
   n_particles = size(particle_list,1)
-  allocate(x_arr(size(particle_list(1)%x,1)  ,n_particles))
-  allocate(st_arr(size(particle_list(1)%st,1),n_particles))
+  allocate(x_arr(3, n_particles))
+  allocate(st_arr(2, n_particles))
   allocate(weight_arr(n_particles)); allocate(i_elm_arr(n_particles));
   allocate(i_life_arr(n_particles)); allocate(t_birth_arr(n_particles));
-  select type(p=>particle_list(1))
+  ! Use dynamic type of polymorphic array directly (safe even when size(particle_list)==0)
+  select type (p => particle_list)
   type is (particle_fieldline)
     allocate(v_1d_arr(n_particles))
-    allocate(B_hat_prev_arr(size(p%B_hat_prev,1),n_particles))
+    allocate(B_hat_prev_arr(3, n_particles))
```
*(In `mod_particle_types.f90:L645-L687`, replace all `size(p%field, k)` inside `select type (p => particle_list)` with their fixed compile-time component extents (`3`, `2`, etc.) so zero-sized arrays allocate valid `(dim, 0)` arrays without ever indexing `particle_list(1)`.)*
