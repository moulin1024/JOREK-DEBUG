# PART-027: `mod_wall_collision` Double-Allocation Crash (`iangle_all`/`iangle_mean`) & Octree Pointer UB, `mod_particle_diagnostics` Dropped 5th Domain Bin, & `mod_initialiser_functions` `v_par`-as-`psi` $\mathbf{B}$-Field / Energy / Slice Bugs

| Field | Value |
|---|---|
| **Bug ID** | `PART-027` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1 (Deterministic Double-Allocation Crash on Group 2 in `mod_wall_collision` + Un-Nullified Octree `children` Pointer UB; `MPI_Reduce` Silently Drops 5th Domain Bin `DOMAIN_LOWER_PRIVATE`; & `mod_initialiser_functions` Dead Allocation Guard, Missing `**2` in Kinetic Energy `H`, Off-by-1 Slice, & `set_velocity_from_T` Computing $\mathbf{B}$ From `v_par` Instead of `psi`)** |
| **Category** | Particle Wall-Collision Export, Diagnostics & Initializers (`particles/`) |
| **Affected File(s)** | [particles/mod_wall_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L72-L77), [L169](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L169), [L202](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L202), [L215-L224](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L215-L224), [L448-L466](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L448-L466); [particles/diagnostics/mod_particle_diagnostics.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_particle_diagnostics.f90#L647-L653); [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L410-L414), [L1530-L1533](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1530-L1533), [L1671-L1674](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1671-L1674), [L1863-L1878](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1863-L1878) |
| **Affected Models** | All particle simulations using multi-group wall-load HDF5 export, 3D wall octrees, `particles_in_regions`, or `mod_initialiser_functions` |
| **Trigger Conditions** | **Bug 1a:** `export_wall_loads` with `size(sim%groups) >= 2` (100% deterministic crash on group 2!). **Bug 1b:** Any leaf octree node (`contained_tri == 0` or `depth == max_depth`). **Bug 2:** Any MPI call to `particles_in_regions` with particles in `DOMAIN_LOWER_PRIVATE`. **Bug 3:** Callers passing `int_samp_to_part_param_in`, `kinetic_leapfrog` energy sampling, `n_geom > 1` `interp_0`, or `set_velocity_from_T` with `v_par = .true.`. |
| **Git Provenance** | Particle wall-collision, diagnostics, & initializer utilities ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `mod_wall_collision.f90`: Deterministic Double-Allocation Crash on Group 2 & Un-Nullified Octree `children` Pointer UB
*(Distinct from [PART-005](PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md) `MPI_Gatherv` offset and [PART-013](PART-013_wall_collision_grazing_drops_and_particle_diag_bugs.md) ray-triangle intersection.)*
1. **Omitted `iangle_all` & `iangle_mean` deallocations (`L169`, `L202`, `L215`, `L223`):**
   ```fortran
   ! Inside do i = 1, size(sim%groups, 1):
   169: allocate( wall_id_all(n_total), weight_all(n_total), energy_all(n_total), iangle_all(n_total) )
   ...
   202: allocate( wetted_id(n_wetted), particle_deposition(n_wetted), energy_deposition(n_wetted), iangle_mean(n_wetted) )
   ...
   215: deallocate(wall_id_all, weight_all, energy_all)              ! <-- iangle_all MISSING! (and non-root ranks leak ALL 4!)
   ...
   223: deallocate( wetted_id, particle_deposition, energy_deposition ) ! <-- iangle_mean MISSING!
   ```
   On iteration `i = 2` (the second particle group), `L169` (`iangle_all` on all ranks, plus `wall_id_all/weight_all/energy_all` on `my_id /= 0`!) and `L202` (`iangle_mean` on rank 0) attempt to `allocate` already-allocated arrays $\to$ **100% deterministic Fortran runtime crash (`Attempting to allocate already allocated variable`)**!
2. **Un-nullified `octree_node%children` pointer (`L76`, `L449`, `L463`):**
   `type(octree_node), pointer :: children(:)` lacks `=> null()` default initialization (`L76`). When `init_octree` returns early for empty (`L449: if (contained_tri == 0) return`) or max-depth (`L463: if (node%depth == max_depth) return`) leaf nodes, `node%children` remains in **undefined pointer association status**, making every subsequent `associated(node%children)` check undefined behavior (random crashes / infinite recursion)!

### 1.2 `mod_particle_diagnostics.f90:650`: `MPI_Reduce` Drops the 5th Domain Bin (`DOMAIN_LOWER_PRIVATE`)
*(Distinct from [PART-013](PART-013_wall_collision_grazing_drops_and_particle_diag_bugs.md), which covers `L492-493`.)*
```fortran
! particles/diagnostics/mod_particle_diagnostics.f90:650-651
650: call MPI_Reduce(tmp, particles_in_regions, DOMAIN_LOWER_PRIVATE-DOMAIN_PLASMA, &
651:   MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ifail)
```
The arrays `tmp` and `particles_in_regions` span `DOMAIN_PLASMA:DOMAIN_LOWER_PRIVATE` — length **`DOMAIN_LOWER_PRIVATE - DOMAIN_PLASMA + 1` = 5** bins! Passing count `DOMAIN_LOWER_PRIVATE - DOMAIN_PLASMA = 4` omits the 5th bin (`DOMAIN_LOWER_PRIVATE`) from the MPI reduction, leaving rank 0 with only its own local count (missing all workers' lower-private-flux particles!).

### 1.3 `mod_initialiser_functions.f90`: Four Independent Initialization Bugs (`L411`, `L1532`, `L1672-1673`, `L1864-1875`)
*(Distinct from [PART-012](PART-012_initializer_pdf_inversion_maxwell_hang_and_recomb_energy.md) and [PART-016](PART-016_edge_domain_heap_overflow_and_var_zero_oob_in_calc_vpar_and_maxwell.md).)*
1. **Inverted allocation guard (`L411-413`):**
   `if (allocated(int_samp_to_part_param)) then; allocate(int_samp_to_part_param(...))` — missing `.not.`! When unallocated it does nothing (silently dropping user parameters); if already allocated it crashes with double-allocation!
2. **Missing `**2` in kinetic energy `H` (`L1532`):**
   `H = mass*ATOMIC_MASS_UNIT*0.5d0 * norm2(pa%v) / EL_CHG` computes $\frac{1}{2}m|\mathbf{v}|$ instead of $\frac{1}{2}m|\mathbf{v}|^2$ (wrong dimensions `[J·s/m]` and wrong by $|\mathbf{v}| \sim 10^5\text{–}10^7\times$!).
3. **Off-by-1 slice in `interp_0` (`L1672-1673`):**
   Passes `vars(n_geom:n_geom+n_mhd)` and `P(n_geom:n_geom+n_mhd)` (length `n_mhd + 1`, starting at the last geometric slot `n_geom`, which is then overwritten by `L1675-1678`!) instead of `vars(n_geom+1:n_geom+n_mhd)` and `P(n_geom+1:n_geom+n_mhd)`.
4. **`set_velocity_from_T` builds $\mathbf{B}$ from `v_par` (`P_s(4)`) instead of `psi` (`P_s(1)`) & adds scalar `v_out(1)` to all 3 components (`L1864-1875`):**
   ```fortran
   1864: psi_R = (  P_s(4) * Z_t - P_t(4) * Z_s )/(R_s * Z_t - R_t * Z_s)   ! <-- P_s(4) is v_par, NOT psi (P_s(1))!
   1865: psi_Z = (- P_s(4) * R_t + P_t(4) * R_s )/(R_s * Z_t - R_t * Z_s)
   ...
   1875: pa%v = v_out(1) + (P(4)/t_norm) * B                                ! <-- scalar v_out(1) broadcast to ALL 3 components instead of vector v_out!
   ```
   Corrupts both the magnetic field direction $\mathbf{B}$ (using $\nabla v_\parallel$ instead of $\nabla\psi$!) and the initialized thermal velocity vector (discarding `v_out(2:3)` and broadcasting scalar `v_out(1)` into `(v_R, v_Z, v_phi)`!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_027`).

---

## 3. Fix Proposals

1. In `particles/mod_wall_collision.f90`: initialize `children(:) => null()` (`L76`), move `deallocate(wall_id_all, weight_all, energy_all, iangle_all)` outside `if (my_id == 0)` (`L215`), and include `iangle_mean` in `L223`.
2. In `particles/diagnostics/mod_particle_diagnostics.f90:650`: change count to `DOMAIN_LOWER_PRIVATE - DOMAIN_PLASMA + 1`.
3. In `particles/initialisers/mod_initialiser_functions.f90`: add `.not.` at `L411` (or deallocate first), square `norm2(pa%v)**2` at `L1532`, fix slice to `n_geom+1:n_geom+n_mhd` at `L1672-1673`, and use `P_s(1)/P_t(1)` at `L1864-1865` and vector `v_out` at `L1875`.
