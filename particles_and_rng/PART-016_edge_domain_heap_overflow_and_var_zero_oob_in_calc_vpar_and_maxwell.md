# PART-016: `LIVE DEFAULT` Heap Buffer Overflow in `find_edge_domains` & Guaranteed `node%values(:,:,0)` Out-of-Bounds Reads in `calc_vpar` and 2T Full-MHD Maxwellian Initializers

| Field | Value |
|---|---|
| **Bug ID** | `PART-016` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Heap Overflow & Uninitialized Domain Index at `kinetic_main` Startup When Boundary Chains Merge; 100% Guaranteed `values(:,:,0)` OOB Read in `calc_vpar` & 2T `#ifdef fullmhd` Maxwellian Seeding)** |
| **Category** | Kinetic Boundary-Domain Construction, Fluid Field Interpolation, & Maxwellian Seeding (`particles/mod_edge_domain.f90`, `particles/mod_fields.f90`, `particles/initialisers/mod_initialiser_functions.f90`) |
| **Affected File(s)** | [particles/mod_edge_domain.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_edge_domain.f90#L344-L350), [L421-L445](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_edge_domain.f90#L421-L445); [particles/mod_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L388); [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L822-L835), [L1250-L1262](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1250-L1262) |
| **Affected Models** | **All `kinetic_main` simulations** (`find_edge_domains`); Full-MHD `model710–750`, `model199`, `model001–004`, and `with_vpar = .false.` runs (`calc_vpar`); 2T Full-MHD `model711`, `model712`, `model750` & `with_rho = .false.` / electron Maxwellian runs (`initialise_particles_maxwell*`) |
| **Trigger Conditions** | **Bug 1 (`LIVE DEFAULT`):** Unconditional `kinetic_main.f90:195` startup whenever any non-final boundary sub-chain merges into an earlier chain; **Bug 2:** Fluid wall sputtering/recombination calling `calc_vpar` when `var_Vpar == 0`; **Bug 3:** Maxwellian particle initialization under 2T `#ifdef fullmhd` (`var_T == 0`) or `#else` with `with_rho = .false.` / electron species |
| **Git Provenance** | [`27df1aee3`](https://github.com/iterorganization/JOREK/commit/27df1aee3b118cc839ecc473c47891c3bdb22409) (2021-05-25, `mod_edge_domain.f90`), [`9c44d29d8`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be) (2026-07-23, `mod_fields.f90`), & [`6451efffd`](https://github.com/iterorganization/JOREK/commit/6451efffd8a82407929a4991189a8cee48d84016) (2026-11-13, `mod_initialiser_functions.f90`) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `LIVE DEFAULT` (`kinetic_main.f90:195`): Heap Buffer Overflow & Uninitialized `lists_used` in `find_edge_domains` (`mod_edge_domain.f90:L344-L350, L421-L445`)
`find_edge_domains` builds boundary-segment chains in `lists(1:n_lists)` and marks merged slots `.false.` in `lists_used_boolean(1:n_lists)`, leaving `unique_lists = count(lists_used_boolean) < n_lists` active chains (e.g. `lists_used_boolean = [T, F, T]`, `n_lists = 3`, `unique_lists = 2`). Lines `421-445` then compact into `allocate(edge_domain(unique_lists))` and `allocate(lists_used(unique_lists))`:
```fortran
! particles/mod_edge_domain.f90:421-445 (TWO COMPOUNDING BUGS!)
li = 1
do i = 1, unique_lists                                   ! BUG A: stops at unique_lists (2) instead of size(lists_used_boolean,1) (3)!
  if (lists_used_boolean(i)) then
    lists_used(li) = i
    li = li + 1
  end if
end do
do li = 1, unique_lists
  list_number = lists_used(li)                           ! uninitialized garbage for li = 2!
  allocate(edge_domain(list_number)%elements(...))       ! BUG B: indexes edge_domain(list_number = 3 > 2) instead of edge_domain(li)!!
```
1. **Truncated scan (`L422`):** For `[T, F, T]`, `do i = 1, 2` visits only indices `1` and `2`, **leaving `lists_used(2)` completely uninitialized**!
2. **Heap buffer overflow (`L434-L445`):** Even if `lists_used = [1, 3]` were populated, indexing `edge_domain(list_number)` instead of `edge_domain(li)` writes `edge_domain(3)` **past the allocated `edge_domain(1:2)` heap array** while leaving `edge_domain(2)` unallocated! *(Additionally, `L344` and `L350` concatenate head-to-head and tail-to-tail boundary chains without reversing element order, breaking contiguous edge traversal.)*

### 1.2 Guaranteed `node%values(:, :, 0)` Out-of-Bounds Read in `calc_vpar` (`mod_fields.f90:L388`)
`calc_vpar` (called unconditionally by fluid wall sputtering and wall recombination at `mod_particle_wall_interaction.f90:1756`) executes:
```fortran
call interp_PRZ(node_list, element_list, i_elm, [var_vpar], 1, s, t, phi, ...)
```
In **all 4 Full-MHD models (`model710–750`)** (which evolve `(u_R, u_Z, u_\phi)` rather than `var_vpar`), in `model199` and `model001–004`, and in any `model303`/`600` build with `with_vpar = .false.`, `equation_variables::var_Vpar == 0` — causing `interp_PRZ` to read **`node%values(:, :, 0)` out of bounds** on every wall element!

### 1.3 Guaranteed `node%values(:, :, 0)` Out-of-Bounds Read in 2T Full-MHD Maxwellian Initializers (`mod_initialiser_functions.f90:L822-L835, L1250-L1262`)
Both `initialise_particles_maxwell` (`L822`) and `initialise_particles_maxwell_phiplanes` (`L1250`) execute `#ifdef fullmhd` unconditionally (even when constant `T_Maxwell` was supplied by the caller!):
```fortran
#ifdef fullmhd
  call interp_PRZ(node_list, element_list, i_elm, [var_T], 1, s, t, phi, ...)  ! BUG: var_T == 0 in 2T Full-MHD!
#else
  call interp_PRZ(node_list, element_list, i_elm, [6], 1, s, t, phi, ...)      ! BUG: hardcoded index 6!
#endif
```
- In **all 2T Full-MHD models** (`model711`, `model712`, and default `model750` where `with_TiTe = .true.`), `var_T == 0` (`var_Ti = 8, var_Te = 9`) $\implies$ **100% guaranteed `node%values(:, :, 0)` OOB read**!
- In `#else` (`L833, L1260`), hardcoded `[6]` reads `var_Vpar` (or OOB) when `with_rho = .false.` (`var_T = 5`) and reads ion temperature `var_Ti = 6` even when initializing thermal **electrons** (`q < 0`) under `WITH_TiTe`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_016`).

---

## 3. Fix Proposals

1. In `particles/mod_edge_domain.f90`: loop `do i = 1, size(lists_used_boolean, 1)` at `L422`, index `edge_domain(li)` instead of `edge_domain(list_number)` across `L434-L445`, and reverse the merged list on head-to-head (`L344`) and tail-to-tail (`L350`) joins.
2. In `particles/mod_fields.f90:388`: under `#ifdef fullmhd`, reconstruct $v_\parallel = (\mathbf{u}\cdot\mathbf{B}) / |\mathbf{B}|$ from `[var_uR, var_uZ, var_up]` and `calc_B`; otherwise return `v_par = 0.d0` whenever `var_vpar <= 0`.
3. In `particles/initialisers/mod_initialiser_functions.f90`: skip fluid temperature interpolation when `present(T_Maxwell)`, and select `ivar_T = merge(var_Te, var_Ti, q < 0)` when `with_TiTe` is active (`var_T` in 1T), guarding `ivar_T > 0`.
