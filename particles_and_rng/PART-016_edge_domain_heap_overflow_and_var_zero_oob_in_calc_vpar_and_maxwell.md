# PART-016: `node%values(:,:,0)` Out-of-Bounds Reads in `calc_vpar` (Garbage $v_\parallel$ in Fluid Wall Actions) and 2T Full-MHD Maxwellian Initializers, & Fragile (Latent) Indexing in `find_edge_domains`

| Field | Value |
|---|---|
| **Bug ID** | `PART-016` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2** *(confirmed on 2026-12-19; `T1` arguable)*. The item that sets the grade: `calc_vpar` reads variable index 0 (`mod_fields.f90` L388) in every build without a parallel-velocity variable, and the garbage $v_\parallel$ silently enters the convective wall flux (`mod_particle_wall_interaction.f90` L1776) and from there the recycling and sputtering yield of opt-in fluid wall actions. Its size was not measured, and no test covers it. It would be `T1` if `kinetic_main` wall recycling on `model750` is counted as a flagship mode. The "guaranteed heap overflow" in `find_edge_domains` is latent (list numbers always stay contiguous), the Maxwellian read is discarded in `kinetic_main`, and no OpenMP RNG race was found. |
| **Category** | Kinetic Boundary-Domain Construction, Fluid Field Interpolation, & Maxwellian Seeding (`particles/mod_edge_domain.f90`, `particles/mod_fields.f90`, `particles/initialisers/mod_initialiser_functions.f90`) |
| **Affected File(s)** | [particles/mod_edge_domain.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_edge_domain.f90#L344-L350), [L421-L445](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_edge_domain.f90#L421-L445); [particles/mod_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L388); [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L822-L835), [L1250-L1262](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1250-L1262) |
| **Affected Models** | `calc_vpar`: builds with `var_Vpar = 0`, i.e. `model001`–`004`, `199`, `710`/`711`/`712`/`750`, and `model180`/`183`/`600` with `with_vpar = .false.` (the default for `180`/`183`); `model303` has a fixed `var_Vpar = 7` and is not affected. Maxwellian: 2T Full-MHD `model711`, `712`, `750` (`var_T = 0`), example drivers only. `find_edge_domains` runs at every `kinetic_main` start (L195) but is harmless. |
| **Trigger Conditions** | **Bug 1 (latent):** no reachable input; it would need the list-numbering scheme to change. **Bug 2:** opt-in `fluid_configs` wall actions (`"wall recomb"`/`"fluid sputter"`, via `calc_fluid_yield` → `project_sputter_vars_on_edge` → L1756) in a build with `var_Vpar = 0`; it aborts only with bounds checking. No test covers it: `particle_imp_xpoint_600` has `with_vpar = .t.`, `particle_rep_600` has no fluid wall actions, and there is no Full-MHD `kinetic_main` test. **Bug 3:** Maxwellian seeding without `T_Maxwell` (example drivers only; `initialise_group`, `mod_particle_group_init.f90` L131, always passes it). |
| **Git Provenance** | **Bug 1:** [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08); the cited `27df1aee3` (2021-05-25) only changed `x(1,1)` to `x(1,1,1)`. **Bug 2:** the `[var_vpar]` read came with [`41fec6d93`](https://github.com/iterorganization/JOREK/commit/41fec6d933f8371a3e439133e71e6926d40799ad) (2026-04-20, in `calc_NeTevpar`; before it the indices were hard-coded `[5,6,7]`, [`9b56e0ab4`](https://github.com/iterorganization/JOREK/commit/9b56e0ab43262461475d5d6f785158fbb4d1d620), 2025-01-14) and was split into `calc_vpar` by [`2e6a36283`](https://github.com/iterorganization/JOREK/commit/2e6a362834982acd91ac4a411d26a510ba8b092d) (2026-06-15); the cited `9c44d29d8` (a `corr_neg` revert) does not touch it, and the README's `711d20d35` predates it. **Bug 3:** [`13cf9b591`](https://github.com/iterorganization/JOREK/commit/13cf9b591a80d442cb82169888f5eb3c1db349f1) (2021-11-29); the cited `6451efffd` (2026-11-13) only renamed the initialisers. |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 Latent: Fragile Indexing in `find_edge_domains` (`mod_edge_domain.f90:L344-L350, L421-L445`; runs at every `kinetic_main` start, `kinetic_main.f90:195`)
**Correction (2026-12-19): this is latent, not a live overflow.** A new list is numbered `maxval(i_list) + 1` (L141) and the walking element is always in the highest-numbered list, so a merge always relabels that list down to the lower number (L383–L387). The list numbers therefore stay contiguous (1..K), `lists_used_boolean` is all `.true.`, `lists_used(li) = li`, and `edge_domain(list_number)` (L443–L445) is the same slot as the allocated `edge_domain(li)` (L434–L436). A simulation of 200,000 random adjacency sequences found no gaps. The code quote below is also inaccurate: the allocations use `edge_domain(li)` and the counter is `j` (L421–L426); only the writes use `list_number`. The analysis below describes what would happen if the numbering ever had gaps.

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
2. **Heap buffer overflow (`L434-L445`):** Even if `lists_used = [1, 3]` were populated, indexing `edge_domain(list_number)` instead of `edge_domain(li)` writes `edge_domain(3)` **past the allocated `edge_domain(1:2)` heap array** while leaving `edge_domain(2)` unallocated! *(Additionally, `L344` and `L350` concatenate head-to-head and tail-to-tail boundary chains without reversing element order, breaking contiguous edge traversal; not verified.)*

### 1.2 Guaranteed `node%values(:, :, 0)` Out-of-Bounds Read in `calc_vpar` (`mod_fields.f90:L388`)
`calc_vpar` (called only from `mod_particle_wall_interaction.f90:1756`, via `project_sputter_vars_on_edge` ← `calc_fluid_yield`, i.e. only when `fluid_configs` wall actions are configured) executes:
```fortran
call interp_PRZ(node_list, element_list, i_elm, [var_vpar], 1, s, t, phi, ...)
```
In **all 4 Full-MHD models (`model710–750`)** (which evolve `(u_R, u_Z, u_\phi)` rather than `var_vpar`), in `model199` and `model001–004`, and in any `model180`/`183`/`600` build with `with_vpar = .false.` (the default for `180`/`183`; `model303` has a fixed `var_Vpar = 7`), `equation_variables::var_Vpar == 0` — causing `interp_PRZ` to read **`node%values(:, :, 0)` out of bounds** on every wall element. `interp_PRZ_1` (`elements/mod_interp.f90` L157) then reads the `n_tor·n_degrees` doubles just before each node's heap block (`data_structure.f90` L233): no crash in normal builds (bounds-checked builds abort), and the garbage $v_\parallel$ feeds `Gamma_convective` (L1776) and from there the recycling/sputtering yield. Its size was not measured. **This is the item that sets the `T2` grade.**

### 1.3 Guaranteed `node%values(:, :, 0)` Out-of-Bounds Read in 2T Full-MHD Maxwellian Initializers (`mod_initialiser_functions.f90:L822-L835, L1250-L1262`)
Both `initialise_particles_maxwell` (`L822`) and `initialise_particles_maxwell_phiplanes` (`L1250`) execute `#ifdef fullmhd` unconditionally (even when constant `T_Maxwell` was supplied by the caller!):
```fortran
#ifdef fullmhd
  call interp_PRZ(node_list, element_list, i_elm, [var_T], 1, s, t, phi, ...)  ! BUG: var_T == 0 in 2T Full-MHD!
#else
  call interp_PRZ(node_list, element_list, i_elm, [6], 1, s, t, phi, ...)      ! BUG: hardcoded index 6!
#endif
```
- In **all 2T Full-MHD models** (`model711`, `model712`, and default `model750` where `with_TiTe = .true.`), `var_T == 0` (`var_Ti = 8, var_Te = 9`) $\implies$ **100% guaranteed `node%values(:, :, 0)` OOB read**. In `kinetic_main` the value is discarded: the only live caller, `initialise_group` (`mod_particle_group_init.f90` L131), always passes `T_Maxwell` (used at L837/L1263), so only example drivers (e.g. `seed_particles.f90` L33) would use the garbage.
- In `#else` (`L833, L1260`), hardcoded `[6]` reads `var_Vpar` (or OOB) when `with_rho = .false.` (`var_T = 5`) and reads ion temperature `var_Ti = 6` even when initializing thermal **electrons** (`q < 0`) under `WITH_TiTe`. *(Latent: this matters only when `T_Maxwell` is absent, i.e. in examples; the comment at L842 shows `Ti` is intended.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_016`; it assumes a `[T, F, T]` list pattern, which the code never produces).

---

## 3. Fix Proposals

1. In `particles/mod_edge_domain.f90`: loop `do i = 1, size(lists_used_boolean, 1)` at `L422`, index `edge_domain(li)` instead of `edge_domain(list_number)` across `L434-L445`, and reverse the merged list on head-to-head (`L344`) and tail-to-tail (`L350`) joins. *(Hardening only: no current input reaches the out-of-bounds path.)*
2. In `particles/mod_fields.f90:388`: under `#ifdef fullmhd`, reconstruct $v_\parallel = (\mathbf{u}\cdot\mathbf{B}) / |\mathbf{B}|$ from `[var_uR, var_uZ, var_up]` and `calc_B`; otherwise return `v_par = 0.d0` whenever `var_vpar <= 0`.
3. In `particles/initialisers/mod_initialiser_functions.f90`: skip fluid temperature interpolation when `present(T_Maxwell)`, and select `ivar_T = merge(var_Te, var_Ti, q < 0)` when `with_TiTe` is active (`var_T` in 1T), guarding `ivar_T > 0`.
