# PART-016: Zero field indices in wall flux and Maxwellian initialization

| Field | Value |
|---|---|
| **Bug ID** | `PART-016` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2**. An absent parallel-velocity field can feed undefined values into opt-in fluid wall actions. The Maxwellian initializer also requests an absent temperature field before applying a supplied override. |
| **Category** | Kinetic Boundary-Domain Construction, Fluid Field Interpolation, & Maxwellian Seeding (`particles/mod_edge_domain.f90`, `particles/mod_fields.f90`, `particles/initialisers/mod_initialiser_functions.f90`) |
| **Affected File(s)** | [particles/mod_edge_domain.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_edge_domain.f90#L344-L350), [L421-L445](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_edge_domain.f90#L421-L445); [particles/mod_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L388); [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L822-L835), [L1250-L1262](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1250-L1262) |
| **Affected Models** | `var_Vpar = 0` in models 001–004, 199, 710, 711, 712 and 750, and in models 180, 183 and 600 with `with_vpar = .false.`. Model303 has `var_Vpar = 7`. The temperature issue affects two-temperature Full-MHD configurations of models 711, 712 and 750. |
| **Trigger Conditions** | Fluid `wall recomb` or `fluid sputter` actions in a build without `var_Vpar`. Both Maxwellian routines can access index zero in two-temperature Full MHD even with `T_Maxwell` supplied. Only callers omitting that override use the result for seeding. |
| **Git Provenance** | **Bug 1:** [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08); the cited `27df1aee3` (2021-05-25) only changed `x(1,1)` to `x(1,1,1)`. **Bug 2:** the `[var_vpar]` read came with [`41fec6d93`](https://github.com/iterorganization/JOREK/commit/41fec6d933f8371a3e439133e71e6926d40799ad) (2026-04-20, in `calc_NeTevpar`; before it the indices were hard-coded `[5,6,7]`, [`9b56e0ab4`](https://github.com/iterorganization/JOREK/commit/9b56e0ab43262461475d5d6f785158fbb4d1d620), 2025-01-14) and was split into `calc_vpar` by [`2e6a36283`](https://github.com/iterorganization/JOREK/commit/2e6a362834982acd91ac4a411d26a510ba8b092d) (2026-06-15); the cited `9c44d29d8` (a `corr_neg` revert) does not touch it, and the README's `711d20d35` predates it. **Bug 3:** [`13cf9b591`](https://github.com/iterorganization/JOREK/commit/13cf9b591a80d442cb82169888f5eb3c1db349f1) (2021-11-29); the cited `6451efffd` (2026-11-13) only renamed the initialisers. |

---

## 1. Findings

### Edge labels remain contiguous

`find_edge_domains` runs at `kinetic_main.f90` L195. Each walk starts at `maxval(i_list)+1` (`mod_edge_domain.f90` L141). Joining a previous chain relabels the newest, highest label to an older one (L383–390). Each step either appends a consecutive label or removes the highest one. Thus the active labels remain $1,\ldots,K$. At L421–445, `lists_used(li) == li`, so allocations using `li` and writes using `list_number` address the same slot. The former overflow claim is withdrawn.

### Wall flux with no parallel-velocity variable

The wall actions call `calc_fluid_yield`, then `project_sputter_vars_on_edge`, then `calc_vpar` (`mod_particle_wall_interaction.f90` L1756). The call at `mod_fields.f90` L388 requests `[var_vpar]` even if the model assigns it zero. [`interp_PRZ_1`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L157) accesses `node%values(:,:,0)`. The third dimension starts at 1, so that slice lies one block of `n_tor * n_degrees` values before the array. Bounds checking can stop the run. Without a check, the value is undefined.

The wall code uses `Gamma_convective = n_e * vpar * norm2(B) * cos_alpha` at L1776 and includes that flux in the recycling or sputtering yield. The magnitude of any resulting flux error has not been measured. `particle_imp_xpoint_600` enables `with_vpar`, and `particle_rep_600` lacks the fluid wall actions.

### Maxwellian temperature selection

Both `initialise_particles_maxwell` and `initialise_particles_maxwell_phiplanes` request `[var_T]` under `fullmhd` at L822 and L1250. In two-temperature Full MHD, `var_T` is zero while `var_Ti` and `var_Te` are 8 and 9. The invalid interpolation precedes the `present(T_Maxwell)` check at L837 or L1263. The override supplied by `initialise_group` (`mod_particle_group_init.f90` L131) discards the interpolated result but cannot protect the earlier read. Callers omitting the override, including example drivers, use the result to sample energy.

The reduced-MHD branches use a literal index 6 at L833 and L1260. When density is omitted and temperature occupies slot 5, slot 6 can designate another variable or fall outside the array. With separate temperatures the comment at L842 assumes ion temperature. A species-specific interpretation requires an explicit choice.

## 2. Minimal reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_016` compares valid and absent fields for model600 and model750 layouts. A three-mode, four-degree example puts the zero-index slice at offsets −12 through −1. A separate walk checks that joins preserve consecutive edge labels.

## 3. Proposed fixes

1. Check that the velocity index is positive before interpolation. For Full MHD, derive the coefficient from the physical velocity and magnetic field in consistent units. The caller multiplies by $|B|$, so the required coefficient is $(\mathbf{u}\cdot\mathbf B)/|\mathbf B|^2$ for a nonzero field. Reject unsupported wall actions unless the model defines a valid fallback.
2. Skip **temperature** interpolation when `T_Maxwell` is present. Otherwise select a valid model temperature index, document which temperature is used for each species and preserve its normalization.
3. The edge labels need no corrective patch at the pin. An assertion of their contiguity could protect future changes.
