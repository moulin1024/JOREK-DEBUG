# PART-018: Missing ionization energies, charge-step bias and particle setup errors

| Field | Value |
|---|---|
| **Bug ID** | `PART-018` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2**. The kinetic impurity loop can index an unallocated energy table through either ionization or radiation. The two independent charge draws also bias large timesteps. |
| **Category** | Kinetic Impurity Charge Evolution, Wall Sputtering, Group Configs, & Hermite–Birkhoff Fields (`particles/`) |
| **Affected File(s)** | [particles/mod_ionisation_recombination.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_ionisation_recombination.f90#L54-L55); [particles/mod_particle_evolution.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L566-L578); [particles/mod_particle_wall_interaction.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1753-L1836); [particles/mod_particle_group_id.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_group_id.f90#L80-L94); [particles/mod_fields_hermite_birkhoff.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_hermite_birkhoff.f90#L435), [L464](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_hermite_birkhoff.f90#L464) |
| **Affected Models** | Kinetic impurity (`ics`), wall sputtering, multi-group `kinetic_main`, & Hermite–Birkhoff runs *(strictly distinct from [PART-005](PART-005_particle_evolution_imp_Prad_diagnostic_and_other_particle_bugs.md), [PART-007](PART-007_eckstein_sputtering_energy_missing_div_Y_and_wall_bugs.md), and [PART-011](PART-011_group_config_misindexing_restart_wipe_and_puffing_mass_loss.md))* |
| **Trigger Conditions** | An `ics` group outside the limits mask with missing `ion*.dat` and either an upward ionization transition or enabled radiation. The charge bias depends on both rates and the step. Other findings concern fluid wall actions, sparse group slots and the separate Hermite–Birkhoff reader. |
| **Git Provenance** | **Bug 1:** [`c279902fa`](https://github.com/iterorganization/JOREK/commit/c279902fad39bf392f98b4368f26fee966fcd900) (2016-05-09); the guard against both transitions firing was removed in [`933207ef2`](https://github.com/iterorganization/JOREK/commit/933207ef23719ace3bf780c8cab8ab742f96d2ea) (2016-10-04); current mask form [`72c64064a`](https://github.com/iterorganization/JOREK/commit/72c64064a690441a2d7793ad395283da59891527) (2017-03-16). **Bug 2:** [`b173b5757`](https://github.com/iterorganization/JOREK/commit/b173b5757a47055c18cb23fb426b1c613b50dac7) (2025-03-05); current lines from [`a0053abf2`](https://github.com/iterorganization/JOREK/commit/a0053abf289044a8dd37385732f58a5fd8b160dc) (2025-07-22) and [`abe1d3a4f`](https://github.com/iterorganization/JOREK/commit/abe1d3a4f89bb4c3689f94046ac861062a1906f3) (2025-10-20). **Bug 3:** raw $n_e$ [`ae22acb9e`](https://github.com/iterorganization/JOREK/commit/ae22acb9e9523fb6013ba835785ddbba2b92199d) (2026-02-19, a deliberate change); `c_s` form [`f599b6e75`](https://github.com/iterorganization/JOREK/commit/f599b6e7563b62aa33ed3b7302447c051c94a96e) (2022-02-07). **Bug 4:** [`c65d86d34`](https://github.com/iterorganization/JOREK/commit/c65d86d348025c019a21addd6806c6d5e03f13f6) (2025-02-10) and [`3a83a0dc7`](https://github.com/iterorganization/JOREK/commit/3a83a0dc7b148edcd8f16bdf34f63b3d265bf69d) (2025-02-11). **Bug 5:** [`93274dbdc`](https://github.com/iterorganization/JOREK/commit/93274dbdc1da2b5711bc03fdb04356ddc02dcd3b) (2017-08-07) and [`160b59b2b`](https://github.com/iterorganization/JOREK/commit/160b59b2b301beedead17f32e4bf789cf7fa153e) (2017-08-17). The cited `112f3a630` (comment cleanup), `43176ce70` (CX diagnostic), `178d27a02` (`Gamma_d` restructure, after the raw $n_e$) and `8f992d647` (spelling fix) exist but are not origins. |

---

## 1. Findings

### Independent charge draws

[`new_charge` L54–55](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_ionisation_recombination.f90#L54-L55) tests separate random numbers for recombination and ionization. Write $a=R_\mathrm{rec}\Delta t$, $b=R_\mathrm{ion}\Delta t$, $p_r=1-e^{-a}$ and $p_i=1-e^{-b}$. Both successes cancel, so

$$P(\Delta q=0)=p_r p_i+(1-p_r)(1-p_i),\qquad P(\Delta q=+1)=(1-p_r)p_i.$$

At $(a,b)=(2,50)$ the probabilities are 0.865 and 0.135. At $(1,1)$ the probability of no net change is 0.535. The chance that the **first** event before the step ends is ionization under constant competing rates is $(1-e^{-(a+b)})b/(a+b)$, about 0.962 for the first example. The final state of a multijump process depends on subsequent rates. The discrepancy for real inputs requires a timestep convergence study. The default step is $10^{-9}$ s (`preset_parameters.f90` L889), and the `particle_imp_xpoint_600` tests use $5\times10^{-7}$ s.

### Missing binding energies

[`mod_openadas.f90` L153–179](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_openadas.f90#L153-L179) tries a full and stripped suffix, for example `ion96_n.dat` then `ion_n.dat`. If neither opens, `ad%ionisation_energy` remains unallocated. The kinetic `ics` loop has two unguarded reads when `limits` is false.

- L566 reads `q_old+1` only after `use_kin_ionisation` produces a charge increase.
- L577 reads the current charge whenever `use_kin_radiation` is enabled, even if ionization is disabled.

Accessing an unallocated array is invalid. No specific runtime failure has been reproduced. The repository's `util/fetch_openadas.sh` L13 omits these files, while the nitrogen regression cases supply `ion_n.dat`. Models 600, 750, 501 and 502 and the diagnostics check allocation.

### Wall sampling weights

`mod_particle_wall_interaction.f90` L1753–1836 uses raw electron density and corrected temperatures. The raw density was chosen deliberately in [`ae22acb9e`](https://github.com/iterorganization/JOREK/commit/ae22acb9e9523fb6013ba835785ddbba2b92199d) for consistency with model600's sheath condition. The sound speed also follows that model. The remaining concern is that an undershoot in density or an inward convective flux can produce negative `Gamma_d`. Its product with timestep and yield feeds the sampling weights in `mod_edge_elements.f90`, where negative weights can break cumulative monotonicity.

### Sparse configuration slots

`generate_part_groups_in_use` writes IDs in their original slots in a fixed 20-entry array (`phys_module.f90` L1164). With only slots 1 and 3 configured, the active count is two, yet slot 2 remains `'non'`. Matching the first two entries encounters 18 unused configurations with that ID. Startup stops with a duplicate-ID message. All writes are within bounds.

### Hermite–Birkhoff restart search

The initializer of `flip_i12` at L435 gives it implicit `SAVE`. It controls restart-file search order. In the reviewed sequence only the first call uses false (L338), with true on later calls (L356, L393), so persistence does not change that search. After a failed import, rank zero can exit at L464 before workers complete the final broadcast. The MPI runtime may terminate the job or leave workers waiting. This reader is outside `kinetic_main`.

## 2. Minimal reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_018` checks both filenames and read paths, the charge probabilities and matching of sparse versus contiguous IDs. It models these decisions without opening ADAS files or running MPI.

## 3. Proposed fixes

1. Validate binding-energy availability before enabling either affected energy calculation. Report the missing data explicitly across ranks.
2. For large rate-step products, sample the waiting time from the total rate and choose the event by relative rates. Recompute the rates after a jump and advance through the remaining time. Handle zero total rate without dividing.
3. Keep the fluid boundary convention. Separate signed wall fluxes from nonnegative sampling weights and check cumulative monotonicity.
4. Compact active IDs while retaining the map to configuration slots, or diagnose gaps directly. Set the restart preference on each call and propagate import failures consistently across ranks.
