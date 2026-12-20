# PART-048: A kinetic restart omits impurity electrons from the first resumed reactions

| Field | Value |
|---|---|
| **Bug ID** | `PART-048` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. Stopping and resuming a coupled calculation changes the surviving neutral inventory, the ion density and the energy radiated by the plasma. |
| **Category** | Kinetic particle coupling across a fluid restart |
| **Affected File(s)** | [Field import](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L393-L414), [projection initialisation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L127-L134), [reaction rates](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L404-L455), [coupling order](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L350-L419) |
| **Affected Models** | `kinetic_main` with `model600`, 1T or 2T. Verified with kinetic deuterium neutrals (`ncs`) and one nitrogen group (`ics`). |
| **Trigger Conditions** | Restart both fluid and particles after a nonzero kinetic impurity charge has been projected. Neutral markers must sample that charge where ionisation or line radiation is active. |
| **Git Provenance** | [`28b01c20f`](https://github.com/iterorganization/JOREK/commit/28b01c20f3d07a6c87f3b4919abb3fd67aa2dcad) includes the charge sum in the electron density. The [field reader](https://github.com/iterorganization/JOREK/commit/4b2dc8da6aa489eb981549d5d1657a04664fb813) and [projection initialisation](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) explain how this state is lost. |

## 1. The same checkpoint gives two reaction rates

In a closed circular plasma, let singly charged nitrogen supply as many electrons as the initial deuterium ions. After one fluid interval the checkpoint contains the expected nitrogen charge density. An uninterrupted 1T calculation ionises $6.3403\times10^{18}$ deuterium atoms during the second interval. A calculation that resumes from the matching fluid and particle checkpoints ionises $3.3326\times10^{18}$. Both runs complete and both conserve the sum of neutral and ionised deuterium. The reaction rate has changed.

The [X-point regression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L140-L178) includes deuterium ionisation, line radiation and kinetic nitrogen. Its [restart procedure](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/settings.sh#L41-L45) enables both restart flags. The measurements below isolate this sequence with fixed nitrogen charge states, implicit Euler and hydrogen 96 data. They quantify a controlled example only.

## 2. The charge is present in the file and absent from the particle calculation

1. [By default](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L631), JOREK exports the auxiliary fields. The [fluid writer](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_export_restart.f90#L628-L634) saves the projected charge in `aux_values`. Its component follows the [kinetic group mapping](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L421-L434).
2. The [driver](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L115-L134) reads the fluid and particle files. The [field reader](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L393-L414) omits the optional auxiliary node list. The [importer](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/mod_import_restart.f90#L1249-L1260) requires that argument to recover the auxiliary data. The [fresh feedback projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L234-L251) starts with [zero nodal values](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_project_particles.f90#L127-L134).
3. At each particle push JOREK [interpolates the prior projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L404-L415). For impurity charge density $q_{imp}$ in elementary charges per cubic metre, it uses $n_e=n_i+\max(0,q_{imp})$. Until the [next projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L405-L419), the restarted calculation therefore uses only $n_i$. Restoring the nitrogen markers alone leaves this interpolated field empty throughout the first resumed fluid interval.

For a deuterium marker of weight $w$ in the deterministic branch, the [ionised weight and line power](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L428-L455) are

$$
\Delta w = w\left[1-\exp(-n_e S_{\rm CD}(n_e,T_e)\Delta t_p)\right], \qquad
P_{\rm line}=w n_e P_{\rm LT}(n_e,T_e).
$$

Both rate coefficients depend on electron density. The difference enters the [feedback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L503-L546) and the [fluid density update](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1681-L1683). Even if the next projection restores the correct charge, the code now evolves different marker weights and plasma fields.

## 3. Measurements and duration

The [reproduction procedure](../verification/kinetic_recombination/restart_charge.md) compares matched step indices in both temperature models. All rows use a 0.5 μs fluid interval. The ratio is the nitrogen charge density divided by the **initial** deuterium ion density of $5\times10^{19}$ m⁻³. Counts are in $10^{18}$ atoms during the first resumed interval. Line powers are in MW.

| Model | Ratio | Uninterrupted count | Restart count | Reduction | Uninterrupted power | Restart power |
|---|---:|---:|---:|---:|---:|---:|
| 1T | 1 | 6.34027 | 3.33258 | 47.44% | 21.2745 | 11.7821 |
| 2T | 1 | 6.33763 | 3.33093 | 47.44% | 21.2664 | 11.7775 |
| 1T | 0.1 | 3.65980 | 3.33258 | 8.94% | 12.7793 | 11.7821 |
| 2T | 0.1 | 3.65802 | 3.33093 | 8.94% | 12.7744 | 11.7775 |

With neutral nitrogen the restart difference vanishes. At ratio one, halving the fluid and particle intervals gives 50.71% less ionisation on restart in both models. Taking four particle steps within the original fluid interval still gives 47.44% less ionisation. Copying **only** the saved nitrogen charge into the projection before the first resumed push recovers the uninterrupted neutral count, line power and every element of the fluid `values` array in both builds.

**How long does the change last?** A separate run stopped after step 3 and resumed through step 8. By step 8 the restarted 1T run still had $5.1934\times10^{17}$ neutral atoms against $3.9120\times10^{17}$ in the continuous run. Its line power was then **higher**, 1.20336 MW against 0.906412 MW, as more neutrals had survived. The cumulative ionisation shortfall over those five intervals was 2.56% in 1T and 2.57% in 2T. This finite test cannot establish a permanent bias.

## 4. Correction and regression test

On a compatible restart restore the prior projected charge of each kinetic impurity group before particle evolution. Match the group, mesh, Fourier modes and local node ownership. Keep the new source accumulators empty. Reprojecting instantaneous markers can differ from restoring the previous interval average when particles move or change charge. Specify how to handle older files or incompatible mappings and report any fallback.

Compare the uninterrupted and split trajectories at the first resumed interval and several intervals later. Check charged and neutral controls, particle subcycling, group reordering and MPI partition changes. The single-rank control here only covers an unchanged mesh and a single impurity group.
