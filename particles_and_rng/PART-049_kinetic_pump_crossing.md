# PART-049: The kinetic pump tests the end of the particle step beyond the wall

| Field | Value |
|---|---|
| **Bug ID** | `PART-049` |
| **Status** | Open at [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |
| **Severity** | **Critical (T0)**. An accepted trajectory can avoid pumping at a pump or lose particles at a reflecting wall. This changes the neutral inventory. |
| **Category** | Kinetic boundary conditions and particle balance |
| **Affected File(s)** | [Particle motion](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L691-L700), [boundary coordinates](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_find_rz_nearby.f90#L119-L137), [wall action selection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1304-L1321) |
| **Affected Models** | `kinetic_main` with a local pump. Reproduced for kinetic deuterium in `model600` with both 1T and 2T. |
| **Trigger Conditions** | A particle crosses the mesh boundary. Its wall contact and the endpoint of the full step lie on opposite sides of the pump polygon. The wall also has a different action outside the polygon. |
| **Git Provenance** | [`d7f1698c3`](https://github.com/iterorganization/JOREK/commit/d7f1698c3f6fa5d81804c54d1cde0fb08042faeb) contains the polygon test before the conversion to wall coordinates. |

## 1. The wall hit and the end of the step select different actions

The [kinetic X-point case](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L156-L163) has global reflection and a local pump with a weight factor of 0.7. A neutral that strikes the pump should lose 30% of its weight in the deterministic branch. The [action priority](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L34-L40) gives the pump precedence over reflection.

After the [push](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L691-L700), `find_RZ_nearby` treats the [trial position as input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_find_rz_nearby.f90#L49-L56). It stores the [boundary element with negative sign and the local coordinates](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_find_rz_nearby.f90#L119-L137). The marker still carries the trial $(R,Z)$ beyond the boundary. The [polygon test](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1309-L1318) uses this trial position. Only after accepting an action does the code convert the local coordinates back to a wall position.

The [pump and reflection yields](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1421-L1444) are 0.7 and 1 in this example. The [weight update](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1500-L1517) changes the live marker. A correctly reconstructed contact in the output can therefore coexist with the wrong outgoing weight.

## 2. A controlled crossing in both directions

The [experiment](../verification/kinetic_pump/README.md) uses the [0.5 μs target particle step](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/particle_imp_xpoint_600/input#L19), local pump and global reflection from the X-point input on a separate circular mesh. A packet of 32 identical deuterium markers represents $3.2\times10^{15}$ atoms. The ballistic trajectory crosses the bicubic boundary after 0.14685 μs at $Z=-0.248851$ m. JOREK places the returned particle at $Z=-0.248822$ m. Both positions lie more than 4.8 mm below the polygon edge at $Z=-0.244$ m. The trial endpoint at $Z=-0.238256$ m lies above it.

| Portion of wall covered by pump | Expected loss | 0.5 μs | 0.25 μs | 0.5 μs using saved contact |
|---|---:|---:|---:|---:|
| Below the edge, including the hit | 30% | 0% | 30% | 30% |
| Above the edge, excluding the hit | 0% | 30% | 0% | 0% |
| Both points inside | 30% | 30% | — | 30% |
| Both points outside | 0% | 0% | — | 0% |

In each reversed decision the error is $9.6\times10^{14}$ atoms. The measured pump count and the weight remaining in the particle checkpoint agree. Moving the same hit to step 4 reproduces the missed loss, and the extra weight remains at step 5. The 30 percentage points describe this packet of trajectories. The overall exhaust error depends on the distribution of crossings near pump edges.

## 3. Correction and regression test

Interpolate the saved contact from the boundary element and local coordinates into temporary variables before selecting the wall action. Preserve the negative element flag until an action accepts the particle. Use the same contact for the polygon test and the return to the mesh. The [control](../verification/kinetic_pump/contact.py) changes only the coordinates passed to the polygon test.

Check both mask orientations, a delayed crossing and agreement between the outgoing marker weight and the pump count. Refining the step removes this particular overshoot but a shorter step can still put a different crossing on the wrong side of an edge. Test the classification at a fixed physical contact.
