# PART-034: Wall-load examples can lose boundary trials and freeze field time, and two diagnostics misreport flux data

| Field | Value |
|---|---|
| **Bug ID** | `PART-034` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. These standalone examples can misclassify wetted triangles near the grid boundary and reverse the sign of a histogram. The default targets, `kinetic_main` and regression tests omit these drivers. |
| **Category** | 3D Wall Heat-Load, Radial $\mathbf{E}\times\mathbf{B}$ Transport, & Volume Postprocessing Drivers (`particles/examples/`) |
| **Affected File(s)** | [particles/examples/fluid_loads_on_3D_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L182-L207), [L235-L240](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L235-L240), [L261-L277](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L261-L277), [L318-L327](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L318-L327), [L374-L399](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L374-L399); [particles/examples/example_wallload.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/example_wallload.f90#L41), [L69-L76](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/example_wallload.f90#L69-L76), [L95-L147](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/example_wallload.f90#L95-L147); [particles/examples/v_ExB_hist.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/v_ExB_hist.f90#L67-L96); [particles/examples/plasma_volume.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/plasma_volume.f90#L59), [L69-L92](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/plasma_volume.f90#L69-L92) |
| **Affected Models** | Standalone example programs: `fluid_loads_on_3D_wall` (documented in `docs/diagnostics/fluid_wall_load.md`), `example_wallload` (cited as an example script in `docs/howto/particles_wall_load.md`), `v_ExB_hist` and `plasma_volume` (undocumented). Each must be built explicitly (`make <name>` or `make all`). |
| **Trigger Conditions** | Only when the user builds and runs these programs by hand; the settings are hard-coded parameters (e.g. `tstep_field = 1.d-2`, `map_wall_to_JOREK_bnd = .true.`, `above_xpoint_only = .true.`), not namelist switches. |
| **Git Provenance** | Trial push [`121f64b81`](https://github.com/iterorganization/JOREK/commit/121f64b8137564e90c1779748e7d3e6f88a73d23) (2024-04-10, then in `example_wall_wetted_area.f90` with a `1e-2` step), cut to `1e-3` in [`35d3face5`](https://github.com/iterorganization/JOREK/commit/35d3face5ed62c37621919df9db85916c8013f4e) (2024-04-11); file renamed in [`8473f4029`](https://github.com/iterorganization/JOREK/commit/8473f4029646510b1b344e1926a4ff2ab9d64954) (2024-07-21, which also added the `ASIN`); step rewritten as `tstep_field*0.1d0` in [`f4922d9b3`](https://github.com/iterorganization/JOREK/commit/f4922d9b346c891fcc65f99593028dc0b7f68c6d) (2024-08-13). `>`/`<` asymmetry [`5da92efc3`](https://github.com/iterorganization/JOREK/commit/5da92efc3a0f7e7a89e6353a444fd0d0619fb646) (2024-07-19); `map_wall_to_JOREK_bnd` and the `find_RZ` branch [`0a751b06b`](https://github.com/iterorganization/JOREK/commit/0a751b06b1d0b4e891946b47697723d47eddfb51) (2024-07-24). `example_wallload` [`f0dfeb3b1`](https://github.com/iterorganization/JOREK/commit/f0dfeb3b11a3a23e2d4c70b438d93db1ecf33e27) (2022-11-11). `v_ExB_hist` minus sign and `plasma_volume` [`b2a84d961`](https://github.com/iterorganization/JOREK/commit/b2a84d96109f8b1b212cb6c0eecde516ce4c5a2c) (2017-11-19); the first version [`18fc967ca`](https://github.com/iterorganization/JOREK/commit/18fc967ca839a6159fab38ddf2bc581769290dfe) had a `+` sign and no factor R. |

---

## 1. Findings and scope

### Wall tracing near the edge of the grid

`fluid_loads_on_3D_wall` advances `particles(j)` in place at line 186 to choose the sign of the tracing direction from a displacement and the wall normal. The positive trial spans `0.1 * tstep_field`, or **1 mm along the unit field direction**. An outward trial crossing the mesh boundary can leave the particle lost before line 197 attempts the reverse direction. Line 204 then exits with no traced distance. A wetted triangle can thus receive zero load.

The wall is meant to lie inside the grid. In a planar example with a field component of 0.03 along the boundary normal, the trial reaches only 30 µm in that direction. The affected fraction depends on the geometry and is unknown.

The count and output loops require `l_part > l_par_min` (237, 376), while the fill loop skips only `l_part < l_par_min` (264). An extra entry would require exact equality to `4.9d0`. The unchecked `find_RZ` failure at lines 320–326 is unreachable with `map_wall_to_JOREK_bnd = .true.`. At line 393 roundoff can put a normalized dot product just outside the `ASIN` domain.

### Time sampling in `example_wallload`

For one interval to the configured stop, `nint(7e-4/1e-12)` gives **700 million substeps**. The guiding-centre and full-orbit loops (111, 131) pass the same `sim%time` to every substep. Line 145 updates it after the loops. This freezes the time argument of the interpolated fields. A static field gives the same values either way. The time arguments are read-only and the OpenMP threads do not race on time.

### Radial velocity and volume output

In the [reduced field convention](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L189-L193), $B_R=\psi_Z/R$ and $B_Z=-\psi_R/R$. Thus $\nabla_{\rm pol}\psi_N=R(-B_Z,B_R)/(\psi_X-\psi_{\rm axis})$. The extra minus at `v_ExB_hist.f90` line 87 mirrors the histogram of $\mathbf v_{E\times B}\cdot\nabla\psi_N$. Uniform sampling in R and Z gives an area sample. A volume histogram would require a separate weighting choice.

`plasma_volume` allocates `psi_norm` at line 59. Draws outside the mesh and those below the selected X-point can skip the assignment (77, 80). The program writes every slot to `psi.h5`, including undefined values. It computes no volume count itself. The effect on downstream estimates depends on the rejected samples and how readers treat them.

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_034` checks the trial reach in a planar field, a static and a linearly varying time profile, and the sign of the radial flux velocity. It makes no assumption about the contents of uninitialised storage.

## 3. Fix Proposals

1. Choose the direction from the field and the wall normal in a common basis, or probe a copy and retain the original state. Use the same strict wetted criterion in every loop, handle failed lookups when direct mapping is enabled, and bound the angle argument after checking the field magnitude.
2. Pass a private start time `sim%time + (k-1)*timesteps(i)` to each substep. Test with time-varying snapshots.
3. Remove the extra minus from `grad_psi`. Write a validity mask for volume draws or initialise rejected slots to a quiet NaN and have readers explicitly exclude them. A negative sentinel could pass a $\psi_N<1$ cut.
