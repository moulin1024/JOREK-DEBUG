# CORE-015: Inconsistent grid failure handling across ranks and nonportable termination status

| Field | Value |
|---|---|
| **Bug ID** | `CORE-015` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Core Main Loop Signal Handling & Grid Validation (`tools/set_trap_sigterm.c`, `jorek2_main.f90`, `grids/grid_utils/check_grid.f90`, `grids/grid_utils/create_polar_lines.f90`) |
| **Affected File(s)** | [grids/grid_utils/check_grid.f90:27-80](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/check_grid.f90#L27-L80), [core/mod_flux_grid.f90:98-101](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_flux_grid.f90#L98-L101), [tools/set_trap_sigterm.c:19-22](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/set_trap_sigterm.c#L19-L22), [jorek2_main.f90:117-120](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L117-L120), [jorek2_main.f90:956-965](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L956-L965), [grids/grid_utils/create_polar_lines.f90:207-225](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/create_polar_lines.f90#L207-L225) |
| **Affected Models** | Main driver, checked grids and unused five-point polar helper |
| **Trigger Conditions** | A checked mesh contains a sign change or a degenerate element, or the main driver polls for termination through the C interface. |
| **Git Provenance** | [`7e7b6c6ffe`](https://github.com/iterorganization/JOREK/commit/7e7b6c6ffe533de14fce986f59c1c31d68704754) (2021-01-28), [`9ad3c78c6c`](https://github.com/iterorganization/JOREK/commit/9ad3c78c6c333ad03a2ac487e5047fedc38207a0) (2016-12-02), [`d5c19d0724`](https://github.com/iterorganization/JOREK/commit/d5c19d0724eb773f3b87475afb9c67a2e9dbe85b) (2017-10-17) |

---

## 1.1 Termination status

[The C function](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/set_trap_sigterm.c#L4-L22) returns `char` for the Boolean comparison. The [Fortran binding](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L117-L120) declares a default logical result. GNU Fortran accepted this isolated interface with a `-Wc-binding-type` warning. The default logical here occupies 32 bits. The two declarations do not define a portable interchange of Boolean values. [The main time loop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L956-L965) reduces the result with logical OR, so one incorrect true value could end the loop across all ranks. Neither a false termination nor a platform-specific failure rate was demonstrated. Use a C `int` result with `integer(c_int)`, convert it to a local default logical by comparison with zero, then reduce that logical.

## 1.2 Grid check

[Only rank zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/check_grid.f90#L27-L32) tests mesh orientation. A sign change across sampled points leads to [restart export and a local stop](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/check_grid.f90#L62-L80). The [initial check](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L416-L422) skips `RZ_grid_inside_wall`. [Flux-grid construction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_flux_grid.f90#L96-L103) checks again immediately before boundary broadcast. Nonroot ranks can therefore enter a collective that root never reaches. A launcher may instead terminate the job. No hang is inevitable. Broadcast a failure flag and perform a coordinated exit.

The strict product test rejects samples (−1, 1) but passes (0, 1) and (0, 0). A collapsed element with a zero determinant at every quadrature point passes even though [matrix terms](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L518-L525) divide by that determinant. Check finite values and a scale-aware minimum magnitude at integration points. Preserve legitimate coordinate degeneracies outside sampled points.

## 1.3 Unused five-point helper

No caller of [`create_polar_lines_5`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/create_polar_lines.f90#L141-L149) was found at the pin. A bounds-checked call with R=1,…,5, Z=0 and all three fractions 0.1 returned consecutive endpoints 3.9 and 3.1. Segment six had controls (3.9, 3.63333, 3.96667, 4.1) and a negative initial tangent. [Use the start of segment five](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/create_polar_lines.f90#L207-L225) to end segment four, and use segment six's own endpoints for its inner controls in both coordinates.

## Git history

[`ebe5e4734f`](https://github.com/iterorganization/JOREK/commit/ebe5e4734f1612fc5fd846c31d4d884a2e3ce408) introduced the C function and a one-byte logical on 2016-12-02. [`9ad3c78c6c`](https://github.com/iterorganization/JOREK/commit/9ad3c78c6c333ad03a2ac487e5047fedc38207a0) changed only the Fortran side to default logical and MPI_LOGICAL that day. [`d5c19d0724`](https://github.com/iterorganization/JOREK/commit/d5c19d0724eb773f3b87475afb9c67a2e9dbe85b) added the helper defects on 2017-10-17. [`7e7b6c6ffe`](https://github.com/iterorganization/JOREK/commit/7e7b6c6ffe533de14fce986f59c1c31d68704754) introduced the rank guard, strict sign test and stop on 2021-01-28. [`f8b9f90d2a`](https://github.com/iterorganization/JOREK/commit/f8b9f90d2a55820146c4def4b72b42f17f77e6bc) removed an intervening axis exemption on 2022-02-15. The default logical binding persists in the 2023-01-24 develop snapshot [`5a49e77291`](https://github.com/iterorganization/JOREK/commit/5a49e77291b09375897982d56f7e01137ae91657).
