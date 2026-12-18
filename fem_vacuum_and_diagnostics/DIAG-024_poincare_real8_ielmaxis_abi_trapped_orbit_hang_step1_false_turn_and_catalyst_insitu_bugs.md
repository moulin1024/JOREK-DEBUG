# DIAG-024: `diagnostics/poincare.f90` `real*8` `ielmaxis` ABI Mismatch, Infinite Hang on Trapped Orbits, & Step-1 False Midplane Turn, Plus ParaView Catalyst 2 Hardcoded Offline Paths, Multi-Rank Blueprint Failure, & 65 KB NUL `catalyst_scripts`

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-024` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`diagnostics/poincare.f90` Passes 8-Byte `real*8 :: ielmaxis` to 4-Byte `integer` in `find_axis`, Hangs Indefinitely on Banana-Trapped / Off-Midplane Island Orbits, Records a False Outer-Midplane Crossing on Step 1, & Clobbers HDF5 Across MPI Ranks; & ParaView Catalyst 2 `slice_rho.py:54` Hardcodes 51 Private Offline `.vtpd` Paths Instead of `TrivialProducer`, Fails `BlueprintMesh::verify` on All MPI Worker Ranks `my_id > 0`, Leaves 65 KB `catalyst_scripts` Uninitialized, & Truncates `c_null_char` at 12 Chars)** |
| **Category** | Kinetic/Field-Line Poincaré Postprocessor & ParaView Catalyst 2 Live In-Situ Pipeline (`diagnostics/poincare.f90`, `diagnostics/mod_catalyst_adaptor.f90`, `diagnostics/catalyst_adaptor.cpp`, `diagnostics/catalyst/slice_rho.py`) |
| **Affected File(s)** | [diagnostics/poincare.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/poincare.f90#L50-L60), [L121-L123](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/poincare.f90#L121-L123), [L137-L221](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/poincare.f90#L137-L221), [L272-L283](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/poincare.f90#L272-L283), [L334-L370](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/poincare.f90#L334-L370), [L430-L445](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/poincare.f90#L430-L445); [diagnostics/catalyst/slice_rho.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/catalyst/slice_rho.py#L53-L56); [diagnostics/catalyst_adaptor.cpp](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/catalyst_adaptor.cpp#L18-L23), [L66-L154](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/catalyst_adaptor.cpp#L66-L154); [diagnostics/mod_catalyst_adaptor.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_catalyst_adaptor.f90#L19), [L60](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_catalyst_adaptor.f90#L60), [L72-L76](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_catalyst_adaptor.f90#L72-L76), [L95-L105](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_catalyst_adaptor.f90#L95-L105) |
| **Affected Models** | Standalone `poincare` tracer (`diagnostics/poincare.f90`) & all `-DUSE_CATALYST` live in-situ runs (`jorek2_main.f90:579, 627, 919, 1175`) |
| **Trigger Conditions** | Running `poincare` (especially with trapped guiding centers or MPI) or compiling/running JOREK with `-DUSE_CATALYST` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

*(Strictly distinct from [DIAG-004](DIAG-004_vtk_3d_helicity_flip_solcurrent_spitzer_and_q_tracers.md) §1.3, which covers `diagnostics/jorek2_poincare.f90`.)*

### 1.1 `diagnostics/poincare.f90` (5 Defects)
1. **ABI Type Mismatch in `find_axis` (`L59, L121-L122`):** Declares `real*8 :: ielmaxis` (8-byte IEEE-754 double) and passes it to external `find_axis(..., i_elm_axis, ...)` expecting 4-byte `integer, intent(out)`.
2. **Infinite Hang on Trapped / Off-Midplane Island Orbits (`L137, L158, L194, L334-L336`):** `do while (finished < nprt)` terminates a confined marker (`i_elm > 0`) *only* when `ncross(iprt) >= norb`, where `ncross` increments solely on outer-midplane crossings (`x(1) > raxis` and $Z$ crosses $Z_{\text{axis}}$) with no step cap — hanging forever whenever any guiding center is banana-trapped above/below $Z_{\text{axis}}$ (or bounces on the HFS) or a field line is trapped in an off-midplane island lobe.
3. **Deterministic Step-1 False Midplane Crossing & Mixed-Kind `sign(1.0, ...)` (`L272, L282, L335`):** Markers initialize at `zprev = zaxis` (`zprev - zaxis = +0.0d0`, `sign = +1.0`) and `x(1) > raxis`; every marker moving initially downward (`x(2) < zaxis`) triggers `sign(1.0, x(2)-zaxis) /= sign(1.0, +0.0d0)` on **Step 1** (`ncross = 1`), and `sign(1.0, real8)` violates ISO Fortran kind matching without `-fdefault-real-8`.
4. **Uninterpolated Post-Step Scatter, Ring-Buffer Overwrite, Meters-vs-Seconds `mileage`, & HDF5 Clobber (`L93, L167, L339-L370, L430-L445`):** Records raw post-step `(R, Z, phi)` instead of interpolating to $\phi = 2\pi k$ ($\sim 18.7\,\text{cm}$ scatter/step at default `tstep = 1e-8 s, E = 1 keV`), wraps `nextslot` to `1` when $q > 19$, accumulates chord length `[m]` instead of documented `[s]` for particles (`L167`), uses `mod` instead of `modulo` (`L430`), checks `hdferr > 0` instead of `hdferr < 0` (`L441`), and truncates `poincare.h5` concurrently on all MPI ranks.

### 1.2 ParaView Catalyst 2 In-Situ Pipeline (`slice_rho.py`, `catalyst_adaptor.cpp`, `mod_catalyst_adaptor.f90`)
1. **Hardcoded Private Offline `.vtpd` Paths in Shipped In-Situ Script ([diagnostics/catalyst/slice_rho.py:L54](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/catalyst/slice_rho.py#L53-L56)):** Referenced by `namelist/model199/intear_with_catalyst:104`, `slice_rho.py:54` instantiates `XMLPartitionedDatasetReader` with 51 hardcoded `/home/<user>/rds/.../datasets/grid_000000.vtpd`..`grid_000050.vtpd` paths instead of `TrivialProducer(registrationName='grid')`, failing immediately on every machine outside that private scratch directory.
2. **Multi-Rank MPI (`n_mpi > 1`) Worker Blueprint Failure & Missing-Fields Schema Mismatch (`catalyst_adaptor.cpp:L66-L154`):** On `my_id > 0`, `catalyst_get_params` is skipped (`nnos = nel = 0`), binding null `std::vector::data()` pointers into Conduit and omitting `mesh["fields"]` (`if (my_id == 0)` at `L131`), so `BlueprintMesh::verify` (`L149`) fails on every worker rank at every step and partition schemas mismatch across MPI ranks.
3. **Uninitialized 65 KB `catalyst_scripts` & 12-Char `c_null_char` Truncation (`mod_catalyst_adaptor.f90:L19, L72-L76, L95-L105`):** `character(len=65536) :: catalyst_scripts` lacks `= ''` (emitting 65,536 raw NUL bytes in `mod_log_params.f90:1285` and omitted from `&in1` in 20/21 models); `character(len=12) :: trimmed_name` truncates `// c_null_char` on variable names $\ge 12$ chars (`std::string(name)` C++ stack over-read); `catalyst_nsub = 1` divides `0.0/0.0 = NaN`; and AMR parent elements (`n_sons /= 0`) and 3D stellarator `interp_RZP` are unhandled.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_024`).

---

## 3. Fix Proposals

1. In `diagnostics/poincare.f90`, declare `integer :: ielmaxis`, test `(zprev - zaxis)*(x(2) - zaxis) < 0.d0` with `1.0d0` and a `max_steps` cap, linearly interpolate crossings to $\phi = 2\pi k$, use `modulo`, check `hdferr < 0`, and write HDF5 on `sim%my_id == 0`.
2. Replace `XMLPartitionedDatasetReader(...)` with `TrivialProducer(registrationName='grid')` in `slice_rho.py:54`, initialize `catalyst_scripts = ''` and widen `trimmed_name` to `len=36` in `mod_catalyst_adaptor.f90`, guard `catalyst_nsub >= 2` + AMR parents, and populate matching `fields` schemas across all MPI ranks in `catalyst_adaptor.cpp`.
