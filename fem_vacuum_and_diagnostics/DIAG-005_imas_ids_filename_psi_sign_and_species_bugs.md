# DIAG-005: IMAS `jorek2_IDS` & `mod_jorek2IMAS` — `projections00001.h5.h5` Abort, Constant `time_SI`, Missing `fact_psi = -2*pi` & Inverted `critical_type`, Flipped Vacuum Sine Handedness, & `ion(2)` Double-Allocation

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-005` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — Tier 2 (`UTILITY / IMAS`: Guaranteed Abort on Radiation-Only Export, $-2\pi$ Flux/Critical-Point Inversion, Reversed 3D Vacuum Handedness, & Species Crash)** |
| **Category** | IMAS IDS Export (`communication/IMAS/`) |
| **Affected File(s)** | [communication/IMAS/jorek2_IDS.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/jorek2_IDS.f90#L218-L226), [L245](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/jorek2_IDS.f90#L245), [L319](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/jorek2_IDS.f90#L319); [communication/IMAS/mod_jorek2IMAS.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L544), [L1307-L1344](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L1307-L1344), [L1674-L1696](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L1674-L1696), [L2315-L2320](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/communication/IMAS/mod_jorek2IMAS.f90#L2315-L2320) |
| **Affected Models** | IMAS IDS exporter `jorek2_IDS` (**Utility / IMAS only** — not called during `jorek2_main`) |
| **Trigger Conditions** | Exporting IMAS IDSs (`rad_only_projections_h5=.true.`, equilibrium/wall IDSs, vacuum field extension, or multi-species impurities with `index_main_imp > 1`) |
| **Git Provenance** | IMAS exporter (`communication/IMAS/`, [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Proofs

1. **Guaranteed `projections00001.h5.h5` Abort & Constant `time_SI` (`jorek2_IDS.f90:L218-226, L245, L319`):**
   - Under `rad_only_projections_h5 .and. export_radiation`, `L219` formats `name_proj = 'projections00001.h5'` (including `.h5`), then `L319` calls `import_hdf5_restart_aux(..., trim(name_proj) // '.h5', ...)` — trying to open **`projections00001.h5.h5`** and always aborting!
   - `L245` computes `time_SI = t_start * fact_time` (`fact_time = 1.d0`) from `jorek_restart.h5`'s normalized `t_start` **before** `L319` reads the slice's SI time from `projections*.h5`, stamping every IDS slice with the same wrong constant time.
2. **Missing `fact_psi = -2*pi` & Inverted `critical_type` (`mod_jorek2IMAS.f90:L544, L1674-1696`):**
   - `contour_tree%node(1..3)%psi` (`L1681, 1691, 1696`) and `wall_ids%...%psi(1)%values(i)` (`L544`) omit `* fact_psi` (`-2*pi`), disagreeing by a factor of **$-2\pi$** with every other $\psi$ field in the IDSs (`L1199-1207`)!
   - Because `fact_psi = -2*pi < 0` flips the sign of $\psi$, `L1674-1678` (`if (ES%axis_is_psi_minimum) critical_type = 0 else 2`) labels an IMAS flux **maximum** as a minimum (`0`) and vice versa!
3. **Missing `fact_phi_dir = -1` on Vacuum Sine Harmonics (`mod_jorek2IMAS.f90:L2315-2320`):**
   `fill_values_harmonics_simple` (used by `fill_fields_vacuum_extension` for vacuum $B_R, B_Z$) fails to multiply odd-indexed (`itor > 1 .and. mod(itor, 2) == 1`) sine harmonics by `fact_phi_dir = -1` (unlike `fill_values_coefficients` at `L2215-2221`), reversing toroidal handedness for all non-axisymmetric vacuum fields!
4. **`ion(2)` Double-Allocation / Overwrite (`mod_jorek2IMAS.f90:L1307-1344`):**
   `i_ion_imp = 2` is allocated at `L1308`, then `L1326-1331` sets `index = 1` and increments `index = 1 + index` **before** `if (i == index_main_imp) cycle`. Whenever `index_main_imp > 1` (e.g. `2`), `i = 1` produces `index = 2 == i_ion_imp`, crashing with double allocation or overwriting the main impurity species (and incrementing `index` even when `nimp_bg(i) <= 1.d-16`, leaving unallocated gaps).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_005`).

---

## 3. Fix Proposals

1. In `jorek2_IDS.f90`: omit `.h5` from `name_proj` at `L219` (append `.h5` only in `inquire`), import `projections*.h5` before setting `time_SI`, and compute `time_SI` from the projection file's timestamp.
2. In `mod_jorek2IMAS.f90`: multiply `L544, 1681, 1691, 1696` by `fact_psi` and invert `critical_type` when `fact_psi < 0`; multiply odd sine harmonics by `fact_phi_dir` in `fill_values_harmonics_simple`; initialize `index = i_ion_imp` and check `i /= index_main_imp .and. nimp_bg(i) > 1.d-16` before incrementing `index`.
