# DIAG-017: `util/IMAS/JOREK2IDS` `dR/ds`-as-`Z` Geometry Corruption, Broken `coefficients` Shape Crash, Missing SI/COCOS Scaling, `1.63e16` Periodic Bezier Explosion, & `33%`–`56%` Lagrange-as-Bernstein Error

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-017` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC` Python IMAS Pipeline `util/IMAS/JOREK2IDS/`: `jorekHDF5toIDS.py` Writes `dR/ds` Instead of `Z` Into 0D Geometry for All Modern `rst_hdf5_version=2` Files, Writes Incompatible `(n_tor, 4*n_nodes)` `coefficients` Crashing Companion `IDS_to_VTK.py`, Emits Raw Code Units Without SI/COCOS Conversion, & Crashes `n_var < 7` Models; `IDS_to_VTK.py` Crashes on Any `-p/--phi` (`type=list`), Writes Uninitialized `xyz[:,2]`, Explodes Periodic Mid-Plane Control Points by `1.63×10¹⁶` at Default `n_plane=3`, Feeds Lagrange Samples to Bernstein-Bezier VTK Cells [`33.3%`/`55.6%` Error], Reverses COCOS Toroidal Handedness, & Has 2 Wrong Analytical Basis Derivatives)** |
| **Category** | IMAS GGD Export & VTK Conversion Tools (`util/IMAS/JOREK2IDS/jorekHDF5toIDS.py`, `util/IMAS/JOREK2IDS/IDS_to_VTK.py`) |
| **Affected File(s)** | [util/IMAS/JOREK2IDS/jorekHDF5toIDS.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/jorekHDF5toIDS.py#L63), [L106](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/jorekHDF5toIDS.py#L106), [L130-L139](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/jorekHDF5toIDS.py#L130-L139), [L269-L324](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/jorekHDF5toIDS.py#L269-L324); [util/IMAS/JOREK2IDS/IDS_to_VTK.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/IDS_to_VTK.py#L35-L40), [L59-L96](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/IDS_to_VTK.py#L59-L96), [L198-L342](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/IDS_to_VTK.py#L198-L342), [L400](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/IDS_to_VTK.py#L400), [L432](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/IMAS/JOREK2IDS/IDS_to_VTK.py#L432) |
| **Affected Models** | All JOREK models exported or visualized through `util/IMAS/JOREK2IDS/` *(distinct from Fortran `DIAG-005` and `imas2jorek.py` `DIAG-015`)* |
| **Trigger Conditions** | Unconditional on every `rst_hdf5_version == 2` file (`jorekHDF5toIDS.py`), running the two-step pipeline into `IDS_to_VTK.py`, passing `-p`/`--phi`, or running `IDS_to_VTK.py` with periodic `phi=[0, 360]` or `--bezier True` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `util/IMAS/JOREK2IDS/jorekHDF5toIDS.py` (5 Bugs)
1. **Swapped index writes `dR/ds` instead of `Z` into 0D node geometry (`L130-L139`)**: For 4D `x` `(n_dim=2, n_degrees=4, n_coord_tor, n_nodes)` (every default `rst_hdf5_version == 2` file since Feb 2021), `z0 = x[0, 1, 0]` reads dim `0` (`R`) degree `1` (`dR/ds`) instead of `x[1, 0, 0]` (`Z`), garbling every node's `[R, Z]` geometry.
2. **Incompatible `coefficients` shape `(n_tor, 4*n_nodes)` crashes `IDS_to_VTK.py` (`L314-L322`)**: Swaps axes `(4, n_tor, n_nodes) -> (n_tor, 4, n_nodes)` and reshapes to `(n_tor, 4*n_nodes)` instead of IMAS GGD's `(n_tor*n_nodes, 4)` (expected by `mod_jorek2IMAS.f90:2198-2224` and `IDS_to_VTK.py:180-187`). Running the documented pipeline computes `n_tor = int(n_tor / n_nodes) = 0` and crashes `IDS_to_VTK.py:185` with `ValueError`.
3. **Missing SI unit scaling & COCOS sine-mode flip (`L278-L308`)**: Converts `time` to SI (`L275-L276`) but writes all 7 fields (`psi, u, j, w, rho, T, v_par`) in raw normalized JOREK code units into SI-labeled IMAS IDS slots (omitting `±2*pi` on `psi`, `rho0`, `0.5/(e*mu0*n0)` on `T -> Te`, `1/sqrt(mu0*rho0)`, and `fact_phi_dir = -1` on sine modes).
4. **Hardcoded `values[6]` crashes on `n_var < 7` (`L106, L269, L308`)**: Ignores `n_var` and immediately raises `IndexError` on `model199` (`n_var = 6`) and `model001–004` (`n_var = 2..4`).
5. **CLI `--occurrence` parsed (`L63`) but never passed to `data_entry.put(mhd_ids)` (`L324`)**.

### 1.2 `util/IMAS/JOREK2IDS/IDS_to_VTK.py` (7 Bugs)
1. **`--phi` uses `type=list` (`L40, L208`)**: Passing `-p 0,180` parses `['0', ',', '1', '8', '0']` and immediately crashes `L208` `phi[0] - phi[1]` with `TypeError`.
2. **Uninitialized `xyz[:, 2]` memory in `--bezier False` (`L79-L82, L96`)**: Allocates `np.empty((len(xyz0), 3))` and only populates `0:2`, writing heap garbage/`NaN` into VTK Z-coordinates.
3. **Broken rational Bezier 3D geometry for periodic `phi=[0, 360]` (`L198-L210, L251-L275`)**: `phis = linspace(0, 360, num=n_plane, endpoint=False)` spaces planes by `360 / n_plane`, yet `alpha = (phi[1] - phi[0]) / (n_plane - 1)` divides by `n_plane - 1`! At default `n_plane = 3` (`-> 5`) and `phi = [0, 360]`, `alpha = 90°`, `w = cos(90°) = 6.12e-17`, exploding all mid-plane control points by **`1/w = 1.63×10¹⁶`** (and at `n_plane = 2 -> 3`, `w = -1` inverts them through the origin). Also `range((n_plane - 1) // 2)` omits the closing `360/n_plane`-degree wedge.
4. **Lagrange sample values attached as Bernstein-Bezier `PointData` (`L301-L307`)**: Uniform 4×4 samples `f(0), f(1/3), f(2/3), f(1)` are assigned directly to `VTK_BEZIER_QUADRILATERAL`/`HEXAHEDRON`, which interpolates in the Bernstein basis! For $f(s) = 4s(1-s)$ (exact peak `1.0`), VTK evaluates `2/3 = 0.6667` (**`-33.3%` amplitude error**, boundary slope `8/3` vs `4` breaking $C^1$); for 2D $16s(1-s)t(1-t)$, peak error is **`-55.6%`** (`4/9` vs `1.0`).
5. **Reversed toroidal handedness vs COCOS 11/17 (`L237-L239, L330-L342`)**: Embeds `(R cos phi, Z, +R sin phi)` (clockwise `+phi` from above, left-handed `(R, phi, Z)`) on right-handed COCOS IDSs from `mod_jorek2IMAS.f90`, flipping non-axisymmetric helicity.
6. **Two wrong analytical derivatives (`L400, L432`)**: `basis_functions_s[0][3]` writes `(-1 + s)**2` instead of `(-1 + s)*s` (`+1.57729` vs `-0.92635` at `(0.37, 0.61)`); `basis_functions_t[2][1]` has an extra minus sign (`+0.30045` vs `-0.30045`).
7. **Single-slice `TimeValue` dropped (`L66`: `all(ids.time == ids.time[0])` is always `True` for `len == 1`) & `--occurrence` ignored (`L35, L59, L142`)**.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_017`).

---

## 3. Fix Proposals

1. In `jorekHDF5toIDS.py`: change `L133` to `z0 = x[1, 0, 0]`; transpose `values` to `(n_tor, n_nodes, 4)` and reshape to `(n_tor * n_nodes, 4)`; apply SI & COCOS factors from `mod_jorek2IMAS.f90`; guard variable loops by `n_var` / `jorek_model`; pass `occurrence=args.occurrence`.
2. In `IDS_to_VTK.py`: parse `--phi` with `nargs=2, type=float`; use `np.zeros` for `xyz`; for periodic tori use `n_plane = 2 * n_seg` (`alpha = 360 / (2 * n_seg) < 90°`) and wrap the closing wedge back to plane `0`; convert Hermite scalar DOFs `(u, u_s, u_t, u_st)` to Bernstein control values just like `xy`; embed `(R cos phi, Z, -R sin phi)` for right-handed IMAS COCOS; fix `L400`/`L432`; check `len(ids.time) > 1` on `L66`.
