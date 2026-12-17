# DIAG-018: `util/paraview` Default 20% Missing Torus & Element-0 Corruption, Bezier Grid-Cache Break, `list > float` Plugin Crash, `install.sh` `$HOME` Install, & Legacy Reader Crashes

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-018` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`POSTPROC` ParaView HDF5 Reader & Plugin Suite: Default `jorek_read_h5.to_vtk()` Drops `288°–360°` [`20%` of Torus] & Duplicates Slab 0; Linear Periodic Drops Closing Wedge via Empty OOB Slice; 3D Bezier Loop `range(1, ...)` Corrupts Element 0 in Every Slab; Repeated `bezier=True` Call Drops `RationalWeights`/Cell Type; Same `1.63×10¹⁶` Periodic Bezier Explosion & `33.3%`/`55.6%` Bernstein Error as `DIAG-017`; `paraview_jorek_read_h5.py` Crashes with `list > float` `TypeError` on Every Interpolated Timestep & `n_var > 9` `IndexError`; `install.sh` Installs Into `$HOME` With No Args; Legacy `proj_read_h5` Unimportable `NameError`)** |
| **Category** | ParaView HDF5 Readers, Plugins, & Installer (`util/paraview/`) |
| **Affected File(s)** | [util/paraview/jorek/jorek_read_h5.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/jorek_read_h5.py#L33-L56), [L75-L213](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/jorek_read_h5.py#L75-L213), [L380-L425](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/jorek_read_h5.py#L380-L425), [L472](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/jorek_read_h5.py#L472), [L504](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/jorek_read_h5.py#L504); [util/paraview/jorek/plugins/paraview_jorek_read_h5.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/plugins/paraview_jorek_read_h5.py#L102-L107), [L194-L195](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/plugins/paraview_jorek_read_h5.py#L194-L195), [L240-L305](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/jorek/plugins/paraview_jorek_read_h5.py#L240-L305); [util/paraview/install.sh](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/install.sh#L7-L31); [util/paraview/old/paraview_proj_read_h5.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/old/paraview_proj_read_h5.py#L18-L107); [util/paraview/old/proj_read_h5.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/old/proj_read_h5.py#L17-L79), [L180](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/old/proj_read_h5.py#L180), [L278-L323](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/old/proj_read_h5.py#L278-L323); [util/paraview/old/paraview_j2p_read_h5.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/old/paraview_j2p_read_h5.py#L28-L48), [L116-L130](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/paraview/old/paraview_j2p_read_h5.py#L116-L130) |
| **Affected Models** | All JOREK models visualized in ParaView (plus `model712`/`model600`/`model750` `n_var > 9` crashes) |
| **Trigger Conditions** | Calling `jorek_read_h5.to_vtk()` with **default** arguments (`phi=[0, 360], n_plane=8, quadratic=True`), calling `to_vtk(..., bezier=True)` twice, playing interpolated timesteps in ParaView, running `./install.sh` without args, or importing `old/proj_read_h5.py` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 `util/paraview/jorek/jorek_read_h5.py` (8 Bugs)
1. **Default quadratic periodic 3D hexahedra drops `20%` of the torus (`L75, L92-L95, L380-L382`)**: With defaults `phi=[0, 360], n_plane=8, quadratic=True, bezier=False`, `n_plane` becomes `15`, `phis = [0°, 24°, ..., 336°]`, and `i_start_plane = [0, 2P, 4P, 6P, 8P, 10P, 12P]`. `if (periodic): i_start_plane[-1] = 0` overwrites the last slab `[12, 13, 14]` (`288°..336°`) with a **duplicate of slab 0** (`0°..48°`), leaving **`288°..360°` (20% of the torus) missing** while overlapping slab 0 on top of itself!
2. **Linear periodic 3D hexahedra off-by-one empty slice drops closing wedge (`L423-L425`)**: `ien` has `len(phis)` blocks (`0 .. len(phis)-1`); `i = len(phis)` slices `ien[len(phis)*n_cells:(len(phis)+1)*n_cells, 1:9]` which has shape `(0, 8)` (a silent NumPy no-op!), leaving block `len(phis) - 1` as degenerate zero-volume cells connecting plane 0 to plane 0.
3. **3D Bezier loop skips element `0` in every toroidal slab (`L146-L148`)**: `for j in range(1, np.shape(xyz)[0] // n_plane // 16):` starts at `j = 1`, leaving `ien2[0, :]` all zeros (degenerate 48-node cell collapsed to vertex 0) in every slab.
4. **Grid-caching breaks repeated `to_vtk(..., bezier=True)` calls (`L106-L113, L158-L166, L201-L213`)**: On a 2nd call with default `force_remake_grid=False`, `etype` stays `None` (falling back to linear `VTK_HEXAHEDRON`/`VTK_QUAD` on 48/16-node Bezier connectivity!), `RationalWeights`/`HigherOrderDegrees` are omitted on the new `output`, and `bezier` is missing from the `settings` cache key.
5. **Same periodic Bezier `1/cos(90°) = 1.63×10¹⁶` blow-up (`L79-L95, L130-L166`), `33.3%`/`55.6%` Lagrange-as-Bernstein scalar error (`L182-L190`), and 2 wrong basis derivatives (`L472, L504`) as `DIAG-017`**.
6. **Python 3 `raise "Error: ..."` (`L56`, raises `TypeError`), `var_names` length-9 `IndexError` on `n_var > 9` (`L33, L196`), & `float` scalar `phi` `TypeError` (`L86`: `isinstance(phi, int)`)**.

### 1.2 `util/paraview/jorek/plugins/paraview_jorek_read_h5.py` (5 Bugs)
1. **`list > float` `TypeError` on every interpolated timestep (`L102-L107, L240, L295`)**: `_get_timesteps()` returns a Python `list`, so `(self._timesteps > req_time).tolist().index(True)` crashes unconditionally with `TypeError` whenever ParaView requests an intermediate time.
2. **Broken lazy-init guard (`L272`)**: `if self._get_timesteps is None:` checks the bound method (always `False`) instead of `self._timesteps is None`.
3. **`req_time is None` crash (`L267-L270, L283`)**: `np.isclose(self._timesteps, None)` raises `TypeError` when `UPDATE_TIME_STEP()` is absent.
4. **`n_var > 9` `IndexError` (`L254-L256, L304-L305`)** on `model712`/`model600`/`model750`; **GUI `@smdomain.intrange(min=0, max=6)` (`L194-L195`)** lets `0` crash `to_vtk` with negative array shape.

### 1.3 `util/paraview/install.sh` & Legacy `old/` Readers
1. **`install.sh` (`L7-L31`)**: Unquoted `if [ ! -d ${install_dir} ]` with no CLI argument evaluates **false** (`[ ! -d ]` tests non-empty string `"-d"`), running `cd ; pwd` and silently installing into **`$HOME`** instead of `$(pwd)`; also prepends leading `:` to empty `PYTHONPATH`/`PV_PLUGIN_PATH` (injecting CWD) and mixes `python`/`pip`/`python3`.
2. **`old/paraview_proj_read_h5.py` (`L18, L37-L107`)**: Inverted `(req_time > xtime).tolist().index(True)` ALWAYS returns `0` (interpolating between file `0` and file `-1`!); `time_from_name` slices `name[i1-1:i2-1]` (`proj012.345.h5 -> 2.34`, dropping `'1'` and `'5'`); passes `phi_range_in_pi = [0.0, 1.0]` unscaled as radians (`57.3°` vs `180°`); crashes on `req_time is None`.
3. **`old/proj_read_h5.py` (`L17-L79, L180, L278-L323`)**: Module-scope `vtk.VTK_FLOAT` raises `NameError` at import; `L58` uses undefined `f` (`NameError`); crashes with `IndexError` on 4D `x` projection HDF5 files; inherits both periodic hexahedra bugs & `raise "str"`.
4. **`old/paraview_j2p_read_h5.py` (`L28-L48, L116-L130`)**: Crashes on `req_time is None` and `float("")` for non-timestamped `.h5` files (e.g., `part_restart.h5`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_018`).

---

## 3. Fix Proposals

1. In `jorek_read_h5.py`: loop `for j in range(0, ...)` at `L147`; fix periodic quadratic wrapping (use `2*n_seg` planes and wrap the closing slab's end vertices to plane `0` instead of clobbering `i_start_plane[-1]`); change `i = len(phis)` to `i = len(phis) - 1` at `L424`; cache `etype`, `RationalWeights`, `HigherOrderDegrees`, and include `bezier` in `settings`; use `raise ValueError(...)`, `isinstance(phi, (int, float))`, and fallback `f"var_{i}"` for `i >= len(var_names)`.
2. In `paraview_jorek_read_h5.py`: convert `self._timesteps` with `np.asarray`, fix `self._timesteps is None`, guard `req_time is None`, set `intrange(min=2, max=6)`, and handle `n_var > 9`.
3. In `install.sh`: quote `if [ -z "$install_dir" ] || [ ! -d "$install_dir" ]` and use `${PYTHONPATH:+$PYTHONPATH:}`.
