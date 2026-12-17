# NUM-011: `util/` Python Suite Swallowed Unit-Test Crashes, 48 Dropped Namelist Params, 21/39 `plot_live_data` Crashes, `2000×` `-ms` Error, & Broken Fortran Modifier

| Field | Value |
|---|---|
| **Bug ID** | `NUM-011` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`UTILITIES` 12 Python Analysis, Test-Runner, & Config Tools in `util/`: `compile_run_unit_tests.py` Swallows Build/Runtime Crashes [Masking Segfaults With Stale `result.xml`], Runs No-Op `OMP_NUM_THREADS=2`, Strips Dir on `--result-dir`, & Breaks `$MPIRUN`; `parameter-overview.py` Truncates on `"contains"` Inside a Comment [Dropping 32 Active Params] + Skips Multi-Line `::` [Dropping 16 More] & 23 Defaults; `plot_live_data.py` Crashes 21/39 `live_data.f90` Quantities & `-q times` Unconditionally; `select_restart_files.py` Omits `/ unit` for Single `-ms` Times [`~2000×` Wrong Restart] & Mis-Indexes Unfiltered `files`; `modify_fortran_file.py` Corrupts `==`/Comments/Multi-Line Continuations Into Uncompilable Fortran)** |
| **Category** | User-Facing Python Analysis, Test-Runner, & Config Utilities (`util/*.py`, `util/python_utils/*.py`) |
| **Affected File(s)** | [util/compile_run_unit_tests.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/compile_run_unit_tests.py#L22), [L163-L169](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/compile_run_unit_tests.py#L163-L169), [L271-L368](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/compile_run_unit_tests.py#L271-L368), [L497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/compile_run_unit_tests.py#L497); [util/parameter-overview.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/parameter-overview.py#L153-L163), [L240](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/parameter-overview.py#L240), [L285](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/parameter-overview.py#L285), [L333](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/parameter-overview.py#L333); [util/plot_live_data.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_live_data.py#L47-L49), [L93](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_live_data.py#L93), [L120-L165](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_live_data.py#L120-L165); [util/select_restart_files.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/select_restart_files.py#L22-L64); [util/plot_mlog.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_mlog.py#L107-L157), [L209-L228](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_mlog.py#L209-L228); [util/plot_poincare.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_poincare.py#L72-L86); [util/phase_space_diagnostic_example.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/phase_space_diagnostic_example.py#L14-L65); [util/read_jorek_logfile.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/read_jorek_logfile.py#L9), [L38-L59](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/read_jorek_logfile.py#L38-L59); [util/particle_diag_conservation_check.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/particle_diag_conservation_check.py#L49-L57); [util/plot_particle_trajectory.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_particle_trajectory.py#L19-L40); [util/python_utils/dictionary_parser_class.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/python_utils/dictionary_parser_class.py#L25-L92); [util/python_utils/modify_fortran_file.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/python_utils/modify_fortran_file.py#L51-L143) |
| **Affected Models** | All models (CI unit tests, documentation generation, live-data plotting, restart selection, memory/particle diagnostics) |
| **Trigger Conditions** | Running FRUIT unit tests, `parameter-overview.py`, `plot_live_data.py` on 21/39 default quantities or `-q times`, `select_restart_files.py -ms` with single times, `plot_poincare.py` on Matplotlib `>= 3.11`, or `python_utils/*` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`util/compile_run_unit_tests.py` (7 bugs)**:
   - **No-op `OMP_NUM_THREADS=2` (`L302, L314`)**: `os.system('export OMP_NUM_THREADS=2')` dies with its transient subshell; test runs inherit caller threads (e.g. `2×64` oversubscription).
   - **Swallowed build/runtime crashes (`L271-L278, L306-L307`)**: Discards `make` and binary exit codes and returns `error = 0` even on invalid driver or `SIGSEGV`/`MPI_Abort`; stale `result.xml` from prior tests masks subsequent crashes as PASS.
   - **`.name` strip (`L338, L364`)**: Passes basename only to `remove_file`, leaving `<result_dir>/result.xml` undeleted when `--result-dir != .` (and deleting CWD's `result.xml`).
   - **Parallelism loop (`L163-L169`)**: With `>= 2` values in `-p`, tests matching key 1 enter `else:` on key 2 and run **twice** (MPI + serial); empty `-p` skips 100% of tests with exit `0`.
   - **`L22` missing space (`getenv("MPIRUN")+"2 "` -> `"mpirun -np2"` / `"mpirun -n 12"`)**, `L359-L366` `UnboundLocalError` on malformed XML, and `L497` `debug_options=0` `TypeError` in `str.join`.
2. **`util/parameter-overview.py` (5 bugs — directly verified against `models/phys_module.f90` & `preset_parameters.f90`)**:
   - **`"contains" in ln` (`L153-L158`)** matches comment `models/phys_module.f90:998` (`!< Flag if simulation contains particles`), silently dropping **32 active namelist parameters** (all particle, mode-family, and RNG params).
   - **Single-line `^[^!]*::` (`L162-L163`)** skips continued lines (`phys_module.f90:318-323`), dropping **16 more active parameters** (`D_perp_num*`, `ZK_*_perp_num*`).
   - **Unanchored `get_vacuum_default` (`L333`)** misattributes `n_pf_coils = 0` to `pf_coils`; **`^[^!] ` (`L285`)** drops **23 real defaults**; **`[( ]` (`L240`)** drops **10 descriptions**.
3. **`util/plot_live_data.py` (4 bugs — strictly inside `plot_live_data.py`, distinct from `RMHD-033`/`FMHD-013`)**:
   - **Whitespace splitting (`L134, L143-L144, L158, L47-L49, L165`)** splits quoted multi-word headers (`"R position"`) into extra tokens (`len(legend) != len(x)`), crashing **21 of 39 `live_data.f90` quantities** with `ValueError: not enough values to unpack`.
   - **`"%" in line[1]` (`L143-L146`)** fails on `@times: "step" "time"` (no `%`), crashing `-q times` with `ValueError`; **`-legend` (`L93`)** uses `store_false` (inverted!); 0-row/missing quantities raise `IndexError`/`UnboundLocalError`.
4. **`util/select_restart_files.py` (5 bugs)**:
   - **Missing `/ unit` for single `-ms` times (`L52-L64`)**: `select_restart_files.sh -time 2.5 -ms` hits `else:` (`L63`) without dividing by `unit` ($\sim 5\times 10^{-4}\,\text{ms}/t_A$), selecting `t_norm = 2.5` instead of `5000` (**`2000×` wrong restart file**)!
   - **Unfiltered `files[index]` (`L22-L23, L44-L46`)**: Indexes unfiltered `files` with index from filtered `available_times` (returning out-of-range step `100000` instead of `20000` when `jorek100000.h5` sorts before `jorek20000.h5`).
   - **0-D scalar `IndexError`** on 1 restart file, **off-by-one `len(sys.argv) < 7`** vs `sys.argv[7]` (`L28, L38`), and **exclusive `np.arange` endpoint** (`L61`).
5. **Remaining 8 Python utilities**:
   - **`plot_mlog.py` (`L107-L157, L209-L228`)**: `IndexError` on blank `-tline` line; `-tline` directory prefix silently ignored; multi-word labels truncated; mixed log prefixes crash & unsorted `-N` drops `nP % nN` ranks; `KeyError` on non-0-based `nodeid`.
   - **`plot_poincare.py` (`L72, L86`)**: Removed `mpl.cm.get_cmap` (`AttributeError` on Matplotlib `>= 3.11`; math/HDF5 clean).
   - **`read_jorek_logfile.py` (`L9, L38-L59`)**: `nmax == 1` sentinel breaks `-n 1` (returns all rows) & negative `-n` slices from end; unused `import pylab`.
   - **`particle_diag_conservation_check.py` (`L49-L57`)**: Zero initial value / lost particle at $t = 0$ poisons `Max delta`/`mean abs` to `NaN`/`inf`; invalid `'\_'` escape (`SyntaxWarning`).
   - **`plot_particle_trajectory.py` (`L19-L40`)**: Unsorted/duplicate CLI IDs crash `h5py` fancy indexing; `glob('part*.h5')` mixes `part_restart*.h5` out of chronological order.
   - **`phase_space_diagnostic_example.py` (`L14-L65`)**: `ModifiableF` uses globals `R1D`/`Z1D` instead of `self.*`, ignores normalized `F0`, leaks unclosed `h5py.File`.
   - **`python_utils/dictionary_parser_class.py` (`L25-L92`)**: `hex`/`oct`/`bin` unconditionally crash (`TypeError` on `str`); `+`/`:` split breaks `1e+5` and strings containing `:`; `'logical'` evaluates `.true.` to `False`; drops `nargs` & wipes default dict.
   - **`python_utils/modify_fortran_file.py` (`L51-L143`)**: `variable is dict` always `False`; `.replace` corrupts string literals (`"run(True)" -> "'run[.true.]'"`); misplaced prefix + `.match()` leaves orphan continuation lines; `regex_double_return` requires `,` before `&`; `dict_compiled_regex_sub` eats `;` & corrupts `==`/comments/keyword args; non-raw `\s` warnings; broken `__main__` `separator='+'`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_011`).

---

## 3. Fix Proposals

1. In `compile_run_unit_tests.py`: set `os.environ['OMP_NUM_THREADS'] = '2'` (via `subprocess.run(..., env=...)`), check exit codes of `make` and test binaries, delete `result.xml` before each run using full `str(result_path)`, fix the parallelism `if/elif/else` loop, add trailing space to `$MPIRUN`, and default `debug_options=''`.
2. In `parameter-overview.py`: match standalone `^\s*contains\b` (outside comments), join Fortran `&` continuation lines before matching `::`, anchor `get_vacuum_default` with `\b`, use `^[^!]* ` for defaults, and allow `[(\s,!<]` after param names.
3. In `plot_live_data.py`: parse headers with `shlex.split`, detect non-numeric header rows without requiring `%`, use `action='store_true'` for `-legend`, and guard empty `dat`.
4. In `select_restart_files.py`: apply `/ unit` in `else:` (`L63`), reassign `files = files[files < len(times)]`, wrap `np.atleast_1d`, check `len(sys.argv) < 8`, and include the upper bound.
5. Fix `dictionary_parser_class.py` (`hex(int(value))`, `maxsplit=2`, `.true.` support, preserve defaults) and `modify_fortran_file.py` (`isinstance(..., dict)`, avoid mutating strings/comments/`==`, use `re.search` with raw strings).
