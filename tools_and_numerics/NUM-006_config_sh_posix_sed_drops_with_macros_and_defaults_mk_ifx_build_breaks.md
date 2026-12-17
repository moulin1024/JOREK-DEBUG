# NUM-006: Non-POSIX `sed` in `util/config.sh` Silently Drops All `-DWITH_*` Physics Macros on BSD/macOS, `defaults.mk:80` `+:` Breaks Intel `ifx`/`ifort` 2021+, & 5 Upstream Build/Regtest Failures

| Field | Value |
|---|---|
| **Bug ID** | `NUM-006` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Silent Preprocessor Physics Stripping `.true.` $\to$ `.` Dropping `-DWITH_Vpar/Rho/T/TiTe/Neutrals/Impurities` on POSIX/BSD `sed`; Hard GNU Make Syntax Abort on Intel `ifx`/`ifort` > 19; GCC `-heap-arrays` & 4 Upstream Model/Serial-HDF5 Compile Breaks)** |
| **Category** | Build System, Feature-Macro Detection, & Regression Test Suite (`util/config.sh`, `defaults.mk`, `models/`, `diagnostics/`, `reg_tests/`) |
| **Affected File(s)** | [util/config.sh](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/config.sh#L70-L81); [defaults.mk](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/defaults.mk#L79-L81), [L186-L225](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/defaults.mk#L186-L225); [models/model001/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model001/mod_elt_matrix.f90#L19-L24); [models/model333/construct_variables.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/construct_variables.f90#L295-L338); [models/model712/initialise_parameters.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/initialise_parameters.f90#L246); [diagnostics/hdf5_io_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L68-L70), [L123-L125](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/hdf5_io_module.f90#L123-L125); [reg_tests/testcases/kink_circ_710/input](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/kink_circ_710/input#L49) |
| **Affected Models** | **All JOREK models** on POSIX/BSD `sed` or Intel `ifx`/`ifort` $\ge 2021$; GCC builds of `model180`/`model183`; `model001`, `model333`, `model712`; `-DNO_HDF5_PARALLEL` builds; `kink_circ_710` regtest |
| **Trigger Conditions** | **Bug 1:** Building any model on macOS / FreeBSD / strict POSIX `sed` (where `\t` inside `[...]` matches literal `t`); **Bug 2:** Building with Intel `ifort` 2021 (`2021.x`) / Intel oneAPI `ifx` (`COMPILER_MAJOR_VERSION > 19`) or building `model180`/`183` with `gfortran`; **Bug 3:** Compiling `model001`, `model333`, `model712`, or `-DNO_HDF5_PARALLEL`, or running `kink_circ_710` |
| **Git Provenance** | [`cb00431f2`](https://github.com/iterorganization/JOREK/commit/cb00431f2808a0f3d20e8d591b10d082c7849bdf) (2021-04-20, `util/config.sh`), [`0686c667d`](https://github.com/iterorganization/JOREK/commit/0686c667ddd349926236c1945c935cda6410c718) (2026-10-20, `defaults.mk`), [`ae4b6d671`](https://github.com/iterorganization/JOREK/commit/ae4b6d671cbfe7da120914d14ea97c09b93cb112) (2023-07-31, `model001`), [`c445e08a5`](https://github.com/iterorganization/JOREK/commit/c445e08a52130a84ea5fdbbfe176d70f294c6945) (2025-08-20, `model333`), & [`a7a335d49`](https://github.com/iterorganization/JOREK/commit/a7a335d495da0a2555af922ac053a199e3819269) (2026-12-03, `model712`) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 Silent Preprocessor Physics Stripping: `[^ !\t]*` in `util/config.sh` Truncates `.true.` to `.` Under POSIX/BSD `sed` (`util/config.sh:L71, L79` + `defaults.mk:L194-L225`)
`defaults.mk:194-225` enables JOREK's core physics preprocessor macros by comparing `./util/config.sh -p with_*` against `.true.`:
```makefile
ifeq (.true., $(shell ./util/config.sh -p with_vpar))
  DEFINES := $(DEFINES) -DWITH_Vpar
endif
```
In [util/config.sh:L79](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/config.sh#L79) (and `setparam` at `L71`), `getparam` parses `equation_variables.f90` using:
```sh
grep -i ":: *$key[ =]" $i | sed -e "s/^.*:: *$key *= *\([^ !\t]*\).*$/\1/i"
```
**IEEE Std 1003.1 (POSIX BRE) Proof:**
1. Inside a POSIX basic regular expression bracket expression `[...]`, backslash `\` loses its escape meaning: `[^ !\t]` excludes space `' '`, `'!'`, literal `'\\'`, **and literal lowercase `'t'`**! (Additionally, the `/i` substitute flag is a non-POSIX GNU `sed` extension rejected by BSD `sed`.)
2. Even when `/i` is accepted or omitted, matching `.true.` against `\([^ !\t]*\)` stops immediately at the `'t'` in `.true.`, capturing **`.`** instead of **`.true.`**!
3. Every `ifeq (.true., .)` in `defaults.mk:194-225` silently evaluates to **FALSE** with zero Make warning — compiling `model600`, `model750`, `model500–502`, `model401`, and `model303` **without `-DWITH_Vpar`, `-DWITH_Rho`, `-DWITH_T`, `-DWITH_TiTe`, `-DWITH_Neutrals`, or `-DWITH_Impurities`**, silently stripping physics blocks across diagnostics, restarts, and particle coupling!

### 1.2 `defaults.mk:L80` Typo `FFLAGS +:` Breaks All Intel `ifx`/`ifort` (> 19) Builds & `L188, L192` Hardcode Intel-Only `-heap-arrays`
1. **GNU Make syntax abort on modern Intel compilers (`defaults.mk:L80`):**
   ```makefile
   ifeq ($(shell test $(COMPILER_MAJOR_VERSION) -gt 19; echo $$?),0)
     FFLAGS +: -warn noexternal     # BUG: `+:` instead of `+=` -> `defaults.mk:80: *** missing separator. Stop.`!
   ```
   Every Intel compiler newer than 2019 (`ifort` 2021.x `MAJOR=2021` and all Intel oneAPI LLVM `ifx` 2022–2025 releases) hits line 80 and aborts immediately before compiling a single file!
2. **Unconditional Intel-only `-heap-arrays` (`defaults.mk:L188, L192`):** Appends `-heap-arrays` outside `ifeq ($(COMPILER_TYPE),intel)` for `model180` and `model183`, failing immediately on `gfortran` (`gfortran: error: unrecognized command-line option '-heap-arrays'`).

### 1.3 Five Upstream Source Compile & Regression-Test Failures (`model001`, `model333`, `model712`, `hdf5_io_module`, `kink_circ_710`)
1. **`models/model001/mod_elt_matrix.f90:L19, L24`:** Declares dummy argument `type(type_node), optional :: aux_nodes(n_vertex_max)` **twice** in the same subroutine (`Error: Symbol 'aux_nodes' at (1) already has basic type of TYPE`).
2. **`models/model333/construct_variables.f90:L295-L338`:** Internal functions `get_deriv_{x,y,xx,yy,xy}(VAR_s, VAR_t, ...)` execute `use equation_variables`, which exports integer parameter `var_T`! Because Fortran identifiers are **case-insensitive**, dummy `real*8 :: VAR_t` collides with imported `integer :: var_T` (`Error: Symbol 'var_t' conflicts with symbol from module 'equation_variables'`).
3. **`models/model712/initialise_parameters.f90:L246`:** Writes `if (eta_ARAZ_on == .true.) then` using `==` instead of `.eqv.` on a `logical` variable (standard-violating Fortran rejected by `gfortran`).
4. **`diagnostics/hdf5_io_module.f90:L68-L70, L123-L125`:** Calls parallel-HDF5-only `H5Pset_fapl_mpio_f` without `#ifndef NO_HDF5_PARALLEL` guards (while `H5Pset_dxpl_mpio_f` elsewhere is only partially guarded), breaking serial HDF5 builds (`NO_HDF5_PARALLEL`).
5. **`reg_tests/testcases/kink_circ_710/input:L49`:** Passes obsolete namelist variable `visco2 = 0.d0` not present in `model710` `/in1/`, crashing `jorek_model710 < reg_tests/testcases/kink_circ_710/input` at runtime (`Cannot match namelist object name visco2`, empirically confirmed).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_006`).

---

## 3. Fix Proposals

1. In `util/config.sh:71, 79`: use POSIX character classes `[[:space:]]` (`sed -e "s/^.*:: *[Kk][Ee][Yy]...` or `awk`/POSIX `tr` + `[^ ![:space:]]*`) without `\t` inside `[...]` and without GNU-only `/i`.
2. In `defaults.mk`: change `FFLAGS +:` to `FFLAGS +=` at `L80`, and gate `-heap-arrays` (`L188, L192`) on `ifeq ($(COMPILER_TYPE),intel)`.
3. Delete duplicate `aux_nodes` (`model001/mod_elt_matrix.f90:24`), remove unused `use equation_variables` from pure geometric helpers `get_deriv_*` (`model333/construct_variables.f90:296,303,310,320,330`), replace `== .true.` with `if (eta_ARAZ_on) then` (`model712/initialise_parameters.f90:246`), wrap `H5Pset_fapl_mpio_f` / `H5Pset_dxpl_mpio_f` in `#ifndef NO_HDF5_PARALLEL` (`diagnostics/hdf5_io_module.f90`), and remove `visco2` from `reg_tests/testcases/kink_circ_710/input:49`.
