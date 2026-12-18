# NUM-018: Build System (`Makefile`, `defaults.mk`, `util/makedepend`, `util/obj_deps`) Passes `-std=c++14/17` to C/Fortran Compilers, Skips Rebuilds Across Feature Toggles, & Loops Infinitely on Mixed-Case `.mod` Names

| Field | Value |
|---|---|
| **Bug ID** | `NUM-018` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3 (`defaults.mk` Injects C++-Only `-std=c++14`/`-std=c++17` Into `CFLAGS`/`FFLAGS` [`gcc`/`clang` C-Compile Error & 1,000+ `f951` Warnings]; `Makefile` Omits `$(EXTRA_FLAGS)` at `L22` & Makes `version.h` Order-Only [Silently Skipping Rebuilds When `-DJOREK_MODEL` / `-DWITH_*` / `-DN_ORDER` Change!]; `mpiversion.mk` Executes MPI Binaries on Cross-Compile Login Nodes; & `util/makedepend` Loops Rebuilds on Mixed-Case `.mod` Names on Linux, Truncates Multi-Dot Filenames, Misses `external :: f1, f2`, & Emits 0-Byte `.d` on `/dev/stdin`)** |
| **Category** | Build System, Compiler Flags & Fortran Dependency Generator (`Makefile`, `defaults.mk`, `util/makedepend`, `util/obj_deps`) |
| **Affected File(s)** | [Makefile](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/Makefile#L15-L75), [L150-L205](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/Makefile#L150-L205); [defaults.mk](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/defaults.mk#L140-L295); [util/makedepend](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/makedepend#L8-L78), [L114-L120](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/makedepend#L114-L120); [util/obj_deps](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/obj_deps#L1-L30) |
| **Affected Subsystem** | Top-level GNU Make build rules, `defaults.mk` toolchain configuration, and Perl dependency scanners `util/makedepend` / `util/obj_deps` |
| **Trigger Conditions** | Compiling C sources (`tools/set_trap_sigterm.c`, `tools/pastix_getmem.c`, `tools/r3_ctlk.c`) when STRUMPACK/Catalyst/Boost adds `-std=c++14/17`; toggling `Make.inc` / CLI `N_ORDER` or `WITH_*` without `make clean`; incremental Linux `make` with mixed-case Fortran modules (`mod_Calculate_B`, `mod_F_profile`); cross-compiling on HPC login nodes |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(distinct from [NUM-006](NUM-006_config_sh_posix_sed_drops_with_macros_and_defaults_mk_ifx_build_breaks.md) `util/config.sh` POSIX `sed` and `defaults.mk:80` `+:`)* |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `defaults.mk` Passes C++-Only `-std=c++14` / `-std=c++17` to Pure-C (`CC -c`) & Fortran (`FC -c`) Compilers (`defaults.mk:140-295`)

In [defaults.mk:L140-L295](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/defaults.mk#L140-L295), enabling C++ dependencies (`USE_STRUMPACK`, `USE_CATALYST`, `USE_BOOST`, or C++ R-tree/Bessel flags) appends `-std=c++14` or `-std=c++17` to shared `EXTRA_FLAGS` / `CFLAGS` instead of `CXXFLAGS`-only!
- On Fortran (`gfortran`), `f951` emits `Warning: command-line option '-std=c++17' is valid for C++/ObjC++ but not for Fortran` on every single `.f90` file (verified live during our `make jorek_model501` build!).
- On strict C compilers (`clang -c` / `gcc -Werror`), passing `-std=c++17` when compiling `.c` files (`tools/set_trap_sigterm.c`, `tools/r3_ctlk.c`) is rejected as an invalid C standard (`error: invalid argument '-std=c++17' not allowed with 'C'`).

### 1.2 `Makefile` Omits Compile-Flag Stamp Dependencies, Drops `$(EXTRA_FLAGS)` at `L22`, & Executes `mpiversion` on Cross-Compile Login Nodes (`Makefile:18-72, 155-205`)

1. **Silent Stale-Object Mix Across Feature/Order Toggles:** `.obj/%.o` rules depend only on source files and order-only `| version.h` (never on `Makefile.inc` or a compiler-defines stamp file!). Toggling `N_ORDER=5`, `USE_OPENMP=1`, or `WITH_Impurities` without `make cleanall` links stale `.o` files compiled with incompatible `type_node` memory layouts!
2. **Dropped `$(EXTRA_FLAGS)` (`Makefile:22`) & Host-Executed `mpiversion.mk` (`L45-L70`):** `Makefile:22` omits `$(EXTRA_FLAGS)` on auxiliary rule invocations, and `mpiversion.mk` compiles and **executes** an MPI binary directly on the build host during `make` — failing on HPC cross-compilation login nodes (Cray/ Slurm frontends where compute-node MPI binaries cannot execute without `srun`).

### 1.3 Four Perl Dependency-Scanner Bugs in `util/makedepend` (`L8-L12, L35-L38, L57-L60, L73-L77, L115-L118`) & `util/obj_deps`

1. **Mixed-Case `.mod` Names & `$basename.mod` vs Module Name Cause Perpetual Rebuilds on Linux (`util/makedepend:35-38, 57-60`):** `gfortran`, `ifort`, and `ifx` always emit **lowercase** `.mod/<modulename>.mod` files named after the Fortran `module` identifier (e.g., `.mod/mod_calculate_b.mod`, `.mod/mod_f_profile.mod`), whereas `util/makedepend` emits `.mod/$basename.mod` (`L38`, using the source filename's casing and stem!) and `.mod/$1.mod` (`L59`, preserving `use mod_Calculate_B` mixed capitalization without `lc(...)`) — and `L35` (`^\s*module\s*([a-z][a-z0-9_]*)`) even matches `module procedure foo` (`$1 = "procedure"`)! On case-sensitive Linux ext4/Lustre/GPFS filesystems, GNU Make sees `.mod/mod_Calculate_B.mod` as **permanently missing** and recompiles those modules and every downstream consumer on every incremental `make`!
2. **`.f90`-Only `$basename` Regex Leaves `.f` Fixed-Form Sources `undef` (`L9-L12`):** `$filename =~ /([^\/]*)[.]f90/` only matches `.f90` (failing on `.f` sources such as `plots/ppplib.f` or `grids/grid_utils/RFT2.f`, leaving `$basename` undefined!).
3. **Repeated Capture Group `([a-z][a-z0-9_]*,?\s*)+` Drops All But the Last `external :: f1, f2` Symbol (`L73-L77`) & `/dev/stdin` Silent Return (`L22, L115-L118`):** In Perl regexes, a quantified capture group `(...)+` overwrites `$1` on each repetition, so `external :: f1, f2` sets `$1 = "f2"` and **completely drops `f1`**; `/dev/stdin` (`L117`) fails silently (`open ... or return` at `L22` with exit code `0`, emitting a 0-byte `.d` file) on platforms without `/dev/stdin`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_018`).

---

## 3. Fix Proposals

1. Scope `-std=c++14` / `-std=c++17` strictly to `CXXFLAGS` (never `CFLAGS` or `FFLAGS`) in `defaults.mk`.
2. Track active preprocessor/compiler flags in a `.build_flags.stamp` prerequisite in `Makefile`, pass `$(EXTRA_FLAGS)` consistently, and probe MPI version via `$(MPIFC) -E -dM` preprocessor macros instead of executing a target MPI binary on the login host.
3. Lowercase all `.mod` target and dependency names (`lc($mod)`) in `util/makedepend`, anchor extension stripping at the trailing dot `/([^\/]+)\.(f90|f|c|cpp)$/i`, and split comma-separated `external` lists.
