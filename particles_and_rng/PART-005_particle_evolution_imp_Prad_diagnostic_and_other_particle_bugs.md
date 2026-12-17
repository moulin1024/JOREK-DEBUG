# PART-005: Additional Verified Kinetic Particle Bugs (`imp_P_rad` Diagnostic, Relativistic Pushers, Hermite–Birkhoff Time Derivative)

This document consolidates the remaining verified bugs in `particles/` from [deep_bug_audit_report.md](../reports/deep_bug_audit_report.md) with independent verification notes (including one key correction to the severity of `imp_P_rad`).

---

## 1. `imp_P_rad` Divided by Timestep Twice — **Diagnostic Projection Slot 7 Only** (`mod_particle_evolution.f90`)
- **Location:** [particles/mod_particle_evolution.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_evolution.f90#L112), [L670](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_evolution.f90#L670) (commits `b173b5757` / `28b01c20f`).
- **Bug:** At `L670`, `imp_P_rad` is divided by `tstep_part_adj` (giving power `[W]`), then accumulated into `part_proj(:, 7)` and divided again by `sim%tstep_fluid_si` at `L112`, yielding `[W/s]` — off by $1/\Delta t_{\text{part}} \sim 10^6\text{–}10^9\times$.
- **Independent Verification Correction:** Directly verified in source that this affects **ONLY diagnostic projection slot 7** (`imp_P_rad` output) — the actual MHD electron cooling feedback (`E_Te_idx_kin` / `E_idx_kin`) is **NOT** affected by this bug!
- **Fix:** Remove `/ tstep_part_adj` at `L670` (accumulate energy `[J]` so division by `sim%tstep_fluid_si` at `L112` yields exact time-averaged radiated power `[W]`).

---

## 2. Hermite–Birkhoff Field Time-Derivative Transposition (`mod_fields_hermite_birkhoff.f90`)
- **Location:** [particles/mod_fields_hermite_birkhoff.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_fields_hermite_birkhoff.f90#L233-L234), [L270](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_fields_hermite_birkhoff.f90#L270).
- **Bug:** Uses `values(:,4,3)` instead of `values(:,3,4)` when computing `P_ttime` (corrupting $\partial_t\mathbf{b}$ in relativistic GC runs using Hermite–Birkhoff time interpolation); also unguarded optional argument `if (i .eq. -1)` at `L270` (latent — all in-tree callers pass `i`).
- **Fix:** Swap indices to `values(:,3,4)` at `L234` and guard `L270` with `present(...)`.

---

## 3. Relativistic Guiding-Center & Full-Orbit Pusher / Restart Bugs
1. *(Not a bug — cosmetic only)* **`len=23` in `mod_particle_types.f90:L685-L686`:** `particle_type_str` is `character(len=:), allocatable` (`L635`), so standard Fortran 2003 LHS reallocation automatically resizes it to 24 on assignment (verified with `gfortran`; no JOREK Makefile sets `-fno-realloc-lhs`). Changing `23` to `24` is harmless tidying only.
2. **Gyroperiod timestep floor omits `EL_CHG` (low reach)** — [particles/pushers/mod_gc_relativistic.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/pushers/mod_gc_relativistic.f90#L220-L223) (commit `582c11a72`, 2020-02-21): missing factor `EL_CHG` ($1.602\times 10^{-19}$) disables the intended gyroperiod floor (only used in `ex9_jorek` and `re_gc_current_density_initialisation`). **Fix:** Multiply charge by `EL_CHG`.
3. **Full-orbit `runge_kutta_fixed_dt` passes momentum `int(particle%p)` instead of `int(particle%q)` *(dead code — no callers)*** — [particles/pushers/mod_kinetic_relativistic.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/pushers/mod_kinetic_relativistic.f90#L345-L350) (commit `c21b704b9`, 2020-02-19). **Fix:** Pass `int(particle%q)`.
4. **Relativistic Coulomb collisions (`mod_ccoll_relativistic.f90`)** — [particles/pushers/mod_ccoll_relativistic.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/pushers/mod_ccoll_relativistic.f90#L179), [L262-L271](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/pushers/mod_ccoll_relativistic.f90#L262-L271), [L291](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/pushers/mod_ccoll_relativistic.f90#L291), [L332, L339](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/pushers/mod_ccoll_relativistic.f90#L332-L339): array-shape mismatch (`2:10` vs size 11), double-allocation at `L291`, `deallocate(dat%ai)` under `allocated(dat%Ii)` at `L179`, and missing `abs(...)` on `qa * qi(i)` in `ccoll_clog` (`bcl < 0` for electrons). *(Currently only wired to `test_bump.f90` / `ccoll_generate_L0L1.f90`, not main production pushers.)*
5. **Wall-collision `MPI_Gatherv` offset & linear field restart `End of record` abort:** [particles/mod_wall_collision.f90:L169-L186](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_wall_collision.f90#L169-L186) sums 0-indexed `particles_per_proc(0:n_mpi-1)` over `1:i` instead of `0:i-1`; [particles/mod_fields_linear.f90:L462](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_fields_linear.f90#L462) writes untrimmed 80-char `tmp_name` + `'.h5'` (83 chars) into 80-char buffer, causing a deterministic Fortran `"End of record"` runtime abort (not a memory overflow).
