# PART-013: 3D Wall Collision Grazing-Hit Drops & Pointer UB, Relativistic $+511\,\text{keV}$ Energy Bug, GC $P_\phi$ Use-Before-Assignment & Signed `mu`, Uncoupled Projection Corner/Zonal Bugs, & Multi-Group Double-Counting

| Field | Value |
|---|---|
| **Bug ID** | `PART-013` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Dropped Grazing Wall Impacts, $+511\,\text{keV}$/e$^-$ Energy Error, Corrupted GC $P_\phi$, Heap Overflow in `do_zonal`, & $2\times$/$92\times$ Multi-Group Errors)** |
| **Category** | 3D Wall Collisions, Kinetic Diagnostics & Tokamak Projections (`particles/`) |
| **Affected File(s)** | [particles/mod_wall_collision.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L76), [L151-L193](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L151-L193), [L317-L396](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_wall_collision.f90#L317-L396); [particles/diagnostics/mod_output_file_routines.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_output_file_routines.f90#L112-L163); [particles/diagnostics/mod_particle_diagnostics.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_particle_diagnostics.f90#L491-L529); [particles/diagnostics/mod_uncoupled_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L224-L288), [L684-L795](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L684-L795), [L1110-L1142](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L1110-L1142); [particles/diagnostics/mod_neutral_density.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_neutral_density.f90#L36-L72); [particles/diagnostics/mod_particle_conservation.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_particle_conservation.f90#L52-L53) |
| **Affected Models** | **Live Production (#2–#5):** Relativistic RE conservation checks, GC diagnostics, tokamak uncoupled projections, multi-group `ncs`/`ics` runs. **Example / Standalone Public API (#1):** 3D triangulated wall tracking (`mod_wall_collision`, used in `particles/examples/` & unit tests; `kinetic_main` uses 2D `mod_particle_wall_interaction`) |
| **Trigger Conditions** | **Live (#2–#5):** `do_conservation_checks=.true.` for relativistic groups; `particle_diagnostics` for `particle_gc`/neutrals; `mod_uncoupled_projection` with corners/`do_zonal`; multi-group particle runs (`kinetic_main.f90:397, 441`). **Example / API (#1):** 3D wall meshes (`mod_wall_collision`) |
| **Git Provenance** | 3D wall octree & particle diagnostics modules ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **3D Wall Collisions (`mod_wall_collision.f90:L76, 151-193, 317-396` — *Example / Standalone Public API*):**
   - **Unnormalized `epsilon = 1.d-6` [$\text{m}^2$] (`L369, 377-386`):** `e3 = e1 x e2` has norm $2\,\text{Area}_\triangle$, so $|\text{det}| = 2\,\text{Area}_\triangle |\cos\theta_{\text{inc}}|$. On a $5\,\text{mm}\times 5\,\text{mm}$ divertor/FILD triangle ($\text{Area} = 1.25\times 10^{-5}\,\text{m}^2$) at standard tokamak grazing incidence $\alpha = 2^\circ$, $|\text{det}| = 8.7\times 10^{-7} < 10^{-6} \implies$ **grazing hits are silently dropped as misses!** Also `invdet = 1/det` divides *before* checking `abs(det) >= epsilon` (divide-by-zero), and `acos(...)` at `L393` is unclamped (`NaN` at normal incidence).
   - **Octree hit loss, tunneling, & first-not-closest hit (`L317-349`):** Exiting the octree box at `q` returns `wall_id = -1` without testing `nodep`; intermediate cells along `p -> q` are skipped (tunneling); `exit` picks the first triangle hit rather than minimum `t`.
   - **Pointer UB & export corruption (`L76, 151-153, 193`):** `children(:)` lacks `=> null()` (`associated(node%children)` UB); failed `find_RZ` leaves `energy(k)` uninitialized while `wall_id(k)/weight(k)` were set; `maxid == 0` misses negative `wall_id < 0`.
2. **Relativistic Energy Conservation Double-Multiplies `mass` by `ATOMIC_MASS_UNIT` (`mod_output_file_routines.f90:L112, 162`):**
   `L112` already converts `mass` to kg, yet `L162` computes `(gamma_m - mass * ATOMIC_MASS_UNIT) * c**2`, subtracting $\approx 0$ instead of $m c^2$ — reporting **total energy $E_{\text{kin}} + 511\,\text{keV}$** per electron (**$11.2\times$ error at $50\,\text{keV}$, $+51\%$ at $1\,\text{MeV}$**!).
3. **GC $P_\phi$ Use-Before-Assignment & Signed `mu` Error (`mod_particle_diagnostics.f90:L491-494, 529`):**
   - `L492` computes `v_par` from `particle%E, particle%mu` **before** `L493` assigns `particle = particle_in` (reading the *previous* particle's `(E, mu)`!).
   - `particle%mu` carries $\text{sign}(v_\parallel)$ (`mod_particle_types.f90:78`), so for every counter-moving particle ($\mu < 0$), `particle%E - particle%mu * B` evaluates $E + |\mu|B = E_\parallel + 2 E_\perp$ instead of $E - |\mu|B = E_\parallel$ (giving $|v_\parallel| = \sqrt{2}\,v_\perp$ at banana tips where $v_\parallel = 0$!). Also `real_stats_tmp(5)` (`psi_bar`) is uninitialized when `q == 0`.
4. **Tokamak Uncoupled Projection (`mod_uncoupled_projection.f90:L224-288, 684-795, 1110-1142`):**
   - `elseif` skips the `s`-boundary Dirichlet BC on corner nodes (`boundary == 3, 9`).
   - `do_zonal = .true.` writes OOB `values(1,k,2)` when `nrhs == 1`, has shape mismatch for `nrhs > 1`, and `L795`/`L730` broadcasts inflated `n=0` `a_mat%nnz` over `n > 0` harmonic masters' smaller buffers (heap overflow!).
5. **Multi-Group Production Double-Counting & Mass Bugs:**
   - `mod_neutral_density.f90:36-72`: `feedback_rhs = 0.d0` sits *outside* the `do group_num` loop, adding group $m$ of $K$ `"ncs"` groups $(K - m + 1)$ times (**$2\times$ neutral density** for $K=2$!).
   - `mod_particle_conservation.f90:52-53` (called unconditionally at `kinetic_main.f90:441`): hardcodes `sim%groups(1)%mass` for every group (**$92\times$ too small** for Tungsten with D as group 1!; same bug in `mod_rhs_projections.f90:112`).
   - *(Diagnostic-only companion defects verified: `mod_phase_space_project.f90:341,402,415` `res_tmp = 0` produces zero-sized rank-7 `RESHAPE` for `ndim < 7`; `mod_count_particles.f90:133,147-151,305-308` treats `n=1` as `n=0`, allocates `N_sub x N_sub`, and underestimates density by `nsub**2 = 16x`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_013`).

---

## 3. Fix Proposals

1. In `mod_wall_collision.f90`: normalize `det_cos = -dot_product(pq, e3)/(length*norm2(e3))`, guard `length == 0` / `abs(det_cos) < 1.d-12` before dividing, clamp `acos`, initialize `children(:) => null()`, traverse all segment-intersected leaves tracking min `t`, zero `energy = 0.d0`, and test `maxid <= 0`.
2. Change `mass * ATOMIC_MASS_UNIT` to `mass` at `mod_output_file_routines.f90:162`.
3. Swap `L492`/`L493` in `mod_particle_diagnostics.f90`, use `max(0.d0, particle%E - abs(particle%mu)*norm2(B))`, and zero `real_stats_tmp(5)` for `q == 0`.
4. Fix `elseif` corner handling and `do_zonal` bounds in `mod_uncoupled_projection.f90`; move `feedback_rhs = 0.d0` inside the group loop in `mod_neutral_density.f90`; replace `groups(1)%mass` with `groups(i)%mass` in `mod_particle_conservation.f90:52-53`.
