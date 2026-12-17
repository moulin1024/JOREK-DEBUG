# PART-012: Initializer & Recombination Bugs — `current_pdf` Core/Vacuum Inversion for $j_\phi < 0$, `maxwell_phiplanes` Uninit Tail/Hang, Broken `include_vpar` ($\sim 10^6 B$), `re_gaussian` `NaN`/Race, & Volume Recombination $-33\text{–}67\%$ Energy / Factorial Crash

| Field | Value |
|---|---|
| **Bug ID** | `PART-012` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Zero Core / Max Vacuum Sampling for $j_\phi < 0$, Uninit Particles / Infinite Hang, & $-33\text{–}67\%$ Recombination Energy + Factorial Crash)** |
| **Category** | Particle Initialisers & Volume Recombination (`particles/initialisers/`, `particles/mod_particle_recomb.f90`, `particles/diagnostics/mod_integrate_recomb.f90`) |
| **Affected File(s)** | [particles/initialisers/mod_spatial_pdf.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_spatial_pdf.f90#L32), [L176-L185](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_spatial_pdf.f90#L176-L185), [L375](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_spatial_pdf.f90#L375); [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L854-L859), [L1146-L1158](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1146-L1158), [L1280-L1285](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1280-L1285), [L1320-L1371](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1320-L1371), [L1427-L1460](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1427-L1460); [particles/diagnostics/mod_integrate_recomb.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L227); [particles/mod_particle_recomb.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L66), [L149-L177](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L149-L177) |
| **Affected Models** | **Live Production:** All `init_function = 'maxwell'` / `'re_gaussian'`, `init_pdf = 'current'` (standard for REs), and `use_kin_recombination = .true.` runs |
| **Trigger Conditions** | `init_pdf = 'current'` with $j_\phi < 0$; `init_function = 'maxwell'` (uninitialized `found` tail / `particle_gc` / `n_phi_planes > 64` / `include_vpar = .true.`); `init_function = 're_gaussian'`; `use_kin_recombination = .true.` |
| **Git Provenance** | Particle initialiser & kinetic recombination modules ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 `current_pdf` Inverts Density Profile for $j_\phi < 0$ ([mod_spatial_pdf.f90:L32, L176-L185, L375](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_spatial_pdf.f90#L369-L377))
```fortran
f = real((P(2)/P(1) - jzmin) / (jzmax - jzmin), 4)
```
When $j_\phi / R \in [-J_{\max}, 0]$ (standard negative-`zj` sign for counter-clockwise $I_p$), `jzmin = -J_max` and `jzmax = 0`, so `current_pdf` returns $f = (j_\phi/R + J_{\max})/J_{\max}$:
- **Magnetic axis (`zj/R = -J_max`):** **`f = 0.0`** (**ZERO runaway electrons placed at the core!**)
- **Vacuum / SOL (`zj/R = 0`):** **`f = 1.0`** (**MAXIMUM density outside the plasma!**)
*(Also module globals `jzmin, jzmax` are never reset between calls.)*

### 1.2 `initialise_particles_maxwell_phiplanes`: Uninitialized `found` Tail, Missing `particle_gc` Flag, & Infinite Hang ([mod_initialiser_functions.f90:L1146-L1158, L1320-L1371](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1146-L1158))
Called for **every** production `init_function = 'maxwell'` run (`mod_particle_group_init.f90:131`):
1. `allocate(found(blocksize))` is never initialized to `.false.`. Whenever `blocksize_tmp * n_gyro_orbit < blocksize`, `count(found)` (`L1341`) and `L1345-1346` read uninitialized tail elements and copy zero/garbage `particles_tmp` entries (`i_elm = 0`) into active particles!
2. When `n_phi_planes > 64` and `to_find <= 64`, `blocksize = 64` gives `blocksize_tmp = 64 - mod(64, n_phi_planes) = 0` $\implies$ **infinite `do while` hang**!
3. For `type is (particle_gc)` (`L1323-1324`), `found(i_gyro_temp) = .true.` is **never set**, leaving the entire `found(:)` array uninitialized for guiding-center runs!

### 1.3 Broken `include_vpar` Shifting ($\sim 10^6 B$) & `re_gaussian` Negative-Energy `NaN` / Thread Race ([mod_initialiser_functions.f90:L854-L859, L1280-L1285, L1427-L1460](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1427-L1460))
- **`include_vpar = .true.`:** Omits `* norm2(B) / t_norm` (off by $\sim 10^6 B$!) and `/ sqrt(2.d0)` on `P(1)`, uses `H - muB` without `abs(muB)` (adding $|\mu|B$ when $\mu B < 0$), never flips `sign(muB)` when shifted $v_\parallel$ reverses, and hardcodes `[7]` instead of `[var_vpar]`.
- **`initialise_particles_re_gaussian`:** Unbounded `energy + std_energy * ran_gaussian < 0` gives **`NaN` momentum `p_tot`** (2.3% at $E = 2\sigma$); unseeded intrinsic `random_number()` inside `!$omp parallel do` creates both an OpenMP data race and identical draws across all MPI ranks!

### 1.4 Volume Recombination: $-33\text{–}67\%$ Thermal Energy Error, Factorial Index Crash, & $P\times$ Velocity Error ([mod_integrate_recomb.f90:L198-L227](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_integrate_recomb.f90#L198-L227); [mod_particle_recomb.f90:L66, L149-L177](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_recomb.f90#L149-L177))
1. `mod_integrate_recomb.f90:226` multiplies by `(GAMMA - 1.d0) * 0.5d0 * T0` ($= \frac{1}{3} T_0$), and `mod_particle_recomb.f90:66` multiplies by `1.5d0 / MU_ZERO`:
   - **1T:** $(\frac{2}{3})(0.5)(1.5) = 0.5\,T = 1.0\,k_B T_i$ vs exact $\frac{3}{2} k_B T_i$ (**$-33.3\%$**).
   - **2T (`WITH_TiTe`):** `L202` reads `var_Te` instead of `var_Ti` AND still multiplies by `0.5` $\implies \mathbf{0.5\,k_B T_e}$ vs $\frac{3}{2} k_B T_i$ (**$-66.7\%$ even at $T_i = T_e$!**). Also `L198` hardcodes `eq_g(mp, 5, ...)`.
2. In `mod_particle_recomb.f90:149-177`: `k = ife + (mp-1)*n_elm_local` indexes `i_free(k)` without checking `size(i_free)`; for `particles_per_element = P > 1`, `k = k * i` causes factorial OOB/thread collisions AND divides `weight` by $P$ without dividing `rec_v` by $P$, inflating neutral speed by **$P\times$** and kinetic energy by **$P^2\times$**!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_012`).

---

## 3. Fix Proposals

1. In `mod_spatial_pdf.f90`: reset `jzmax = 0.d0`, calibrate `jzmax = max(jzmax, abs(P(2)/P(1)))`, and normalize `f = max(0.d0, sign_axis*(P(2)/P(1))) / jzmax`.
2. In `mod_initialiser_functions.f90`: initialize `found = .false.`, ensure `blocksize >= n_gyro_orbit*n_phi_planes`, set `found = .true.` in `particle_gc`, fix `include_vpar` with `norm2(B)/t_norm` and `abs(muB)`, and replace `random_number` in `re_gaussian` with per-thread `pcg32_rng` + positive-energy rejection.
3. In `mod_integrate_recomb.f90` / `mod_particle_recomb.f90`: use `var_rho`/`var_Ti`, drop `(GAMMA - 1.d0)` (and `0.5` in 2T), compute bulk velocity independent of `particles_per_element` (+ thermal Maxwellian), and allocate unique consecutive `i_free` indices via atomic counter guarded by `n_free`.
