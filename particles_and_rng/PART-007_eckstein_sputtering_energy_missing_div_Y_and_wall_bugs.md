# PART-007: Sputtered Atom Energy Uses Eckstein $Y_E$ Without Dividing by Yield $Y$ ($10^3\text{–}4\times 10^4\times$ Too Cold!), Plus `T_e` vs. `T_i`, Mass Scaling, & `0/0` NaNs

| Field | Value |
|---|---|
| **Bug ID** | `PART-007` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Sputtered W Atoms $10^3\text{–}4\times 10^4\times$ Too Cold, Speed $32\text{–}207\times$ Too Slow!)** |
| **Category** | Plasma–Wall Sputtering & Reflection (`particles/mod_particle_wall_interaction.f90`) |
| **Affected File(s)** | [particles/mod_particle_wall_interaction.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L934), [L1447-L1450](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1447-L1450), [L1483-L1494](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1483-L1494), [L1617-L1636](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1617-L1636), [L1830](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1830), [L1925-L1931](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1925-L1931), [L2057-L2059](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L2057-L2059) |
| **Affected Models** | Kinetic impurity sputtering & reflection runs (`"fluid sputter"`, `"self sputter"`, `"reflection"`; distinct from `PART-003`) |
| **Trigger Conditions** | **Bug A:** Default `use_thompson = .false.` (`L93`) in `"fluid sputter"` / `"self sputter"` (live production default; `"reflection"` double-counting is conditional on `ye_*.dat` storing raw $R_E$). **Bug B:** `WITH_TiTe` with $T_i \neq T_e$. **Bug C:** Non-main-ion mass in `sample_fluid_particle_energy`. **Bug D:** Below-threshold `total_yield = 0` or `phi = k*dphi` in wall projection (`nsub_toroidal` omission is currently latent because `kinetic_main.f90:197` hardcodes `1`) |
| **Git Provenance** | [`88f871fd0a`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020, original sputtering energy bug); refactored into `mod_particle_sputtering.f90` in [`711d20d35a`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3) (2025-02-25) |

---

## 1. Detailed Bug Description & Mathematical Proof

### Bug A: `E = Y_E * E` Omits `/ Y` ([L1492-L1493](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1492-L1493), [L1449-L1450](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1449-L1450))
```fortran
! Default path (use_thompson = .false.):
energy_coeff = this%energy%interp(E, theta)
E = energy_coeff * E                          ! BUG: Y_E = Y * <E_sput>/E_0 => must divide by Y!!
```
In [particles/mod_eckstein_y_ye.f90:L206-L224](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_eckstein_y_ye.f90#L206-L224), `this%energy` computes Eckstein's **sputtered energy coefficient** $Y_E(E_0, \theta) \equiv \frac{\sum E_{\text{sput}}}{E_0} = Y(E_0, \theta)\frac{\langle E_{\text{sput}}\rangle}{E_0}$ (explicitly vanishing at threshold as $(E_0/E_{\text{th}} - 1)^\mu$). Because the outgoing superparticle weight is **already** scaled by $Y$, setting `E = Y_E * E_0` instead of $\langle E_{\text{sput}}\rangle = (Y_E / Y)\, E_0$ underestimates sputtered atom energy by a factor of $Y$:
- For $\text{D}\to\text{W}$ at $E_0 = 250\,\text{eV}$ ($Y = 2.34\times 10^{-5}$, physical $\langle E_{\text{sput}}\rangle \approx 5\,\text{eV}$, $Y_E \approx 4.68\times 10^{-7}$): buggy `E = Y_E * E0` gives **$1.17\times 10^{-4}\,\text{eV}$** (**$4.27\times 10^4\times$ too cold**, atom speed **$207\times$ too slow**!).
- At $E_0 = 500\,\text{eV}$ ($Y \approx 10^{-3}$, $\langle E_{\text{sput}}\rangle \approx 12\,\text{eV}$): buggy `E` is **$0.012\,\text{eV}$** (**$1{,}000\times$ too cold**, speed **$31.6\times$ too slow**), collapsing neutral W penetration depth and grossly overestimating prompt redeposition!
- Similarly in `"reflection"` (`L1449-L1450`), fast reflection is already selected conditionally with probability $R_N$, so `E = R_E * E` double-counts $R_N$ **if** the external `ye_*.dat` files (`extra_remote_files`, not stored in git, hence unverifiable from the repository alone) store raw Eckstein $R_E$ rather than pre-divided $R_E / R_N$.

### Secondary Confirmed Bugs in the Same Module
1. **`fluid_sputtering_yield` uses $2 T_e + 3 q T_e$ instead of $2 T_i + 3 q T_e$ under `WITH_TiTe` (`L1636, L1830`):** Contradicts its own comment (`L1634`) and `L1863` (underestimates impact energy whenever $T_i > T_e$ in SOL/divertor).
2. **`sample_fluid_particle_energy` (`L1925-L1931`):** Multiplies total energy by `sqrt(atomic_weights(Z_ion)/central_mass)`, violating thermal equipartition ($\frac{3}{2} k_B T_i$ is mass-independent while drift energy scales linearly as $m_{\text{ion}}/m_0$, not $\sqrt{m_{\text{ion}}/m_0}$!).
3. **`0/0 = NaN` crashes & poloidal/toroidal axis swap in wall projection:** `L934` divides by `total_yield` without guarding `total_yield == 0` below sputtering threshold; `L2057-L2059` computes `modulo(dphi - phi, dphi)` and `modulo(phi - dphi, dphi)` which are **both `0.d0`** whenever `phi` is a multiple of `dphi` (including `phi = 0` in 2D!), producing `0/0 = NaN` in `area(k)/sum(area)**2`. Furthermore, in [tools/mod_edge_elements.f90:L153-L161](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_edge_elements.f90#L153-L161) and `L2037-L2039`, `i_edge_nodes([1,3])` lie at $\phi_0$ and `i_edge_nodes([2,4])` lie at $\phi_1$ (toroidal index increments by `+1`, poloidal by `+toroidal_offset`), so scaling `area(1:2)` vs `area(3:4)` also applies toroidal weights to poloidal node pairs! *(Omitting `nsub_toroidal` at `L2057` is currently latent because `kinetic_main.f90:197` hardcodes `nsub_toroidal = 1`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_007`).

---

## 3. Fix Proposal

1. At `L1492-L1493`, evaluate `y_eval = this%yield%interp(E, theta)` and set `E = (energy_coeff / y_eval) * E` (when `y_eval > 0`, else `0.d0`), and document/divide by `fast_reflect_chance` in `"reflection"` if `ye_*.dat` stores $R_E$.
2. Pass `Ti_eV` into `fluid_sputtering_yield` (`2*Ti_eV + U_drop`).
3. Replace `central_mass` with `atomic_weights(Z_ion)` at **both** `L1925` (thermal $v_\parallel$) and `L1929` (reconstructed kinetic energy `0.5d0 * m_ion * v**2 / EL_CHG`) in `sample_fluid_particle_energy`, keep main-ion sound speed $c_s$ at `L1928`, and remove `L1931`.
4. Guard `total_yield <= 0.d0` before `L934`, use `patch%ien([1,2,4,3], i_edge_elm)` at `L2037-L2039` (so toroidal wraparound elements preserve `[n0@phi0, n0@phi1, n1@phi0, n1@phi1]` ordering), and branch on toroidal resolution at `L2057-L2062`: in 2D axisymmetric mode (`patch%nsub_toroidal * n_plane <= 1`), set pure 1D poloidal weights `weights = [d_pol1, d_pol1, d_pol0, d_pol0] / (2.d0 * max(d_pol0 + d_pol1, 1.d-30))` (avoiding spurious $\phi$ coupling and `0/0 = NaN` at `x = x_n1, phi = 0`), while in 3D multiply `[1,3]` by `(dphi - phi_loc)/dphi` and `[2,4]` by `phi_loc/dphi` (`phi_loc = modulo(particle%x(3), dphi)`).
