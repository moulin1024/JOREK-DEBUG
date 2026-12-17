# PART-007: Sputtered Atom Energy Uses Eckstein $Y_E$ Without Dividing by Yield $Y$ ($10^3\text{–}4\times 10^4\times$ Too Cold!), Plus `T_e` vs. `T_i`, Mass Scaling, & `0/0` NaNs

| Field | Value |
|---|---|
| **Bug ID** | `PART-007` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Sputtered W Atoms $10^3\text{–}4\times 10^4\times$ Too Cold, Speed $32\text{–}207\times$ Too Slow!)** |
| **Category** | Plasma–Wall Sputtering & Reflection (`particles/mod_particle_wall_interaction.f90`) |
| **Affected File(s)** | [particles/mod_particle_wall_interaction.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L934), [L1447-L1450](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L1447-L1450), [L1483-L1494](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L1483-L1494), [L1617-L1636](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L1617-L1636), [L1830](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L1830), [L1925-L1931](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L1925-L1931), [L2057-L2059](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L2057-L2059) |
| **Affected Models** | Kinetic impurity sputtering & reflection runs (`"fluid sputter"`, `"self sputter"`, `"reflection"`; distinct from `PART-003`) |
| **Trigger Conditions** | **Bug A:** Default `use_thompson = .false.` (`L93`) in `"fluid sputter"` / `"self sputter"` (and `"reflection"` with Eckstein $R_E$ tables). **Bug B:** `WITH_TiTe` with $T_i \neq T_e$. **Bug C:** Non-main-ion mass in `sample_fluid_particle_energy`. **Bug D:** Below-threshold `total_yield = 0` or `phi = 0` in wall projection |
| **Git Provenance** | `711d20d35a` (2025-02-25, Daniel Maris) |

---

## 1. Detailed Bug Description & Mathematical Proof

### Bug A: `E = Y_E * E` Omits `/ Y` ([L1492-L1493](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L1492-L1493), [L1449-L1450](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_particle_wall_interaction.f90#L1449-L1450))
```fortran
! Default path (use_thompson = .false.):
energy_coeff = this%energy%interp(E, theta)
E = energy_coeff * E                          ! BUG: Y_E = Y * <E_sput>/E_0 => must divide by Y!!
```
In [particles/mod_eckstein_y_ye.f90:L206-L224](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/particles/mod_eckstein_y_ye.f90#L206-L224), `this%energy` computes Eckstein's **sputtered energy coefficient** $Y_E(E_0, \theta) \equiv \frac{\sum E_{\text{sput}}}{E_0} = Y(E_0, \theta)\frac{\langle E_{\text{sput}}\rangle}{E_0}$ (explicitly vanishing at threshold as $(E_0/E_{\text{th}} - 1)^\mu$). Because the outgoing superparticle weight is **already** scaled by $Y$, setting `E = Y_E * E_0` instead of $\langle E_{\text{sput}}\rangle = (Y_E / Y)\, E_0$ underestimates sputtered atom energy by a factor of $Y$:
- For $\text{D}\to\text{W}$ at $E_0 = 250\,\text{eV}$ ($Y = 2.34\times 10^{-5}$, physical $\langle E_{\text{sput}}\rangle \approx 5\,\text{eV}$, $Y_E \approx 4.68\times 10^{-7}$): buggy `E = Y_E * E0` gives **$1.17\times 10^{-4}\,\text{eV}$** (**$4.27\times 10^4\times$ too cold**, atom speed **$207\times$ too slow**!).
- At $E_0 = 500\,\text{eV}$ ($Y \approx 10^{-3}$, $\langle E_{\text{sput}}\rangle \approx 12\,\text{eV}$): buggy `E` is **$0.012\,\text{eV}$** (**$1{,}000\times$ too cold**, speed **$31.6\times$ too slow**), collapsing neutral W penetration depth and grossly overestimating prompt redeposition!
- Similarly in `"reflection"` (`L1449-L1450`), fast reflection is already selected conditionally with probability $R_N$, so `E = R_E * E` double-counts $R_N$ whenever `ye_*.dat` stores Eckstein $R_E$ instead of $R_E/R_N$.

### Secondary Confirmed Bugs in the Same Module
1. **`fluid_sputtering_yield` uses $2 T_e + 3 q T_e$ instead of $2 T_i + 3 q T_e$ under `WITH_TiTe` (`L1636, L1830`):** Contradicts its own comment (`L1634`) and `L1863` (underestimates impact energy whenever $T_i > T_e$ in SOL/divertor).
2. **`sample_fluid_particle_energy` (`L1925-L1931`):** Multiplies total energy by `sqrt(atomic_weights(Z_ion)/central_mass)`, violating thermal equipartition ($\frac{3}{2} k_B T_i$ is mass-independent while drift energy scales linearly as $m_{\text{ion}}/m_0$, not $\sqrt{m_{\text{ion}}/m_0}$!).
3. **`0/0 = NaN` crashes:** `L934` divides by `total_yield` without guarding `total_yield == 0` below sputtering threshold; `L2057-L2059` computes `modulo(dphi - phi, dphi)` and `modulo(phi - dphi, dphi)` which are **both `0.d0`** whenever `phi` is a multiple of `dphi` (including `phi = 0` in 2D!), producing `0/0 = NaN` in `area(k)/sum(area)**2` (and omits `nsub_toroidal`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_007`).

---

## 3. Fix Proposal

1. At `L1492-L1493`, evaluate `y_eval = this%yield%interp(E, theta)` and set `E = (energy_coeff / y_eval) * E` (when `y_eval > 0`, else `0.d0`), and document/divide by `fast_reflect_chance` in `"reflection"` if `ye_*.dat` stores $R_E$.
2. Pass `Ti_eV` into `fluid_sputtering_yield` (`2*Ti_eV + U_drop`).
3. Sample thermal $v_\parallel$ with `m_ion` in `sample_fluid_particle_energy`, add $c_s$, and remove `L1931`.
4. Guard `total_yield <= 0.d0` before `L934`, and fix `L2057-L2059` to `dphi = TWOPI/(n_period*n_plane*nsub_toroidal)`, `phi_loc = modulo(particle%x(3), dphi)`, `area(1:2) = area(1:2)*(dphi - phi_loc)`, `area(3:4) = area(3:4)*phi_loc`.
