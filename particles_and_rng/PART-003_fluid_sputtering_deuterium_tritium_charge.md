# PART-003: Fluid Sputtering Treats Deuterium (`Z=-2`) as $q=2$ and Tritium (`Z=-3`) as $q=3$

| Field | Value |
|---|---|
| **Bug ID** | `PART-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — Tier 1 (Critical Near Sputtering Threshold: $+60\%$ D / $+120\%$ T Impact Energy Overestimate)** |
| **Category** | Plasma–Wall Interaction / Impurity Source (`particles/`) |
| **Affected File(s)** | [particles/mod_particle_wall_interaction.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1822-L1831), [L1861-L1863](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1861-L1863) |
| **Trigger Conditions** | Fluid-driven wall sputtering (`type = "fluid sputter"`) or wall energy projection (`do_wall_projection = .true.`) with Deuterium (`fluid_Z = -2`) or Tritium (`fluid_Z = -3`) background plasma |
| **Git Provenance** | [`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3) (2025-02-25) |

---

## 1. Detailed Bug Description

In JOREK's atomic-element convention ([tools/mod_atomic_elements.f90:L14-L19](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_atomic_elements.f90#L14-L19)), `-1` = electron, `+1` = Hydrogen (H), `-2` = Deuterium (D, ion charge $q = 1$), and `-3` = Tritium (T, ion charge $q = 1$), while positive integers $> 1$ denote impurity atomic numbers $Z$.

At [particles/mod_particle_wall_interaction.f90:L1822-L1830](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1822-L1830), the code converts `this%fluid_Z` into ion charge state `q`:

```fortran
! particles/mod_particle_wall_interaction.f90:1822-1831 (BUGGY!)
! Assume an impact angle of 0!
! need the abs here because we cheat using negative numbers to indicate D, T
! cap ionisation level to 4
q = min(abs(this%fluid_Z), 4)    ! BUG: fluid_Z = -2 (D) -> q = 2; fluid_Z = -3 (T) -> q = 3 !!
select case(trim(this%type))
case("wall recomb")
  yield = 1.d0
case("fluid sputter")
  yield = fluid_sputtering_yield(this%yield, T_e * K_BOLTZ/EL_CHG, q, 0.d0)
```
And at [L1861-L1863](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1861-L1863), the same wrong `q` is used in incident wall energy flux:
```fortran
Gamma_d * this%delta_t * (2.d0 * k_boltz * T_i + 3.d0 * k_boltz * q * T_e)
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Sheath-Accelerated Impact Energy
A singly charged hydrogen isotope ion ($\text{D}^+$ or $\text{T}^+$, physical charge $q = 1$) falling through the Debye sheath potential $V_{\text{sh}} \approx 3 k_B T_e / e$ strikes the tungsten (W) divertor target with kinetic energy:
$$E_{\text{impact}} = 2 k_B T_i + 3 q k_B T_e.$$
Assuming $T_i = T_e = T$:
- **True ($\text{D}^+, \text{T}^+$ with $q = 1$):** $E_{\text{impact}} = 5 T$.
- **Buggy ($\text{D}^+$ with `q = 2`):** $E_{\text{impact}} = 8 T$ (**$+60\%$** impact energy and diagnostic wall heat flux!).
- **Buggy ($\text{T}^+$ with `q = 3`):** $E_{\text{impact}} = 11 T$ (**$+120\%$** impact energy and diagnostic wall heat flux!).

### 2.2 Exponential/Threshold Sensitivity of Tungsten Physical Sputtering Yield
For Deuterium on Tungsten (Eckstein 2007 threshold $E_{\text{th}} \approx 220\,\text{eV}$; Tritium on W $E_{\text{th}} \approx 150\,\text{eV}$):
- At $T_e = T_i = 35\,\text{eV}$ (typical attached/inter-ELM divertor):
  - True $\text{D}^+$ ($q=1$): $E_{\text{impact}} = 175\,\text{eV} < E_{\text{th}} = 220\,\text{eV} \implies \mathbf{Y = 0}$ (below threshold, zero sputtering!).
  - Buggy $\text{D}^+$ (`q = 2`): $E_{\text{impact}} = 280\,\text{eV} > E_{\text{th}} \implies \mathbf{Y > 0}$ (spurious nonzero sputtering where physically zero occurs!).
- At $T_e = T_i = 50\,\text{eV}$:
  - True $\text{D}^+$ ($q=1$): $E_{\text{impact}} = 250\,\text{eV}$ (just above threshold, $Y \sim 10^{-5}$).
  - Buggy $\text{D}^+$ (`q = 2`): $E_{\text{impact}} = 400\,\text{eV}$ (near threshold, yield amplification depends on the loaded Eckstein table and can become very large right around $E_{\text{th}}$, while well above threshold the ratio moderates).
- For Tritium (`fluid_Z = -3` $\to$ `q = 3`): $E_{\text{impact}}$ is inflated by **$2.2\times$** ($11 T$ vs $5 T$), shifting the effective sputtering temperature threshold from $T_{\text{th}} = 30\,\text{eV}$ down to $13.6\,\text{eV}$!

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_part_003`).
2. Call `fluid_sputtering_yield` for Deuterium (`fluid_Z = -2`) at $T_e = 35\,\text{eV}$ with `q = 1` vs `q = min(abs(-2), 4) = 2`: `q = 1` returns $0$ (below threshold) while `q = 2` returns substantial sputtering!

---

## 4. Impact Analysis

- **Affected studies (`2025–2026` ONLY — introduced 2025-02-25):** Any 2025–2026 JOREK tungsten erosion / impurity-sourcing simulation driven by `"fluid sputter"` with Deuterium or Tritium plasma (e.g., sections of Hoelzl et al., *Nucl. Fusion* 2026). Older 2019–2024 tungsten studies predate `711d20d35`.

---

## 5. Fix Proposal

```diff
--- a/particles/mod_particle_wall_interaction.f90
+++ b/particles/mod_particle_wall_interaction.f90
@@ -1821,8 +1821,11 @@
       ! Assume an impact angle of 0!
-      ! need the abs here because we cheat using negative numbers to indicate D, T
-      ! cap ionisation level to 4
-      q = min(abs(this%fluid_Z), 4)
+      ! Negative fluid_Z encodes D (-2) and T (-3), which have ion charge q = 1 (H is +1, electron is -1).
+      ! For positive impurity Z, cap ionisation level to 4.
+      if (this%fluid_Z < 0) then
+        q = 1
+      else
+        q = min(this%fluid_Z, 4)
+      end if
```
