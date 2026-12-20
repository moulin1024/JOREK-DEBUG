# PART-003: Fluid Sputtering Treats Deuterium (`Z=-2`) as $q=2$ and Tritium (`Z=-3`) as $q=3$

| Field | Value |
|---|---|
| **Bug ID** | `PART-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** *(re-graded from T2 on 2026-12-19)*. A silent error of up to three orders of magnitude in the D/T-driven tungsten source of `kinetic_main`'s opt-in `"fluid sputter"` wall action (the documented D→W use case, `docs/physics/kinetic_models/neutrals_and_impurities/particle_wall_interactions.md` L124–L133), with no regression test. The yield sets the weight of the sputtered W particles (`mod_particle_wall_interaction.f90` L1570, L1155) and the split between target species (L917–L934); with `ics` coupling those particles feed impurity density and radiation back into the MHD equations (`mod_particle_evolution.f90` L111–L113). When the fluid also carries positive-Z impurities (e.g. N, Ne), their sputtering is computed correctly, so the net W-source error is weighted by the D/T share of the yield. |
| **Category** | Plasma–Wall Interaction / Impurity Source (`particles/`) |
| **Affected File(s)** | [particles/mod_particle_wall_interaction.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1822-L1831), [L1861-L1863](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1861-L1863) |
| **Trigger Conditions** | Opt-in `kinetic_main` fluid wall actions with a D (`fluid_Z = -2`) or T (`-3`) background: `type = "fluid sputter"` sets the yield (fluid actions are off by default, `fluid_configs(:)%Z = -999`, `preset_parameters.f90` L1002–L1008); `"wall recomb"` gets only a wrong `fluid_heatflux` diagnostic (yield = 1). `do_wall_projection` is not a user switch (hard-coded `.true.`, L111). No regression test uses `"fluid sputter"`; `particle_imp_xpoint_600` and `_fixed_rng` run `"wall recomb"` with `fluid_Z = -2`, so they execute the line but only the diagnostic is affected. |
| **Git Provenance** | [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08, "first commit of merged branches develop and feature_ccs"), where the code sat in `particles/mod_particle_sputtering.f90` (L1117: `q = min(abs(background_species(j)), 4)`, with the same `3*q*T_e` heat-flux line and the same `Z <= 0 → q = 1` mapping inside the yield function); earlier history of the `feature_ccs` branch is not in the repository. [`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3) (2025-02-25) only moved the code into `mod_particle_wall_interaction.f90`; the bug was already there just before it. |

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
`fluid_sputtering_yield` already maps `Z <= 0` to `q = 1` (L1628–L1632), but the caller's `abs()` defeats it; `fluid2part_action` derives `q` correctly for the same species (L1109–L1111).

And at [L1861-L1863](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1861-L1863), the same wrong `q` is used in incident wall energy flux:
```fortran
Gamma_d * this%delta_t * (2.d0 * k_boltz * T_i + 3.d0 * k_boltz * q * T_e)
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Sheath-Accelerated Impact Energy
A singly charged hydrogen isotope ion ($\text{D}^+$ or $\text{T}^+$, physical charge $q = 1$) falling through the Debye sheath potential $V_{\text{sh}} \approx 3 k_B T_e / e$ strikes the tungsten (W) divertor target with kinetic energy:
$$E_{\text{impact}} = 2 k_B T_i + 3 q k_B T_e.$$
Assuming $T_i = T_e = T$ (the yield itself uses $E = 2T_e + 3qT_e$, L1612 and L1635–L1636, so for the yield these ratios are exact; the heat-flux diagnostic uses $2T_i$, so there they need $T_i = T_e$):
- **True ($\text{D}^+, \text{T}^+$ with $q = 1$):** $E_{\text{impact}} = 5 T$.
- **Buggy ($\text{D}^+$ with `q = 2`):** $E_{\text{impact}} = 8 T$ (**$+60\%$** impact energy and diagnostic wall heat flux!).
- **Buggy ($\text{T}^+$ with `q = 3`):** $E_{\text{impact}} = 11 T$ (**$+120\%$** impact energy and diagnostic wall heat flux!).

### 2.2 Exponential/Threshold Sensitivity of Tungsten Physical Sputtering Yield
For Deuterium on Tungsten (the D–W Eckstein coefficients in `mod_eckstein_y_ye.f90` L242 give $E_{\text{th}} = 228.84\,\text{eV}$; Tritium on W $E_{\text{th}} \approx 150\,\text{eV}$ is not verified, since no `y_TW.dat` is in the repository):
- At $T_e = T_i = 35\,\text{eV}$ (typical attached/inter-ELM divertor):
  - True $\text{D}^+$ ($q=1$): $E_{\text{impact}} = 175\,\text{eV} < E_{\text{th}} = 220\,\text{eV} \implies \mathbf{Y = 0}$ (below threshold, zero sputtering!).
  - Buggy $\text{D}^+$ (`q = 2`): $E_{\text{impact}} = 280\,\text{eV} > E_{\text{th}} \implies \mathbf{Y > 0}$ (spurious nonzero sputtering where physically zero occurs!).
- At $T_e = T_i = 50\,\text{eV}$:
  - True $\text{D}^+$ ($q=1$): $E_{\text{impact}} = 250\,\text{eV}$ (just above threshold, $Y \approx 2.5\times 10^{-5}$).
  - Buggy $\text{D}^+$ (`q = 2`): $E_{\text{impact}} = 400\,\text{eV}$ ($Y \approx 7.1\times 10^{-4}$, $28\times$ too large).
- For Tritium (`fluid_Z = -3` $\to$ `q = 3`): $E_{\text{impact}}$ is inflated by **$2.2\times$** ($11 T$ vs $5 T$), shifting the effective sputtering temperature threshold from $T_{\text{th}} = 30\,\text{eV}$ down to $13.6\,\text{eV}$ (assuming $E_{\text{th}}(\text{T→W}) = 150\,\text{eV}$; not verified).
- **D→W yield ratio (buggy / true) from the code's own Eckstein fit** (`mod_eckstein_y_ye.f90` L182–L199, coefficients L242): $1426\times$ at $T_e = 46\,\text{eV}$, $100\times$ at $47.3$, $28\times$ at $50$, $10\times$ at $56.7$, $2.5\times$ at $100$, $2\times$ at $121$ and $1.3\times$ at $200\,\text{eV}$. For $28.6 < T_e < 45.8\,\text{eV}$ the true yield is 0 but the buggy one is not.

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_part_003`).
2. Call `fluid_sputtering_yield` for Deuterium (`fluid_Z = -2`) at $T_e = 35\,\text{eV}$ with `q = 1` vs `q = min(abs(-2), 4) = 2`: `q = 1` returns $0$ (below threshold) while `q = 2` returns substantial sputtering!

---

## 4. Impact Analysis

- **Affected studies (since October 2020, [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6)):** any JOREK tungsten erosion / impurity-sourcing simulation driven by `"fluid sputter"` with a deuterium or tritium plasma. The earlier claim that only 2025–2026 studies are affected was wrong: `711d20d35` only moved the code. *(The cited Hoelzl et al., Nucl. Fusion 2026 was not verified.)*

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

*(Simpler alternative: pass `this%fluid_Z` to `fluid_sputtering_yield`, whose L1628–L1632 mapping already handles D and T, and reuse the `q` logic of L1109–L1111 for the heat-flux diagnostic.)*
