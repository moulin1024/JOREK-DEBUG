# PART-003: Fluid sputtering assigns charges 2 and 3 to deuterium and tritium

| Field | Value |
|---|---|
| **Bug ID** | `PART-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** (regraded from T2 on 2026-12-19). An optional wall interaction can create a kinetic impurity source below the intended sputtering threshold. The size of the source depends on external yield data. |
| **Category** | Plasma–wall interaction and kinetic impurity sources |
| **Affected File(s)** | [particles/mod_particle_wall_interaction.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1822-L1835) and its [heat-flux projection](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1858-L1863) |
| **Affected Models** | `kinetic_main` with `fluid_configs` exposed in [model307](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/initialise_parameters.f90#L145) and [model600](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L218) |
| **Trigger Conditions** | A fluid origin with `Z = -2` (D) or `-3` (T), a `"fluid sputter"` action, nonzero incident flux and an active target with yield data. The separate `"wall recomb"` action shares the diagnostic error and keeps unit yield. |
| **Git Provenance** | [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08) contains the charge conversion. [`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3) (2025-02-25) moved it and changed the default interpolation. |

---

## 1. Detailed Bug Description

JOREK uses [negative identifiers](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_atomic_elements.f90#L12-L20) to distinguish isotopes. [Particle creation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1109-L1112) and [`fluid_sputtering_yield`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1628-L1636) assign charge 1 to both isotopes and cap positive atomic numbers at 4. In `project_sputter_vars_on_edge`, taking the absolute value first destroys the isotope information.

```fortran
q = min(abs(this%fluid_Z), 4)
select case(trim(this%type))
case("wall recomb")
  yield = 1.d0 !<assuming complete wall saturation
case("fluid sputter")
  yield = fluid_sputtering_yield(this%yield, T_e * K_BOLTZ/EL_CHG, q, 0.d0)
```

The [wall action defaults](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L90-L94) set `use_Yn_func = .false.`. [Loading the coefficients](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L861-L885) copies this flag into the yield object, overriding its own default. The [interpolator](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_eckstein_y_ye.f90#L102-L165) therefore uses tabulated normal-incidence yields. The D–W coefficients in [the format example](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_eckstein_y_ye.f90#L239-L249) illustrate a file layout. The production `y_DW.dat` and `y_TW.dat` files are external. An [unreadable file](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_eckstein_y_ye.f90#L279-L301) leaves the yield array unallocated and the interpolator returns zero.

---

## 2. Mathematical Derivation & Proof

With temperatures in eV, the [sheath increment and yield lookup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1606-L1636) give $E=(2+3q)T_e$. Both isotopes should sample $5T_e$. The pin samples $8T_e$ for D (**+60%**) and $11T_e$ for T (**+120%**). The incident heat projection uses $2T_i+3qT_e$, so those percentages apply to that diagnostic only for $T_i=T_e$ at fixed flux.

At normal incidence, the table returns zero for $E\le E_{\rm th}$. Between rows $(E_1,Y_1)$ and $(E_2,Y_2)$ the result is

$$
Y(E)=Y_1^aY_2^{1-a}, \qquad a=\max\left(0,\frac{\log E_2-\log E}{\log E_2-\log E_1}\right).
$$

The example D–W threshold of **228.84 eV** gives an onset temperature of $228.84/5=45.768$ eV. The erroneous charge lowers it to $228.84/8=28.605$ eV. At $T_e=35$ eV the sampled energy changes from 175 to 280 eV, crossing this threshold. When the reference yield is zero, a finite yield ratio is undefined.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` and inspect `verify_part_003`. To reproduce the isolated Fortran control, give `fluid_sputtering_yield` a D–W yield object with `use_Yn_func=.false.`, the example threshold, normal incidence and two **synthetic** rows at 250 and 400 eV. Set the first yield to $2.34\times10^{-5}$. Use $2.34\times10^{-4}$ for the second row in the rising table and repeat the first yield in the flat table. Compare charge 2 with charge 1.

| Table | $T_e$ (eV) | Pinned yield (atoms/ion) | Corrected yield (atoms/ion) |
|---|---:|---:|---:|
| Rising | 35 | $4.07698\times10^{-5}$ | 0 |
| Rising | 50 | $2.34\times10^{-4}$ | $2.34\times10^{-5}$ |
| Flat | 50 | $2.34\times10^{-5}$ | $2.34\times10^{-5}$ |

The same incident energies at 50 eV produce ratios of **10 and 1**. A separate forced analytic fit exercises a different branch and cannot establish a production yield multiplier.

---

## 4. Impact Analysis

[`kinetic_main`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/kinetic_main.f90#L292-L297) runs the configured wall actions. The code [integrates](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1565-L1571) $\Gamma_d\,\Delta t\,Y$ over the edge and uses it for [particle weight](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L1150-L1155). A [group sharing one target](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L911-L936) apportions superparticle counts among **origins** by their weighted yields. Positive atomic numbers keep the existing cap. The total change depends on each origin's incident flux and table. MHD feedback requires enabled coupling and interaction processes. The [extra density and radiated-power projections](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_evolution.f90#L90-L115) alone establish no change in the solved fields.

The [documented D and N example](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/kinetic_models/neutrals_and_impurities/particle_wall_interactions.md#L121-L142) enables sputtering into a tungsten target. Fluid wall actions [default to off](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L1002-L1009). The supplied `particle_imp_xpoint_600` and `particle_imp_xpoint_600_fixed_rng` inputs select D wall recombination. Neither tests sputtering. The wall projection [defaults to enabled](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_particle_wall_interaction.f90#L110-L112).

The charge conversion already appears in `mod_particle_sputtering.f90` at [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6). After the move in [`711d20d35`](https://github.com/iterorganization/JOREK/commit/711d20d35a2fcb1405e3e67e45337cbaf85b12c3), the current configuration path appears in [`ec82ae328`](https://github.com/iterorganization/JOREK/commit/ec82ae328c01a1b20597419c7927c89c38c77f48) (model307 namelist), [`ad87259b9`](https://github.com/iterorganization/JOREK/commit/ad87259b99a810854b328ff697a2fad4b2bf561b) (wall-action groups) and [`d3578a6cb`](https://github.com/iterorganization/JOREK/commit/d3578a6cb144118b035aa8f4bd0a242c9f22d1c2) (model600 namelist). These dates describe source history. Establishing an effect on an individual run requires its revision, input files, yield data and a paired rerun.

---

## 5. Fix Proposal

Use the same charge mapping as particle creation for both the yield lookup and heat projection. Preserve the signed identifier for file selection.

```diff
--- a/particles/mod_particle_wall_interaction.f90
+++ b/particles/mod_particle_wall_interaction.f90
@@ -1822,5 +1822,5 @@
       ! Assume an impact angle of 0!
-      ! need the abs here because we cheat using negative numbers to indicate D, T
-      ! cap ionisation level to 4
-      q = min(abs(this%fluid_Z), 4)
+      q = this%fluid_Z
+      if (q <= 0) q = 1
+      q = min(q, 4)
       select case(trim(this%type))
```

Repeat the two table controls, check D and T heat projections with unequal temperatures, and verify that H, positive impurity charges and unit recombination yield remain unchanged. In a mixed-origin wall test, compare the integrated weight and the per-origin counts separately.
