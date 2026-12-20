# Potential effects of numerical errors on published JOREK plasma simulations

## Abstract

We assessed how numerical errors in JOREK, a nonlinear magnetohydrodynamic code for magnetically confined plasmas, could affect published predictions. We examined 11 possible sources of error across 17 papers. Of 27 comparisons, four warrant controlled simulations, eight remain unresolved and 15 involved calculations that excluded the proposed mechanism. The four proposed tests address electron temperature near the wall, plasma cooling, carbon erosion and the position of a radiating layer. The available evidence does not establish a change to any published result.

## Methods

We screened 121 records from 2020–2026, representing 120 distinct works. Of the 111 available in full text, 104 reported JOREK simulations. We selected papers by matching their equations and operating conditions to 13 potential sources of error in the [JOREK reference version](https://github.com/iterorganization/JOREK/tree/963d5790afd65acc1ee8d770ae205dab9f04b2be). Two mechanisms had no corresponding study.

Each comparison paired one mechanism with one published calculation. A controlled comparison required a documented physical process and a reported observable that could be tested by varying one term. We classified comparisons as unresolved when a required model choice was unknown and excluded those for which the stated assumptions ruled out the mechanism.

## Results

### Predictions suitable for controlled comparison

**Electron temperature near the wall.** [Artola et al. (2021, Fig. 8)](https://arxiv.org/abs/2101.01755v1) found that reducing the minimum angle between the magnetic field and the wall from 2° to 1° increased the electron temperature near contact by up to 25%. The angle sets lower bounds on both heat and particle flux. Varying only the heat loss coefficient at each angle would separate these effects.

**Cooling after injection.** [Bandaru et al. (2024, Figs. 1–2)](https://doi.org/10.1063/5.0213962) found that JOREK and a second simulation code, GO, predicted similar plasma currents after deuterium and neon injection. Their temperature profiles differed mainly in timing. JOREK can account for deuterium ionization energy twice, through both the change in ion density and an explicit energy loss. Holding the imposed cooling history fixed would isolate how counting this energy once affects the subsequent cooling front.

**Carbon erosion.** [Z. Liang et al. (2026, section 2.2)](https://doi.org/10.1016/j.nme.2026.102206) calculated carbon ejection from the energy of deuterium ions striking the target. Assigning charge two to a singly charged ion overestimates sheath acceleration. The yield can change sharply near the sputtering threshold. The test would vary only the assumed charge at fixed flux, temperature, incidence angle and yield curve.

**Radiation near the magnetic X-point.** [Y. C. Liang et al. (2026, Figs. 5–7)](https://doi.org/10.1063/5.0326876) simulated a stationary radiating layer 6.8 cm above the X-point after nitrogen injection. Nitrogen contributes electrons but supplies no deuterium ions. A charge-exchange model that counts all electrons as proxies for deuterium ions therefore overestimates the collision rate. The deuterium-only phase provides a control. After seeding, the relevant observables are the charge-exchange rate, boundary heat flux and height of the radiating layer.

### Magnitudes in isolated calculations

**Table 1.** Local calculations at fixed plasma conditions. Each reference value changes only the term in question. The differences quantify errors in those terms and cannot be extrapolated to a discharge.

| Quantity and conditions | JOREK implementation | Reference calculation |
|---|---:|---:|
| [Minimum sheath heat loss](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) relative to the prescribed value, single temperature and transmission coefficient 11 | 0.394 | 1 |
| [Energy removed per deuterium ionization](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md), with both terms active in JOREK | 27.31 eV | 13.60 eV |
| [Incident deuterium energy](../particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) at electron temperature $T_e$ expressed in eV | $8T_e$ | $5T_e$ |
| [Charge-exchange probability](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) during 0.5 μs at 10 eV | 58.57% | 35.64% |

The charge-exchange probability is $1-\exp(-K n\Delta t)$, where $K$ is the rate coefficient, $n$ the density of collision partners and $\Delta t$ the time interval. The [hydrogen atomic data](https://open.adas.ac.uk/element/detail/adf11/ccd96/ccd96_h.dat) gave $K=1.76250\times10^{-14}$ m³ s⁻¹. At a fixed electron density of $10^{20}$ m⁻³, using the deuterium ion density of $5\times10^{19}$ m⁻³ for $n$ reduced the probability by 23 percentage points.

## Interpretation and limitations

Conservation tests alone can miss errors in reaction and energy transfer rates. In a deuterium–neon mixture at an electron temperature of 1.5 eV, evaluating [atomic rates](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md) at the electron density in place of normalized mass density reversed the net reaction from ionization to recombination. Both calculations conserved the number of deuterium nuclei. Whether Bandaru et al. used density-dependent rates remains unknown.

At 50% argon by mass, the [electron heating rate](../full_mhd/FMHD-022_model750_impurity_thermalization.md) calculated by treating all mass as deuterium exceeded the sum of the individual species contributions by 35.7% at fixed Coulomb logarithm. The heat gained by electrons still matched the heat lost by ions. [Zhang et al. (2025)](https://doi.org/10.1088/1741-4326/adcfb4) omitted this exchange. Their [2026 study](https://doi.org/10.1088/1741-4326/ae7613) included it, but the treatment of impurity mass remains uncertain.

## Conclusion

The four proposed comparisons require the original software and inputs. Each should reproduce the published observable, change one term and compare the resulting difference with numerical and sampling uncertainty. The selected sample cannot establish how often numerical errors affect the wider literature.

## Supporting material

[Study selection and evidence for all 27 comparisons](./publication_evidence.md) · [Supplementary figures](./publication_figures.md) · [Bibliography](./publication_bibliography.csv) · [Numerical calculations](../verification/verify_all_derivations.py) · [Mixed-plasma tests](../verification/mixed_species/README.md)
