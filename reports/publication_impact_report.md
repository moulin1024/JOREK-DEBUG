# Potential biases in JOREK predictions of plasma cooling and wall erosion

## Abstract

A tokamak uses magnetic fields to confine a fusion plasma, a hot gas of ions and electrons. Energy escaping the plasma can heat and erode the vessel wall. JOREK simulates the plasma as an electrically conducting fluid coupled to the magnetic field. We examined whether numerical errors could alter published predictions of plasma cooling and wall erosion. Under specific conditions, JOREK underestimates heat loss at the wall and overestimates the energy of incoming ions. Both effects could widen the predicted area of erosion. No change to a published conclusion has been demonstrated.

## Methods

From 104 JOREK simulation studies available between 2020 and 2026, we selected [17 papers](./publication_evidence.md) whose physical models were relevant to errors in the [JOREK source code](https://github.com/iterorganization/JOREK/tree/963d5790afd65acc1ee8d770ae205dab9f04b2be). Four linked a potentially affected process to a testable prediction. We compared the published assumptions with the equations in this version of JOREK and varied one term at a time under fixed plasma conditions. We did not repeat the original simulations.

## Heat loss and erosion at the wall

Heat flows along magnetic field lines. Where they run nearly parallel to the wall, JOREK imposes a minimum heat flux to prevent artificial heat accumulation. [Artola et al. (2021)](https://doi.org/10.1088/1361-6587/abf620) simulated a plasma moving vertically into contact with the wall of the COMPASS tokamak. Reducing the assumed minimum angle between the magnetic field and the wall from 2° to 1° increased the electron temperature near contact by up to 25%. The plasma motion and current decay changed little.

The [heat flux calculation](../rmhd_core/RMHD-003_grazing_sheath_ion_heating.md) subtracts heat carried by plasma flow even when that contribution vanishes. For zero flow across the wall, equal ion and electron temperatures and the study’s heat transmission coefficient of 11, only 39% of the prescribed minimum heat flux remains. This could leave the plasma hotter near contact. Because the angle also controls particle losses, the 25% temperature response cannot be attributed to the heat flux error.

The temperature near the wall also influences erosion. In simulations of the HL-3 tokamak, [Z. Liang et al. (2026)](https://doi.org/10.1016/j.nme.2026.102206) found that an energy burst broadened the region where deuterium ions dislodged carbon atoms from the target. This process, called physical sputtering, requires a minimum impact energy.

Ions gain energy in the electric field next to the target in proportion to their charge. Deuterium is a hydrogen isotope with mass number two and ionic charge one. The [impact energy formula](../particles_and_rng/PART-003_fluid_sputtering_deuterium_tritium_charge.md) in one JOREK model uses the mass number as the charge. At an electron temperature of 10 electronvolts (eV), this gives an impact energy of 80 eV instead of 50 eV. This 60% overestimate could extend predicted erosion into cooler regions where ions fall below threshold. The paper does not specify how its sputtering model assigns the charge.

## Cooling by ionization and radiation

Ionizing a neutral deuterium atom takes 13.6 eV. In simulations of rapid cooling after deuterium and neon injection, [Bandaru et al. (2024)](https://doi.org/10.1063/5.0213962) found that JOREK and a second code predicted similar plasma currents. Their temperature profiles differed mainly in the timing of cooling from the edge towards the centre.

JOREK can [count the ionization energy twice](../rmhd_core/RMHD-007_double_counted_D_ionization_energy.md), once as the ion population grows and again as a separate loss of 13.71 eV by default. The combined cost of 27.31 eV per ionization would accelerate cooling at a fixed ionization rate. The model examined here lacks the option for high-energy electrons used by Bandaru et al. Whether their version included both losses is unknown. The timing difference remains unexplained.

Injected nitrogen radiates part of the plasma’s energy, spreading the heat load over a wider area. In simulations of the ASDEX Upgrade tokamak, [Y. C. Liang et al. (2026)](https://doi.org/10.1063/5.0326876) found a steady peak in radiation 6.8 cm above the magnetic X-point. The X-point lies on the boundary separating closed magnetic surfaces from field lines that reach the wall.

A neutral deuterium atom can transfer its electron to a fast deuterium ion. This charge exchange produces a fast neutral atom that can carry energy away from the radiating region. In pure deuterium, electron and ion densities are equal. Ionized nitrogen supplies extra electrons but no deuterium ions. If nitrogen supplies half the electrons, [using electron density to count collision partners](../particles_and_rng/PART-043_kinetic_cx_impurity_electron_density.md) doubles the calculated charge exchange rate at a fixed rate coefficient.

An [earlier thesis](https://pure.mpg.de/pubman/item/item_3628051_2/component/file_3628052/IPP%202025-01.pdf#page=34) reported the same height before this implementation was documented. The original collision formula and any resulting shift in the radiation peak remain uncertain.

## Implications for published results

In the COMPASS study, the plasma current gave little indication of the sensitivity of the local temperature. Even exact conservation of particles and energy can conceal errors in reaction and heating rates.

In a deuterium plasma containing 80% neon by mass at an electron temperature of 1.5 eV, JOREK predicted net ionization when it used scaled mass density to [evaluate atomic rates](../rmhd_core/RMHD-039_model600_deuterium_adas_mass_density.md). Using the electron density required by the atomic data reversed the balance in favour of recombination, in which ions capture electrons. Both calculations conserved deuterium nuclei. In a separate test with equal masses of deuterium and argon, ions at 1,500 eV heated electrons at 1,000 eV. [Treating all ions as deuterium](../full_mhd/FMHD-022_model750_impurity_thermalization.md) overestimated the heating rate by 35.7%. The electrons still gained exactly the energy that the ions lost.

The size of a local error alone cannot establish its impact on a published prediction. A 60% overestimate of ion energy could have little effect far below the sputtering threshold but determine whether erosion occurs near it. Quantifying the bias requires comparing the original simulation with one in which only the relevant term is corrected, allowing for uncertainty from numerical resolution and particle sampling.

## Supplementary material

[Study selection, equations and numerical comparisons](./publication_evidence.md) · [Figures from the literature](./publication_figures.md) · [Bibliography](./publication_bibliography.csv)
