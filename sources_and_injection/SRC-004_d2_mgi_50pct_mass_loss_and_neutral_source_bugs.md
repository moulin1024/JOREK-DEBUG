# SRC-004: MGI molecular conversion, gas parameters, onset and drift normalization

| Field | Value |
|---|---|
| **Bug ID** | `SRC-004` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** |
| **Category** | Massive Gas Injection (`models/mod_injection_source.f90`, `models/mod_neutral_source.f90`) |
| **Affected File(s)** | [models/mod_injection_source.f90:101-128](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L101-L128), [models/mod_injection_source.f90:143-167](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L143-L167), [models/mod_injection_source.f90:205-256](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L205-L256), [models/mod_injection_source.f90:400-432](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L400-L432), [models/mod_neutral_source.f90:75-147](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L75-L147) |
| **Affected Models** | Impurity MGI (501, 502, 600, 750), neutral MGI (500, 600, 712, 750), impurity drift in model600 and diagnostics |
| **Trigger Conditions** | Non-SPI gas sources can miscount deuterium molecules, shift onset with positive tube length or use undefined volume when impurity drift is requested. |
| **Git Provenance** | [`08043628ce`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd) (2015-03-18), [`759a298940`](https://github.com/iterorganization/JOREK/commit/759a298940d4d3d5b8e1953b89055baa998cea7a) (2019-04-19), [`203c6196e6`](https://github.com/iterorganization/JOREK/commit/203c6196e68bb7e3e857ce3206a6aa52077005e9) (2023-07-26), [`3e6ab4e32f`](https://github.com/iterorganization/JOREK/commit/3e6ab4e32f3adb0237bd257ba1897ae6e60bffe5) (2023-09-28) |

---

## 1.1 Molecules versus atoms

[Model600](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1376-L1382) selects the neutral routine for fluid neutrals alone. With fluid impurities it calls [total_imp_source](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1451-L1459). [Both MGI flags, drift and tube length default off or zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L780-L810). The [502 regression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inxflow_502_fft/input#L142-L148) disables JET MGI.

[ADAS initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L37-L65) accepts D and rejects literal D2. D reaches the [D₂ fallback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L101-L128) with a warning and [atomic mass 2](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5338-L5353). Pressure-volume counts molecules. In [both impurity profiles](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L205-L256) multiplication by molecular mass cancels against the conversion to number density. The [final division](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L424-L432) uses the atomic mass ratio, leaving one atom per molecule. Apply the unused multiplicity for molecular profiles only. This halves the local coefficient relative to two atoms per D₂ molecule. Integrated reservoir error also depends on the pulse law and disabled [inventory cutoff](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L197-L205).

A compiled probe of the extracted routines used D, unit shape and volume, background mass 2, density normalization 1, tube length 4 m, area $10^{-4}$ m², reservoir $10^{-3}$ m³, 1 bar and correction 1. At 0.25 ms after onset, JET impurity and neutral sources were 0.00048894 and 0.00097787.

## 1.2 ASDEX gas

[Neutral JET](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L115-L121) doubles the count. [Neutral ASDEX](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L123-L147) omits doubling and uses neon parameters. Its speed coefficient is 252.15 m/s against 532.49 for D₂ at mass 4.0282 and heat-capacity ratio 1.4. This changes the decay time by 2.11× at fixed geometry. Impurity ASDEX uses mass 4 and 1.666, yielding 566.64 m/s. Specify gas-dependent constants separately from the SRC-001 pulse issue.

## 1.3 Onset and drift

[Impurity timing](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L158-L167) advances even constant and ASDEX sources by 1.444 ms in the probe. At −1 ms ASDEX returned 0.003994 versus zero for neutrals. With $x=5c_0t_{loc}/L$, the JET series derivative scales as $(1-1/x)^5(1+5/x)$. Its root at 1 implies 0.866 ms, whereas [neutral JET](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L75-L105) starts at 5/3. Gate unshifted time first and offset only JET by $L/(n_{gas}c_0)$.

[Non-SPI drift](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L402-L418) passes undefined volume with positive drift and the optional impurity output. Initialize it to zero for analytic normalization. [Model600 density](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1654) consumes this result.

## Git history

[`08043628ce`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd) added neutral ASDEX parameters and tube timing on 2015-03-18. [`759a298940`](https://github.com/iterorganization/JOREK/commit/759a298940d4d3d5b8e1953b89055baa998cea7a) added molecular conversion and atomic rescaling on 2019-04-19. [`203c6196e6`](https://github.com/iterorganization/JOREK/commit/203c6196e68bb7e3e857ce3206a6aa52077005e9) passed undefined drift volume on 2023-07-26. [`3e6ab4e32f`](https://github.com/iterorganization/JOREK/commit/3e6ab4e32f3adb0237bd257ba1897ae6e60bffe5) reintroduced it on 2023-09-28 after [`521a43dda9`](https://github.com/iterorganization/JOREK/commit/521a43dda9ebd1fbe224f0d9cbd231753a70834d) used initialized volume. [`c445e08a52`](https://github.com/iterorganization/JOREK/commit/c445e08a52130a84ea5fdbbfe176d70f294c6945) changed mass units on 2025-08-20.
