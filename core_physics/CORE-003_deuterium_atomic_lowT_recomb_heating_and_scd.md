# CORE-003: Deuterium Atomic Coefficients Inject Discontinuous $+13.71\,\text{eV}$ Spurious Electron Heating Below $0.2\,\text{eV}$ (and at All $T_e$ in `old_deuterium_atomic`), Plus `Srec` $\sqrt{2}$ Factor & `rec_rate_to_kinetic` `scd(1)` Bug

| Field | Value |
|---|---|
| **Bug ID** | `CORE-003` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Energy Conservation Violation & Artificial $0.2\,\text{eV}$ Heating Barrier)** |
| **Category** | Shared Deuterium Atomic Coefficients (`models/mod_atomic_coeff_deuterium.f90`) |
| **Affected File(s)** | [models/mod_atomic_coeff_deuterium.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_atomic_coeff_deuterium.f90#L129-L137), [L177-L186](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_atomic_coeff_deuterium.f90#L177-L186), [L235-L243](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_atomic_coeff_deuterium.f90#L235-L243), [L270-L275](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_atomic_coeff_deuterium.f90#L270-L275), [L285-L286](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_atomic_coeff_deuterium.f90#L285-L286), [L370](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_atomic_coeff_deuterium.f90#L370) |
| **Affected Models** | `model600` (`with_neutrals = .true.`), `model500` *(Bug B `correct_neg` only passed by `model600`+diagnostics; Bug D `rec_rate_to_kinetic` is currently **latent** with zero runtime impact)* |
| **Trigger Conditions** | **Bug A:** Detached divertor / cold MGI / SPI plasma cooling below $T_e = 0.2\,\text{eV}$. **Bug B:** `model600`+diagnostics (`correct_neg = .true.`) when raw `ne0 < rho_min` (default `1.d-20`, i.e., negative density). **Bug C:** Opt-in `old_deuterium_atomic = .true.` (default `.false.`, active in 3 regtests). **Bug D:** Latent (`Sion_T`/`dSion_dT` from `rec_rate_to_kinetic` unused or multiplied by `rn0 = 0` at all 4 call sites) |
| **Git Provenance** | **[`b3011f7a52`](https://github.com/iterorganization/JOREK/commit/b3011f7a5251802a9b72dfe3fd61699393058fd7)** (2025-04-10 — moved `LradDcont_corr = LradDcont_T - Srec_T * ksi_ion_norm` to `L285`, introducing Bugs A, B interaction, and C1); [`7e35756ce2`](https://github.com/iterorganization/JOREK/commit/7e35756ce2dca501fde03f43f7377cf1fdbc45f2) (2021-01-29 — Bug D `rec_rate_to_kinetic` only) |

---

## 1. Detailed Bug Description

In [models/mod_atomic_coeff_deuterium.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_atomic_coeff_deuterium.f90#L129-L137), both the default ADAS polynomial fit (`L129–L137`) and the OpenADAS branch (`L235–L243`) zero `LradDcont_T` below $0.2\,\text{eV}$ while leaving `Srec_T` active, and then unconditionally subtract `Srec_T * ksi_ion_norm` at `L285`:

```fortran
! L129-137 (and identically L235-243 in OpenADAS branch):
if ( Te_eV < 0.2d0) then  ! --- Don't radiate or ionize below 0.2 eV, recombination allowed
  LradDcont_T   = 0.d0
  ...
  Sion_T        = 0.d0
endif
...
! L270-275 (when correct_neg = .true. and ne0 < rho_min):
if (ne0 < rho_min) then
  Sion_T = 0.d0; dSion_dT = 0.d0; Srec_T = 0.d0; dSrec_dT = 0.d0  ! LradDcont_T NOT zeroed!
endif
...
! L285-286:
LradDcont_corr     = LradDcont_T   - Srec_T   * ksi_ion_norm   ! BUG: 0 - 13.71 eV * Srec_T < 0 !!
dLradDcont_dT_corr = dLradDcont_dT - dSrec_dT * ksi_ion_norm
```

Additionally:
- **`old_deuterium_atomic = .true.` (`L177-L185`, `L285`):** `L183` includes Bremsstrahlung **only** (no recombination radiation), yet `L285` still subtracts `13.71 eV * Srec_T` at **all** $T_e$; `L177` multiplies `13.6` by `2.d0` AND divides `T0` by `2.d0` (extra $\sqrt{2} = +41.4\%$ factor in `Srec_T`); and `L185` has `8` instead of `4` ($2\times$ derivative error).
- **`rec_rate_to_kinetic` (`L370`) *(Latent — zero current runtime impact)*:** Calls `ad_deuterium%scd%interp(1, ...)` instead of `0` (reading unfilled ADAS slot `1` = $10^{-66}\,\text{m}^3/\text{s}$), though all 4 in-tree callers either ignore `Sion_T`/`dSion_dT` (`model307:800`, `mod_integrals3D:908`, `mod_integrate_recomb:205,210`) or have `rn0 = 0` (`model600:1400`).

---

## 2. Mathematical Derivation & Proof

In the electron internal-energy equation, each recombination emits total photon power $L_{\text{PRB}} = \chi_{\text{ion}} S_{\text{rec}} + \langle E_{e,\text{cap}}\rangle S_{\text{rec}} - Q_{3\text{body}}$, where $\chi_{\text{ion}} = 13.71\,\text{eV}$. Removing the ionization potential $\chi_{\text{ion}} S_{\text{rec}}$ gives the net electron kinetic-energy loss $L_{\text{cont,corr}} = L_{\text{PRB}} - \chi_{\text{ion}} S_{\text{rec}}$, which enters `model600`/`model500` as `- n_e * n_D * LradDcont_corr`.

- At $T_e = 0.2000\,\text{eV}$ ($n_e = 10^{20}\,\text{m}^{-3}$, default ADAS fit): $L_{\text{PRB}}/S_{\text{rec}} = 12.13\,\text{eV}$, so $L_{\text{cont,corr}}/S_{\text{rec}} = -1.58\,\text{eV}$ (small three-body heating; at $n_e \lesssim 10^{18}\,\text{m}^{-3}$, $L_{\text{PRB}}/S_{\text{rec}} > 13.71\,\text{eV}$, net cooling).
- At $T_e = 0.1999\,\text{eV}$: setting `LradDcont_T = 0` yields:
  $$L_{\text{cont,corr}} = 0 - 13.71\,\text{eV}\cdot S_{\text{rec}} \implies \text{spurious electron heating jumps by } \mathbf{+12.13\,\text{eV/recomb}} \text{ (}8.7\times\text{ jump!)}$$
  violating total energy conservation and creating an unphysical heating wall right at $T_e = 0.2\,\text{eV}$!
- Conversely, at `ne0 < rho_min` (`L270-L275`), zeroing `Srec_T` while leaving `LradDcont_T` nonzero produces a discontinuous $+12.13\,\text{eV}\cdot S_{\text{rec}}$ cooling spike.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_003`).

---

## 4. Impact Analysis

- Directly impacts deeply detached divertor simulations, X-point radiators, and cold MGI/SPI post-TQ plasmas in `model600` and `model500` whenever $T_e$ approaches $0.2\,\text{eV}$ (causing discontinuous $+13.71\,\text{eV}$ heating spikes and stalling Newton convergence), and breaks energy conservation at all $T_e$ under `old_deuterium_atomic = .true.`.

---

## 5. Fix Proposal

1. Below $T_e = 0.2\,\text{eV}$ (`L129-137`, `L235-243`): freeze `LradDcont_T` at its $0.2\,\text{eV}$ value alongside `Srec_T` (removing `LradDcont_T = 0.d0`, keeping `dLradDcont_dT = 0.d0`) so `LradDcont_corr` stays continuous and energy-conserving.
2. At `L270-275`: also zero `LradDcont_T, dLradDcont_dT, LradDrays_T, dLradDrays_dT` when `ne0 < rho_min`.
3. For `old_deuterium_atomic`: skip `- Srec_T * ksi_ion_norm` at `L285` (since `L183` is pure Bremsstrahlung), remove `2.d0*` in `L177-178`, and change `8` $\to$ `4` in `L185`.
4. At `L370`: change `ad_deuterium%scd%interp( 1, ...)` to `ad_deuterium%scd%interp( 0, ...)`.
