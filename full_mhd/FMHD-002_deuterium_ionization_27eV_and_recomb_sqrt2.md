# FMHD-002: Deuterium Ionization Threshold Doubled to $27.2\,\text{eV}$ ($10^6\times$ Underestimate at $1\,\text{eV}$) & Recombination Rate Inflated by $\sqrt{2}$ (`model712` & `model750`)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Orders-of-Magnitude Wrong D Ionization & $+41.4\%$ Recombination Error)** |
| **Category** | Full-MHD Neutral Atomic Physics (`models/model712/`, `models/model750/`) |
| **Affected File(s)** | [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1196-L1244); [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4867-L4914) |
| **Affected Models** | `model712`, `model750` (both 1T and 2T!) |
| **Trigger Conditions** | Unconditional whenever `with_neutrals = .true.` (default in both models) |
| **Git Provenance** | [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (2020-10-10 in `model712`), copied to `model750` in [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09) |

---

## 1. Detailed Bug Description

In both [models/model750/mod_elt_matrix_fft.f90:L4867-L4914](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4867-L4914) and [models/model712/mod_elt_matrix_fft.f90:L1196-L1244](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1196-L1244), single-$T$ `model500` formulas (where $T_0 = T_e + T_i = 2 T_e$) were copied directly and divided by **`Te0`** (already $T_e$, NOT $2 T_e$, even in 1T `model750` where `Te0 = T0 / 2.d0` at `L1138, 1154`!):

```fortran
! models/model750/mod_elt_matrix_fft.f90:4867-4914 (BUGGY on L4875, L4913-4914; identical in model712!)
Te_eV = Te0/(EL_CHG*MU_ZERO*central_density*1.d20)
...
coef_ion_3 = EL_CHG*MU_ZERO*central_density*1.d20 * 27.2d0   ! BUG 1: 27.2 eV divided by Te0 => U = 27.2 / Te_eV !!
Sion_T     = coef_ion_1*((coef_ion_3/Te0)**S_ion_puiss)*1/(coef_ion_2+coef_ion_3/Te0)*exp(-coef_ion_3/Te0)
...
Srec_T     = coef_rec_1 * 0.7d-19 * (13.6d0*(2.d0*EL_CHG*MU_ZERO*central_density*1.d20))**(0.5d0) * (Te0_corr)**(-0.5d0) ! BUG 2: extra sqrt(2)!
dSrec_dT   = - 0.25d0 * ... ! BUG 3: -0.25 instead of -0.5!
```

---

## 2. Mathematical Derivation & Proof

The Voronov (1997) hydrogenic electron-impact ionization rate is $\langle\sigma v\rangle_{\text{ion}} = A\frac{U^K}{X+U}e^{-U}$ with $U = 13.6\,\text{eV}/T_e$, $X = 0.232$, $K = 0.39$. Evaluating with $U_{\text{bug}} = 27.2\,\text{eV}/T_e = 2 U_{\text{true}}$ yields:
$$\frac{S_{\text{ion,bug}}}{S_{\text{ion,true}}} = 2^{0.39}\frac{0.232 + U}{0.232 + 2U} e^{-U}.$$
- $T_e = 1\,\text{eV}$ ($U=13.6$): **$8.20\times 10^{-7}$** (**$1.22\times 10^6\times$ too small!**)
- $T_e = 2\,\text{eV}$ ($U=6.8$): **$7.42\times 10^{-4}$** (**$1{,}348\times$ too small!**)
- $T_e = 5\,\text{eV}$ ($U=2.72$): **$0.0449$** (**$22.3\times$ too small!**)
- $T_e = 10\,\text{eV}$ ($U=1.36$): **$0.181$** (**$5.51\times$ too small!**)
- $T_e = 50\,\text{eV}$ ($U=0.272$): **$0.648$** (**$-35.2\%$ too small!**)

Meanwhile, `(13.6 * 2 * e*mu0*n0 / Te0)**0.5 = sqrt(2) * sqrt(13.6 / Te_eV)` inflates `Srec_T` by **$\sqrt{2} = +41.4\%$** at all $T_e > 0.1\,\text{eV}$ (and `dSrec_dT` uses `-0.25d0` instead of `-0.5d0`, currently masked in 2T by `dTe0_corr_dT = 0` at `model712:891`/`model750:1071` and offset in 1T `model750` by `dTe0_corr_dT = 1.0`).

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_002`).

---

## 4. Impact Analysis

- Shifts the ionization–recombination detachment temperature in Full-MHD `model712` and `model750` by a factor of $\sim 2$, delaying neutral burn-through and severely distorting divertor detachment, MGI, and SPI neutral dynamics.

---

## 5. Fix Proposal

Replace `27.2d0` with `13.6d0` in `coef_ion_3` (`model712:1205`, `model750:4875`), remove `2.d0*` in `Srec_T`/`dSrec_dT` (`model712:1243-1244`, `model750:4913-4914`), and change `-0.25d0` to `-0.5d0` (pairing with `FMHD-003` fixing `dTe0_corr_dT` in both `model750:1071` and `model712:891`).
