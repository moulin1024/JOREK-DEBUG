# RMHD-028: FFT assembly omits ECCD equations in `model305` and `model306`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-028` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Reduced-MHD ECCD Models & Neutral/Impurity Momentum Balance (`models/model305/`, `models/model306/`, `models/model501/`, `models/model502/`) |
| **Affected File(s)** | [models/model305/mod_elt_matrix_fft.f90:729-747](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix_fft.f90#L729-L747), [models/model306/mod_elt_matrix_fft.f90:729-747](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix_fft.f90#L729-L747), [models/model501/mod_elt_matrix_fft.f90:1330](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L1330), [models/model502/mod_elt_matrix_fft.f90:1518](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1518) |
| **Affected Models** | `model305`, `model306`, `model501`, `model502` |
| **Trigger Conditions** | Full toroidal range with `n_tor >= n_tor_fft_thresh` (preset 99) after resolving RMHD-019 build failures. |
| **Git Provenance** | [`bba126e631`](https://github.com/iterorganization/JOREK/commit/bba126e631ea9f97e535a57e78aea7b94725df10) (2013-04-03), [`304b2db356`](https://github.com/iterorganization/JOREK/commit/304b2db3569a761773bbd76a3945b1dc40c158aa) (2014-03-05), [`9ecc192997`](https://github.com/iterorganization/JOREK/commit/9ecc192997909010b32b404039f8053c7984326c) (2020-10-30), [`50b6822005`](https://github.com/iterorganization/JOREK/commit/50b68220053fc524803508c73477c98051f2b4c9) (2020-10-30) |

---

**The FFT path drops every electron cyclotron current drive (ECCD) equation in models 305 and 306.** The JOREK pin `963d5790a` has the independent RMHD-019 build failures. I used the existing local compile fixes (six rotation declarations per initializer and optional `aux_nodes` arguments for the two 306 assemblers). They leave the assembly expressions intact. The local edits were confined to the build prerequisites in those files.

## What runs

The [dispatch condition](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L62-L81) is the **full** toroidal range with `n_tor >= n_tor_fft_thresh`. Both models disable unified assembly. The [preset is 99](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L16-L17), and both namelists expose the threshold at `initialise_parameters.f90:41`. Equality triggers FFT. Count 99 needs at least 196 planes and a power of two without FFTW (`core/mod_startup_teardown.f90:327–345`). I found no shipped 305/306 regression case.

I called the real `elementary_matrix_build` on one interior bicubic element with four vertices, three harmonics, four planes, `keep_n0_const=.false.` and no boundary terms. Every entry was finite. The table counts exactly zero rows and columns per element, with every missing index in an ECCD slot.

| Range and threshold | 305, 384 full DOFs | 306, 432 full DOFs |
|---|---:|---:|
| 1–3, preset 99, direct | 0 / 0 | 0 / 0 |
| 1–3, 3 or 2, FFT | 48 / 48 | 96 / 96 |
| 2–3, 2, direct | 0 / 0 | 0 / 0 |

Changing the axisymmetric current in each ECCD field from 0 to 1 produced maximum absolute changes in the direct axisymmetric flux RHS of 1.58449e-6 (305) and 3.16897e-6 (306) at constant resistivity 1e-4. FFT had zero response and an identically zero ECCD RHS. Unconstrained interior ECCD rows remain null under summation. A global solve or a particular solver crash was not tested. Axis constraints, boundary treatment and the [mode-zero freeze](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L195-L206) can change individual rows.

Both `mod_model_settings.f90:38–41,59–61,66` distinguish 305 `var_jec=8` from 306 `var_jec1=8, var_jec2=9, var_jec=0`. The two 306 fields are components with opposite source signs and separately configurable relaxation rates. [305 FFT](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix_fft.f90#L729-L747) and [306 FFT](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix_fft.f90#L729-L747) only fill seven fields. For both pinned FFT files, see also 559, 1297–1380. The direct flux RHS subtracts current (305:682, 306:694), while the direct `amat_18` and `amat_19` entries are **positive** (305:1003,1521,1557–1558 and 306:1033–1034,1567–1568,1604–1608). Until the missing equations are ported, route 305/306 through direct assembly or reject FFT explicitly.

## Rotation in 501 and 502

The initializers read normalized parallel velocity or convert angular frequency to `2π R² Ω/F0` for `abs(V_0)>=1e-19` or `num_rot` (501:63–71,118–159 and 502:68–76,138–179). A `rot_file` activates `num_rot` (`models/read_num_profiles.f90:179–181`). Presets give zero rotation and `visco_par=1e-5`. Neither shipped case specifies rotation. `SPI_501/input:75` uses viscosity 1e-4 and `inxflow_502_fft/input:59` uses zero.

The four viscous residuals use the evolving gradient alone (501 direct:1272, FFT:1330 and 502 direct:1471, FFT:1518). Compiling those source expressions with a matching normalized target, unit radial gradient, unit radial test gradient, R=3 and unit weights gave −3e-5 in all four, versus 0 in 303 FFT:1000. A flat normalized profile gave zero throughout. The angular-frequency comparator uses a different geometry-dependent expression (303 FFT:1002–1003). This establishes a difference in forcing. Whether the equilibrium should be maintained needs a model specification. A diffusion-only estimate cannot establish a universal simulation decay time.

## Provenance

- [bba126e631](https://github.com/iterorganization/JOREK/commit/bba126e631ea9f97e535a57e78aea7b94725df10) (2013-04-03, 305) and [304b2db356](https://github.com/iterorganization/JOREK/commit/304b2db3569a761773bbd76a3945b1dc40c158aa) (2014-03-05, 306) introduced the direct ECCD equations with seven-field FFT files on SVN trunk. [f8a0ab9a8](https://github.com/iterorganization/JOREK/commit/f8a0ab9a8a827ca55c9188dbf9efe4c7d1418489) set threshold 99.
- [9ecc192997](https://github.com/iterorganization/JOREK/commit/9ecc192997909010b32b404039f8053c7984326c) (501) and [50b6822005](https://github.com/iterorganization/JOREK/commit/50b68220053fc524803508c73477c98051f2b4c9) (502) added rotation initialization on 2020-10-30 while retaining the unsubtracted viscous terms. The combination is present in observed `develop` snapshots [`8d01fba988`](https://github.com/iterorganization/JOREK/commit/8d01fba988d8d986ffa26813eae564fc1277606f) (January 2021) and [`8fa2e55d5f`](https://github.com/iterorganization/JOREK/commit/8fa2e55d5f278d15d6a3d7e11c326019640cffb4) (May 2021), second parents of [`3c8c380e8a`](https://github.com/iterorganization/JOREK/commit/3c8c380e8a4f1b8904f3221627c6035868763eb5) and [`f2a07a504c`](https://github.com/iterorganization/JOREK/commit/f2a07a504cce5ac62e186aacbb3b05dcb2e58214).
- Parent diffs and ancestry checked. The cited [`80eba13d26`](https://github.com/iterorganization/JOREK/commit/80eba13d26dbcd77d7eea674693b01348913b8b7) removed a comment. [`4e18ca76f8`](https://github.com/iterorganization/JOREK/commit/4e18ca76f8c83ffb91448c508199e243b39493c7) changed reconstruction dimensions.
