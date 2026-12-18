# FMHD-019: `model750` Dual `total_neutral_source` + `total_imp_source` Species Duplication (100% Phantom D Neutrals in Impurity SPI/MGI & 200% $\text{D}_2$ MGI Mass), Lost Pellet Mass When `with_neutrals = .false.`, & Missing 2T `particle_source` Friction Heating (`750` & `712`)

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-019` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`100%` Silent `exit = 0` Species Mass & 2T Energy Non-Conservation in Flagship Full-MHD `model750` & `model712`: Calling Both `total_neutral_source` and `total_imp_source` Injects `100%` Phantom Deuterium Neutrals Alongside Every Pure-Impurity Ne/Ar SPI or MGI Injection and `200%` Mass in $\text{D}_2$ MGI; Drops `drift_distance` on Impurity Sources; Loses `100%` of Pellet Mass When `with_neutrals = .false.`; & Drops 2T `particle_source` Kinetic-Friction Ion Heating)** |
| **Category** | Full-MHD Disruption Injection (SPI/MGI/Pellet) & 2T Energy Conservation (`models/model750/`, `models/model712/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1516-L1573), [L1884-L1920](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1884-L1920), [L1990-L2000](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1990-L2000), [L2046-L2064](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2046-L2064), [L4934-L5000](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4934-L5000); [models/model712/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1478-L1558) |
| **Affected Models** | `model750`, `model712` |
| **Trigger Conditions** | **Bug 1:** Any `model750` simulation with `with_neutrals = .true.` AND `with_impurities = .true.` using pure-impurity SPI (`spi_quantity_bg == 0`), any impurity or $\text{D}_2$ MGI (`JET_MGI`, `ASDEX_MGI`, `ns_amplitude`), or `drift_distance > 0`. **Bug 2:** Any `model750` run with `use_pellet = .true.` and `with_neutrals = .false.`. **Bug 3:** Every 2T (`with_TiTe = .true.`) `model750` or `model712` run with nonzero flow `vv2 > 0` and `particlesource /= 0` (or `use_pellet = .true.` in `model712`). |
| **Git Provenance** | [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09, `model750`), `model712` 2T energy port |

---

## 1. Detailed Bug Cluster & Conservation Proofs

*(Strictly distinct from [FMHD-006](FMHD-006_neutral_antidrag_vms_openbc_and_precond_bugs.md), [FMHD-011](FMHD-011_model750_double_d_ionization_hardcoded_imp1_hall_ne_and_missing_zk_namelist.md), [FMHD-017](FMHD-017_model750_uninit_phi_sc_sigill_and_vms_elm_corruptions.md), and [SRC-004](../sources_and_injection/SRC-004_d2_mgi_50pct_mass_loss_and_neutral_source_bugs.md).)*

### 1.1 Unconditional Dual Execution of `total_neutral_source` + `total_imp_source` Creates 100% Phantom Deuterium Neutrals in Pure-Impurity SPI/MGI & 200% Mass in $\text{D}_2$ MGI (`model750/mod_elt_matrix_fft.f90:1516, 1572, 1885, 2050, 2061, 4946, 4990`)

In reduced-MHD `model600` ([models/model600/mod_elt_matrix_fft.f90:L1376-L1382](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1376-L1382)), injection routing is **mutually exclusive**: `if (with_impurities) call total_imp_source(...) else call total_neutral_source(...)`, because `total_neutral_source` (`models/mod_neutral_source.f90`) is the species-blind single-species evaluator that returns the raw atom deposition rate `spi_source` / `neutral_source` of **every** active injector `1..n_inj` without checking whether the injector contains impurities!

By contrast, `model750` executes **both** routines sequentially whenever `with_neutrals = .true.` and `with_impurities = .true.`:

```fortran
! models/model750/mod_elt_matrix_fft.f90:1516, 1572, 1885, 2050, 2061, 4946, 4990
1516: if (with_neutrals) call neutrals_modeling()      ! -> calls total_neutral_source -> Qvec_p(var_rhon) += v * source_neutral_drift (L2050)
...
1572: if (with_impurities) call impurities_modeling()  ! -> calls total_imp_source     -> Qvec_p(var_rho) += v*(source_bg+source_imp) (L1885), Qvec_p(var_rhoimp) += v*source_imp (L2061)
```

Note that `models/model750/initialise_parameters.f90:348` only blocks `if (with_impurities .and. with_neutrals .and. using_spi .and. maxval(spi_quantity_bg) > 0.)`! All other `with_neutrals .and. with_impurities` workflows run cleanly (`exit = 0`) with catastrophic species/mass duplication:
1. **Pure-impurity Neon/Argon SPI (`using_spi = .true., spi_quantity_bg = 0`) or Impurity MGI (`JET_MGI`, `ASDEX_MGI`, `ns_amplitude` with `n_adas >= 1`):**
   - `total_imp_source` (`models/mod_injection_source.f90`) deposits $\dot{n}_{\text{imp}} (m_{\text{imp}}/m_i)$ into `source_imp` $\to$ `var_rhoimp` and `var_rho`.
   - Simultaneously, `total_neutral_source` (`L4946`) reads the **same impurity injector's atom rate $\dot{n}_{\text{imp}}$** and deposits **100% of those impurity atoms a second time into `var_rhon` as phantom Deuterium neutrals**, which subsequently ionize (`Sion_T`) into main-ion Deuterium plasma (`var_rho`)! Every ablated Neon ($A = 20$) or Argon ($A = 40$) atom silently creates **1 Neon/Argon ion PLUS 1 phantom Deuterium atom** ($+10\%$ spurious mass and **$+100\%$ spurious main-ion particle inventory** for Ne; $+5\%$ mass and **$+100\%$ spurious main-ion inventory** for Ar)!
2. **Main-ion $\text{D}_2$ MGI (`index_main_imp == 0` or background gas puff with `with_impurities = .true.`):**
   - `total_neutral_source` deposits $100\%$ of the injected $\text{D}$ mass into `var_rhon` (`L2050`), **AND** `total_imp_source` deposits $100\%$ into `source_bg` $\to$ `var_rho` (`L1885`) — **injecting $200\%$ ($2\times$) of the physical gas mass**!
3. **Dropped plasmoid drift (`drift_distance > 0`) on all impurity/mixed sources (`L4990`):**
   `L4990` calls `total_imp_source(..., index_main_imp)` **without** the optional `source_bg_drift_arr, source_imp_drift_arr` arguments (compare `model600:L1377-L1378`, which passes and uses `source_bg_drift, source_imp_drift`), silently ignoring `drift_distance` for all `source_imp` and `source_bg` deposition in `model750`!

---

### 1.2 `use_pellet = .true.` Loses 100% of Ablated Pellet Mass When `with_neutrals = .false.` (`model750/mod_elt_matrix_fft.f90:1516, 4934-4940`)

Unlike `models/model712/mod_elt_matrix_fft.f90:1265` (which evaluates `pellet_source2` unconditionally and adds `source_pellet` directly to `var_rho`), `model750` moved `if (use_pellet) call pellet_source2(...)` inside `subroutine neutrals_modeling()` (`L4934-4940`), which is only invoked `if (with_neutrals)` (`L1516`). Whenever `model750` is configured with `with_neutrals = .false.` and `use_pellet = .true.` (explicitly accepted by `model750/initialise_parameters.f90:87` with `exit = 0`), `source_pellet` is never computed and **100% of the pellet mass is silently discarded**.

---

### 1.3 Missing 2T `particle_source` Kinetic-Friction Ion Heating Violates Total Energy Conservation in `model750` & `model712` (`model750:1907-1915`, `model712:1549-1557`)

In non-conservative velocity form, injecting stationary mass at rate $S_\rho = \texttt{particle\_source}$ into a plasma flowing at velocity $\mathbf{U}$ ($v^2 \equiv |\mathbf{U}|^2 = \texttt{vv2}$) requires momentum drag $-S_\rho \mathbf{U}$ in the velocity equation so that kinetic energy $\mathcal{E}_{\text{kin}} = \frac{1}{2}\rho |\mathbf{U}|^2$ changes at rate:
$$\left.\frac{\partial\mathcal{E}_{\text{kin}}}{\partial t}\right|_{S_\rho} = \frac{1}{2} S_\rho |\mathbf{U}|^2 + \rho\mathbf{U}\cdot\left(-\frac{S_\rho}{\rho}\mathbf{U}\right) = -\frac{1}{2} S_\rho |\mathbf{U}|^2 < 0.$$
Total energy conservation ($\partial_t(\mathcal{E}_{\text{kin}} + \mathcal{E}_{\text{th}}) = 0$ for zero-energy mass injection) therefore requires $+(\gamma - 1)\frac{1}{2} S_\rho |\mathbf{U}|^2$ in the ion pressure equation!
- Both `model750` (`L1776, 1811, 1848`) and `model712` (`L1478, 1495, 1517`) apply the momentum drag `- v * particle_source(ms,mt) * U`, and 1T `model750` (`L1996`) properly includes `+ v * (gamma-1.d0) * 0.5d0 * vv2 * particle_source(ms,mt)` in `Qvec_p(var_T)`.
- However, **in 2T (`with_TiTe = .true.`), both [models/model750/mod_elt_matrix_fft.f90:L1907-L1915](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1907-L1915) and [models/model712/mod_elt_matrix_fft.f90:L1549-L1557](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1549-L1557) omit `+ v * (gamma-1.d0) * 0.5d0 * vv2 * particle_source(ms,mt)`** (and `+ source_pellet` in `model712`), silently leaking $-\frac{1}{2} S_\rho |\mathbf{U}|^2$ of total energy everywhere `particlesource > 0`!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_019`), which reproduces:
1. Pure-Neon SPI (`A_imp = 20, A_D = 2, spi_quantity_bg = 0`) under `model750` dual `neutrals_modeling` + `impurities_modeling`: injects $100\%$ phantom $\text{D}$ atom rate into `var_rhon` ($2.0\times$ total atom inventory, $1.10\times$ total mass) and $2.0\times$ ($200\%$) mass for $\text{D}_2$ MGI.
2. `use_pellet = .true., with_neutrals = .false.` in `model750`: $0.0$ mass deposited (`-100%` loss).
3. 2T `particle_source` energy balance in `model750`/`model712`: $\dot{\mathcal{E}}_{\text{kin}} + \dot{\mathcal{E}}_{\text{th}} = -\frac{1}{2} S_\rho |\mathbf{U}|^2 \neq 0$ (vs $0.0$ in 1T and after fix).

---

## 3. Fix Proposals

1. **Eliminate dual species injection & pass drift arrays in `models/model750/mod_elt_matrix_fft.f90`:**
   - When `with_impurities .and. with_neutrals`, call `total_imp_source(..., source_bg_drift_arr, source_imp_drift_arr)` once: route `source_imp_drift` into `var_rhoimp` + `var_rho` (ionized impurity model) and route neutral background `source_bg_drift` + `source_pellet` **only** into `var_rhon` (do not also add `source_bg` directly to `var_rho` at `L1885`, and do not call `total_neutral_source` at `L4946`!).
   - When `with_impurities .and. (.not. with_neutrals)`, evaluate `pellet_source2` when `use_pellet = .true.` and add `source_bg_drift + source_imp_drift + source_pellet` to `var_rho` (and `source_imp_drift` to `var_rhoimp`), and when `(.not. with_impurities) .and. (.not. with_neutrals)`, evaluate `pellet_source2` into `var_rho` (plus `-v * source_pellet * U` drag and 1T/2T kinetic friction heating).
2. **Restore 2T `particle_source` kinetic-friction ion heating (+ velocity Jacobians) in `model750:L1907-L1915` and `model712:L1549-L1557`:**
   Add `+ v * (gamma - 1.d0) * 0.5d0 * vv2 * particle_source(ms,mt)` (`+ source_pellet` in `model712`) to `Qvec_p(var_Ti)` and corresponding `+ v * (gamma - 1.d0) * (UR0*UR / UZ0*UZ / Up0*Up) * particle_source(ms,mt)` entries to `Qjac_p(var_Ti, var_UR/UZ/Up)`.
