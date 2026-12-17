# SRC-006: `total_neutral_source` Fails to Disable `JET_MGI`/`ASDEX_MGI` Under `using_spi` (`L_tube=0` `NaN` or Full-Reservoir Injection per Shard), `total_imp_source` Divides by `ns_grad_psi = 0` When `ns_delta_minor_rad > 0`, & Latent `mod_add_pellet` Bugs

| Field | Value |
|---|---|
| **Bug ID** | `SRC-006` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — Tier 1 (`1/0 = Inf/NaN` or Full MGI Reservoir Fired per SPI Shard in `total_neutral_source`, Unguarded `spi_grad_psi_tmp = 0` Division in Non-SPI `total_imp_source`, & 4 Latent Math/OOB Bugs in `mod_add_pellet`)** |
| **Category** | Neutral & Impurity Gas/Pellet Injection Sources (`models/mod_neutral_source.f90`, `models/mod_injection_source.f90`, `models/mod_source_shape.f90`, `models/mod_add_pellet.f90`) |
| **Affected File(s)** | [models/mod_neutral_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L95-L147), [L203-L235](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L203-L235); [models/mod_injection_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L321-L325), [L405-L411](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L405-L411); [models/mod_source_shape.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_source_shape.f90#L39-L43); [models/mod_add_pellet.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_add_pellet.f90#L39-L154) |
| **Affected Models** | `model500`, `model501`, `model502`, `model600`, `model712`, `model750` *(strictly distinct from [SRC-001](SRC-001_asdex_mgi_valve_exponential_formula.md)–[SRC-004](SRC-004_d2_mgi_50pct_mass_loss_and_neutral_source_bugs.md))* |
| **Trigger Conditions** | **Bug 1:** `using_spi = .true.` with $\text{D}_2$/mixed shards when `JET_MGI = .true.` or `ASDEX_MGI = .true.` is also present in the input deck (e.g. combined MGI+SPI or MGI-derived decks). **Bug 2:** Non-SPI `total_imp_source` (`using_spi = .false.`) with `ns_delta_minor_rad > 0.d0`. **Bug 3:** Latent `mod_add_pellet` |
| **Git Provenance** | [`c445e08a5`](https://github.com/iterorganization/JOREK/commit/c445e08a52130a84ea5fdbbfe176d70f294c6945) (2025-08-20, `mod_neutral_source.f90`, `mod_injection_source.f90`) & [`1cf85f3af`](https://github.com/iterorganization/JOREK/commit/1cf85f3af9181da6c71f14976865ccda26d9d118) (2021-01-12, `mod_add_pellet.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `total_neutral_source` Omits `JET_MGI = .false.; ASDEX_MGI = .false.` Under `using_spi = .true.` (`L_tube = 0` `NaN` or $N_{\text{shards}}\times$ Full MGI Reservoir)
- In [models/mod_injection_source.f90:L321-L325](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L321-L325), `total_imp_source` explicitly disables both MGI valve models before evaluating each SPI shard's ablation cloud:
  ```fortran
  if (using_spi) then
    JET_MGI   = .false.
    ASDEX_MGI = .false.
  ```
- By contrast, [models/mod_neutral_source.f90:L203-L235](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L203-L235) (`total_neutral_source`, used for Deuterium neutral deposition in `model500`, `model600`, `model712`) **omits `JET_MGI = .false.; ASDEX_MGI = .false.`** and passes global `JET_MGI, ASDEX_MGI` together with literal **`L_tube = 0.`** (`L233`) into `neutral_source`:
  1. If `JET_MGI = .true.` alongside `using_spi = .true.`: `neutral_source` (`L95-L107`) evaluates `5.d0 * c0_D * t_loc / L_tube` and `(L_tube)**(-1.d0)` with **`L_tube == 0.0`**, dividing by zero (`Inf**0 = NaN`) on the very first active SPI shard!
  2. If `ASDEX_MGI = .true.` alongside `using_spi = .true.`: `neutral_source` (`L123-L147`) ignores `pellets(spi_i)%spi_abl` and fires a full DMV MGI reservoir pulse (at `P_Dmv = 35 bar` and default `V_Dmv = 9.75d-4 m^3` from `preset_parameters.f90:816`, $1.69\times 10^{24}$ atoms per valve) **once per SPI shard** (`i = 1 .. n_spi`)! *(In addition, mutating shared module globals `JET_MGI`/`ASDEX_MGI` inside `total_imp_source` races across OpenMP threads when called concurrently.)*

### 1.2 Unguarded Division by `spi_grad_psi_tmp == 0.d0` in Non-SPI `total_imp_source` (`mod_injection_source.f90:L405-L411`)
In the non-SPI `else` branch (`using_spi = .false.`), `mod_neutral_source.f90:L274-L278` explicitly aborts if `ns_delta_minor_rad /= 0.` because `spi_grad_psi_tmp = 0.d0`. By contrast, [models/mod_injection_source.f90:L405-L411](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L405-L411) sets `spi_psi_tmp = 0.d0; spi_grad_psi_tmp = 0.d0` and calls `inj_source` **without any guard**, so [models/mod_source_shape.f90:L39-L42](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_source_shape.f90#L39-L42) evaluates `dminrad = abs(psi - 0.d0) / 0.d0` (`Inf`, or **`0.0/0.0 = NaN`** at $\psi = 0$), silently zeroing `exp(-Inf) = 0.0` everywhere else and injecting `NaN` on the $\psi = 0$ surface!

### 1.3 Four Latent Mathematical & OOB Bugs in `models/mod_add_pellet.f90` (`L39-L154`)
*(Latent module for instant adiabatic 3D pellet deposition, 0 current callers in `jorek2_main`:)*
1. **Swapped Hessian `dradius_DRZ` vs `dradius_DZZ` & `0/0 = NaN` at pellet center (`L39-L44`):** `dradius_DRZ` (`L43`) computes $\partial^2 r / \partial Z^2$ while `dradius_DZZ` (`L44`) computes $\partial^2 r / \partial R\partial Z$, corrupting `dradius_dsdt` (`L56-L58`), and `radius == 0` divides `0.d0 / 0.d0 = NaN`.
2. **Missing parentheses in `delta_density_dsdt` (`L138`) & missing `d2atn` term in `T_phi_st` (`L110`):** `L138` writes `amplitude_n(in) * pellet_density * datn * dradius_dsdt + d2atn * dradius_ds * dradius_dt` — omitting `amplitude_n(in) * pellet_density` on the second term (injecting unscaled `d2atn` into **every** harmonic `in = 1..n_tor`, even zero-amplitude harmonics!), while `T_phi_st` (`L110`) omits `+ pellet_density * d2atn * dradius_ds * dradius_dt * delta_n_phi(in)` completely.
3. **Wrong `rft2` Fourier harmonic indexing (`L126-L130`):** Reads `delta_n_phi(in + 1)` (`in = 2..n_tor`), off-by-one against `rft2`'s packed `[DC, Nyquist_or_0, cos_1, sin_1, ...]` layout and ignoring `n_period` / `mode(in)`.
4. **Hardcoded variable indices `5` and `6` (`L70-L153`):** Assumes `var_rho = 5, var_T = 6` (`model303`), reading/writing **out of bounds** in `model199` (`n_var = 4`) and corrupting wrong variables (`var_j`, `var_uZ`, `var_uphi`) in `model600`, `model750`, or any `with_TiTe` model!

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_src_006`).

---

## 3. Fix Proposals

1. Pass local `jet_mgi_loc = JET_MGI .and. (.not. using_spi)` and `asdex_mgi_loc = ASDEX_MGI .and. (.not. using_spi)` in both `total_neutral_source` (`mod_neutral_source.f90:230-243`) and `total_imp_source` (`mod_injection_source.f90:321-395`) without mutating shared globals under OpenMP.
2. Add the same `if (ns_delta_minor_rad /= 0.d0) stop` guard to the non-SPI `else` branch of `total_imp_source` (`mod_injection_source.f90:402`).
3. In `models/mod_add_pellet.f90`: swap `dradius_DRZ` and `dradius_DZZ` (`L43-L44`) with a `radius == 0` limit, parenthesize `(datn * dradius_dsdt + d2atn * dradius_ds * dradius_dt)` at `L110` and `L138`, use `var_rho` / `var_T` (`var_Ti`, `var_Te`), and map `rft2` slots via `mode(in)` and `n_period`.
