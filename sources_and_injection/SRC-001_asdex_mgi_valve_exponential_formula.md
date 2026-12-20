# SRC-001: The ASDEX MGI valve rate jumps at full opening and exceeds the reservoir inventory

| Field | Value |
|---|---|
| **Bug ID** | `SRC-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** (regraded from T2 on 2026-12-20). Both implementations of the ASDEX massive gas injection (MGI) valve supply a discontinuous rate directly to the density equations. With the preset geometry, complete Ar and Ne pulses exceed nominal inventory by about 80% and 90% respectively. |
| **Category** | Massive gas injection and reservoir conservation |
| **Affected File(s)** | [models/mod_injection_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L218-L256) (`inj_source`, 1 ms opening) and [models/mod_neutral_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L123-L147) (`neutral_source`, 1.5 ms opening) |
| **Affected Models** | `model600` and `model750`. Additional assembly callers include [model500](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L776), [model501](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model501/mod_elt_matrix_fft.f90#L957), [model502](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model502/mod_elt_matrix_fft.f90#L1071) and [model712](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_elt_matrix_fft.f90#L1276). |
| **Trigger Conditions** | `using_spi=.false.`, `ASDEX_MGI=.true.`, `JET_MGI=.false.`, positive `P_Dmv`, an active neutral or impurity source and a run reaching the fully open part of the pulse. |
| **Git Provenance** | [`08043628c`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd) (2015-03-18) introduced the exponential. [`78ac64053`](https://github.com/iterorganization/JOREK/commit/78ac6405370631b5a57387e8afbe4277c72458cf) (2022-05-12) gave the injection branch its current gas dependence and 1 ms opening. |

---

## 1. Detailed Bug Description

The valve opens linearly, then empties at a constant fractional rate `gam`. Both implementations calculate the opening profile with `gam` multiplying time. At full opening they switch to a different remaining inventory.

```fortran
prof_temp = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open/(2*gam))
```

The error enters the assembled equations through these paths.

- In model600, [neutral assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1376-L1387) calls `total_neutral_source` for neutrals alone. With impurities, [`total_imp_source`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L400-L434) routes non-SPI MGI into the impurity array, including [when neutrals are disabled](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1451-L1459). The [density equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2156-L2194) use `source_neutral_drift` and `source_imp_drift`.
- In model750, [the neutral and impurity calls](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1516-L1572) have separate switches. The [source routines](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4942-L4994) feed [both density equations](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2043-L2065) when both are enabled. The controls below measure one routine at a time.

The [JET branch takes precedence](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L165-L168), and [SPI initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L620-L624) rejects either valve flag. The constant `ns_amplitude` source also bypasses this exponential. The [presets](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L780-L816) disable both valves and specify JET DMV-2 area and volume. Supply [reservoir pressure in bar](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/phys_module.f90#L467-L470) explicitly.

---

## 2. Mathematical Derivation & Proof

Let $t$ be local time in seconds, $d$ the opening duration and $\gamma$ the full-opening rate in $\mathrm{s}^{-1}$. The routine defines nominal gas inventory $N_0=10^3 P_{\rm Dmv} V_{\rm Dmv} N_{\rm barlitre}$, using volume in cubic metres. The rate constant is

$$
\gamma=\frac{A_{\rm Dmv}}{V_{\rm Dmv}}
\left(\frac{2}{1+k}\right)^{1/(k-1)}
\sqrt{\frac{2k}{k+1}\frac{8314.4\times293}{m}},\qquad k=1.666.
$$

While opening, $\dot N=-\gamma(t/d)N$ gives $N(t)/N_0=\exp[-\gamma t^2/(2d)]$. The remaining fraction at full opening is $f=\exp(-\gamma d/2)$. The subsequent injection rate must therefore be $N_0\gamma f\exp[-\gamma(t-d)]$.

The implementation uses $b=\exp[-d/(2\gamma)]$. Its exponent has units of seconds squared. The rate jumps by a factor $b/f$, and integrating the two phases gives

$$
\frac{N_{\rm injected}}{N_0}=\underbrace{1-f}_{\rm opening}+\underbrace{b}_{\rm tail}.
$$

Replacing $b$ with $f$ restores continuity and unit inventory for a complete pulse.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` and inspect `verify_src_001`. The test numerically integrates the two phases separately and checks their sum against the closed form and isolated Fortran results.

For the routine control, call `inj_source` or `neutral_source` at the source center with unit shape and volume normalization, `P_Dmv=1` bar, `L_tube=0`, `t_ns=0`, zero drift and `ns_delta_minor_rad=0`. Undo time and number-density normalization. Sample immediately before and after full opening and integrate the entire opening plus 0.12 s of the tail. The [preset JET geometry](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L812-L816) uses $A=0.0177$ m² and $V=0.000975$ m³. The [commented ASDEX geometry](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L222-L233) uses $A=\pi(0.007)^2$ m² and $V=0.000080$ m³.

| Routine | $m$ | Opening | JET rate ratio | JET inventory ratio | ASDEX rate ratio | ASDEX inventory ratio |
|---|---:|---:|---:|---:|---:|---:|
| `inj_source`, Ar | 40 | 1 ms | 5.08592 | **1.80338** | 1.18815 | **1.15836** |
| `inj_source`, Ne | 20 | 1 ms | 9.97602 | **1.89976** | 1.27610 | **1.21636** |
| `inj_source`, mass-4 control | 4 | 1 ms | 171.29189 | 1.99416 | 1.72491 | 1.42026 |
| `neutral_source`, fixed mass | 20.2 | 1.5 ms | 30.97417 | 1.96771 | 1.43893 | 1.30504 |

The rate ratio compares the right and left limits. The inventory ratio compares the integrated **temporal source** with $N_0$. With the corrected exponent, the isolated Fortran checks returned both ratios within about $10^{-8}$ of one across all eight cases.

---

## 4. Impact Analysis

Ar and Ne establish the excess on the impurity path. The mass-4 case tests the [gas selector](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L101-L128) directly. [ADAS initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L39-L65) accepts `D` and rejects literal `D2`. The `D` label reaches the mass-4 fallback in `inj_source`. The neutral routine hardcodes 20.2 for this valve.

The ratios exclude spatial losses, molecular conversion and the separate timing and drift effects in [SRC-004](SRC-004_d2_mgi_50pct_mass_loss_and_neutral_source_bugs.md). A partial pulse can deliver less. The [3D diagnostics](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1465-L1506) reuse the source routines, so agreement with those diagnostics provides no independent reservoir check. No input in `reg_tests` or `namelist` selects this valve. Quantifying an effect on a particular discharge requires its revision, input settings and a paired rerun.

The original model500 law in [`08043628c`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd) used 1.5 ms and mass 20.2. [`d9bf9c39b`](https://github.com/iterorganization/JOREK/commit/d9bf9c39b1d0a84376049bd06846428b2349f93f) and [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) copied it into model502 injection and model712 neutral sources. [`dc5a0127e`](https://github.com/iterorganization/JOREK/commit/dc5a0127e9ab38d739cc9dd339b437d5e38d1713) and [`2a9a043e3`](https://github.com/iterorganization/JOREK/commit/2a9a043e310adbddd94894af261594e7f7ac91d9) moved them into shared modules on 2021-04-30. The current per-gas injection figures apply after [`78ac64053`](https://github.com/iterorganization/JOREK/commit/78ac6405370631b5a57387e8afbe4277c72458cf).

---

## 5. Fix Proposal

Use the opening solution as the initial condition for both tails.

```diff
--- a/models/mod_injection_source.f90
+++ b/models/mod_injection_source.f90
@@ -243 +243 @@
-          prof_temp = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open/(2*gam))
+          prof_temp = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open*gam/2.d0)
--- a/models/mod_neutral_source.f90
+++ b/models/mod_neutral_source.f90
@@ -140 +140 @@
-          prof_temp    = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open/(2*gam))
+          prof_temp    = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open*gam/2.d0)
```

Check zero pre-pulse rate, continuity, and integrated inventory for both geometries and opening times. In a model600 regression, exercise Ar or Ne injection and a separate neutral-only pulse. Compare the source integral with the supplied reservoir inventory after accounting for the spatial normalization and simulated time interval.
