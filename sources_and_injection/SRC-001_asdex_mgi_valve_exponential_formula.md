# SRC-001: ASDEX Upgrade DMV MGI Valve Exponential Formula `exp(-dt_open/(2*gam))` Discontinuity & Reservoir Conservation Violation

| Field | Value |
|---|---|
| **Bug ID** | `SRC-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(re-graded from T2 on 2026-12-20)*. A silent error in the MGI gas source of the equations model600 and model750 solve (`var_rhon`/`var_rhoimp`, reached through `total_neutral_source`/`total_imp_source`); MGI in model600/750 is a flagship workflow even though it is opt-in. With the default valve parameters (the JET DMV-2 `A_Dmv`/`V_Dmv` in `preset_parameters.f90` L814–L815) an `ASDEX_MGI` run injects 1.8–2.0× the reservoir inventory; with the ASDEX valve size quoted in the code comments (L226–L227) the excess is +16% to +42%. The 3D integrals call the same routines, so nothing flags it. |
| **Category** | Massive Gas Injection (MGI) Source Term (`models/`) |
| **Affected File(s)** | [models/mod_injection_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L235-L247) (`dt_open = 1.0d-3`) and [models/mod_neutral_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L134-L142) (`dt_open = 1.5d-3`) |
| **Affected Models** | `model500` (L776), `model501` (L931/L957), `model502` (L1053/L1071), `model600` (L1379/L1381/L1452), `model712` (L1276), `model750` (L4946/L4990). `model401` only `use`s the module; `model002`–`004` read the switch but never call the source routines. |
| **Trigger Conditions** | `ASDEX_MGI = .true.` (default `.false.`, `preset_parameters.f90` L781) in a non-SPI run: SPI together with `ASDEX_MGI` stops at start-up (`pellet_module.f90` L620–L624). No regression test or shipped namelist sets `ASDEX_MGI`. Unaffected: `JET_MGI` and constant-rate `ns_amplitude`. |
| **Git Provenance** | Origin [`08043628c`](https://github.com/iterorganization/JOREK/commit/08043628ce0cace61d38e6b3439e04883da225cd) (2015-03-18, `models/model500/mgi_source.f90`, with `dt_open = 1.5d-3` and `mnum = 20.2`). Copied into `model502/mod_injection_source.f90` by [`d9bf9c39b`](https://github.com/iterorganization/JOREK/commit/d9bf9c39b1d0a84376049bd06846428b2349f93f) (2020-01-21) and moved to `models/mod_injection_source.f90` by [`dc5a0127e`](https://github.com/iterorganization/JOREK/commit/dc5a0127e9ab38d739cc9dd339b437d5e38d1713) (2021-04-30); copied into `model712/mod_neutral_source.f90` by [`0ead5e868`](https://github.com/iterorganization/JOREK/commit/0ead5e8683adf15d201e328fed0f4ff4974759c2) (2020-10-10) and moved to `models/mod_neutral_source.f90` by [`2a9a043e3`](https://github.com/iterorganization/JOREK/commit/2a9a043e310adbddd94894af261594e7f7ac91d9) (2021-04-30). [`78ac64053`](https://github.com/iterorganization/JOREK/commit/78ac6405370631b5a57387e8afbe4277c72458cf) (2022-05-12) set `dt_open = 1.0d-3` and `mnum = A_gas` in `mod_injection_source`; the per-species figures below date from it (before it, every species gave +43.9% / +30.5%). |

**Audit corrections (2026-12-20):**
- Neon in `mod_injection_source` uses `mnum = A_gas` = 20 (L116, L223): $\gamma = 487.6\,\text{s}^{-1}$, +27.6% rate jump and +21.6% extra particles (originally given as $m = 20.2$, 485.2, +27.5%, +21.5%).
- The figures in §2.2 assume the ASDEX valve area and volume in the comments at L226–L227. The defaults are the JET DMV-2 values (`A_Dmv` = $1.77\times10^{-2}\,\text{m}^2$, `V_Dmv` = $9.75\times10^{-4}\,\text{m}^3$, `preset_parameters.f90` L814–L815; $A/V$ 9.4× larger). With them the rate jump is ×5.1 (argon) to ≈×171 (D₂) and the extra particles are +80% to +99%.
- The only reference for the formula is the comment "formulae given by G. Pautasso (ASDEX-U)" (L251); the intended form follows from continuity and dimensions.
- The publication list in §4 was not checked against the papers.

---

## 1. Detailed Bug Description

In both [models/mod_injection_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L235-L247) and [models/mod_neutral_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L136-L142), the ASDEX Upgrade Disruption Mitigation Valve (DMV) outflow rate is modeled in two phases: linear valve opening ($0 \le t < \Delta t_{\text{open}}$) and fully open exponential reservoir depletion ($t \ge \Delta t_{\text{open}}$):

```fortran
! models/mod_injection_source.f90:235-247 (BUGGY on L243; identical bug at mod_neutral_source.f90:140)
if (t_loc .lt. dt_open) then
  prof_temp   = - exp(-t_loc*t_loc/2.d0/dt_open*gam)
  ns_dNinj_dt = - prof_temp*t_loc*V_Dmv*1.d3*gam*P_Dmv*N_barlitre/dt_open
else
  prof_temp   = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open/(2*gam))  ! BUG: divided by gam instead of multiplied!
  ns_dNinj_dt = - prof_temp*gam*V_Dmv*1.d3*P_Dmv*N_barlitre
endif
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Exact Reservoir Depletion ODE
Let $N(t)$ be the number of gas atoms remaining in the DMV reservoir (initial inventory $N_0 = P_{\text{DMV}} V_{\text{DMV}} \cdot 10^3 N_{\text{barlitre}}$), with choked-flow rate constant $\gamma_{\text{DMV}} = \frac{A_{\text{DMV}}}{V_{\text{DMV}}} y$ (units $\text{s}^{-1}$). The effective valve aperture ramps linearly over $[0, \Delta t_{\text{open}}]$:
$$\frac{dN}{dt} = -\gamma_{\text{eff}}(t)\, N(t), \qquad \gamma_{\text{eff}}(t) = \begin{cases} \gamma_{\text{DMV}}\,\dfrac{t}{\Delta t_{\text{open}}}, & 0 \le t < \Delta t_{\text{open}}, \\[8pt] \gamma_{\text{DMV}}, & t \ge \Delta t_{\text{open}}. \end{cases}$$

Integrating $\frac{d\ln N}{dt} = -\gamma_{\text{eff}}(t)$ with $N(0) = N_0$:
1. For $0 \le t < \Delta t_{\text{open}}$:
   $$N(t) = N_0 \exp\!\left(-\frac{\gamma_{\text{DMV}} t^2}{2\,\Delta t_{\text{open}}}\right), \qquad \dot{N}_{\text{inj}}(t) = -\frac{dN}{dt} = N_0 \gamma_{\text{DMV}}\frac{t}{\Delta t_{\text{open}}}\exp\!\left(-\frac{\gamma_{\text{DMV}} t^2}{2\,\Delta t_{\text{open}}}\right).$$
   Evaluating at $t = \Delta t_{\text{open}}^-$ gives:
   $$N(\Delta t_{\text{open}}^-) = N_0 \exp\!\left(-\frac{\gamma_{\text{DMV}}\,\Delta t_{\text{open}}}{2}\right).$$
2. For $t \ge \Delta t_{\text{open}}$, continuity of $N(t)$ and $\dot{N}_{\text{inj}}(t)$ requires:
   $$N(t) = N(\Delta t_{\text{open}}^-) \exp\!\left(-\gamma_{\text{DMV}}(t - \Delta t_{\text{open}})\right) = N_0 \exp\!\left(-\gamma_{\text{DMV}}(t - \Delta t_{\text{open}})\right)\exp\!\left(\mathbf{-\frac{\gamma_{\text{DMV}}\,\Delta t_{\text{open}}}{2}}\right).$$
3. Exact total particles injected over $[0, \infty)$:
   $$\int_0^\infty \dot{N}_{\text{inj}}(t)\,dt = N_0\left(1 - e^{-\gamma_{\text{DMV}}\Delta t_{\text{open}}/2}\right) + N_0 e^{-\gamma_{\text{DMV}}\Delta t_{\text{open}}/2} = N_0.$$

### 2.2 Dimensional & Conservation Error in Buggy `exp(-dt_open/(2*gam))`
- **Units:** $[\Delta t_{\text{open}} / (2\gamma_{\text{DMV}})] = [\text{s}^2]$ — **dimensionally invalid inside `exp(...)`**!
- **Jump discontinuity at $t = \Delta t_{\text{open}}$:**
  $$\frac{\dot{N}_{\text{inj}}(\Delta t_{\text{open}}^+)}{\dot{N}_{\text{inj}}(\Delta t_{\text{open}}^-)} = \frac{\exp(-\Delta t_{\text{open}} / (2\gamma_{\text{DMV}}))}{\exp(-\gamma_{\text{DMV}}\Delta t_{\text{open}}/2)} \approx \exp\!\left(+\frac{\gamma_{\text{DMV}}\Delta t_{\text{open}}}{2}\right).$$
- **Total injected particle overshoot:**
  $$\frac{N_{\text{inj,tot}}^{\text{bug}}}{N_0} = 1 - e^{-\gamma_{\text{DMV}}\Delta t_{\text{open}}/2} + e^{-\Delta t_{\text{open}}/(2\gamma_{\text{DMV}})} \approx 2 - e^{-\gamma_{\text{DMV}}\Delta t_{\text{open}}/2}.$$
- **Concrete AUG DMV numbers** (using the exact choked-flow formula in `mod_injection_source.f90:222-231` with $R_{\text{Asdex}} = 8314.4$, $T = 293\,\text{K}$, $A_{\text{DMV}} = \pi(0.7\,\text{cm})^2 = 1.539\times 10^{-4}\,\text{m}^2$, $V_{\text{DMV}} = 8.0\times 10^{-5}\,\text{m}^3$):
  - **Argon** ($m = 40.0$, $k = 1.666$, $\gamma_{\text{DMV}} = 344.8\,\text{s}^{-1}$):
    - $\Delta t_{\text{open}} = 1.0\,\text{ms}$ (`mod_injection_source`): $e^{-\gamma\Delta t/2} = 0.8416 \implies$ **$+18.8\%$ rate jump** and **$+15.8\%$ extra particles**!
  - **Neon** ($k = 1.666$; $m = 20$ = `A_gas` in `mod_injection_source`, $\gamma_{\text{DMV}} = 487.6\,\text{s}^{-1}$; $m = 20.2$ hardcoded in `mod_neutral_source`, $\gamma_{\text{DMV}} = 485.2\,\text{s}^{-1}$):
    - $\Delta t_{\text{open}} = 1.0\,\text{ms}$ (`mod_injection_source`): $e^{-\gamma\Delta t/2} = 0.7837$ vs $e^{-\Delta t/(2\gamma)} = 1.000 \implies$ **$+27.6\%$ rate jump** and **$+21.6\%$ extra particles** injected!
    - $\Delta t_{\text{open}} = 1.5\,\text{ms}$ (`mod_neutral_source`, which also hardcodes `mnum = 20.2, kst = 1.666` at `L127-L128` even for Deuterium neutrals): $e^{-\gamma\Delta t/2} = 0.6950 \implies$ **$+43.9\%$ rate jump** and **$+30.5\%$ extra particles**!
  - **Deuterium** ($m = 4.0$):
    - In `mod_injection_source` (hardcoded `kst = 1.666`, $\gamma_{\text{DMV}} = 1090.4\,\text{s}^{-1}$, $\Delta t_{\text{open}} = 1.0\,\text{ms}$): $e^{-\gamma\Delta t/2} = 0.5797 \implies$ **$+72.5\%$ rate jump** and **$+42.0\%$ extra particles**!
    - *(Hypothetical if physical diatomic `kst = 1.4` were used instead of hardcoded `1.666`: $+67.2\%$ jump / $+40.2\%$ extra at $1.0\,\text{ms}$, and $+116.2\%$ jump / $+53.8\%$ extra at $1.5\,\text{ms}$; note `mod_neutral_source.f90` hardcodes both `mnum = 20.2` and `kst = 1.666`.)*
- **With the default JET DMV-2 valve** (`A_Dmv` $= 1.77\times10^{-2}\,\text{m}^2$, `V_Dmv` $= 9.75\times10^{-4}\,\text{m}^3$, `preset_parameters.f90` L814–L815; $\gamma_{\text{DMV}}$ 9.4× larger): rate jump ×5.1 (Ar) to ≈×171 (D₂), extra particles **+80% to +99%**.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_src_001`).

---

## 4. Impact Analysis

- **Potentially affected publications (`2015–2026`, not checked against the papers):** ASDEX Upgrade MGI disruption simulations that selected `ASDEX_MGI = .true.` (e.g., AUG MGI sections of A. Fil's PhD thesis 2015, E. Nardon et al. *PPCF* 2017, M. Hoelzl et al. *Nucl. Fusion* 2021 & 2024 — only where `ASDEX_MGI = .true.` was used rather than prescribed `ns_amplitude`). JET MGI runs (`JET_MGI`) are **unaffected**.

---

## 5. Fix Proposal

```diff
--- a/models/mod_injection_source.f90
+++ b/models/mod_injection_source.f90
@@ -240,7 +240,7 @@
         else
 
-          prof_temp = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open/(2*gam))
+          prof_temp = - exp(-(t_loc-dt_open)*gam)*exp(-dt_open*gam/2.d0)
 
           ns_dNinj_dt = - prof_temp*gam*V_Dmv*1.d3*P_Dmv*N_barlitre
```
Apply the identical fix to [models/mod_neutral_source.f90:L140](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L140).
