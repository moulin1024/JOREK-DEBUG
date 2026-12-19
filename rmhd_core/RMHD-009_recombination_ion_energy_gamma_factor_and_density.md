# RMHD-009: Recombination Ion Thermal Energy Sink Has Spurious `(GAMMA-1.)` Factor in 1T and Wrong Density Factor `r0_corr**2` in 1T & 2T (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-009` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2 (1T Ion-Thermal Recombination Sink 1/3 Too Small: About 2–6% of the Total Recombination Energy Loss at 0.5–2 eV, 33% Only Below the 0.2 eV Radiation Floor; Wrong Impurity Scaling in 1T & 2T)** |
| **Category** | Reduced-MHD Core PDE RHS (`var_T`, `var_Ti`) + Jacobian |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1862), [L2051](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2051) (+ Jacobians [L4124](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4124), [L4249](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4249) and `amat(var_Ti, ...)`) |
| **Affected Models** | `model600` (`model500` omits recombination ion thermal sink altogether) |
| **Trigger Conditions** | `with_neutrals = .true.` (compile-time default `.false.`) or kinetic neutrals (`use_ncs` with kinetic recombination, L1399–L1400), in cold recombining plasmas ($T_e \lesssim 5\,\text{eV}$); the `r0_corr**2` bug also requires `with_impurities = .true.`. Run by the 1T regression tests `AUGSPI_600_vpar_T_rhon`, `inxflow_600_novpar_T_rhon_all` and `particle_imp_xpoint_600(_fixed_rng)`, and (density part, 2T) `SPI_600_rhon_TiTe`; their reference data include the error. |
| **Git Provenance** | **1T line (and Jacobian L4124, L4249):** origin [`3f5c01a63`](https://github.com/iterorganization/JOREK/commit/3f5c01a634d6948a62f0299cd5372aa59826ad8f) (2025-04-28) on `kinetic_develop`, where the line never changed. It was fixed only on a feature branch ([`b2fcdabd4`](https://github.com/iterorganization/JOREK/commit/b2fcdabd47629b16fc4a22d21eb644deb7b2c1ae) removed the `(GAMMA-1.)`, [`aea0c82f1`](https://github.com/iterorganization/JOREK/commit/aea0c82f19184e1a3fb1f991c06a75d2934b8173) added the `0.5d0`, both 2025-09-02), and that fix was reverted by [`85808c935`](https://github.com/iterorganization/JOREK/commit/85808c935c41e1b2c25d0744a90f635e4802eff2) (2025-11-12) just before `kinetic_develop` was merged back. **2T `var_Ti` line:** added in [`bcd6698b7`](https://github.com/iterorganization/JOREK/commit/bcd6698b7638f61481051605791536c45d741ab6) (2025-08-28), current coefficient from `b2fcdabd4`; [`203ca153a`](https://github.com/iterorganization/JOREK/commit/203ca153ae1a7eb8bfee9cc070c61c9858ecea0b) (2026-02-06) only moved it. Both reached `develop` through [`67ef3ffeb`](https://github.com/iterorganization/JOREK/commit/67ef3ffeb9d1257ac1aa3e7d40f054dcde4c3cbb) (2026-07-27). |

---

## 1. Detailed Bug Description

Compare the recombination ion thermal energy sink in 2T (`var_Ti`, [L1862](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1862)) vs. 1T (`var_T`, [L2051](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2051)):

```fortran
! var_Ti (L1862 — 2T): coefficient 1.0 (CORRECT), density r0_corr**2 (WRONG with impurities)
- v * Ti0 * BigR * r0_corr * r0_corr * Srec_T * xjac * tstep * factor(var_Ti,18)

! var_T (L2051 — 1T): coefficient (GAMMA-1.)*0.5*T0 = (2/3)*Ti0 (WRONG!), density r0_corr**2 (WRONG with impurities)
- (GAMMA-1.) * v * 0.5d0 * T0 * BigR * r0_corr * r0_corr * Srec_T * xjac * tstep * factor(var_T,23)
```

Compare against the recombination rate used in continuity (`var_rho`, [L1669](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1669)) and continuum radiation (`var_Te`/`var_T`, [L1911](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1911), [L2048](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2048)):
```fortran
- v * (r0+alpha_e*rimp0) * (r0-rimp0) * BigR * Srec_T
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Exact Coefficient in the Pressure Equation
When a plasma ion with mean thermal energy $\frac{1}{\gamma-1} k_B T_i$ ($\frac{3}{2} k_B T_i$ for $\gamma = 5/3$) recombines into a cold neutral at rate $R_{\text{rec}} = n_e n_D S_{\text{rec}}$:
- Ion internal energy equation:
  $$\frac{\partial}{\partial t}\left(\frac{n_i k_B T_i}{\gamma - 1}\right) = \dots - \frac{1}{\gamma - 1} k_B T_i R_{\text{rec}}.$$
- Multiply both sides by $(\gamma - 1)$ to obtain JOREK's **pressure equation** $\partial_t(n_i T_i)$:
  $$\frac{\partial(n_i T_i)}{\partial t} = \dots - \underbrace{(\gamma - 1)\cdot\frac{1}{\gamma - 1}}_{= \; \mathbf{1.0}} T_i R_{\text{rec}} = \dots - 1.0\cdot T_i R_{\text{rec}}.$$
- **Thermodynamic check:** Expand $\partial_t(n_i T_i) = n_i \partial_t T_i + T_i \partial_t n_i$ with $\partial_t n_i = -R_{\text{rec}}$:
  $$n_i \frac{\partial T_i}{\partial t} = -1.0\cdot T_i R_{\text{rec}} - T_i(-R_{\text{rec}}) = 0.$$
  Removing ions at the mean temperature $T_i$ leaves the temperature of the remaining ions unchanged!

### 2.2 Spurious Heating Residual in 1T Mode (`L2051`)
In 1T mode, $T_i = \frac{1}{2} T_0$, so the exact ion thermal-loss term in $\partial_t(\rho T_0)$ is $-1.0\cdot \frac{1}{2} T_0 R_{\text{rec}}$.
Because `L2051` has an extra `(GAMMA - 1.) = 2/3` factor, it subtracts only $-\frac{2}{3}\cdot\frac{1}{2} T_0 R_{\text{rec}} = -\frac{1}{3} T_0 R_{\text{rec}}$ — **33% less ion recombination cooling** than exact (`+1/6 * T0 * R_rec = +1/3 * Ti * R_rec` relative to the exact ion loss term). **Size:** with the default deuterium fit (`deuterium_adas = .false.`) the missing $\frac{1}{2}T_i$ per event compares with a total recombination energy loss of $\frac{3}{2}T_i + \text{PRB}/\text{ACD}$ ($12.1\text{–}13.7\,\text{eV}$ of photon energy), i.e. **$1.9\%$ at $0.5\,\text{eV}$, $3.6\%$ at $1\,\text{eV}$ and $6.0\%$ at $2\,\text{eV}$**; above about $2\,\text{eV}$ ionization dominates ($S_{\text{ion}}/S_{\text{rec}} = 120$ at $2\,\text{eV}$). Only below $0.2\,\text{eV}$, where PRB is set to zero but recombination continues, is the shortfall $33\%$ of the whole recombination energy loss. It is missing cooling rather than a heat source. Note that even after fixing the ion term, total 1T $T_0$ (and 2T $T_e$) still rises under zero-radiation recombination because electron thermal energy loss is carried separately by `LradDcont`.

### 2.3 Wrong Density Factor with Impurities (Both `L1862` and `L2051`)
Both `L1862` and `L2051` use `r0_corr * r0_corr` instead of `n_e * n_D = (r0_corr + alpha_e * rimp0_corr) * (r0_corr - rimp0_corr)`. In an impurity-dominated plasmoid where $n_D = r_0 - r_{\text{imp}} \to 0$ (no Deuterium ions left to recombine!), `L1669` correctly has $R_{\text{rec}} = 0$, yet `L1862`/`L2051` continue draining ion thermal energy at rate $r_0^2 T_i S_{\text{rec}} > 0$!

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_009`).
2. **JOREK 0D Test:** Run `model600` in 1T vs. 2T (with $T_i = T_e = T/2$ and zero radiation) at $T_e = 1\,\text{eV}$, `with_neutrals = .true.`: in 2T (`L1862`) $T_i$ stays strictly constant during pure recombination, whereas in 1T (`L2051`) $T$ **increases** unphysically by $(1/\rho)^{1/3}$ on the ion component!

---

## 4. Impact Analysis

- **Affected studies:** Single-temperature (`with_TiTe = .false.`) `model600` runs with fluid or kinetic neutrals on `develop` since 2026-07-27 (`67ef3ffeb`), and on `kinetic_develop` since 2025-04/06 (`3f5c01a63`); combined fluid-neutral + impurity runs (density factor, 1T and 2T) over the same window. The effect on the total recombination energy balance is a few percent at $0.5\text{–}2\,\text{eV}$.

---

## 5. Fix Proposal

Remove the spurious `(GAMMA-1.)` factor from `L2051` (and Jacobian lines [L4124](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4124), [L4249](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L4249), after confirming with the author of `85808c935c`) and replace `r0_corr * r0_corr` with `(r0_corr + alpha_e*rimp0_corr) * (r0_corr - rimp0_corr)` in both `L1862` and `L2051` (plus their matching Jacobian entries in `amat(var_Ti, ...)` and `amat(var_T, ...)`):

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -1859,7 +1859,7 @@
-                         - v * Ti0 * BigR * r0_corr * r0_corr  * Srec_T                              * xjac * tstep * factor(var_Ti,18) 
+                         - v * Ti0 * BigR * (r0_corr+alpha_e*rimp0_corr) * (r0_corr-rimp0_corr) * Srec_T * xjac * tstep * factor(var_Ti,18)
@@ -2048,7 +2048,7 @@
-                             -(GAMMA-1.) * v * 0.5d0 * T0 * BigR * r0_corr * r0_corr * Srec_T                  * xjac * tstep * factor(var_T,23) & ! ion thermal energy lost from plasma due to recombination
+                             - v * 0.5d0 * T0 * BigR * (r0_corr+alpha_e*rimp0_corr) * (r0_corr-rimp0_corr) * Srec_T * xjac * tstep * factor(var_T,23) & ! ion thermal energy lost from plasma due to recombination
```

The Jacobian also needs `amat(var_T, var_rhoimp)` / `amat(var_Ti, var_rhoimp)` entries for the $n_e n_D$ factor; optionally add $dS_{\text{rec}}/dT_e$ to `amat(var_Ti, var_Te)` (L3501). The reference data of the 1T neutral regression tests will need regenerating.
