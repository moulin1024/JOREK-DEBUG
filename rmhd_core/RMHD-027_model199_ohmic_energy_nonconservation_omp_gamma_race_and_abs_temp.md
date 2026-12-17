# RMHD-027: Flagship Tearing Model `model199` Violates Magnetic+Thermal Energy Conservation by $1/\rho(r)$, Races on Global `GAMMA = 5/3` Inside `!$omp do`, & Bypasses Floor via `T0 = abs(...)`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-027` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` in `model199`: $1/\rho(r) \sim 10\text{–}20\times$ Excess Edge Ohmic/Source Heating, OpenMP Data Race & Namelist `gamma` Override Between 3D FFT and Preconditioner, & `abs(T)` Negative-Undershoot Reflection)** |
| **Category** | Reduced-MHD Tearing & Sawtooth Physics (`models/model199/`) |
| **Affected File(s)** | [models/model199/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix_fft.f90#L111), [L276](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix_fft.f90#L276), [L339](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix_fft.f90#L339), [L415-L421](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix_fft.f90#L415-L421), [L578-L585](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix_fft.f90#L578-L585); [models/model199/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix.f90#L251), [L306](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix.f90#L306), [L388-L394](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix.f90#L388-L394); [models/model199/init_live_data_model.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/init_live_data_model.f90#L44) |
| **Affected Models** | `model199` (constant-per-surface density reduced-MHD tearing/kink/sawtooth model) |
| **Trigger Conditions** | **Live Default** in `model199` whenever $\rho(\psi) \neq 1$ with `eta_ohmic > 0` or `heatsource > 0` (Bug 1), in OpenMP/non-`5/3` `gamma` runs (Bug 2), or on negative $T$ undershoots (Bug 3) |
| **Git Provenance** | [`1496ffbc2`](https://github.com/iterorganization/JOREK/commit/1496ffbc28c449f5a4714e7f292736aa5cbad337) (2021-07-09) & [`8c5cb4488`](https://github.com/iterorganization/JOREK/commit/8c5cb4488657f54137e62ac148d70067a76f9df7) (2025-04-03) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Energy Equation Evolves $\partial_t T$ Yet Adds Un-Divided Volumetric Heating $(\gamma-1)(\eta_{\text{ohm}} j_\phi^2 + S_H)$ (`1/\rho` Conservation Error)
Unlike `model303`/`model600` (whose pressure equation evolves $\partial_t(\rho T)$), `model199` has no continuity variable (`n_var = 6`) and evolves **temperature directly** with mass matrix $\int v\,\delta T\,R\,dR\,dZ$ ([mod_elt_matrix_fft.f90:L415-L421](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix_fft.f90#L415-L421), [mod_elt_matrix.f90:L388-L394](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/mod_elt_matrix.f90#L388-L394)):
```fortran
! models/model199/mod_elt_matrix_fft.f90:415-421 (mass term at L578: v * T * BigR * xjac)
rhs_ij_6 = ( + v * BigR**2 * ( T0_s * u0_t - T0_t * u0_s )                      &
             + v * (gamma-1.d0) * T0 * 2.d0 * BigR * u0_y            * xjac     &
             + v * BigR * heat_source                                * xjac     &  ! BUG: missing / r0!
             - ZK_perp * BigR * ( v_x * T0_x + v_y * T0_y )          * xjac     &  ! (kinematic diffusivity chi_perp)
             + v / (BigR * F0**2) * (GAMMA - 1.d0) * eta_T_ohm * zj0**2 * xjac ) * tstep ! BUG: missing / r0!
```
*(Note: in `model199`, `zj0 = -F0 * j_tor` so `zj0**2 / (BigR * F0**2) * dR dZ = (j_tor**2 / R^2) * R dR dZ = j_\phi^2 dV` is the exact volumetric Ohmic power density!)*

**Conservation Proof:**
Thermal internal energy is $W_{\text{th}} = \int_\Omega \frac{\rho(\psi)\,T}{\gamma - 1}\,dV$. Differentiating in time for prescribed $\rho = r_0(R,Z)$ requires:
$$\rho\frac{\partial T}{\partial t} = (\gamma - 1)\bigl(\eta j_\phi^2 + Q_H\bigr) \implies \frac{\partial T}{\partial t} = \frac{(\gamma - 1)}{\mathbf{r_0}}\eta j_\phi^2 + \frac{\texttt{heat\_source}}{\mathbf{r_0}}.$$
Omitting `/ r0` solves $\partial_t T = (\gamma - 1)\eta j_\phi^2 + \texttt{heat\_source}$, so magnetic dissipation $-\int \eta j_\phi^2\,dV$ generates thermal energy at rate:
$$\left.\frac{d W_{\text{th}}}{dt}\right|_{\text{Ohm,code}} = \int_\Omega \mathbf{r_0(R,Z)}\,\eta j_\phi^2\,dV \neq \int_\Omega \eta j_\phi^2\,dV,$$
while local temperature heating $\partial_t T$ is inflated by **$1/r_0(R,Z)$** (**$10\text{–}20\times$ too high** in pedestal/edge regions where $r_0 = 0.05\text{–}0.10$, and off by $1/\rho_0$ everywhere whenever central `rho_0 /= 1`)!

### 1.2 OpenMP Data Race & 3D/2D `GAMMA` Mismatch (`mod_elt_matrix_fft.f90:L111`)
Line `111` of `model199/mod_elt_matrix_fft.f90` executes **`GAMMA = 5.d0/3.d0`** on the shared `phys_module::GAMMA` global inside the `!$omp do` element assembly loop (`construct_matrix_mod.f90:530`):
1. Every OpenMP thread concurrently writes to the same global memory address `phys_module::GAMMA` on every element.
2. Worse, `model199/mod_elt_matrix.f90` (used for `n_tor <= n_tor_fft_thresh` and non-FFT harmonic preconditioner blocks) **does not** overwrite `GAMMA`, using namelist `gamma` (`initialise_parameters.f90`)! For any user setting `gamma /= 5/3` (e.g. incompressible/isothermal tests `gamma = 1.0`), the 2D/preconditioner matrix and 3D FFT matrix assemble **different PDEs**.

### 1.3 `T0 = abs(eq_g(mp,6,ms,mt))` Makes `ZK_prof_neg_thresh` Dead Code & Reflects Negative Undershoots (`mod_elt_matrix_fft.f90:L276, L339`; `mod_elt_matrix.f90:L251, L306`)
Setting `T0 = abs(eq_g(mp,6,ms,mt))` (`L276`) guarantees `T0 >= 0.d0`, making `if (T0 < ZK_prof_neg_thresh)` (`L339`, default `ZK_prof_neg_thresh = 0.d0`) **unreachable dead code** and reflecting any negative temperature overshoot $T_{\text{raw}} = -\delta < 0$ onto $+\delta$ (`dT/d(T_raw) = -1`, unrepresented in the Jacobian!). In addition, [models/model199/init_live_data_model.f90:L44](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model199/init_live_data_model.f90#L44) writes `write(63,*) "WARNING: model199 does not include density equation..."` on every MPI rank without closing unit `63`, leaking `fort.63` files.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_027`).

---

## 3. Fix Proposals

1. Divide both `heat_source` and the Ohmic heating term (and its `zj` and `T` Jacobians at `mod_elt_matrix_fft.f90:L584-L585` / `mod_elt_matrix.f90:L498-L499`) by `max(r0, 1.d-12)`.
2. Delete `GAMMA = 5.d0/3.d0` at `models/model199/mod_elt_matrix_fft.f90:L111` so `phys_module::GAMMA` from `/in1/` is read-only across OpenMP threads and consistent with `mod_elt_matrix.f90`.
3. Use `T0 = eq_g(mp, 6, ms, mt)` and `T0_corr = corr_neg_temp(T0)` (matching `model303`), testing raw `T0 < ZK_prof_neg_thresh`; replace `write(63,*)` with rank-0 `write(*,*)` in `init_live_data_model.f90:44`.
