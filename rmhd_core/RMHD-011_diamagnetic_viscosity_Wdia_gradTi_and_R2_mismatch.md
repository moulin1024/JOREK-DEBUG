# RMHD-011: Diamagnetic viscosity fails to cancel the default flow operator in `model600`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-011` |
| **Status** | Open (verified against `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1**. The optional diamagnetic term leaves most of the viscous force in an axisymmetric zero-ion-flow test. |
| **Category** | Reduced-MHD perpendicular viscosity and Jacobian |
| **Affected File(s)** | [model600 viscosity setup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1160-L1185), [flow terms](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1573-L1575), [diamagnetic terms](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1594-L1596), [temperature columns](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2600-L2654) |
| **Affected Models** | `model600`. `model401` contains the two-temperature gradient mismatch but omits `Wdia` from its namelist. |
| **Trigger Conditions** | Enable `Wdia` with nonzero `tauIC`, `visco` and diamagnetic vorticity. The radial mismatch requires `visco_old_setup=.false.`. The gradient error also occurs with legacy weights when viscosity varies with temperature and the relevant gradients differ. |
| **Git Provenance** | [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2T expression), [`8a1701402`](https://github.com/iterorganization/JOREK/commit/8a1701402f5ce3ff077f6bd4b5032a90bb578d59) (1T gradient), [`4105b4720`](https://github.com/iterorganization/JOREK/commit/4105b4720eccabd17e9e29c276695a2b38b2adf0) (namelist), [`70895b1f3`](https://github.com/iterorganization/JOREK/commit/70895b1f3b8587182245c4a9b53a883e9eac0357) (relative radial weight) |

---

## 1. Which operators should cancel

[`Wdia` is a namelist option](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/initialise_parameters.f90#L86) and [defaults off with zero `tauIC`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L525-L526). The [new viscosity setup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L54) and [temperature dependence](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L29) default on. No pinned regression input enables `Wdia`. The [model401 expression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L931-L932) likewise uses an ion gradient with [electron-dependent viscosity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_elt_matrix_fft.f90#L625-L629), but its [namelist](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/initialise_parameters.f90#L20-L153) provides no activation switch.

Take an axisymmetric state with $w=-W_{\rm dia}$ and vanishing boundary terms. For test function $v$, the default flow contribution integrated over $dR\,dZ$ is

$$
\int \left[-\mu R^3\nabla v\cdot\nabla w-2\mu R^2 w v_R\right]\,dR\,dZ
=\int R^3 w \left[\nabla\mu\cdot\nabla v+\mu\left(v_{RR}+v_R/R+v_{ZZ}\right)\right]\,dR\,dZ.
$$

Integration by parts produces $3\mu R^2wv_R$. The explicit second term leaves one copy, already included in the cylindrical Laplacian. The [documented diamagnetic expression](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/howto/physics_options/physical_terms/wdia.md#L120-L152) and pinned code use $R$ in place of $R^3$. That weight matches the legacy flow operator. The proposed $R^3$ follows from matching the **new** operator in this control. The local ratio $R^2$ cannot predict an integrated force or an ELM amplitude.

## 2. Temperature and matrix terms

[Viscosity](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_plasma_functions.f90#L366-L395) takes [`T` in 1T or `Te` in 2T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1112-L1128), while the diamagnetic term multiplies `dvisco_dT` by $\nabla T_i$. In [1T](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L683-L696) this halves the gradient contribution. In 2T independent ion and electron gradients can differ even in sign. Constant viscosity or a clipped region where the derivative vanishes removes this error.

The [trial functions](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2299-L2310) use full basis derivatives in [`W_dia_Ti`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2356-L2369). In [the pinned 1T matrix](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2649-L2654), variations through $T_i=T/2$ miss a factor of one half, including the old ion gradient. The terms differentiating viscosity itself use the full temperature.

## 3. Numerical control

The isolated Fortran expressions were integrated with 10,000 Simpson intervals on $R=R_c+z$, $-0.2\le z\le0.2$ m. Set density to one, $v=1+\cos(\pi z/0.2)$, $T=1+0.1\cos(\pi z/0.2)$, $T_i=T/2$, $\tau_{IC}=0.01$ and $u=-0.01T$. Both $v$ and its first derivative vanish at the ends. For $\mu=10^{-5}$ the signed residual $(I_{\rm flow}+I_{\rm dia})/I_{\rm flow}$ was

| Central radius | Default setup | Legacy setup |
|---|---:|---:|
| 3 m | 88.94% | Below $10^{-14}$ in magnitude |
| 6.2 m | 97.40% | Below $10^{-14}$ in magnitude |

With $\mu=10^{-5}T^{-3/2}$ the legacy residual was about −0.473% at both radii. Matching both weight and gradient reduced all eight absolute residual fractions below $5\times10^{-15}$ in the compiled control. This tests local operator consistency. Three-dimensional toroidal derivatives and boundary terms need separate checks.

## 4. Correction and verification

Use `BigR**3 * visco_fact_old` for both diamagnetic terms and their [density](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2559-L2560) and temperature columns. Use the gradient of the viscosity argument. In 2T move that gradient variation to the electron column, keeping ion pressure variations in the ion column. In 1T halve the variation through $T_i$ in $W_{\rm dia}$ and retain the **full** corrected $\nabla T$ variation. Update the guide for both setups. Run `python3 verification/verify_all_derivations.py` for `verify_rmhd_011`, which repeats the quadrature and checks the corrected 1T variation by finite differences.

## Git history

[`39eb3109b`](https://github.com/iterorganization/JOREK/commit/39eb3109b87be226d84a61765092913e1691d6bc) introduced the older `model401` expression on 2020-08-25. [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) copied it into `model600` on 2021-03-23. [`8a1701402`](https://github.com/iterorganization/JOREK/commit/8a1701402f5ce3ff077f6bd4b5032a90bb578d59) added the 1T branch on May 18 and [`4105b4720`](https://github.com/iterorganization/JOREK/commit/4105b4720eccabd17e9e29c276695a2b38b2adf0) exposed the switch on June 7. [`ff0a06a00`](https://github.com/iterorganization/JOREK/commit/ff0a06a00c0ce5c008addb032a2470308e4ef6cd) scaled viscosity for both terms on 2022-12-20. [`70895b1f3`](https://github.com/iterorganization/JOREK/commit/70895b1f3b8587182245c4a9b53a883e9eac0357) changed the flow operator four days later, introducing the relative mismatch. It was present on `develop` by 2023-08-10 ([`cf96310b5`](https://github.com/iterorganization/JOREK/commit/cf96310b5ae5e11e013145b6e41b9ff39bce5d02), parent of [`93b32440d`](https://github.com/iterorganization/JOREK/commit/93b32440d1dcc952032804bae156d791e6a85643)).
