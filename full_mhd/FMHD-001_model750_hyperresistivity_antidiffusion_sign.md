# FMHD-001: Positive hyper-resistivity opposes damping in model 750

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** |
| **Category** | Full-MHD Induction Equations (`models/model750/`) |
| **Affected File(s)** | [models/model750/mod_elt_matrix_fft.f90:1752-1786](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1752-L1786), [models/model750/mod_elt_matrix_fft.f90:2825-2833](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2825-L2833), [models/model750/mod_elt_matrix_fft.f90:2889-2908](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2889-L2908), [models/model750/mod_elt_matrix_fft.f90:2953-2985](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2953-L2985) |
| **Affected Models** | `model750` |
| **Trigger Conditions** | Model 750 time stepping with `eta_num > 0` affects A3 and, when `eta_ARAZ_on` is enabled, AR and AZ. |
| **Git Provenance** | [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09), [`e24f515f58`](https://github.com/iterorganization/JOREK/commit/e24f515f58ce8930ee965ee9bca3f4dab799dc8c) (2021-03-19) |

---

## Reach and sign

The [namelist](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initialise_parameters.f90#L70-L74) accepts `eta_num`, [zero by default](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L305-L305). [Unified assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_model_settings.f90#L85-L86) dispatches to [element_matrix_fft](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/matrix/construct_matrix_mod.f90#L61-L80) even for direct toroidal integration. Both model 750 inxflow regressions run [multiple steps](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inxflow_750_TiTe_rhon/settings.sh#L27-L38) but leave this parameter at zero. They also disable [the AR/AZ switch](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/reg_tests/testcases/inxflow_750_TiTe_rhon/input#L108-L110), [normally enabled](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L715-L717).

The [induction residuals](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1752-L1786) each add

$$
Q(v,A)=s\,\eta_{\rm num}\int (Lv)(LA)\,R\,dR\,dZ,
\qquad L=\partial_{RR}+R^{-1}\partial_R+\partial_{ZZ}.
$$

Here [the switch](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L458-L461) gives $s=0$ or $1$ for AR and AZ. A3 always has $s=1$. [The trial Laplacian](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2772-L2772) gives the same positive Jacobian sign at lines 2833, 2908 and 2985. [RHS assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L2071-L2090) adds $\Delta t Q$ and [implicit assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L4482-L4508) subtracts $\theta\Delta t Q'$ from the scaled mass matrix.

With $v=A$, this contribution to the semidiscrete squared-norm balance is nonnegative. It vanishes for $LA=0$. In a local constant-coefficient transverse mode approximation, the combined rate is $-\eta k^2 + \eta_{\rm num}k^4$ for an enabled component. Net growth depends on competing terms, resolved scales and time integration.

## Check and fix

A GNU Fortran probe integrated the six extracted products for $A=v=R^2+Z^2$ on $[1,2]\times[0,1]$ by 3×3 Gauss quadrature. With $L A=6$, the mass was 13.3. Changing `eta_num` from zero to 0.01 gave +0.54 in each enabled residual and Jacobian. Disabling AR/AZ left only A3. Reverse all six signs to match models 710–712 and [other stabilizers](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_elt_matrix_fft.f90#L1872-L1876). Check older inputs for compensating negative values.

## Git history

[`e24f515f58`](https://github.com/iterorganization/JOREK/commit/e24f515f58ce8930ee965ee9bca3f4dab799dc8c) (2021-03-19) added the positive products in 711/712. [`a2b0c241df`](https://github.com/iterorganization/JOREK/commit/a2b0c241df3ba1c72791b9d1edfc6ece13590d94) (2023-01-13) reversed them in 710–712 on a separate branch. [`1b7814be13`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09) copied its parent's 712 matrix byte-for-byte into 750. The 2023-02-10 merge [`533d80ecfc`](https://github.com/iterorganization/JOREK/commit/533d80ecfc4da66f7246e3a9e0d8b901ffa7bd91) retained both conventions, still present at [`aa7bfc28cf`](https://github.com/iterorganization/JOREK/commit/aa7bfc28cf5ddf6677f54de5edc0a9688a45157b) (2024-05-22).
