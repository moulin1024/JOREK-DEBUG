# FEM-001: Reversed toroidal coordinate derivatives in stellarator particle interpolation

| Field | Value |
|---|---|
| **Bug ID** | `FEM-001` |
| **Status** | Open (verified against `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2**. The first-derivative error reaches stellarator particle fields. The separate T1 open-current defect is tracked in [STEL-010](../stellarator/STEL-010_model183_openbc_jpar_metric_sheath_enthalpy_and_gvec_maintain_profiles.md). |
| **Category** | Finite-element interpolation, toroidal basis derivatives and table gradients |
| **Affected File(s)** | [coordinate phase](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L628-L647), [field curvature](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L220-L223), [coordinate curvature](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L483-L490), [mixed derivatives](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L547-L571), [Gaussian basis](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/basis_at_gaussian.f90#L76-L100), [table gradient](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_splinear.f90#L155-L188) |
| **Affected Models** | [`model180` and `model183`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/defaults.mk#L186-L193) stellarator particle fields, plus shared interpolation helpers |
| **Trigger Conditions** | Use linear particle-field interpolation with `n_coord_tor > 1` and nonzero coordinate slopes. A field changes when its gradient couples to the reversed slopes. |
| **Git Provenance** | [`bbcfb5617`](https://github.com/iterorganization/JOREK/commit/bbcfb56176152adc7d2b0732f2d419b54d3d76bb) added the coordinate helper. [`e3dae8e85`](https://github.com/iterorganization/JOREK/commit/e3dae8e85c1b9e76b409987bdecdcb80b34fc110) reversed its phase without changing the derivative signs. [`dd8e65562`](https://github.com/iterorganization/JOREK/commit/dd8e65562def462670c86230629ae971994e4aa5) introduced the table error. |

---

## 1.1 Coordinate phase and particle fields

The [coordinate basis](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L639-L646) uses $(a,b)=(\cos k\phi,-\sin k\phi)$. Its derivative is $(kb,-ka)$. The code returns $(-kb,ka)$, appropriate for the [positive-phase field basis](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L608-L624). Change the two coordinate derivative signs, keeping the negative phase. [`interp_RZP_1`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L1224-L1231) and the [Gaussian basis](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/basis_at_gaussian.f90#L94-L99) give independent checks.

A compiled [`interp_PRZP_1`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L430-L448) control with a unit cosine in $R$ and negative sine in $Z$ at $k=5$, $\phi=0.73$ gave **(−2.43393, −4.36760)**. Centered differences of the positions with step $10^{-7}$ gave **(+2.43393, +4.36760)**. The constant mode has zero derivative.

The [linear wrapper](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L212-L229) supplies these slopes to [`calc_EBpsiU`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L158-L190). Converting a grid derivative to fixed physical position subtracts $R_\phi U_R+Z_\phi U_Z$. Reversing both slopes changes the toroidal electrostatic field and can change the magnetic field through the analogous $\Psi_\phi$ correction. The inductive term remains separate. These checks do not measure trajectory changes. The [Hermite–Birkhoff implementation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_hermite_birkhoff.f90#L238-L254) returns without assigning these outputs. Implement that method or reject unsupported use.

## 1.2 Second and mixed derivatives

Use $-k^2 H$ for `ddHZ` in both second-derivative routines and for `ddHZ_coord`. Replace `H_s` with `H_t` in `R_tphi` and `Z_tphi`. No pinned call selects [`interp_PRZP_2`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/mod_interp.f90#L453-L464). The [linear](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_linear.f90#L140-L166) and [Hermite–Birkhoff](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields_hermite_birkhoff.f90#L184-L236) wrappers keep `interp_PRZ_2`'s `P_phiphi` local.

Explicitly set `HZ_coord_pp(1,k)=0`. [Initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/elements/basis_at_gaussian.f90#L76-L100) skips that entry, which [volume](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_elt_matrix_fft.f90#L175-L190) and [boundary](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_matrix_open.f90#L178-L198) assembly read. It was zero in the compiled boundary control. No numerical failure was established for that omission.

## 1.3 Open-boundary current

[STEL-010](../stellarator/STEL-010_model183_openbc_jpar_metric_sheath_enthalpy_and_gvec_maintain_profiles.md) covers the separate `model183` metric defect in both the current residual and matrix. Its warped-edge test and T1 assessment apply there only.

## 1.4 Table gradients

[`L2D2interp_grad`](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_interp_splinear.f90#L176-L183) differentiates in **x for `dim=2`** and **y for `dim=1`**. The second y interpolation in `dim=2` starts from `f(ix1,iy2,:)`. Use `f(ix2,iy1,:)` instead. With $x=(2,3.5)$, $y=(1,2)$ and query $(2.5,1.4)$, the compiled routine gave

| Function | Pinned x derivative | Correct x derivative | Pinned and correct y derivative |
|---|---:|---:|---:|
| $2x+3y+0.5xy$ | 2.86667 | 2.7 | 4.25 |
| $3x+5$ | 0 | 3 | 0 |

The [coronal](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_coronal.f90#L277-L291) and [OpenADAS](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_openadas.f90#L209-L227) wrappers contain the faulty call. No active caller of `interp_gradients` or `interp_grad_n` was found. The [impurity module](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L207-L208) calls the [temperature derivative](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_openadas.f90#L189-L200), which uses `dim=1`. Its [other path](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_impurity.f90#L165-L166) calls a [different interpolator](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_openadas.f90#L250-L275).

Run `python3 verification/verify_all_derivations.py` for `verify_fem_001`, which checks the phase, physical gradient transformation, curvature and both table axes.

## Git history

[`dd8e65562`](https://github.com/iterorganization/JOREK/commit/dd8e65562def462670c86230629ae971994e4aa5) added the table expression on 2018-03-05. [`013b3664a`](https://github.com/iterorganization/JOREK/commit/013b3664ae18bb8f1381cfeacb14b1b7fa49fca0) introduced density-gradient calls on March 16. [`b2554a26c`](https://github.com/iterorganization/JOREK/commit/b2554a26c23505f42374ff7a1127f353bd7faac9) removed those calls on May 25. [`083d5fac1`](https://github.com/iterorganization/JOREK/commit/083d5fac17a77e5ca43ec8939e6b7323f4ed2b27) carried the expression into the interpolation module. [`ddac4b0f7`](https://github.com/iterorganization/JOREK/commit/ddac4b0f7988945ad73d925c669b801e1b3afef7) contains the field curvature sign on 2018-04-18. [`60c4294a4`](https://github.com/iterorganization/JOREK/commit/60c4294a40b13d9f92856f1bd1356cafc6cc5ad1) introduced the incomplete Gaussian initialization on 2021-01-28. [`bbcfb5617`](https://github.com/iterorganization/JOREK/commit/bbcfb56176152adc7d2b0732f2d419b54d3d76bb) added the coordinate helper, curvature and mixed derivatives on 2024-09-28. [`e3dae8e85`](https://github.com/iterorganization/JOREK/commit/e3dae8e85c1b9e76b409987bdecdcb80b34fc110) changed the phase on October 9.
