# PART-039: The SOFT input generator treats a current line integral as a current density and rejects low-field-side candidates

| Field | Value |
|---|---|
| **Bug ID** | `PART-039` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. The error affects the manual SOFT postprocessor. The default build and regression tests omit it. Downstream use requires a separate step such as `generate_particle_restart_from_SOFT.f90`, which multiplies the distribution into particle weights at line 553. |
| **Category** | Runaway-Electron Synthetic Diagnostics & SOFT Input Generator (`particles/postprocessors/utils/generate_input_files_for_SOFT.f90`) |
| **Affected File(s)** | [particles/postprocessors/utils/generate_input_files_for_SOFT.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L120-L245), [L310-L490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L310-L490), [L540-L795](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L540-L795), [L830-L940](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L830-L940) |
| **Affected Subsystem** | `generate_input_files_for_SOFT` standalone postprocessor. It integrates only the current (`var_zj`) into a uniform-phase RE pdf (`r, f, p, xi`, L743–L772) and writes a B/Ψ map (`maxis, r, z, wall, separatrix, Psi, Br, Bz, Bphi`, L371–L396); it does not export nₑ, Tₑ or Z_eff profiles. |
| **Trigger Conditions** | Every run of `generate_input_files_for_SOFT` (all parameters hard-coded, L41–L63) for the integral, filter and Hermite items. The `elm(0)` read needs a failed Newton solve on piece `jj` (tolerance 1e-16, L561); the `log10(0)` trap needs a `DEBUG=1` build with FPE traps. |
| **Git Provenance** | Filter and Hermite-node evaluation [`1ab0900e3`](https://github.com/iterorganization/JOREK/commit/1ab0900e37faabfd85274c90959c488b88568d45) (2023-03-03); `ids_to_test` [`ee9141a30`](https://github.com/iterorganization/JOREK/commit/ee9141a309866faaeb25fd702efc48cbdd19bdf6) (2023-03-06); unnormalised integral [`634aa3895`](https://github.com/iterorganization/JOREK/commit/634aa389512908a9dc523523f63d37527d4692e5) (2023-03-06); `TWOPI` factor, `cospitch_mesh(2)` and `abs(charge)` [`bf6581ade`](https://github.com/iterorganization/JOREK/commit/bf6581ade9fd728f1fcc22e2085c36a7344ba8f1) (2023-03-09); `log10` [`d8be29ca6`](https://github.com/iterorganization/JOREK/commit/d8be29ca65b67c3881ac799b2031fa1cd4121361) (2023-03-07); backslash continuation and axis piece [`8c3adbd7e`](https://github.com/iterorganization/JOREK/commit/8c3adbd7e836d2890804c96106091b96f8e5fcf3) (2023-05-24). The intent was a flux-surface average ([`fccaede89`](https://github.com/iterorganization/JOREK/commit/fccaede893e7ebd7d759ff778292d66148482e1a), 2023-03-07: "flux surface averaged current density"). |

---

## 1. Findings and scope

### Current normalization

Lines 692 and 696 of `generate_input_files_for_SOFT` accumulate `-wgs(kk)*zjgi*dl/Rgi` and then multiply the sum by $2\pi/\mu_0$. With $j=-z_j/(\mu_0R)$, the result is $2\pi\oint j\,d\ell$. Line 637 consumes it as a local current density in the runaway distribution, leaving an extra unit of length. This calculation integrates only the current.

A constant $j_0$ must survive averaging unchanged. Instead the result divided by $j_0$ is $2\pi L_{\rm pol}$. For a circular contour that is $4\pi^2 r$, or 19.74 m at radius 0.5 m and 39.48 m at 1 m. An ellipse with horizontal radius 1 m and elongation 1.7 gives about 54 m. The ratio tends to zero on shrinking contours. The exact-axis piece at lines 929–930 can leave a mesh-dependent residual.

### Minor radius and piece selection

The target lies on the outer midplane at $Z=Z_{\rm axis}$ and $R\ge R_{\rm axis}$. Line 488 skips a candidate whenever **any** sampled R reaches the axis radius or exceeds it. This rejects wholly low-field-side pieces. Lines 478–481 also pass Hermite derivative entries as local coordinates, so the R and Z filters can receive spurious positions. The integral at lines 681–684 evaluates the Hermite data with `CUB1D` correctly.

After a failed Newton search, lines 493–498 try `jj-1` and `jj+1` without checking the ends of the piece array. Lines 509–510 recompute a successful neighbour match using the original element. In addition, `ifail = 999` is set only once at line 469. After a successful surface a later surface with no candidates can keep the earlier success status and write a radius of −999.

### Pitch normalization and output

Line 630 uses `cospitch_mesh(2)` in place of the first endpoint in the full $\xi^2$ range. The relative error is about $10^{-4}$ for the shipped mesh. The momentum and pitch factors are both negative and `abs(charge)` leaves a positive denominator.

On rank 0, line 761 evaluates `log10(real(r_id))` before handling `r_id = 0`. Floating-point traps can stop the run there. Otherwise line 762 replaces the value. The backslash continuation at line 902 depends on preprocessing.

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_039` checks the current integral and a normalized control on three circles, then tests the R filter on both sides of the axis. These are geometric examples, independent of any discharge.

## 3. Fix Proposals

1. For a flux-surface average use $\oint j\,w\,d\ell/\oint w\,d\ell$ with $w=R/|\nabla\psi|$. For a contour mean use $w=1$ throughout. Document the choice, evaluate the axis separately, and check a uniform current.
2. Evaluate positions on the Hermite curve. Retain possible outer crossings and verify the side at the converged root. Reset the search status per surface, bound or wrap neighbours according to the contour topology, and preserve the matching element.
3. Use endpoints 1 and `n_pitch` for the squared-cosine range. Handle zero before the logarithm or use `I0` formatting. Use Fortran continuations for portability.
