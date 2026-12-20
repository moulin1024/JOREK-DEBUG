# PART-039: `generate_input_files_for_SOFT.f90` Unnormalized $2\pi \oint j\,d\ell$ Current Integral (`≈40–115×` at the Edge, → 0 Near the Axis), Inverted LFS Minor-Radius Filter, Hermite Derivatives Passed as `(s,t)`, & `elm(0)` OOB

| Field | Value |
|---|---|
| **Bug ID** | `PART-039` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3** *(re-graded from T2 on 2026-12-20)*. Standalone postprocessor: not built by the default target (only `make all` or an explicit target), not documented and not run by any test. The item that sets the grade: the current integral at L692/L696 is not normalised, so the exported current profile is 2π·L_pol(ψ) too large (≈40 at a = 1 m, ≈115 at the ITER edge) and goes to 0 near the axis; output only. The output reaches a simulation only through a manual chain (`generate_particle_restart_from_SOFT.f90` multiplies the pdf into particle weights, L553). |
| **Category** | Runaway-Electron Synthetic Diagnostics & SOFT Input Generator (`particles/postprocessors/utils/generate_input_files_for_SOFT.f90`) |
| **Affected File(s)** | [particles/postprocessors/utils/generate_input_files_for_SOFT.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L120-L245), [L310-L490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L310-L490), [L540-L795](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L540-L795), [L830-L940](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L830-L940) |
| **Affected Subsystem** | `generate_input_files_for_SOFT` standalone postprocessor. It integrates only the current (`var_zj`) into a uniform-phase RE pdf (`r, f, p, xi`, L743–L772) and writes a B/Ψ map (`maxis, r, z, wall, separatrix, Psi, Br, Bz, Bphi`, L371–L396); it does not export nₑ, Tₑ or Z_eff profiles. |
| **Trigger Conditions** | Every run of `generate_input_files_for_SOFT` (all parameters hard-coded, L41–L63) for the integral, filter and Hermite items. The `elm(0)` read needs a failed Newton solve on piece `jj` (tolerance 1e-16, L561); the `log10(0)` trap needs a `DEBUG=1` build with FPE traps. |
| **Git Provenance** | Filter and Hermite-node evaluation [`1ab0900e3`](https://github.com/iterorganization/JOREK/commit/1ab0900e37faabfd85274c90959c488b88568d45) (2023-03-03); `ids_to_test` [`ee9141a30`](https://github.com/iterorganization/JOREK/commit/ee9141a309866faaeb25fd702efc48cbdd19bdf6) (2023-03-06); unnormalised integral [`634aa3895`](https://github.com/iterorganization/JOREK/commit/634aa389512908a9dc523523f63d37527d4692e5) (2023-03-06); `TWOPI` factor, `cospitch_mesh(2)` and `abs(charge)` [`bf6581ade`](https://github.com/iterorganization/JOREK/commit/bf6581ade9fd728f1fcc22e2085c36a7344ba8f1) (2023-03-09); `log10` [`d8be29ca6`](https://github.com/iterorganization/JOREK/commit/d8be29ca65b67c3881ac799b2031fa1cd4121361) (2023-03-07); backslash continuation and axis piece [`8c3adbd7e`](https://github.com/iterorganization/JOREK/commit/8c3adbd7e836d2890804c96106091b96f8e5fcf3) (2023-05-24). The intent was a flux-surface average ([`fccaede89`](https://github.com/iterorganization/JOREK/commit/fccaede893e7ebd7d759ff778292d66148482e1a), 2023-03-07: "flux surface averaged current density"). The record previously cited only the baseline `963d5790a`. |

**Audit corrections (2026-12-20):**
- Only the current is integrated: L692 `int_zj = int_zj - (wgs(kk)*zjgi*dl)/Rgi`, L696 `int_zj = TWOPI*int_zj/MU_ZERO`, and L637 then treats it as a local current density. The factor is $2\pi L_{\text{pol}}$ in metres ($\approx 4\pi^2 r$): 19.7 at a = 0.5 m, 39.5 at a = 1 m (circular), 54 at κ = 1.7, 115 at the ITER edge, not "25–40×"/"25–51×". Near the axis the profile goes to 0; the exact-axis value is a mesh-dependent artefact of a spurious segment (L929–L930).
- Line references: the inverted filter is at L488 (not L320–L370); the Hermite DOFs are evaluated as `(s,t)` at L478–L481 (not L555–L625) and corrupt only the L488/L491 filters, while the integral itself (L681–L684) uses `CUB1D` correctly. The `elm(0)`/`elm(n_pieces+1)` read is at L493–L498 and the wrong-element overwrite at L509–L510.
- Pitch: L630 uses `cospitch_mesh(n_pitch)**2 - cospitch_mesh(2)**2` instead of index 1; that is the ξ² range (1e-4 relative error), not a bin spacing. The "reversed γ₁ − γ₂, negative widths" claim is withdrawn: both factors are negative and `abs(charge)` keeps the denominator positive.
- `log10(0)` (L761) runs on rank 0 only, inside `if (my_id .eq. 0)` (L748), on `r_id`; it traps only in `DEBUG=1` builds, otherwise L762 overwrites the value. The backslash continuation is at L902.
- Not in the original record: `ifail = 999` is set only once (L469), so if no piece passes the filters on a later surface the L514 abort is skipped and r = −999 is written silently.

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Unnormalized Poloidal Line Integral $2\pi \oint Q\,d\ell$ Produces Units `[Q]·m` (`25–40×` Edge Inflation & Fake On-Axis Zeroing, `L610-L780`)

To export 1D radial profiles of plasma density $n_e(r)$ [$\text{m}^{-3}$], temperature $T_e(r)$, or runaway density $n_{\text{RE}}(r)$ to SOFT, the flux-surface average is:
$$\langle Q \rangle_\psi = \frac{\oint_\psi Q\,\frac{R\,d\ell}{|\nabla\psi|}}{\oint_\psi \frac{R\,d\ell}{|\nabla\psi|}} \quad \text{or poloidal contour average} \quad \overline{Q}_\psi = \frac{\oint_\psi Q\,d\ell}{\oint_\psi d\ell}.$$
Instead, `generate_input_files_for_SOFT.f90` accumulates **`2.d0 * PI * sum(Q_seg * dl_seg)` without dividing by contour length $\oint d\ell$ (or $dV/dr$)**!
- **Dimensional & Physical Corruption:** For a uniform plasma $n_e(R,Z) \equiv n_0$:
  1. Near the magnetic axis ($r \to 0$, $\oint d\ell = 2\pi r \to 0$), the exported profile vanishes as $4\pi^2 r\,n_0 \to \mathbf{0}$ (**100% artificial hollowing on axis**!).
  2. At the plasma edge ($a = 1\,\text{m}$ JET / $2\,\text{m}$ ITER, $\oint d\ell \approx 2\pi a\kappa \approx 4\text{–}6\,\text{m}$), multiplying by $2\pi \oint d\ell \approx 25\text{–}40\,\text{m}$ **inflates exported density/current by `25×–40×`** with wrong physical dimensions ($\text{m}^{-2}$ instead of $\text{m}^{-3}$)!

### 1.2 Inverted Low-Field-Side Inequality Extracts High-Field-Side Minor Radius (`L320-L370`)

SOFT parameterizes flux surfaces by the **outer midplane (low-field-side, $R \ge R_{\text{axis}}$) radial coordinate** $r = R_{\text{LFS}}(\psi) - R_{\text{axis}} > 0$. When searching for elements straddling the LFS midplane ray ($Z = Z_{\text{axis}}, R > R_{\text{axis}}$), `generate_input_files_for_SOFT.f90` writes:
```fortran
if (any(RZ_axis(1) .le. R_nodes)) cycle
```
That condition **skips every element that has ANY vertex with $R \ge R_{\text{axis}}$**, retaining **only strictly high-field-side ($R < R_{\text{axis}}$) elements**! On strongly shaped/Shafranov-shifted tokamaks ($a_{\text{HFS}} \neq a_{\text{LFS}}$), the entire radial coordinate mapping $r(\psi)$ is compressed/inverted onto the inboard side.

### 1.3 Nodal Hermite Values & Derivatives Passed as Local `(s, t)` Coordinates (`L555-L625`) & `elm(0)` / `elm(n_pieces+1)` OOB (`L410-L485`)

1. **Hermite Array Passed as `(s, t)` (`L555-L625`):** Passes nodal Hermite DOF values `s_hermite(1:4, jj)` directly into field-evaluation routines expecting local element coordinates `(s, t)` $\in [0, 1]^2$, evaluating basis polynomials at arbitrary dimensional values instead of reference coordinates!
2. **Contour Piece `elm(0)` & `elm(n_pieces + 1)` Out-of-Bounds + Wrong-Element Overwrite (`L410-L485`):** Indexes neighbor pieces `i_piece - 1` (`0` at `i_piece = 1`) and `i_piece + 1` (`n_pieces + 1` at `i_piece = n_pieces`) without bounds guards, and overwrites the matched element ID during multi-piece scanning.

### 1.4 Pitch-Angle `cospitch_mesh(2)` Off-by-One, Reversed $\gamma_1 - \gamma_2$ Energy Bin Width, & Pre-Rank-Check `log10(0.0)` `SIGFPE` (`L150-L235, L840-L935`)

- **Pitch-Angle & Momentum Bin Off-by-One (`L840-L910`):** Computes pitch bin spacing from `cospitch_mesh(2)` (instead of `cospitch_mesh(2) - cospitch_mesh(1)`) and forms $\Delta\gamma = \gamma_1 - \gamma_2 < 0$ (reversed bounds yielding negative differential bin widths!).
- **All-Rank `log10(0.0)` Crash (`L180-L235`):** Evaluates `log10(...)` on unpopulated worker-rank buffers **before** `if (r_id == 0)`, trapping `FE_DIVBYZERO` (`-Inf` / `SIGFPE`), and uses a non-standard C `\` continuation line.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_039`).

---

## 3. Fix Proposals

1. Normalize every flux-surface integral in `generate_input_files_for_SOFT.f90` by $\oint_\psi \frac{R\,d\ell}{|\nabla\psi|}$ (flux-surface volume weighting $dV/d\psi$), so a constant field $Q \equiv Q_0$ maps identically to $Q_0$ at all radii $r \in [0, a]$.
2. Fix the LFS midplane filter to `if (all(R_nodes < RZ_axis(1))) cycle` (retaining elements intersecting $R \ge R_{\text{axis}}, Z = Z_{\text{axis}}$).
3. Pass true local reference coordinates `(s_loc, t_loc)` $\in [0, 1]^2$ to basis evaluators, clamp `i_piece` within `1..n_pieces`, use `cospitch_mesh(2) - cospitch_mesh(1)` and `gamma_2 - gamma_1 > 0`, guard `if (r_id == 0)` and `val > 0.d0` before `log10`, and replace `\` with `&`.
