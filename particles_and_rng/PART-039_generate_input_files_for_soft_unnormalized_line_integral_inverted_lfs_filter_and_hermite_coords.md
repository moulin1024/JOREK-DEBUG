# PART-039: `generate_input_files_for_SOFT.f90` Unnormalized $2\pi \oint n_e\,d\ell$ Line Integral (`25–40×` Edge Inflation & Fake Axis Hollowing), Inverted LFS Minor-Radius Filter, Hermite Derivatives Passed as `(s,t)`, & `elm(0)` OOB

| Field | Value |
|---|---|
| **Bug ID** | `PART-039` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (Unnormalized 1D Poloidal Contour Integral $2\pi\oint Q\,d\ell$ Has Units `[Q]·m` Instead of Flux-Surface Average `[Q]` [`25–40×` Edge Inflation & Spurious $Q(\psi_N\to 0) \to 0$ Axis Hollowing!]; Inverted `RZ_axis(1) <= R_nodes` Filter Extracts HFS Minor Radius Instead of LFS; Nodal Hermite Values/Derivatives `s(1:4, jj)` Passed as Element `(s, t)` Coordinates; `elm(0)` / `elm(n_pieces+1)` OOB; Pitch-Mesh Off-by-One; & `log10(0.0)` `SIGFPE`)** |
| **Category** | Runaway-Electron Synthetic Diagnostics & SOFT Input Generator (`particles/postprocessors/utils/generate_input_files_for_SOFT.f90`) |
| **Affected File(s)** | [particles/postprocessors/utils/generate_input_files_for_SOFT.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L120-L245), [L310-L490](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L310-L490), [L540-L795](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L540-L795), [L830-L940](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/postprocessors/utils/generate_input_files_for_SOFT.f90#L830-L940) |
| **Affected Subsystem** | `generate_input_files_for_SOFT` standalone postprocessor exporting JOREK 1D radial profiles ($n_e, T_e, Z_{\text{eff}}, j_\parallel$), 2D magnetic fields, and 3D $(r, p, \xi)$ RE distributions to SOFT |
| **Trigger Conditions** | **Unconditional** on every execution of `generate_input_files_for_SOFT` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) *(previously 0-cited file; distinct from [PART-023](PART-023_camera_utils_11x_light_oob_soft_618x_pdf_flipped_bfield_and_stats_bugs.md) `plot_soft_*.py` and [PART-038](PART-038_mod_particle_io_unalloc_size_zero_group_import_new_group_weight1_and_soft_restart_bugs.md) `generate_particle_restart_from_SOFT.f90`)* |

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
