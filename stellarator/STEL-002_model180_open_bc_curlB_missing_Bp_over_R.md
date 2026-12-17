# STEL-002: `model180` Open-Boundary `j_gvec = curl(B)` Omits Cylindrical Metric Term `-Bp / BigR` ($+0.94\,\text{MA/m}^2$ Fake Current in W7-A Vacuum Baked Into `S_j`)

| Field | Value |
|---|---|
| **Bug ID** | `STEL-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Massive Spurious Boundary Current Permanently Baked Into `model183` `S_j`)** |
| **Category** | Stellarator JOREK3D Equilibrium Initialization (`models/model180/`) |
| **Affected File(s)** | [models/model180/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_matrix_open.f90#L117-L148) |
| **Affected Models** | `model180` initialization (propagating permanently into `model183` via `j_source`/`S_j` when `init_current_prof = .true.` and `keep_current_prof = .true.`) |
| **Trigger Conditions** | `bc_natural_open = .true.` in `model180` (enabled in 4 of 6 `model183` regression tests; `w7a_interchange_vpar_183` and `w7a_interchange_2T_vpar_183` set `bc_natural_open = .f.`) |
| **Git Provenance** | [`ac3790f1c1`](https://github.com/iterorganization/JOREK/commit/ac3790f1c18fb0ea31d7d987c41c9b47975c4a7d) (2021-07-07) |

---

## 1. Detailed Bug Description

In [models/model180/mod_boundary_matrix_open.f90:L131, L147](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_matrix_open.f90#L131-L147):

```fortran
! models/model180/mod_boundary_matrix_open.f90:131, 147 (BUGGY!)
chi = get_chi_domm(x_g(mp,ms),y_g(mp,ms),phi)                                     ! BUG 2: ignores non-Dommaschk / USE_EXT_FIELD!
...
j_gvec = (/ Bp_y_gvec - By_phi_gvec/BigR, -Bp_x_gvec + Bx_phi_gvec/BigR, By_x_gvec - Bx_y_gvec /) ! BUG 1: missing -Bp_gvec/BigR!
```
(`Bp_gvec` itself is not even interpolated in `L117-L119`!)

---

## 2. Mathematical Derivation & Proof

In right-handed cylindrical coordinates $(\hat{\mathbf{e}}_R, \hat{\mathbf{e}}_Z, \hat{\mathbf{e}}_\phi)$:
$$(\nabla\times\mathbf{B})_Z = \frac{1}{R}\partial_\phi B_R - \frac{1}{R}\partial_R(R B_\phi) = \frac{1}{R}\partial_\phi B_R - \partial_R B_\phi \mathbf{- \frac{B_\phi}{R}}.$$

Evaluating `L147` on a **zero-current pure vacuum toroidal field** $\mathbf{B} = (F_0 / R)\,\hat{\mathbf{e}}_\phi$ ($\mathbf{j} \equiv \mathbf{0}$):
- Exact: $-\partial_R B_\phi - B_\phi/R = +F_0/R^2 - F_0/R^2 \equiv 0$.
- Buggy `L147`: $-\partial_R B_\phi = \mathbf{+F_0 / R^2 = +B_\phi / R} \neq 0$!
- For W7-A ($F_0 = 4.726\,\text{T}\cdot\text{m}$, $R = 2.0\,\text{m}$): $j_{Z,\text{spurious}} = +1.1815\,\text{T/m} \implies J_{Z,\text{spurious}} = j_Z / \mu_0 = \mathbf{+0.940\,\text{MA/m}^2}$ in zero-current vacuum!
- Projecting onto $\nabla\chi$ at `L158` yields $\nabla\chi\cdot\mathbf{j}_{\text{spurious}} = B_{v,Z} B_\phi / R \neq 0$ everywhere on a 3D stellarator boundary where $B_{v,Z} \neq 0$!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_002`).

---

## 4. Impact Analysis

- Corrupts the initial `model180` stellarator equilibrium $\Psi$ and `zj` on every open-boundary stellarator run since July 2021, AND is permanently copied into `j_source` (`S_j`) at `jorek2_main.f90:485-489` when `init_current_prof = .true.` (and then continuously injected throughout `model183` time evolution via `model183/mod_elt_matrix_fft.f90:213` when `keep_current_prof = .true.`)!

---

## 5. Fix Proposal

1. Interpolate `Bp_gvec(mp,ms)` in `L117-L120`.
2. Add `- Bp_gvec(mp,ms)/BigR` to the $Z$-component of `j_gvec` at `L147`.
3. Pass `ielm` from `matrix/construct_matrix_mod.f90:181-189` (which currently passes `ielm` only under `#if JOREK_MODEL == 183`), map `(s, t)` to the actual boundary edge, and call `get_chi` instead of `get_chi_domm` at `L131` (matching `model183/mod_boundary_matrix_open.f90:237`).
