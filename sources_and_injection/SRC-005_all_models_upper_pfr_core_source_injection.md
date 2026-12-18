# SRC-005: `mod_sources.f90` Across 18 JOREK Models Omits Upper Private-Flux Mirroring, Injecting 100% Core Heat & Particle Sources into the Upper Divertor (`UPPER_XPOINT` & `DOUBLE_NULL`)

| Field | Value |
|---|---|
| **Bug ID** | `SRC-005` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — T0** *(audited 2026-12-18; stays `T0` under the flagship-workflow rule)*. Silent PDE source error in flagship `model600` and `model750` in every upper-single-null (`UPPER_XPOINT`) and double-null (`DOUBLE_NULL`) equilibrium: `sources()` mirrors $\psi_n \to 2 - \psi_n$ only below the lower X-point, while `velocity()`, `density()` and `get_psi_n` (`equil_info.f90`) treat both X-points, so the upper private-flux region receives core-level heat and particle sources. The error is $O(1)$ locally in the upper divertor region; the total misplaced power is limited by that region's small volume. It is not a default: it needs `xcase = UPPER_XPOINT` or `DOUBLE_NULL`, a standard configuration used by the `model600` regression test `inmast_coils_600` (`xcase = 3`). |
| **Category** | Core Heat & Particle Sources (`models/model*/mod_sources.f90`) |
| **Affected File(s)** | [models/model600/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_sources.f90#L42-L48), [L94-L100](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_sources.f90#L94-L100); [models/model303/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_sources.f90#L35-L41); [models/model401/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_sources.f90#L35-L41); [models/model710/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_sources.f90#L35-L41); [models/model711/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_sources.f90#L35-L41); [models/model712/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_sources.f90#L35-L41); [models/model750/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_sources.f90#L39-L45), [L87-L93](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_sources.f90#L87-L93) *(identical in `model001`, `180`, `183`, `199`, `305`, `306`, `307`, `333`, `500`, `501`, `502`)* |
| **Affected Models** | **16 tokamak/slab models** (`model001`, `199`, `303`, `305`, `306`, `307`, `333`, `401`, `500`, `501`, `502`, `600`, `710`, `711`, `712`, `750`) + **2 stellarator copy-pastes** (`model180`, `183`, latent because `xpoint2 = .false.`) *(note: `model002–004` omit both lower and upper PFR mirroring)* |
| **Trigger Conditions** | Every upper-single-null (`xcase = UPPER_XPOINT`) or double-null (`xcase = DOUBLE_NULL`) equilibrium with a non-zero core source (default `heatsource = 1e-7`, `heatsource_i = heatsource_e = 0.5e-7`, `particlesource = 1e-5`, all with `*_psin = 1.0`, `*_sig = 0.1`). Used by the `model600` regression test `inmast_coils_600` (`xcase = 3`; also `grid_with_patches_mastu_303` and `freebound_equil_NSTX_db_Xp_grid` for `model303`/`199`) *(corrected 2026-12-18 from "Live Default")* |
| **Git Provenance** | The upper private-flux region has never been mirrored. The lower-only mirroring was added in [`aa3bd0e41`](https://github.com/iterorganization/JOREK/commit/aa3bd0e41c7461b23186e63443ae040858e3b9a4) (2017-01-31, `model303/sources.f90`, *"psi definition for edge source added"*; before it, neither region was mirrored), copied into `model600` at its creation in [`9f59147b9`](https://github.com/iterorganization/JOREK/commit/9f59147b99f69368f25b6311ac82b038cbeee9ee) (2021-03-23) and into `model750` in [`1b7814be1`](https://github.com/iterorganization/JOREK/commit/1b7814be133538eb880981418a2d2421b11db520) (2023-02-09); [`872a26376`](https://github.com/iterorganization/JOREK/commit/872a26376a2c0765c78e7c6927a34c2b3ef9e160) (2021-07-07) only renamed `sources.f90` to `mod_sources.f90` *(added 2026-12-18)* |

---

## 1. Detailed Bug Description & Mathematical Proof

In JOREK's X-point convention ([models/equil_info.f90:L1009-L1020](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equil_info.f90#L1009-L1020)), `Z_xpoint(1)` holds the lower X-point ($-99\,\text{m}$ when `UPPER_XPOINT`) and `Z_xpoint(2)` holds the upper X-point ($+99\,\text{m}$ when `LOWER_XPOINT`). While `equil_info.f90:1011-1017` and `velocity()` mirror normalized flux $\psi_n \to 2 - \psi_n$ in **both** the lower ($Z < Z_{\text{xpoint}}(1)$) and upper ($Z > Z_{\text{xpoint}}(2)$) private flux regions (PFRs), `sources()` across all 18 models checks **only** `Z_xpoint(1)`:

```fortran
! models/model600/mod_sources.f90:42-48 (and L94-100, and 17 sibling models)
psi_n = (psi - psi_axis) / (psi_bnd - psi_axis)

if (xpoint2) then
  if ((Z .lt. Z_xpoint(1)) .and. (psi_n .lt. 1.d0) ) then
     psi_n = 2.d0 - psi_n
  endif
endif
```

In any `UPPER_XPOINT` or `DOUBLE_NULL` equilibrium, the upper private flux region ($Z > Z_{\text{xpoint}}(2)$) has $\psi_n < 1$ (typically $\psi_n \in [0.85, 1.0)$). Because `Z_xpoint(2)` is never checked, `psi_n` stays $< 1$:
- For default `heatsource_psin = 1.0, heatsource_sig = 0.1` at an upper-PFR point with $\psi_n = 0.85$:
  $$S_{\text{code}}(\psi_n = 0.85) = S_0 \left[\tfrac{1}{2} - \tfrac{1}{2}\tanh(-1.5)\right] = \mathbf{0.9526\,S_0},$$
  whereas the mirrored physical value at $\psi_{n,\text{eff}} = 2 - 0.85 = 1.15$ is:
  $$S_{\text{exact}}(\psi_{n,\text{eff}} = 1.15) = S_0 \left[\tfrac{1}{2} - \tfrac{1}{2}\tanh(+1.5)\right] = \mathbf{0.0474\,S_0} \quad (\mathbf{20.1\times\text{ too large!}})$$
- At deeper upper-PFR points ($\psi_n = 0.70$, $\psi_{n,\text{eff}} = 1.30$): $S_{\text{code}} = \mathbf{0.9975\,S_0}$ vs. $S_{\text{exact}} = \mathbf{0.00247\,S_0}$ (**$403\times$ too large** — injecting **~100% of the core heat and particle source directly into the cold upper divertor PFR**, while suppressing `edgeparticlesource` there!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_src_005`).

---

## 3. Fix Proposal

Mirror both lower and upper private flux regions symmetrically in all 18 `models/model*/mod_sources.f90` files (and in `model002–004` if used on diverted grids; for disconnected double-null equilibria where $\psi_{n,\text{xpt2}} > 1$, mirror across the secondary separatrix via `psi_n = 2.d0*psi_n_xpt2 - psi_n`):
```fortran
if (xpoint2) then
  if ((xcase2 .ne. UPPER_XPOINT) .and. (Z .lt. Z_xpoint(1)) .and. (psi_n .lt. 1.d0)) then
    psi_n = 2.d0 - psi_n
  endif
  if ((xcase2 .ne. LOWER_XPOINT) .and. (Z .gt. Z_xpoint(2)) .and. (psi_n .lt. 1.d0)) then
    psi_n = 2.d0 - psi_n
  endif
endif
```
