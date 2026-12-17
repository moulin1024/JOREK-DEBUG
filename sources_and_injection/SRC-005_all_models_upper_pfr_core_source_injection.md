# SRC-005: `mod_sources.f90` Across 18 JOREK Models Omits Upper Private-Flux Mirroring, Injecting 100% Core Heat & Particle Sources into the Upper Divertor (`UPPER_XPOINT` & `DOUBLE_NULL`)

| Field | Value |
|---|---|
| **Bug ID** | `SRC-005` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Converged-Physics PDE RHS Error in Every `UPPER_XPOINT` & `DOUBLE_NULL` Simulation)** |
| **Category** | Core Heat & Particle Sources (`models/model*/mod_sources.f90`) |
| **Affected File(s)** | [models/model600/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_sources.f90#L42-L48), [L94-L100](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_sources.f90#L94-L100); [models/model303/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model303/mod_sources.f90#L35-L41); [models/model401/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model401/mod_sources.f90#L35-L41); [models/model710/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_sources.f90#L35-L41); [models/model711/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/mod_sources.f90#L35-L41); [models/model712/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/mod_sources.f90#L35-L41); [models/model750/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_sources.f90#L39-L45), [L87-L93](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/mod_sources.f90#L87-L93) *(identical in `model001`, `180`, `183`, `199`, `305`, `306`, `307`, `333`, `500`, `501`, `502`)* |
| **Affected Models** | **16 tokamak/slab models** (`model001`, `199`, `303`, `305`, `306`, `307`, `333`, `401`, `500`, `501`, `502`, `600`, `710`, `711`, `712`, `750`) + **2 stellarator copy-pastes** (`model180`, `183`, latent because `xpoint2 = .false.`) *(note: `model002–004` omit both lower and upper PFR mirroring)* |
| **Trigger Conditions** | **Live Default** in every `UPPER_XPOINT` and `DOUBLE_NULL` equilibrium (default `heatsource = 1e-7`, `heatsource_i = heatsource_e = 0.5e-7`, `particlesource` non-zero in standard runs) |
| **Git Provenance** | Legacy copy-paste across all 18 `models/model*/mod_sources.f90` files ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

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
