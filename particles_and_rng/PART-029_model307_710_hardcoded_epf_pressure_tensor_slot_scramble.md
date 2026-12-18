# PART-029: Hardcoded `eq_aux_g(mp, 1..6, ms, mt)` Indices & Mutually Exclusive `elseif (use_epf)` Scramble Multi-Scheme Energetic-Particle Pressure-Tensor Coupling in `model307` and `model710`

| Field | Value |
|---|---|
| **Bug ID** | `PART-029` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — T2** *(re-graded from T0 on 2026-12-18)*. The fixed indices `1..6` in `model307` and `model710` are wrong whenever `epf` is combined with another coupling scheme, but the trigger is narrow and the models are not flagship. A standalone `epf` run is correct (the tensor components are assigned slots `1..6` and `rho_ep` slot `7`). The misread needs a 1T (`epf` rejects `with_TiTe` and fluid neutrals/impurities) `kinetic_main` run on `model307` or `model710` that combines `epf` with `ncs`, `ics` or `rep`; `model710` does not read any `ncs`/`ics`/`rep` slot, and all `kinetic_main` regression tests use `model600`. The `elseif (use_epc / use_epp)` concern cannot occur, because `epc` and `epp` stop the run as not yet implemented. |
| **Category** | Coupled Kinetic–Fluid Pressure-Tensor Feedback (`models/model307/`, `models/model710/`, `particles/`) |
| **Affected File(s)** | [models/model307/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L461-L511); [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1070-L1112); [particles/mod_coupling_settings.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L405-L501) |
| **Affected Models** | `model307` and `model710` coupled via `kinetic_main` (`use_epf = .true.` combined with `use_ncs`, `use_ics` or `use_rep`; 1T only) |
| **Trigger Conditions** | A 1T `kinetic_main` run on `model307` or `model710` where an `epf` group is combined with an `ncs`, `ics` or `rep` group, so that `PI_RR_idx_kin > 1` and the fixed indices `1..6` stay in bounds with no runtime warning even under `DEBUG=1` `-fcheck=bounds`. A standalone `epf` run is not affected, and `epc`/`epp` cannot be enabled (corrected 2026-12-18). |
| **Git Provenance** | Fixed indices `1..6`: [`f85c106b7`](https://github.com/iterorganization/JOREK/commit/f85c106b76c0cca45ee76a7ad0e4459249cba099) (2022-01-04, `model307`) and [`8cdf2f9dd`](https://github.com/iterorganization/JOREK/commit/8cdf2f9ddf7aacb75cc9ba6407cef56002cbed2c) (2022-01-04, `model710`), written when `epf` was the only scheme filling those slots. They became wrong when `epf` joined the shared slot assignment in [`867f3f3f0`](https://github.com/iterorganization/JOREK/commit/867f3f3f0716c6049561cf52e3905cc0d5002bef) (2025-12-15); `model600` was given the assigned indices the same day in [`6220ed3e0`](https://github.com/iterorganization/JOREK/commit/6220ed3e0584aafb1a3060c4444feead50d81e79). [`417839cfa`](https://github.com/iterorganization/JOREK/commit/417839cfa71c4d9ce01dbec8d0856a0415b051ca) (2025-06-12) only added placeholder flags *(corrected 2026-12-18; previously `88f871fd0a`, a link with a nonexistent full SHA to `model307`'s 2020 creation, and `417839cfa7`)* |

---

## 1. Detailed Bug Description & Slot-Mapping Proof

*(Strictly distinct from [PART-026](PART-026_coupled_slot_overwrite_rel_pusher_uninit_bcast_oob_and_clogee.md), which covers hardcoded diagnostic slots `6/7/8` inside `mod_particle_evolution.f90`.)*

In [particles/mod_coupling_settings.f90:L405-L501](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_coupling_settings.f90#L405-L501), `determine_coupling_variables()` packs active kinetic feedback channels sequentially into `aux_nodes(i)%values(in, j, 1:n_aux_var)` in the strict order:
1. **`ncs` / `ics` shared fluid sources:** `rho_idx_kin` (if `ncs`), `mom_par_idx_kin`, `E_idx_kin` (1T) or `E_Te_idx_kin, E_Ti_idx_kin` (2T);
2. **`ics` per-species charge densities:** `ics_indices_kin(1:n_ics)`;
3. **`rep` runaway-electron pressure coupling:** `P_par_idx_kin, P_perp_idx_kin, j_Phi_idx_kin`;
4. **`epf` energetic-particle full pressure-tensor coupling:** `rho_ep_idx_kin`, followed by the 6 stress-tensor slots **`PI_RR_idx_kin`, `PI_ZZ_idx_kin`, `PI_PHIPHI_idx_kin`, `PI_RZ_idx_kin`, `PI_RPHI_idx_kin`, `PI_ZPHI_idx_kin`**.

For a standalone `use_epf = .true.` run (`use_ncs = use_ics = use_rep = .false.`), `determine_coupling_variables` assigns `PI_RR` … `PI_ZPHI` to slots `1..6` and `rho_ep` to slot `7`, so the fixed indices below happen to be correct *(corrected 2026-12-18; this sentence previously claimed that even a standalone run was affected)*. In any multi-scheme `ncs + epf`, `ics + epf` or `rep + epf` run, however:
- In [models/model600/mod_elt_matrix_fft.f90:L770-L810](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L770-L810), `model600` properly indexes `eq_aux_g(mp, PI_RR_idx_kin, ms, mt)` through `PI_ZPHI_idx_kin`.
- By contrast, **both [models/model307/mod_elt_matrix_fft.f90:L461-L510](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L461-L510) and [models/model710/mod_elt_matrix_fft.f90:L1070-L1111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1070-L1111) hardcode literal indices `1, 2, 3, 4, 5, 6`**:

```fortran
! models/model307/mod_elt_matrix_fft.f90:461-510 (and models/model710/mod_elt_matrix_fft.f90:1070-1111)
if (use_epc) then
  aux_q0    = eq_aux_g(mp,4,ms,mt)
  aux_jx0   = eq_aux_g(mp,5,ms,mt)
  aux_jy0   = eq_aux_g(mp,6,ms,mt)
  aux_jz0   = eq_aux_g(mp,7,ms,mt)
elseif (use_epp) then
  aux_P0      = eq_aux_g(mp,1,ms,mt)
  aux_jz0_pcs = 0.d0
elseif(use_epf) then
  aux_PIRR    = eq_aux_g(mp,1,ms,mt)   ! BUG: reads slot 1 instead of PI_RR_idx_kin!
  ...
  aux_PIZZ    = eq_aux_g(mp,2,ms,mt)   ! BUG: reads slot 2 instead of PI_ZZ_idx_kin!
  ...
  aux_PIPP    = eq_aux_g(mp,3,ms,mt)   ! BUG: reads slot 3 instead of PI_PHIPHI_idx_kin!
  ...
  aux_PIZR    = eq_aux_g(mp,4,ms,mt)   ! BUG: reads slot 4 instead of PI_RZ_idx_kin!
  ...
  aux_PIRP    = eq_aux_g(mp,5,ms,mt)   ! BUG: reads slot 5 instead of PI_RPHI_idx_kin!
  ...
  aux_PIZP    = eq_aux_g(mp,6,ms,mt)   ! BUG: reads slot 6 instead of PI_ZPHI_idx_kin!
```

### Concrete Cross-Channel Corruption Table (`1T` `use_ncs + use_epf`, `n_aux_var = 15`)

When `use_ncs = .true.` (slots `1 = rho`, `2 = mom_par`, `3 = E`) and `use_epf = .true.` (where `determine_coupling_variables` assigns `PI_RR_idx_kin .. PI_ZPHI_idx_kin` to slots `4..9`, or `5..10` if `rho_ep_idx_kin` is allocated):
1. **`aux_PIRR`, `aux_PIZZ`, `aux_PIPP` (`1..3`)** silently read the **neutral ionization mass source $S_\rho$, parallel momentum source $S_{m_\parallel}$, and energy/radiation source $S_E$** and differentiate them spatially (`\nabla \cdot \mathbf{\Pi}`) as diagonal fast-ion pressure forces in the MHD vorticity (`var_u` in `model307`) and full-MHD momentum (`var_uR, var_uZ, var_up` in `model710`) equations!
2. **`aux_PIZR`, `aux_PIRP`, `aux_PIZP` (`4..6`)** silently read the **diagonal fast-ion pressures** ($\Pi_{RR}, \Pi_{ZZ}, \Pi_{\phi\phi}$ or $n_{\text{ep}}, \Pi_{RR}, \Pi_{ZZ}$) as **off-diagonal shear stresses** ($\Pi_{RZ}, \Pi_{R\phi}, \Pi_{Z\phi}$), driving a spurious axisymmetric toroidal torque $(\nabla\cdot\mathbf{\Pi})_\phi = \partial_R\Pi_{R\phi} + \frac{2}{R}\Pi_{R\phi} + \partial_Z\Pi_{Z\phi} \neq 0$ even for an isotropic gyrotropic fast-ion population where true $\Pi_{R\phi} = \Pi_{Z\phi} = 0$!
3. **True off-diagonal fast-ion stresses (`slots >= 7`)** are **100% discarded**.
4. **Mutually exclusive `elseif` in `model307:L461-L469` — not reachable** *(corrected 2026-12-18)*: the `elseif (use_epf)` branch would be skipped if `use_epc` or `use_epp` were also active, but choosing `coupling_scheme = 'epc'` or `'epp'` stops the run with *"coupling scheme ... is not yet implemented"* (`particles/mod_coupling_settings.f90:L55-L62`), so neither flag can be true alongside `use_epf`.

Because `n_aux_var >= 11` exceeds `6`, every array access `eq_aux_*(mp, 1..6, ms, mt)` is strictly in-bounds (`exit = 0` with zero error even under `-fcheck=bounds`).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_029`), which executes `determine_coupling_variables`'s exact slot allocator for `ncs + epf` on an isotropic fast-ion pressure profile $p_{\text{fast}}(R) = p_0 R / R_0$ ($\Pi_{RR} = \Pi_{ZZ} = \Pi_{\phi\phi} = p_{\text{fast}}$, $\Pi_{RZ} = \Pi_{R\phi} = \Pi_{Z\phi} = 0$), proving that `model307`/`model710` generate a nonzero spurious toroidal force $(\nabla\cdot\mathbf{\Pi})_\phi = 3 p_0 / R_0 \neq 0$ (exact: $0.0$) while replacing radial/vertical fast-ion pressure gradients with neutral mass/energy gradients.

---

## 3. Fix Proposals

1. In [models/model307/mod_elt_matrix_fft.f90:L461-L510](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L461-L510) and [models/model710/mod_elt_matrix_fft.f90:L1070-L1111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L1070-L1111):
   - Import `PI_RR_idx_kin, PI_ZZ_idx_kin, PI_PHIPHI_idx_kin, PI_RZ_idx_kin, PI_RPHI_idx_kin, PI_ZPHI_idx_kin` from `coupling_variables` and replace hardcoded indices `1..6` with those dynamic indices (matching [models/model600/mod_elt_matrix_fft.f90:L770-L810](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L770-L810)).
2. In `models/model307/mod_elt_matrix_fft.f90:L461-L469`, split `if (use_epc) ... elseif (use_epp) ... elseif (use_epf)` into independent `if (...)` blocks using dynamically assigned `coupling_variables` indices.
