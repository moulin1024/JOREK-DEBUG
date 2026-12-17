# CORE-008: Full-MHD `F_profile` Free-Boundary Force-Balance Violation & X-Point Overwrite ($-50\%$), `neutral_density` Spurious $Z$-Derivatives, `equil_info` Double-Null/X-Point Bugs, & `diffusivities` SOL Anti-Diffusion

| Field | Value |
|---|---|
| **Bug ID** | `CORE-008` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **High — Tier 1 (Initial Radial Alfvén Shock in Free-Boundary Full-MHD, $-50\%$ X-Point $F_Z$, Corrupted Initial Neutral DOFs, & SOL Anti-Diffusion)** |
| **Category** | Shared Equilibrium, Profile, & Transport Modules (`models/mod_F_profile.f90`, `neutral_density.f90`, `equil_info.f90`, `diffusivities.f90`) |
| **Affected File(s)** | [models/mod_F_profile.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_F_profile.f90#L275-L300), [L476-L484](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_F_profile.f90#L476-L484); [models/neutral_density.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/neutral_density.f90#L148-L156); [models/equil_info.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equil_info.f90#L208-L219), [L307-L314](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equil_info.f90#L307-L314), [L421-L431](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equil_info.f90#L421-L431), [L600-L610](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equil_info.f90#L600-L610), [L648-L658](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/equil_info.f90#L648-L658); [models/diffusivities.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/diffusivities.f90#L436-L445), [L526-L535](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/diffusivities.f90#L526-L535) |
| **Affected Models** | Full-MHD (`model710–750`), neutral models (`model500`, `600`, `712`, `750`), all tokamak models (`equil_info.f90`), `model333` (`diffusivities.f90`) |
| **Trigger Conditions** | **Live Default:** X-point Full-MHD `F_profile`, `equil_info` (every timestep). **Live Opt-In:** Free-boundary Full-MHD (`freeboundary_equil=.true.`), X-point neutral init (`n_order=3`), `model333` `D_perp(10)=1`/`ZK_perp(10)=1` |
| **Git Provenance** | Legacy Full-MHD / neutral / equilibrium profile modules ([`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 `mod_F_profile.f90`: Free-Boundary Force-Balance Violation, X-Point In-Place Overwrite ($-50\%$), & Uninitialized $\psi_N = \psi_{\text{edge}}$ ([L275-L300, L476-L484](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_F_profile.f90#L275-L300))
1. **Free-boundary force-balance violation (`L291-300`):** When `freeboundary_equil .and. num_ffprime`, ONLY `FFprime_prof` (and its derivatives) are scaled by `current_FB_fact` ($c_{\text{FB}}$), while `F_prof` and `dF_dpsi` remain unscaled! Thus Grad–Shafranov solves $\Delta^*\psi = -c_{\text{FB}}(FF')_0 - R^2 p'$, whereas Full-MHD initializes $B_\phi = F_{\text{eq}}/R$ with unscaled $F_{\text{eq}} F'_{\text{eq}} = (FF')_0$, leaving an unbalanced $t=0$ radial force:
   $$(\mathbf{J}\times\mathbf{B} - \nabla p)_{t=0} = -\frac{(1 - c_{\text{FB}})(FF')_0}{\mu_0 R^2}\nabla\psi \neq 0.$$
   For a $10\%$ current feedback adjustment ($c_{\text{FB}} = 1.10$), this launches a $10\%$ Alfvénic radial shock at $t = 0$. (For analytical `ffprime`, `integrate_F_profile` runs once in `read_num_profiles` before `equilibrium` scales `FF_0`, so `F_profile` ignores `current_FB_fact` completely.)
2. **X-point in-place overwrite (`L275-287`):** `F_prof`, `dF_dpsi`, `FFprime_prof`, `dFF_dpsi` are multiplied by `atn_z * atn_z_u` **before** computing `dF_dz`, `dF_dz2`, `dF_dpsi_dz`, `dFF_dz`, `dFF_dz2`, `dFF_dpsi_dz`, multiplying all six $Z$-derivatives by an extra spurious `atn_z * atn_z_u` (**$-50\%$ error** right at the X-point!).
3. **Uninitialized grid point at $\psi_N = \psi_{\text{edge}}$ (`L476-484`):** Uses strict `.gt.` (`if (psi_large(j) .gt. psi)`), so whenever a uniform grid point equals `psi_large(n_integral) = 1.0` (e.g. `Fprofile_psi_max = 1.0`, or default `1.5` with `n_Fprofile_internal = 3k + 1` such as `301, 601, 1000`), `Fprofile_internal(i_prof)` is left uninitialized!

### 1.2 `neutral_density.f90`: Spurious Copy-Pasted `prof1 +` / `dprof1_dpsi +` in All Five X-Point $Z$-Derivatives ([L148-L156](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/neutral_density.f90#L148-L156))
Since $\partial_Z(\text{prof1}(\psi)) \equiv 0$, lines `152-156` (`dn_dz = prof1 + (-datn_z)*...`, `dn_dz2 = prof1 + ...`, `dn_dpsi_dz = dprof1_dpsi + ...`, etc.) add spurious $\mathcal{O}(100\%)$ core offsets to every $Z$-derivative used to populate cubic Bézier nodal DOFs `values(1, 2:4, var_rhon)` in `model500/600/712/750` `initial_conditions.f90`.

### 1.3 `equil_info.f90` (Every Timestep) & `diffusivities.f90` (`model333`)
- **`equil_info.f90:L208-219, L307-314`:** In `DOUBLE_NULL` when one X-point disappears (`far_axis_xpoint` has one `.true.` and one `.false.`), neither `L208-219` nor `L307` (`if (xcase /= DOUBLE_NULL)`) updates `ES%R_bnd, Z_bnd, i_elm_bnd`, leaving `ES%i_elm_bnd` stale/uninitialized for `mod_poiss.f90:242`. At `L421-431` (`is_axis_psi_mininum`), `interp(..., i_elm_out, ...)` is called **before** `if (ifail /= 0)` (OOB crash). At `L606, L654` (`find_xpoint`), checking `include_pt_lw(i_elm, 1, 1)` instead of `ifail == 0` causes an infinite retry loop (`500` iterations) whenever the X-point element straddles `Z_xpoint_limit`.
- **`diffusivities.f90:L442, 532, 628, 724`:** Adapted pedestal profiles (`D_perp(10)=1`/`ZK_perp(10)=1`) check `if (psi_norm < 0.5)` instead of `if (psi_D < 0.5)`. In the reflected SOL ($\psi_N > 1.9 \implies \psi_D < 0$), $d\rho/d\psi$ crosses zero and $D_\perp \propto (d\rho/d\psi)^{-1}$ diverges and turns **negative** (anti-diffusion!), and `L443-444` omit `if (xpoint)`.
- *(Minor edge cases verified in companion modules: `models/corr_neg_include.f90:37,...` uses `.ge. 0.d0` instead of `.gt. 0.d0` causing `0/0 = NaN` if `T_min_neg = 0`; `models/neo_coef.f90:74` uses global `xcase` instead of dummy `xcase2`; `models/read_num_profiles.f90:136` checks `num_d_perp` instead of `num_d_perp_imp`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_008`).

---

## 3. Fix Proposals

1. In `mod_F_profile.f90`: scale $F^2 - F_0^2$ by `current_FB_fact` consistently inside `L178-185` (both `F_prof` and `dF_dpsi`, removing `L291-300`); compute all 6 $Z$-derivatives **before** overwriting `F_prof`, `dF_dpsi`, `FFprime_prof`, `dFF_dpsi`; change `L478` `.gt.` to `.ge.` and clamp `psi_n`.
2. In `neutral_density.f90:152-156`: remove the leading `prof1 +`, `dprof1_dpsi +`, and `dprof1_dpsi2 +`.
3. In `equil_info.f90`: remove `if (xcase /= DOUBLE_NULL)` at `L307`, guard `if (ifail == 0)` before `L422`, and check `elseif (ifail == 0)` at `L606, L654`.
4. In `diffusivities.f90:442, 532, 628, 724`: check `if (psi_D .lt. 0.5d0)` and guard `xcase` lines with `if (xpoint)`.
