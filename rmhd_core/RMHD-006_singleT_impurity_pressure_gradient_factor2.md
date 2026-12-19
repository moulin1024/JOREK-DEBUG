# RMHD-006: Single-Temperature Impurity Pressure Gradient (`P0_x/y/s/t/p`, `Pe0_x/y/s/t/p`) Off by $2\times$ on $dZ_{\text{imp}}/dT$ (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-006` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0** *(promoted from T1 on 2026-12-18 under the 1T+2T flagship-workflow rule)*. Silent, leading-order $O(1)$ force-balance corruption in 1T `model600` impurity disruption-mitigation runs (`with_TiTe = .false., with_impurities = .true.`): `alpha_e_bis` multiplies $d\alpha_e/dT_0$ by `Te0 = T0/2` instead of `T0`, halving the ionization-gradient $dZ_{\text{imp}}/dT$ contribution to $\nabla P$ (about $-33\%$ at $s_Z = 2$) across both perpendicular (`var_u`) and parallel (`var_vpar`) momentum equations. |
| **Category** | Reduced-MHD Core PDE RHS (`var_u`, `var_vpar`, `var_psi`) via `construct_pressure()` |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5360-L5363), [L5403](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5403), [L5434-L5443](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5434-L5443), [L5662-L5692](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5662-L5692) |
| **Affected Models** | `model600` 1T impurity mode ONLY (`model501` is unaffected; `model750` is **not affected** — `alpha_e_bis` is never read in `models/model750/` and `model750` has a separate `dTe0_corr_dT` bug tracked in [FMHD-003](../full_mhd/FMHD-003_model750_dTe0_corr_dT_zero_ne_jorek_and_frad_bg.md)) |
| **Trigger Conditions** | `with_TiTe = .false.` and `with_impurities = .true.`. Exercised by the `SPI_600` regression test (`with_vpar=.true. with_impurities=.true. with_TiTe=.false. with_neutrals=.false.`), whose reference data therefore include the error. |
| **Git Provenance** | [`a80db6d7d2`](https://github.com/iterorganization/JOREK/commit/a80db6d7d2dc731ba0c7e45d854d4c0618d3b402) (2022-03-17, *"Simplified and corrected the calculation of the impurity charge state terms"*) on `feature/model600-with-impurities`. Before it, `dZ_imp_dT` was a derivative with respect to $T_e$ in both modes (`dTe0_corr_dT`), so multiplying by `Te0` was right; this commit made the 1T derivative one with respect to $T_0$ (factor $1/2$ in `dTe_corr_eV_dT`) without updating `alpha_e_bis`. On `develop` since 2023-01-26 ([`cf39b4a7c`](https://github.com/iterorganization/JOREK/commit/cf39b4a7c2a899ec5f3bf912ed6b479eacb332e4) fast-forward). |

---

## 1. Detailed Bug Description

When unifying 1T (`model501`) and 2T (`model502`) into `model600`, `construct_pressure()` ([L5641-L5693](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5641-L5693)) always builds total pressure and its spatial derivatives as `P0 = Pi0 + Pe0`, `P0_x = Pi0_x + Pe0_x`, etc., using `alpha_e_bis` inside `Pe0_x/y/s/t/p`:

```fortran
! construct_imp_charge_states() (L5360-5363, L5403, L5433-5443):
if (with_TiTe) then
  dTe_corr_eV_dT = dTe0_corr_dT / (EL_CHG*MU_ZERO*central_density*1.d20)
else
  dTe_corr_eV_dT = dT0_corr_dT / (2.d0*EL_CHG*MU_ZERO*central_density*1.d20)  ! d(Te_eV)/d(T0) !!
endif
...
dZ_imp_dT     = dZ_imp_dT * dTe_corr_eV_dT * EL_CHG / K_BOLTZ                 ! In 1T: d(Z_imp)/d(T0) = 0.5 * dZ/dTe !!
...
alpha_e       = m_i_over_m_imp*Z_imp - 1.
dalpha_e_dT   = m_i_over_m_imp*dZ_imp_dT                                      ! In 1T: d(alpha_e)/d(T0) !!
alpha_e_bis   = alpha_e + dalpha_e_dT * Te0                                   ! BUG in 1T: multiplies by Te0 = T0/2 !!

! construct_pressure() (L5662-5667):
Pe0   = (r0 + rimp0*alpha_e) * Te0
Pe0_x = (r0_x + rimp0_x*alpha_e) * Te0 + (r0 + rimp0*alpha_e_bis) * Te0_x     ! Uses buggy alpha_e_bis!
...
P0_x  = Pi0_x + Pe0_x                                                         ! Corrupted total pressure gradient!
```

---

## 2. Mathematical Derivation & Proof

In single-temperature mode (`with_TiTe = .false.`), $T_i = T_e = T_0 / 2$ and:
$$P_e = (\rho + \rho_{\text{imp}} \alpha_e(T_0)) \frac{T_0}{2}, \qquad P_i = (\rho + \rho_{\text{imp}} \alpha_i) \frac{T_0}{2}, \qquad P_0 = P_i + P_e = (\rho + \rho_{\text{imp}} \alpha_{\text{imp}}(T_0)) T_0,$$
where $\alpha_{\text{imp}} = \frac{1}{2}(\alpha_i + \alpha_e) = \frac{1}{2}\frac{m_i}{m_{\text{imp}}}(Z_{\text{imp}} + 1) - 1$.

Differentiating $P_e$ exactly by the chain rule with respect to any coordinate $\xi \in \{R, Z, s, t, \phi\}$ (remembering that `dalpha_e_dT` $= \frac{d\alpha_e}{dT_0}$ and $T_{e,\xi} = \frac{1}{2} T_{0,\xi}$):
$$\frac{\partial P_e}{\partial \xi} = (\rho_\xi + \rho_{\text{imp},\xi}\alpha_e) T_e + \rho_{\text{imp}} \frac{d\alpha_e}{dT_0} T_{0,\xi} T_e + (\rho + \rho_{\text{imp}}\alpha_e) T_{e,\xi}$$
$$= (\rho_\xi + \rho_{\text{imp},\xi}\alpha_e) T_e + \left[ \rho + \rho_{\text{imp}}\left(\alpha_e + \frac{d\alpha_e}{dT_0}\cdot \mathbf{2 T_e}\right) \right] T_{e,\xi}$$
$$= (\rho_\xi + \rho_{\text{imp},\xi}\alpha_e) T_e + \left[ \rho + \rho_{\text{imp}}\left(\alpha_e + \frac{d\alpha_e}{dT_0}\cdot \mathbf{T_0}\right) \right] T_{e,\xi}!!$$

Compare with what `construct_pressure()` actually computes when [L5436](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5436) sets `alpha_e_bis = alpha_e + dalpha_e_dT * Te0`:
$$\left(\frac{\partial P_e}{\partial \xi}\right)_{\text{buggy}} = (\rho_\xi + \rho_{\text{imp},\xi}\alpha_e) T_e + \left[ \rho + \rho_{\text{imp}}\left(\alpha_e + \mathbf{\frac{1}{2}}\frac{d\alpha_e}{dT_0} T_0\right) \right] T_{e,\xi}.$$

Adding `Pi0_x` gives total pressure gradient:
$$\left(\frac{\partial P_0}{\partial \xi}\right)_{\text{buggy}} = (\rho_\xi + \rho_{\text{imp},\xi}\alpha_{\text{imp}}) T_0 + \left[ \rho + \rho_{\text{imp}}\left(\alpha_{\text{imp}} + \mathbf{\frac{1}{2}}\frac{d\alpha_{\text{imp}}}{dT_0} T_0\right) \right] T_{0,\xi}$$
whereas the **exact** derivative $\nabla P_0$ has coefficient $\alpha_{\text{imp,bis}} = \alpha_{\text{imp}} + \mathbf{1.0}\frac{d\alpha_{\text{imp}}}{dT_0} T_0$!

### Magnitude Across an Argon / Neon Ionization Front
In a radiating Ne/Ar front ($T_e \sim 5\text{–}30\,\text{eV}$), the logarithmic slope $s_Z = \frac{d\ln Z_{\text{imp}}}{d\ln T_e} = \frac{T_0}{Z_{\text{imp}}}\frac{dZ_{\text{imp}}}{dT_0}$ is typically $s_Z \approx 1\text{–}3$.
For an impurity-dominated plasmoid ($\rho_{\text{imp}} \approx \rho$), the exact temperature-gradient coefficient of $\nabla P_0$ is proportional to $(1 + s_Z) Z_{\text{imp}} + 1$, whereas the buggy code produces $(1 + \frac{1}{2} s_Z) Z_{\text{imp}} + 1$:
- For $s_Z = 2$ (typical ionization front): $\frac{\nabla P_{\text{buggy}}}{\nabla P_{\text{true}}} \approx \frac{1 + 1}{1 + 2} = \frac{2}{3}$ (**$-33\%$ error** in $\nabla P$!).
- For $s_Z = 3$: **$-37.5\%$ error**!
- These figures hold where impurity electrons dominate. In general the missing part of the $T_{0,\xi}$ coefficient is $\tfrac{1}{4}\rho_{\text{imp}}\frac{m_i}{m_{\text{imp}}}Z_{\text{imp}}s_Z$, so the relative error is about $\tfrac{1}{4}s_Z$ times the ratio of impurity to main-ion electrons: about $2.5\%$ at $s_Z = 2$ when impurities supply $5\%$ of the electrons.
- Moreover, $\nabla \times (\text{buggy }\mathbf{P}_{\text{grad}}) \neq \mathbf{0}$ whenever $\nabla\rho_{\text{imp}} \times \nabla T_0 \neq \mathbf{0}$: the momentum equation sees a **non-conservative pressure force**!

### Affected RHS Terms
`P0_s, P0_t, P0_p, Pe0_s, Pe0_t, Pe0_p` enter directly into:
1. Perpendicular momentum pressure drive (`var_u`, [L1578](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1578)): `+ BigR**2 * (v_s * p0_t - v_t * p0_s)`
2. Parallel acoustic pressure drive (`var_vpar`, [L1702-L1703](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1702-L1703)): `- v * F0/BigR * P0_p - v * (P0_s * ps0_t - P0_t * ps0_s)`
3. Hall / electron diamagnetic induction (`var_psi`, [L1556-L1557](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1556-L1557)): `Pe0_s, Pe0_t, Pe0_p`

*(Note: `var_T` advection [L2004-L2015](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L2004-L2015) uses `alpha_imp_bis = alpha_imp + dalpha_imp_dT * T0` directly — which IS exact — creating a direct thermodynamic inconsistency between the $\nabla P$ used in momentum and the $\nabla P$ used in energy!)*

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_006`).
2. **Finite-Difference Check on `construct_pressure()`:**
   - Evaluate `P0(T0 + eps)` and `P0(T0 - eps)` with `with_TiTe = .false., with_impurities = .true.` at $T_e = 10\,\text{eV}$ (Ar or Ne), `r0 = 1.0`, `rimp0 = 0.5`, `T0_x = 1.0`, `r0_x = rimp0_x = 0.0`.
   - Compare `(P0(T0 + eps) - P0(T0 - eps)) / (2*eps)` against `P0_x`: `P0_x` misses **exactly half** of `rimp0 * dalpha_imp_dT * T0 * T0_x`!

---

## 4. Impact Analysis

- **Affected studies:** All 1T `model600` impurity simulations (Ne/Ar MGI, SPI thermal-quench and plasmoid-drift studies) on `develop` since **January 2023** (2023-01-26), and on the `feature/model600-with-impurities` branch since **March 2022** (`a80db6d7d2`).
- **Physical consequences:**
  - Underestimates the parallel acoustic expansion pressure gradient $-\mathbf{B}\cdot\nabla P$ of ablated Ne/Ar SPI plasmoids by up to 30%–40% right in the ionization layer, slowing parallel homogenization and modifying plasmoid $\nabla B$ drift / ballooning forces (`var_u`).
  - Breaks exact energy exchange between $p \nabla\cdot\mathbf{v}$ work in `var_T` (which uses exact `alpha_imp_bis`) and $-\mathbf{v}\cdot\nabla p$ work in `var_u`/`var_vpar` (which uses buggy `P0_x/y/p`).

---

## 5. Fix Proposal

In `construct_imp_charge_states()` ([models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L5433-L5443)), `dalpha_e_dT` is $\frac{d\alpha_e}{dT_e}$ when `with_TiTe = .true.` and $\frac{d\alpha_e}{dT_0}$ when `with_TiTe = .false.`. Using `T_or_Te` (`Te0` in 2T, `T0` in 1T) — or equivalently setting `alpha_e_bis = alpha_e + dalpha_e_dT * T0` in the `else` branch — makes `Pe0_x/y/s/t/p` and `P0_x/y/s/t/p` exact in **both** 1T and 2T! (And similarly for the second-derivative terms in `Pe0_ss/tt/st/xx/yy/xy` using `T_or_Te` and fixing `d2Z_imp_dT2`, see `RMHD-TIER3`.)

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -5433,8 +5433,13 @@ subroutine construct_imp_charge_states()
   alpha_e       = m_i_over_m_imp*Z_imp - 1.
   dalpha_e_dT   = m_i_over_m_imp*dZ_imp_dT
   d2alpha_e_dT2 = m_i_over_m_imp*d2Z_imp_dT2
-  alpha_e_bis   = alpha_e + dalpha_e_dT*Te0
-  alpha_e_tri   = 2. * dalpha_e_dT + d2alpha_e_dT2 * Te0
+  if (with_TiTe) then
+    alpha_e_bis = alpha_e + dalpha_e_dT*Te0
+    alpha_e_tri = 2.d0 * dalpha_e_dT + d2alpha_e_dT2 * Te0
+  else
+    alpha_e_bis = alpha_e + dalpha_e_dT*T0
+    alpha_e_tri = 2.d0 * dalpha_e_dT + d2alpha_e_dT2 * T0
+  endif
```

Also check all `amat` blocks in 1T mode that differentiate `P0_s/t/p` w.r.t. `T` (`amat(var_u, var_T)`, `amat(var_vpar, var_T)`, `amat(var_psi, var_T)`) to ensure they use `alpha_imp_bis` / fixed `alpha_e_bis` consistently. *(Do not apply this change to `model750`: `alpha_e_bis` is unused there and `model750`'s `dTe0_corr_dT` bug is handled separately in `FMHD-003`.)*
