# RMHD-016: FFT Toroidal-Derivative Corruption (`model307`/`333`), `model500` Double `xjac*theta*tstep` & Inverted `amat(8,2)`, `Btheta2/BigR` ($R\times$) & Unregularized `1/Btheta2**2`, & `model333` Uninit Pellet `phi`

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-016` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **High — Tier 2 (Wrong 3D FFT Toroidal Coupling, `model500` `LIVE DEFAULT` Broken `amat(7,6)`, $R\times$ Poloidal-Field Metric Error, Axis Singularity, & Broken 3D Pellets)** |
| **Category** | Specialized Reduced-MHD Element Matrices (`models/model{305,306,307,333,500}/`) |
| **Affected File(s)** | [models/model307/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L1550), [L1619](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L1619), [L1739-L1748](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model307/mod_elt_matrix_fft.f90#L1739-L1748); [models/model500/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L1902), [L1948-L1951](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L1948-L1951), [L2035-L2037](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model500/mod_elt_matrix_fft.f90#L2035-L2037); [models/model305/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix.f90#L671), [L1391-L1408](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model305/mod_elt_matrix.f90#L1391-L1408); [models/model306/mod_elt_matrix.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix.f90#L684), [L1422-L1439](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model306/mod_elt_matrix.f90#L1422-L1439); [models/model333/equations.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/equations.f90#L926); [models/model333/equations_numm.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/equations_numm.f90#L285-L318), [L395-L402](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/equations_numm.f90#L395-L402); [models/model333/construct_variables.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model333/construct_variables.f90#L559-L603) |
| **Affected Models** | `model500`, `model307`, `model333`, `model305`, `model306` *(plus `model303:1689` for `1/Btheta2**2`; none in `model600`)* |
| **Trigger Conditions** | **Live Default:** `model500` `amat(7,6)` (`delta_n_convection=0`). **Live Opt-In:** `model307` `use_epc=.true.` or `eta_ohmic>0`; `model500` `delta_n_convection /= 0`; `NEO=.true.`; `model333` `tgnum>0` or `use_pellet=.true.`; `model305/306` `TGNUM(7)>0` *(missing ECCD in `model305/306` FFT is latent for `n_tor < 99`)* |
| **Git Provenance** | [`88f871fd0a`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (`model307`), [`17eb570f61`](https://github.com/iterorganization/JOREK/commit/17eb570f61f8503caaa533a081e0627d6651bb14) (`model500`), [`bba126e631`](https://github.com/iterorganization/JOREK/commit/bba126e631ea9f97e535a57e78aea7b94725df10) (`model305/306`), [`19bb96d705`](https://github.com/iterorganization/JOREK/commit/19bb96d7053d8bc0eee8e4e7ffd0a0265a093466) / [`66646ede9c`](https://github.com/iterorganization/JOREK/commit/66646ede9c93514eb530822531a490aeaa6a4e31) (`model333`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

1. **`model307` FFT Toroidal-Derivative Corruption (`L1746-1748`) & Phantom Ohmic Heating Jacobian (`L1550, 1619`):**
   - In FFT mode (`n_tor >= 2`), `u_p = u` carries no wavenumber $n$ or $\cos\leftrightarrow -\sin$ parity shift until assembled into `ELM_n`. Placing `-v * aux_q0 * F0**2 / BigR * u_p` inside `amat(7,2)` instead of `amat_n(7,2)` evaluates $\partial_\phi \delta u$ as $\delta u$, injecting spurious $n=0$ coupling and wrong $n \ge 1$ coupling in every `use_epc = .true.` run!
   - `rhs_ij(6)` (`L981-1028`) omits Ohmic heating completely, yet `amat(6,3)` and `amat(6,6)` include its full linearization — making LHS and RHS solve different PDEs whenever `eta_ohmic > 0`.
2. **`model500` Double `* xjac * theta * tstep` (`LIVE DEFAULT`, `L1948-1951`) & Inverted `amat(8,2)` Sign (`L2035-2037`):**
   - Every term inside `(1 - delta_n_convection) * (...)` in `amat(7,6)` already multiplies by `* xjac * theta * tstep`, and `L1951` multiplies the closing parenthesis by `* xjac * theta * tstep` a **second time** (wrong dimensions & magnitude!).
   - In `amat(8,2)` (`delta_n_convection /= 0`), both $E\times B$ convection Jacobian terms have `+` instead of `-` (opposite of RHS `L1145-1146` and `amat(8,8)` `L2058-2059`).
3. **`NEO = .true.` Poloidal-Field Metric `Btheta2 / BigR` (`model305:671`, `model306:684`) & Unregularized `1/Btheta2**2` Singularity (`model333:926`, `305:1408`, `306:1439`, `307:1739`, `500:1902`, `303:1689`):**
   - `Btheta2 = (ps0_x**2 + ps0_y**2) / BigR` omits `**2`, inflating $B_\theta^2$ by **$R$** ($3\times$ JET, $6.2\times$ ITER) and shrinking $1/(B_\theta^2 + \epsilon)^2$ by $R^2$ ($9\text{–}38\times$).
   - Differentiating $1/(B_\theta^2 + \epsilon)$ in `amat(7,1)` omits `+ epsil`, diverging as $1/r^4 \to \infty/\text{NaN}$ at the magnetic axis and X-point (`model401:1759` and `model600:2957` already fixed this).
4. **`model333` FFT `equations_numm.f90` (`L285-318, 395-402`) & Uninitialized 3D Pellet `phi` (`construct_variables.f90:559-603`):**
   - `v_p` in `rhs(7)` and `rho_p` in `amat(6,5)`/`amat_k(6,5)` are not split into `rhs_k(7)`/`amat_n(6,5)`/`amat_kn(6,5)` (breaking FFT toroidal derivatives when `tgnum > 0`), and `TG_num6` LHS uses `R**2` instead of RHS's `R**3` (off by $R$).
   - `phi` is never assigned anywhere in `model333`, and `pellet_source2` is gated inside `if (i_plane == 1)` using equilibrium `zn, zT/2` — passing garbage `phi` and copying plane 1 across all toroidal planes!
5. **`model305`/`306` Quadratic-in-`psi` `TG_NUM7` Jacobian (`model305:1391-1397`, `306:1422-1428`):**
   - `amat_71` multiplies `(psi_s*vpar0_t - ...) * (psi_s*v_t - ...)` (quadratic in trial function `psi` instead of product-rule linear!). *(Note: missing ECCD Eq 8/9 in `model305/306` `mod_elt_matrix_fft.f90` is latent for `n_tor < 99` due to `preset_parameters.f90:17`.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_016`).

---

## 3. Fix Proposals

1. In `model307`: move `- v * aux_q0 * F0**2 / BigR * u_p` to `amat_n(7,2)` and add Ohmic heating to `rhs_ij(6)`.
2. In `model500`: remove duplicate `* xjac * theta * tstep` on `L1951` and flip `+` to `-` in `amat(8,2)` `L2036-2037`.
3. Fix `/BigR` $\to$ `/BigR**2` in `model305:671, 306:684` and `Btheta2**2` $\to$ `(Btheta2 + epsil)**2` across all 6 `amat(7,1)` files.
4. In `model333`: split `v_p`/`rho_p` into `rhs_k`/`amat_n`/`amat_kn`, use `R**3` in `TG_num6` LHS, compute `phi = 2*PI*(i_plane-1)/(n_plane*n_period)` outside `if (i_plane == 1)`, and pass local `r0, T0/2`. Fix product-rule `TG_NUM7` in `model305/306`.
