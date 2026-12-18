# CORE-002: Sauter Bootstrap Current Violates $\nabla\cdot\mathbf{j}_\parallel = 0$ ($+40\text{–}117\%$ LFS Bias), Destroys Counter-Current Bootstrap (`abs(Jb)`), and Corrupts Pedestal $q(\psi_N)$ / $\epsilon$ Splines

| Field | Value |
|---|---|
| **Bug ID** | `CORE-002` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Severe — T1** *(re-graded from T0 on 2026-12-18)*. Opt-in physics (`bootstrap = .false.` by default). In 1D axisymmetric conventional-aspect-ratio Ohm's law, Bug 1 cancels over each flux surface: $\oint (J_b/R)\,dA$ and $\langle \mathbf{j}_{\text{bs}}\cdot\mathbf{B}\rangle$ are reproduced to $O(B_p^2/B^2)$ because $\langle B\rangle_\psi = F_0\langle 1/R\rangle_\psi[1 + O(B_p^2/B^2)]$ cancels against $\oint R^{-1}\,d\ell/B_p$ (the $+11.7\text{–}59.4\%$ unweighted average in §2 does not enter the 1D toroidal current integral). However, **Bug 1 remains an $O(1)$ physical error in two key regimes**: (i) **3D high-$n$ outboard-localized peeling–ballooning / ELM / EHO modes** (the primary production reason `bootstrap = .true.` is enabled), whose eigenfunctions localize on the bad-curvature LFS midplane ($\theta \approx 0, R \approx R_{\text{LFS}}$) and do not sample the HFS, leaving the local perturbed bootstrap drive $\eta\tilde{J}_b$ $+37\text{–}41\%$ over-driven where the mode lives; and (ii) **spherical tokamaks** (MAST-U/NSTX/STEP, $B_p \sim B_\phi$), where $O(B_p^2/B^2) \sim 15\text{–}30\%$ breaks even the 1D $n = 0$ cancellation. Compounding this, **Bug 3** (`abs(Jb)` silently flips the sign of counter-current bootstrap wherever the Sauter bracket reverses, e.g. inverted density gradients around pellets or SPI fragments) and **Bug 4** (the $q$ spline fitted across $q = 0$ SOL knots is off by $-13$ to $+66\%$ at $\psi_N \gtrsim 0.97$, i.e. $-5$ to $-15\%$ in $J_b$ via $\nu_*$) reinforce the `T1` grade; Bugs 2 and 5–7 are T3–T4. |
| **Category** | Shared Neoclassical Bootstrap Current (`models/mod_bootstrap_functions.f90`) |
| **Affected File(s)** | [models/mod_bootstrap_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L141), [L157-L158](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L157-L158), [L184-L195](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L184-L195), [L418-L434](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L418-L434), [L689-L695](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L689-L695), [L734](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L734), [L926-L935](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L926-L935), [L1105-L1108](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L1105-L1108); [diagnostics/determine_q_profile.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/determine_q_profile.f90#L46) |
| **Affected Models** | **All tokamak MHD models** with `bootstrap = .true.` (`model303`, `307`, `333`, `401`, `500`–`502`, `600`, `710`–`712`, `750`) + `jorek2vtk` / `new_diag` |
| **Trigger Conditions** | **Opt-in** `bootstrap = .true.` (defaults `.false.`, `preset_parameters.f90:201`). Note MHD models evolve `Jb - Jb_0` ($t=0$ equilibrium unaffected; every bootstrap perturbation & direct `Jb` diagnostic carries the full bias) |
| **Git Provenance** | [`30e08f1aab`](https://github.com/iterorganization/JOREK/commit/30e08f1aabcbefefe23a2554997b4ac8273003f9) (2015-03-16 — original `abs(Jb)`); [`a2af348643`](https://github.com/iterorganization/JOREK/commit/a2af34864344469e05466ad1b8c6308961a4827a) (2024-02-15 — `sign(1.d0, psi_bnd-psi_axis)`) |

---

## 1. Detailed Bug Description

In [models/mod_bootstrap_functions.f90:L184-L195](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_bootstrap_functions.f90#L184-L195), Sauter's flux-surface-averaged $\langle \mathbf{j}_{\text{bs}}\cdot\mathbf{B}\rangle$ is converted to JOREK's toroidal current source $j_{\text{bs}} = -R\mu_0 j_{\text{bs},\phi,\text{SI}}$ as:

```fortran
! models/mod_bootstrap_functions.f90:184-195 (BUGGY!)
Jb = - II * Pe * ( L31*dP_dpsi/Pe + L32*dTe_dpsi/Te + L34*alpha*(1-Rpe)/Rpe*dTi_dpsi/Ti )
Jb = - R * Jb * MU_ZERO / B_average         ! BUG 1: divides by <B> and multiplies by R instead of F0/<B^2>!
B_tot = sqrt( (F0/R)**2 + (grad_psi/R)**2 )
B_phi = sqrt( (F0/R)**2 )                   ! BUG 2: discards sign(F0)!
Jb = Jb * B_phi / B_tot                     ! BUG 1 cont.: injects R/R_axis poloidal asymmetry (div j_par /= 0)!
Jb = abs(Jb) * sign(1.d0,psi_bnd-psi_axis)  ! BUG 3: forces reversed-gradient bootstrap to stay co-current!
```

Compounding this, `bootstrap_get_q_and_ft_splines` and `bootstrap_spline3_eval_all` introduce **four further severe errors**:
- **Bug 4 (`L926-L935` + `determine_q_profile.f90:46, 75`):** `determine_q_profile` leaves `q_knots(1) = 0` and (when `n_open > 0`) SOL knots `q_knots(n_flux+1:n_spline) = 0`, then `L926-L933` shifts `q_knots(1:2) = 0` and fits a global natural cubic spline across both the $0$ core knots and the discontinuous cliff from $q(\psi_N=1)\sim 5\text{–}20$ to `0` in the SOL!
- **Bug 5 (`L1105-L1108`):** `bootstrap_spline3_eval_all` uses 0-based loop `do i = n-1, 1, -1` on 1-based `psi_knots(1:30)`, skipping the final interval `[29, 30]` (lies in the pedestal for limiter/non-flux-aligned grids or `n_open = 0`; in the SOL beyond `bootstrap_psin_cutoff = 0.9995` for standard X-point grids with `n_open > 0`).
- **Bug 6 (`L141, 157-158`):** Uses global edge $\epsilon = a / R_{\text{axis}}$ instead of local $\epsilon(\psi_N) = r(\psi_N)/R_{\text{axis}}$ in Sauter $\nu_{*e}, \nu_{*i} \propto \epsilon^{-3/2}$ (discarding `rad(i)` already returned by `determine_q_profile` at `L734`; small $\sim 4\%$ at the pedestal, large in the core).
- **Bug 7 (`L689-L695`, `L638-L653`, and identically `L418-L434, L470-L476` in `bootstrap_get_averaged_j_spline`):** In symmetric double-null (`n_grids(3) = 0`), leaves tail `flux_list%psi_values` uninitialized; also mutates global `grid_xpoint_data` variables in-place on every step.

---

## 2. Mathematical Derivation & Proof

### 2.1 Exact Divergence-Free Parallel Bootstrap Current in JOREK (COCOS 8)
A divergence-free parallel current $\mathbf{j}_{\text{bs}} = \lambda(\psi)\mathbf{B}$ ($\nabla\cdot\mathbf{j}_{\text{bs}} = \mathbf{B}\cdot\nabla\lambda = 0$) has flux function $\lambda(\psi) = \langle\mathbf{j}_{\text{bs}}\cdot\mathbf{B}\rangle / \langle B^2\rangle$. In JOREK COCOS-8 ($\sigma_{Bp} = -1$, Sauter & Medvedev 2013 Eq. 24), $\langle\mathbf{j}_{\text{bs}}\cdot\mathbf{B}\rangle = +F_0\, p_e \left[\mathcal{L}_{31}\frac{p'}{p_e} + \mathcal{L}_{32}\frac{T_e'}{T_e} + \mathcal{L}_{34}\alpha\frac{1-R_{pe}}{R_{pe}}\frac{T_i'}{T_i}\right]$. Projecting onto $\hat{\mathbf{e}}_\phi$ ($B_\phi = F_0 / R$) and converting to JOREK's toroidal current $j = -R\mu_0 j_{\phi,\text{SI}}$:
$$j_{\text{bs,JOREK}}^{\text{exact}} = -R\mu_0\left(\frac{\langle\mathbf{j}_{\text{bs}}\cdot\mathbf{B}\rangle}{\langle B^2\rangle}\frac{F_0}{R}\right) = -\mu_0 \frac{F_0^2}{\langle B^2\rangle}\,p_e\left[\mathcal{L}_{31}\frac{dp/d\psi}{p_e} + \mathcal{L}_{32}\frac{dT_e/d\psi}{T_e} + \mathcal{L}_{34}\alpha\frac{1-R_{pe}}{R_{pe}}\frac{dT_i/d\psi}{T_i}\right].$$

Notice that **$R$ cancels identically** ($j_{\text{bs,JOREK}}$ is a pure flux function $\propto R^0$, matching $FF'$ in $j = FF' - R^2 p'$) and $F_0^2 > 0$ automatically produces the exact sign for **all** $(I_p, B_\phi)$ orientations **and** naturally reverses sign on inverted pressure/temperature gradients!

### 2.2 Quantitative Error of Implemented Lines 189–195
The code computes $|j_{\text{bs}}^{\text{code}}| / |j_{\text{bs}}^{\text{exact}}| = \frac{\langle B^2\rangle}{\langle B\rangle B_{\text{tot}}(R, Z)}$. For a circular large-aspect-ratio torus ($B \approx B_0 R_0 / R$, $R = R_0(1 + \epsilon\cos\theta)$, $\langle R^{-2}\rangle = R_0^{-2}(1-\epsilon^2)^{-1/2}$, $\langle R^{-1}\rangle = R_0^{-1}$, wait: flux-surface average weighting $d\theta / B_{\text{pol}} \propto R\,d\theta$, so $\langle B^2\rangle = B_0^2 / \sqrt{1-\epsilon^2}$ and $\langle B\rangle = B_0$!):
$$\frac{|j_{\text{bs}}^{\text{code}}(\theta)|}{|j_{\text{bs}}^{\text{exact}}|} = \frac{1 + \epsilon\cos\theta}{\sqrt{1 - \epsilon^2}}, \qquad \left\langle\frac{|j_{\text{bs}}^{\text{code}}|}{|j_{\text{bs}}^{\text{exact}}|}\right\rangle = \frac{1 + \epsilon^2/2}{\sqrt{1-\epsilon^2}} > 1!!$$
- **ITER / JET ($\epsilon = 0.33$):** **$+40.9\%$** at LFS ($\theta = 0$), **$-29.0\%$** at HFS ($\theta = \pi$), **$+11.7\%$** flux-surface average (exact with $B_{\text{pol}} \neq 0$: $+39.5\%$ LFS / $-28.7\%$ HFS / $+11.2\%$ avg).
- **Spherical tokamaks MAST / NSTX ($\epsilon = 0.65$):** **$+117.1\%$** at LFS, **$-53.9\%$** at HFS, **$+59.4\%$** flux-surface average!

### 2.3 Spline & $\epsilon$ Quantitative Errors
- Fitting a natural cubic spline to `q_knots = [0, 0, q_3, ..., q_sep=5.0, 0, 0]` produces **$+35\text{–}43\%$ overshoot** in pedestal $q$ ($\psi_N \in [0.95, 0.97]$) and $-100\%$ collapse at the axis.
- Using edge $\epsilon = a/R_{\text{axis}}$ underestimates $\nu_* \propto \epsilon^{-3/2}$ by $(a/r)^{3/2}$: **$1.68\times$** at $\psi_N = 0.5$, **$2.83\times$** at $\psi_N = 0.25$, **$5.62\times$** at $\psi_N = 0.1$.

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_core_002`).

---

## 4. Impact Analysis

- **Affected studies (`2015–2026`):** Every JOREK pedestal, ELM, peeling-ballooning, neoclassical tearing mode (NTM), and current-drive simulation using `bootstrap = .true.` over the last decade!
- Excess $+40\text{–}117\%$ bootstrap current density specifically on the **outboard bad-curvature midplane** directly biases peeling-ballooning stability boundaries and ELM crash dynamics (via `Jb - Jb_0` perturbations during inter-ELM buildup, ELM crashes, and NTM island flattening), while `abs(Jb)` breaks bootstrap suppression inside magnetic islands, ELM filaments, and hollow-density / pellet perturbations.

---

## 5. Fix Proposal

1. Accumulate `B2_knots(i)` ($\langle B^2\rangle$ using `B_tot**2 / B_pol`) in `bootstrap_get_q_and_ft_splines` instead of `B_knots` ($\langle B\rangle$).
2. Replace `L184-L195` with the exact COCOS-8 divergence-free formula:
```diff
--- a/models/mod_bootstrap_functions.f90
+++ b/models/mod_bootstrap_functions.f90
@@ -181,15 +181,6 @@
-  Jb = - II * Pe * ( L31*dP_dpsi/Pe + L32*dTe_dpsi/Te + L34*alpha*(1-Rpe)/Rpe*dTi_dpsi/Ti )
-  Jb = - R * Jb * MU_ZERO / B_average
-  B_tot =  sqrt( (F0/R)**2 + (grad_psi/R)**2 )
-  B_phi =  sqrt( (F0/R)**2 )
-  Jb = Jb * B_phi / B_tot
-  Jb = abs(Jb) * sign(1.d0,psi_bnd-psi_axis) ! Jb source consistent with the direction of IP
+  ! Exact COCOS-8 (sigma_Bp = -1) divergence-free parallel bootstrap current in JOREK units:
+  Jb = - MU_ZERO * (II**2 / B2_average) * Pe * ( L31*dP_dpsi/Pe + L32*dTe_dpsi/Te &
+       + L34*alpha*(1.d0 - Rpe)/Rpe*dTi_dpsi/Ti )
```
3. Build $q, f_t, \langle B^2\rangle, r(\psi_N)$ splines strictly on **closed flux surfaces** $\psi_N \in (0, \texttt{bootstrap\_psin\_cutoff}]$ with local `n_flux_loc` (no `q=0` axis or SOL cliff; also fix `bootstrap_get_averaged_j_spline` `L418-434`), use local `eps = max(r_local/R_axis, 1.d-3)` computed from `(R_max - R_min)/2` or `dl`-weighted radius around `(R_axis, Z_axis)`, and fix `bootstrap_spline3_eval_all` with **`do i = n_spline - 1, 2, -1`** (so out-of-range $\psi_N < \psi_1$ falls through safely to `i = 1`, never OOB `i = 0`!).
