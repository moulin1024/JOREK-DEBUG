# RMHD-013: Shock-Capturing Parallel Impurity Diffusivity Omitted from Toroidal `rhs_ij_k(var_rhoimp)` (`model600`)

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-013` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Medium — Tier 2 (Breaks Field-Alignment & Total-vs-Impurity Mass Consistency)** |
| **Category** | Reduced-MHD Core PDE RHS (`var_rhoimp`, RHS-only omission — Jacobian is already correct) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2203) vs. [L2173](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2173) and [L1690](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1690) (Jacobians `L4580-4581`, `L4636`, `L4652` already include the term) |
| **Affected Models** | `model600` ONLY |
| **Trigger Conditions** | `use_sc = .true.`, `with_impurities = .true.`, `D_par_imp_sc_num /= 0`, `n_tor > 1` (3D) |
| **Git Provenance** | `601553233` (2022-02-16 — omission already present before [`8c5cb44886`](https://github.com/iterorganization/JOREK/commit/8c5cb4488657f54137e62ac148d70067a76f9df7) renamed `D_prof_par_imp` to `D_par_local_imp` in April 2025) |

---

## 1. Detailed Bug Description

In `model600`, parallel anisotropic diffusion $-\nabla\cdot(D_\parallel \hat{\mathbf{b}}\hat{\mathbf{b}}\cdot\nabla\rho_{\text{imp}})$ is split in weak form into a poloidal test-derivative part (`rhs_ij`, using `Bgrad_rho_star`) and a toroidal test-derivative part (`rhs_ij_k`, using `Bgrad_rho_k_star`).

Compare total mass `var_rho` ([L1658, L1690](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L1658-L1690)) with impurity mass `var_rhoimp` ([L2173, L2203](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L2173-L2203)):

```fortran
! var_rho (L1658 & L1690): BOTH poloidal and toroidal include + D_par_imp_sc_num*tau_sc
- ((D_par_local_imp+D_par_imp_sc_num*tau_sc) - D_prof_imp) * BigR / BB2 * Bgrad_rho_star   * Bgrad_rhoimp
- ((D_par_local_imp+D_par_imp_sc_num*tau_sc) - D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * Bgrad_rhoimp

! var_rhoimp (L2173 & L2203): toroidal rhs_ij_k OMITS + D_par_imp_sc_num*tau_sc !!
- ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_star   * (Bgrad_rhoimp)  ! L2173
- (D_par_local_imp-D_prof_imp)                           * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhoimp)  ! L2203 BUG!
```

---

## 2. Mathematical Derivation & Proof

Let $D_{\text{sc}} = \texttt{D\_par\_imp\_sc\_num}\cdot\tau_{\text{sc}}$. The intended symmetric, positive-definite parallel diffusion bilinear form is:
$$a_{\text{sc}}(v, \rho_{\text{imp}}) = -\int \frac{D_{\text{sc}}}{B^2} (\mathbf{B}\cdot\nabla v)(\mathbf{B}\cdot\nabla\rho_{\text{imp}})\,dV = -\int \frac{D_{\text{sc}}}{B^2} \left(\mathbf{B}_{\text{pol}}\cdot\nabla v + \frac{F_0}{R^2}\partial_\phi v\right)(\mathbf{B}\cdot\nabla\rho_{\text{imp}})\,dV.$$

Because `L2203` omits $D_{\text{sc}}$ from the $\frac{F_0}{R^2}\partial_\phi v$ term, `var_rhoimp` actually integrates the **asymmetric, non-self-adjoint** operator:
$$-\int \frac{D_{\text{sc}}}{B^2} (\mathbf{B}_{\text{pol}}\cdot\nabla v)(\mathbf{B}\cdot\nabla\rho_{\text{imp}})\,dV.$$
For $n > 0$ modes:
1. Setting $v = \rho_{\text{imp}}$ no longer guarantees $\le 0$ (dissipative)! In a tokamak where $|B_\phi| \gg |B_{\text{pol}}|$, the omitted toroidal term dominates $(\mathbf{B}\cdot\nabla v)$ for helical modes, so `D_par_imp_sc_num` can even be **anti-diffusive** (destabilizing) on non-field-aligned perturbations!
2. Subtracting `var_rhoimp` from `var_rho` leaves a spurious main-ion mass flux $+\int \frac{D_{\text{sc}}}{B^2}(\frac{F_0}{R^2}\partial_\phi v)(\mathbf{B}\cdot\nabla\rho_{\text{imp}})\,dV$ in $\rho_D = \rho - \rho_{\text{imp}}$, violating Deuterium vs. impurity species separation!

---

## 3. Minimal Reproduction

1. Run `model600` in 3D (`n_tor >= 3`) with `use_sc = .true.`, `with_impurities = .true.`, `D_par_imp_sc_num > 0` on a purely toroidal impurity perturbation $\rho_{\text{imp}}(\phi) = \bar{\rho} + \delta\rho\cos(n\phi)$ (so $\mathbf{B}_{\text{pol}}\cdot\nabla v = 0$ for the $m=0, n>0$ mode, $\partial_\phi v \neq 0$).
2. Compare the shock-capturing diffusion on `var_rho` vs. `var_rhoimp`: `var_rho` damps the perturbation by $D_{\text{sc}}$, while `var_rhoimp` receives **zero** shock-capturing parallel damping — driving $\rho_D = \rho - \rho_{\text{imp}}$ negative!

---

## 4. Impact Analysis

- **Affected studies:** 3D `model600` SPI/MGI impurity simulations using shock-capturing parallel impurity diffusion (`D_par_imp_sc_num > 0`) since **February 2022** (`601553233`).

---

## 5. Fix Proposal

```diff
--- a/models/model600/mod_elt_matrix_fft.f90
+++ b/models/model600/mod_elt_matrix_fft.f90
@@ -2200,7 +2200,7 @@
                rhs_ij_k(var_rhoimp) =  & 
                                 ! The new diffusion scheme for the impurities
-                    - (D_par_local_imp-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhoimp)             * xjac * tstep * factor(var_rhoimp,1)&
+                    - ((D_par_local_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BigR / BB2 * Bgrad_rho_k_star * (Bgrad_rhoimp) * xjac * tstep * factor(var_rhoimp,1)&
                     - D_prof_imp * BigR  * (            v_p * rimp0_p /BigR**2)                             * xjac * tstep * factor(var_rhoimp,2)&
```
No Jacobian edits are needed — `amat_k(var_rhoimp, var_psi/rhoimp)` ([L4580-L4581](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L4580-L4581), [L4636](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L4636)) and `amat_kn(var_rhoimp, var_rhoimp)` ([L4652](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L4652)) already include `+ D_par_imp_sc_num * tau_sc` (so fixing `L2203` also resolves the RHS/Jacobian mismatch!).
