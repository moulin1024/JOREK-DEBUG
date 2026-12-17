# FEM-001: Core FEM Interpolation Sign/Derivative Bugs (`elements/mod_interp.f90`, `basis_at_gaussian.f90`) & Stellarator Open BC Missing `/BigR`

| Field | Value |
|---|---|
| **Bug ID** | `FEM-001` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **High — Tier 1 (§§1.1, 1.3, 1.4 Confirmed Active); Low — Latent (§1.2 No Callers / Unused Outputs)** |
| **Category** | Core FEM Interpolation, ADAS Splinear Gradient, & Stellarator JOREK3D Open BC |
| **Affected File(s)** | [elements/mod_interp.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/mod_interp.f90#L221-L223), [L484-L490](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/mod_interp.f90#L484-L490), [L553-L570](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/mod_interp.f90#L553-L570), [L639-L646](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/mod_interp.f90#L639-L646); [elements/basis_at_gaussian.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/basis_at_gaussian.f90#L78-L82); [models/model183/mod_boundary_matrix_open.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L348-L349), [L469-L470](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L469-L470); [tools/mod_interp_splinear.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_interp_splinear.f90#L180-L183) |
| **Trigger Conditions** | **Active:** Stellarator (`n_coord_tor > 1`) particle tracing via `interp_PRZP_1` (`mod_fields_linear.f90:215`), stellarator open-boundary `model183` (`bc_natural_open = .true.`), and callers of `L2D2interp_grad(..., dim=2)` (`mod_coronal:291`, `mod_openadas:220`). **Latent (§1.2):** `interp_PRZP_2` has no callers; `P_phiphi` is never returned; `HZ_coord_pp` is a static zero-initialized module array unless compiled with init-to-NaN |
| **Git Provenance** | [`15a2469ea`](https://github.com/iterorganization/JOREK/commit/15a2469ea54be3387c2b5281a27e4c143bfae52f) (2021-09-22, `model183` open BC); [`bbcfb5617`](https://github.com/iterorganization/JOREK/commit/bbcfb56176152adc7d2b0732f2d419b54d3d76bb) / [`e3dae8e85`](https://github.com/iterorganization/JOREK/commit/e3dae8e85c1b9e76b409987bdecdcb80b34fc110) (2024-09/10, `mod_interp.f90`) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 `sincosperiod_moivre_ncoord` Negates ALL Coordinate Toroidal Derivatives (`elements/mod_interp.f90:L639-L646`)
```fortran
! elements/mod_interp.f90:639-646 (BUGGY!)
do i=1,n_mode
  phase            = real(n_coord_period*i,8)*-1*phi  ! e^(-i k phi) = cos(k phi) - i sin(k phi)
  H_complex        = exp(cmplx(0.d0,1.d0)*phase)
  HZ_coord(2*i)    = real(H_complex)                  ! = +cos(k phi)
  HZ_coord(2*i+1)  = aimag(H_complex)                 ! = -sin(k phi)
  dHZ_coord(2*i)   = HZ_coord(2*i+1)*(-n_coord_period*i) ! = (-sin)(-k) = +k sin(k phi)  [WRONG SIGN! Should be -k sin]
  dHZ_coord(2*i+1) = HZ_coord(2*i)  *( n_coord_period*i) ! = (+cos)(+k) = +k cos(k phi)  [WRONG SIGN! Should be -k cos]
end do
```
**Proof:** Differentiating $H_{2i} = \cos(k\phi)$ gives $\frac{d}{d\phi}\cos(k\phi) = -k\sin(k\phi) = +k\,H_{2i+1}$ (since $H_{2i+1} = -\sin(k\phi)$). Differentiating $H_{2i+1} = -\sin(k\phi)$ gives $-k\cos(k\phi) = -k\,H_{2i}$. Both signs in `L644–L645` are **exact opposites**, negating `R_phi`, `Z_phi`, `R_sphi`, `Z_sphi`, `R_tphi`, `Z_tphi` in all stellarator `interp_PRZP_1/2` calls! (Compare the correct signs in [elements/basis_at_gaussian.f90:L94-L99](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/basis_at_gaussian.f90#L94-L99).)

### 1.2 *(Latent / Low Severity)* `interp_PRZP_2` `R_tphi`/`Z_tphi`, `ddHZ`/`ddHZ_coord`, & `HZ_coord_pp(1,k)`
All three defects below are real code errors, **but currently latent** (nothing in-tree consumes their wrong outputs):
- **[mod_interp.f90:L554, L570](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/mod_interp.f90#L554-L570):** `R_tphi` and `Z_tphi` use `H_s` instead of `H_t`, **but `interp_PRZP_2` has no callers in the repository**.
- **[mod_interp.f90:L221-L223, L484-L490](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/mod_interp.f90#L221-L223):** `ddHZ` and `ddHZ_coord` omit the minus sign, **but `P_phiphi` is never returned by any particle wrapper** (`mod_fields_linear` and `hermite_birkhoff` keep it local).
- **[basis_at_gaussian.f90:L78-L82](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/elements/basis_at_gaussian.f90#L78-L82):** `HZ_coord_pp(1, k) = 0.d0` is never assigned explicitly; because it is a static module array (`L41`), it is zero in practice and poses a NaN risk only under init-to-NaN debug builds.

### 1.3 Stellarator `model183` Open-Boundary `zj` Missing `/BigR` ([models/model183/mod_boundary_matrix_open.f90:L348-L349](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_boundary_matrix_open.f90#L348-L349))
Look at `L348-L349` (computing $(\mathbf{B}_v\cdot\nabla)(\mathbf{B}_v\cdot\nabla\Psi_0)$ where $B_{v,\phi} = \frac{1}{R}\partial_\phi \chi = \texttt{chi(0,0,1)}/R$):
```fortran
+ chi(0,0,1)*(chi(1,0,1)*Psi0_x + chi(1,0,0)*Psi0_xphi + chi(0,1,1)*Psi0_y + chi(0,1,0)*Psi0_yphi &
+ (chi(0,0,2)*Psi0_phi + chi(0,0,1)*Psi0_phiphi)/BigR**2)/BigR   ! BUG: should be /BigR**2 !!
```
**Proof:** The toroidal component of $\mathbf{B}_v\cdot\nabla f$ is $\frac{1}{R^2}\chi_\phi f_\phi$. Applying it to $f = \mathbf{B}_v\cdot\nabla\Psi_0$ produces $\frac{\chi_\phi}{R^2}\partial_\phi(\mathbf{B}_v\cdot\nabla\Psi_0)$, which has an outer factor **`/ BigR**2`**, NOT `/ BigR`! Because line `349` divides by `BigR` instead of `BigR**2`, the dominant toroidal second derivative is **$R\times$ too large** ($\sim 5.5\times$ in W7-X!), failing to cancel `Bv2 * Psi0_phiphi / BigR**2` inside `div_Bv2_pgrad_Psi0` (`L350`)!

### 1.4 `L2D2interp_grad(..., dim=2)` Wrong Vertex Index ([tools/mod_interp_splinear.f90:L180-L183](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/tools/mod_interp_splinear.f90#L180-L183))
```fortran
! tools/mod_interp_splinear.f90:180-183 (BUGGY on L182!)
elseif (dim .eq. 2) then
  fx1 = (f(ix1,iy1,:) - f(ix1,iy2,:))/(ty(iy1) - ty(iy2)) * (y - ty(iy1)) + f(ix1,iy1,:)
  fx2 = (f(ix2,iy1,:) - f(ix2,iy2,:))/(ty(iy1) - ty(iy2)) * (y - ty(iy1)) + f(ix1,iy2,:)  ! BUG: f(ix1,iy2,:) instead of f(ix2,iy1,:)
  fout = (fx1 - fx2) / (tx(ix1) - tx(ix2))
```
**Proof:** For any function $f(x, y) = g(x)$ independent of $y$: `fx1 = g(ix1)`, `fx2 = 0 + g(ix1) = g(ix1)`, so `fout = (fx1 - fx2)/(tx1 - tx2) == 0` identically (returns 0 instead of $g'(x)$)! Corrupts coronal (`mod_coronal.f90:291`) and OpenADAS (`mod_openadas.f90:220`) density-gradient lookups.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fem_001`).

---

## 3. Impact Analysis

- **Stellarator JOREK3D studies (`2022–2026`):** Open-boundary divertor simulations in `model183` (`bc_natural_open = .true.`) suffer an $R\times$ error in the natural `zj` BC; post-Oct-2024 stellarator particle tracing via `interp_PRZP_1` gets inverted `R_phi, Z_phi`. (§1.2 defects are latent today.)
- **ADAS / Coronal density gradients:** `L2D2interp_grad(..., dim=2)` returns a *wrong but plausible* derivative for $\partial/\partial(\log_{10} n_e)$ (e.g., $2.867$ vs. exact $2.700$ on $f = 2R + 3Z + 0.5RZ$, and $0$ on pure $g(x)$ independent of $y$; used in `mod_coronal:291` and `mod_openadas:220`).

---

## 4. Fix Proposals

```diff
--- a/elements/mod_interp.f90
+++ b/elements/mod_interp.f90
@@ -220,7 +220,7 @@
-    ddHZ(i) = HZ(i)*(n_period*(i/2))**2
+    ddHZ(i) = -HZ(i)*(n_period*(i/2))**2
@@ -484,7 +484,7 @@
-    ddHZ_coord(i) = HZ_coord(i)*(n_coord_period*(i/2))**2
+    ddHZ_coord(i) = -HZ_coord(i)*(n_coord_period*(i/2))**2
@@ -551,7 +551,7 @@
     R_sphi = R_sphi + vp*H_s(kf,kv)
-    R_tphi = R_tphi + vp*H_s(kf,kv)
+    R_tphi = R_tphi + vp*H_t(kf,kv)
@@ -567,7 +567,7 @@
     Z_sphi = Z_sphi + vp*H_s(kf,kv)
-    Z_tphi = Z_tphi + vp*H_s(kf,kv)
+    Z_tphi = Z_tphi + vp*H_t(kf,kv)
@@ -641,8 +641,8 @@
     HZ_coord(2*i)    = real(H_complex)
     HZ_coord(2*i+1)  = aimag(H_complex)
-    dHZ_coord(2*i)   = HZ_coord(2*i+1)*(-n_coord_period*i)
-    dHZ_coord(2*i+1) = HZ_coord(2*i)  *( n_coord_period*i)
+    dHZ_coord(2*i)   = HZ_coord(2*i+1)*( n_coord_period*i)
+    dHZ_coord(2*i+1) = HZ_coord(2*i)  *(-n_coord_period*i)

--- a/elements/basis_at_gaussian.f90
+++ b/elements/basis_at_gaussian.f90
@@ -80,6 +80,7 @@
     HZ_coord(1,k)    = 1.d0
     HZ_coord_p(1,k)  = 0.d0
+    HZ_coord_pp(1,k) = 0.d0

--- a/models/model183/mod_boundary_matrix_open.f90
+++ b/models/model183/mod_boundary_matrix_open.f90
@@ -346,4 +346,4 @@
                                 + chi(0,0,1)*(chi(1,0,1)*Psi0_x + chi(1,0,0)*Psi0_xphi + chi(0,1,1)*Psi0_y + chi(0,1,0)*Psi0_yphi &
-                                + (chi(0,0,2)*Psi0_phi + chi(0,0,1)*Psi0_phiphi)/BigR**2)/BigR
+                                + (chi(0,0,2)*Psi0_phi + chi(0,0,1)*Psi0_phiphi)/BigR**2)/BigR**2

--- a/tools/mod_interp_splinear.f90
+++ b/tools/mod_interp_splinear.f90
@@ -180,3 +180,3 @@
 elseif (dim .eq. 2) then
   fx1 = (f(ix1,iy1,:) - f(ix1,iy2,:))/(ty(iy1) - ty(iy2)) * (y - ty(iy1)) + f(ix1,iy1,:)
-  fx2 = (f(ix2,iy1,:) - f(ix2,iy2,:))/(ty(iy1) - ty(iy2)) * (y - ty(iy1)) + f(ix1,iy2,:)
+  fx2 = (f(ix2,iy1,:) - f(ix2,iy2,:))/(ty(iy1) - ty(iy2)) * (y - ty(iy1)) + f(ix2,iy1,:)
```
(Also apply the same `/BigR**2` fix in the matching Jacobian line of `model183/mod_boundary_matrix_open.f90:L469-L470`!)
