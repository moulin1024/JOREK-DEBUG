# NUM-004: 2D Taylor Cross-Term Factor of 2 Error & $\mathcal{O}(1/h)$-Diverging Boundary `psi_RZ` in `mod_eqdsk_tools`

| Field | Value |
|---|---|
| **Bug ID** | `NUM-004` |
| **Status** | **Branched — Fix Ready** (`origin/bugfix/eqdsk-taylor-interpolation`, [`b68551c0a`](https://github.com/moulin1024/JOREK/commit/b68551c0a35f88bec0017e77c194ad41550bef3d)); still open in `upstream/develop` (`963d5790a`) |
| **Severity** | **Medium — T3 (Opt-In GEQDSK Path: $\mathcal{O}(h^2)$ Interior Error & $\mathcal{O}(h)$ Boundary Error in $\psi$)** |
| **Category** | Equilibrium Grid / GEQDSK Interpolation (`grids/grid_utils/mod_eqdsk_tools.f90`) |
| **Affected File(s)** | [grids/grid_utils/mod_eqdsk_tools.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_eqdsk_tools.f90#L518-L533), [L623-L656](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_eqdsk_tools.f90#L623-L656) |
| **Affected Models** | **Opt-in only:** GEQDSK grid generation with `RZ_grid_inside_wall = .true.` (defaults `.false.`, [preset_parameters.f90:L696](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/preset_parameters.f90#L696); callers `grid_inside_wall.f90:234`, `finish_grid.f90:198`) |
| **Trigger Conditions** | `RZ_grid_inside_wall = .true.` (Bug A whenever $\psi_{RZ} \neq 0$; Bug B on boundary/corner EQDSK grid points) |
| **Git Provenance** | [`9e1510423b`](https://github.com/iterorganization/JOREK/commit/9e1510423bf343f0cdef72d1bfffdd4e6076c7df) (2018-07-04) |

---

## 1. Detailed Bug Description

### Bug A: Spurious `0.5` Factor on Mixed Partial Derivative $\Delta R\,\Delta Z\,\psi_{RZ}$ ([mod_eqdsk_tools.f90:L518-L529](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_eqdsk_tools.f90#L518-L529))
```fortran
! grids/grid_utils/mod_eqdsk_tools.f90:518-529 (BUGGY on L520, L523, L526, L529!)
psi =       0.25 * (psi1 + (R_find-xx(i_save-1))   *psi_R1      + (Z_find-yy(j_save-1))   *psi_Z1  &
                     + 0.5*(R_find-xx(i_save-1))**2*psi_RR1 + 0.5*(Z_find-yy(j_save-1))**2*psi_ZZ1 &
                     + 0.5*(R_find-xx(i_save-1))*(Z_find-yy(j_save-1))*psi_RZ1)  ! BUG: 0.5 instead of 1.0!
```
(repeated identically for all 4 corners `psi1`, `psi2`, `psi3`, `psi4`).

### Bug B: Diverging $\mathcal{O}(1/h)$ Boundary/Corner Stencil for `psi_RZ` ([mod_eqdsk_tools.f90:L623-L656](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/grid_utils/mod_eqdsk_tools.f90#L623-L656))
```fortran
! grids/grid_utils/mod_eqdsk_tools.f90:624-631 (BUGGY — computes 1st difference / (dx*dy)!)
if ( (iR .eq. 1) .and. (iZ .eq. 1) ) then
  psi_RZ = (psirz(iR+1,iZ+1) - psirz(iR, iZ)) / (xx(iR+1) - xx(iR)) / (yy(iZ+1) - yy(iZ))
```
Every corner (`L625–L631`) and edge (`L634–L648`) divides a **single first difference** $\psi(i\pm 1, j\pm 1) - \psi(i, j)$ by $\Delta R\,\Delta Z$!

---

## 2. Mathematical Derivation & Proof

### 2.1 2D Second-Order Taylor Expansion (Bug A)
For a smooth function $\psi(R, Z)$ expanded about $(R_k, Z_k)$ with $\Delta R = R - R_k$, $\Delta Z = Z - Z_k$:
$$\psi(R, Z) = \psi_k + \Delta R\,\psi_R + \Delta Z\,\psi_Z + \frac{1}{2}\left(\Delta R^2 \psi_{RR} + \mathbf{2\,\Delta R\,\Delta Z\,\psi_{RZ}} + \Delta Z^2 \psi_{ZZ}\right) + \mathcal{O}(h^3)$$
$$= \psi_k + \Delta R\,\psi_R + \Delta Z\,\psi_Z + \frac{1}{2}\Delta R^2 \psi_{RR} + \mathbf{1}\cdot\Delta R\,\Delta Z\,\psi_{RZ} + \frac{1}{2}\Delta Z^2 \psi_{ZZ} + \mathcal{O}(h^3).$$

Inserting an erroneous factor $\frac{1}{2}$ on $\Delta R\,\Delta Z\,\psi_{RZ}$ misses **exactly half** of the mixed quadratic term!
- Test on the exact quadratic function $\psi(R, Z) = R Z$ on a cell $[0, h]\times[0, h]$ evaluated at $(R, Z) = (R, Z)$:
  - Averaging the 4 corner Taylor expansions with the buggy `0.5` yields a systematic error of:
    $$\Delta\psi_{\text{bug}}(R, Z) = -\frac{1}{2}\left[\frac{1}{4}\sum_{k=1}^4 (R - R_k)(Z - Z_k)\right]\psi_{RZ}$$
    Wait: at a general point $(R, Z)$ near a corner — e.g., $(R, Z) = (0.25h, 0.25h)$ — let's check both the individual corner Taylor expansions (each off by $-\frac{1}{2}\Delta R_k \Delta Z_k \psi_{RZ}$, which is $\mathcal{O}(h^2)$!) AND their 4-corner average:
    $$\frac{1}{4}\sum_{k=1}^4 (R - R_k)(Z - Z_k) = \frac{1}{4}\left[R Z + (R - h)Z + (R - h)(Z - h) + R(Z - h)\right] = \left(R - \frac{h}{2}\right)\left(Z - \frac{h}{2}\right)!$$
    Notice this is **non-zero everywhere except the two midlines** $R = h/2$ or $Z = h/2$ — at $(R, Z) = (0, 0)$ (a grid node!), the buggy 4-corner average doesn't even reproduce $\psi(0, 0)$: it has error $-\frac{1}{8} h^2 \psi_{RZ} \neq 0$, destroying both exactness on quadratic polynomials and $C^0$ continuity at cell nodes!

### 2.2 $\mathcal{O}(1/h)$ Blow-Up of Buggy Boundary `psi_RZ` Stencil (Bug B)
Expanding the corner formula at $(i, j) = (1, 1)$ by Taylor's theorem:
$$\frac{\psi(R_1 + \Delta R, Z_1 + \Delta Z) - \psi(R_1, Z_1)}{\Delta R\,\Delta Z} = \frac{\psi_R}{\Delta Z} + \frac{\psi_Z}{\Delta R} + \frac{\Delta R}{2\Delta Z}\psi_{RR} + \psi_{RZ} + \frac{\Delta Z}{2\Delta R}\psi_{ZZ} + \mathcal{O}(h).$$
On a pure linear function $\psi(R, Z) = R + Z$ (exact $\psi_{RZ} \equiv 0$) on a uniform grid $\Delta R = \Delta Z = h$:
- **Exact:** $\psi_{RZ} = 0$.
- **Buggy corner `(1, 1)`:** $\psi_{RZ}^{\text{bug}} = \frac{2h}{h^2} = \mathbf{\frac{2}{h}} \to \infty$ as the EQDSK grid is refined ($h \to 0$)!
- **Buggy edge `iR = 1` (`L634–L636`):** $\frac{1}{2}\left(\frac{-\psi_Z h + \psi_R h}{-h^2} + \frac{\psi_Z h + \psi_R h}{h^2}\right) = \mathbf{+\frac{\psi_Z}{h}} \to \infty$!
- **Fixed stencil (`d/dR(get_dpsi_dZ)`):** Exact ($\psi_{RZ} = 0$ on linear functions, $\psi_{RZ} = 1$ on $\psi = RZ$) at **all** interior, edge, and corner grid points!

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Run `python3 verification/verify_all_derivations.py` (test `verify_num_004`).
2. Compare `taylor_psi_from_eqdsk_grid` on $\psi(R, Z) = R Z$ at $(R_1, Z_1)$: exact gives $\psi = R_1 Z_1$; buggy code has $-\frac{1}{8} h^2$ error at every interior grid node, while boundary `psi_RZ` diverges as $2/h$ (yielding an $\mathcal{O}(h)$ error in $\psi$ after multiplying by $\Delta R\,\Delta Z \sim h^2$).

---

## 4. Impact Analysis

- Only reachable when `RZ_grid_inside_wall = .true.` (defaults `.false.`).
- Degrades EQDSK $\psi$ interpolation from $\mathcal{O}(h^3)$ to $\mathcal{O}(h^2)$ in interior cells ($\psi_{RZ} \neq 0$) and to $\mathcal{O}(h)$ in boundary cells (because $\psi_{RZ} \sim \mathcal{O}(1/h)$ is multiplied by $\Delta R\,\Delta Z \sim h^2$, the error in $\psi$ itself decreases with refinement rather than blowing up).

---

## 5. Fix Proposal (Branch `bugfix/eqdsk-taylor-interpolation`, `b68551c0a`)

1. Remove the erroneous `0.5*` factor on all four `(R_find - xx)*(Z_find - yy)*psi_RZ` terms at `L520, L523, L526, L529`.
2. Replace `L624–L656` with finite differences of `get_dpsi_dZ_from_eqdsk_grid_point` along $R$ (matching `psi_RR` and `psi_ZZ` in the same routine).
