# STEL-012: `model180` Missing Hermite `bnd_element%size` Scaling ($\mathbf{n}\cdot\mathbf{B} \neq 0$ Kinks), Odd `m_pol_bc` Singular Rows & MPI Deadlock, Ignored `ierr = 3` in `jorek2_main`, & `n_order >= 5` / `boundary > 3` Unconstrained DOFs in `model180`/`183`

| Field | Value |
|---|---|
| **Bug ID** | `STEL-012` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`model180` `setup_boundary_condition` Omits `bnd_element%size` Scaling on $(R_s, Z_s)$ and Tangential $\partial_b\Psi$ DOFs [Breaking $C^1$ Boundary Continuity & $\mathbf{n}\cdot\mathbf{B} = 0$ on Non-Uniform Meshes]; Odd `m_pol_bc` Leaves `n_tor` Zero Rows/Cols & Deadlocks MPI; `jorek2_main:400` Ignores `ierr = 3`; & `n_order >= 5` / `boundary > 3` Leave Boundary DOFs Unconstrained in `model180` & `183`)** |
| **Category** | Stellarator Vacuum-Field & Reduced-MHD Boundary Conditions (`models/model180/mod_boundary_conditions.f90`, `models/model180/initialise_equilibrium.f90`, `models/model183/mod_boundary_conditions.f90`, `jorek2_main.f90`) |
| **Affected File(s)** | [models/model180/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L107-L150), [L214-L249](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L214-L249), [L301-L310](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L301-L310), [L385-L418](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L385-L418), [L459-L501](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L459-L501), [L542-L552](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L542-L552); [models/model180/initialise_equilibrium.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/initialise_equilibrium.f90#L32), [L66-L73](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/initialise_equilibrium.f90#L66-L73); [jorek2_main.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L400); [models/model183/mod_boundary_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L123-L186) |
| **Affected Models** | `model180` (3D stellarator magnetic-potential initialization, feeding `model183` restarts) & `model183` (flagship 3D stellarator reduced MHD) |
| **Trigger Conditions** | **Bug 1:** Every `model180` closed-flux-surface (`ndotB = 0`) run on any mesh with `bnd_element%size /= 1` (graded poloidal boundary spacing); **Bug 2:** Odd `m_pol_bc` or multi-rank `setup_boundary_condition` error (`ierr = 3`); **Bug 3:** `n_order >= 5` or divertor/extended boundary types `boundary > 3` (`4, 5, 9, 11, 12, 15, 19–21`) in `model180` & `model183` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Missing Hermite `bnd_element%size` Scaling in `model180` `setup_boundary_condition` Violates $\mathbf{n}\cdot\mathbf{B} = 0$ (`model180/mod_boundary_conditions.f90:214-249, 459-501`)

In JOREK's $G^1$-continuous Bezier/Hermite formulation, nodal derivative DOFs (`ivar = 2` for $\partial_s$, `ivar = 3` for $\partial_t$) are scaled into reference-element coordinates $u \in [0, 1]$ by multiplying by the local element metric `bnd_element%size(iv, 1)`:
$$\frac{\partial R}{\partial u}(u) = \sum_{i=1}^2 \bigl[ R_i H_{1,i}(u) + \underbrace{s_{i,\text{bnd}}\,R_{b,i}}_{\text{scaled tangent}} H_{2,i}(u) \bigr].$$
In [models/model180/mod_boundary_conditions.f90:L214-L249](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L214-L249) (geometry interpolation of $(R, Z)$ and boundary tangent $(R_u, Z_u)$ at Gauss points) and [L459-L501](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L459-L501) (Galerkin projection of the solved Fourier boundary potential $\Psi_{\text{BC}}(\theta,\phi)$ back onto nodal Hermite DOFs), `setup_boundary_condition` multiplies raw nodal `x(i_tor, 2, :)` and `Psi` derivative basis functions `H(2, iv)` **without `bnd_element%size(iv, 1)`**!
- **Physical Impact (`exit = 0`):** Whenever adjacent poloidal boundary elements have unequal sizes $s_1 \neq s_2$ (standard around high-curvature stellarator bean/triangle tips), omitting `bnd_element%size` distorts the evaluated boundary normal $\mathbf{n} \propto (Z_u, -R_u)$ at Gauss points and stores unscaled $\partial_u\Psi$ into global `values(:, ivar, var_psi)` (which interior elements immediately multiply by `element%size`!). At a `2:1` poloidal element-size ratio, tangential $\partial_\ell\Psi$ suffers a **`100%` ($2\times$) discontinuity across every graded vertex**, injecting $\mathcal{O}(1)$ normal magnetic flux leakage $\mathbf{n}\cdot\mathbf{B} \neq 0$ into the initial `model180` $\to$ `model183` equilibrium!

### 1.2 Odd `m_pol_bc` Leaves `n_tor` Zero Matrix Rows/Columns (`DGESV` Singularity), Rank-0 `stop` Deadlock, & Ignored `ierr = 3` in `jorek2_main`

1. **Odd `m_pol_bc` Loop Upper Bound (`L118-L135, L301-L310`):** `setup_boundary_condition` allocates an `(m_pol_bc * n_tor) x (m_pol_bc * n_tor)` dense linear system for `m = 0` (`1` mode) plus cosine/sine pairs `k = 1, (m_pol_bc - 1)/2` (`1 + 2 * ((m_pol_bc - 1)/2)` modes). When `m_pol_bc` is **even** (e.g., `m_pol_bc = 16`), `1 + 2*7 = 15 < 16`, leaving the final **`n_tor` rows and columns (`m = m_pol_bc`) identically zero** (`DGESV` returns `INFO > 0` singular matrix!).
2. **Multi-Rank MPI Deadlock & Ignored `ierr = 3` (`model180/initialise_equilibrium.f90:32, 66-73`, `jorek2_main.f90:400`):** On failure, `L305` executes a rank-local `stop` (deadlocking MPI if rank-divergent), while `initialise_equilibrium.f90:66-73` sets `ierr = 3` and returns to [jorek2_main.f90:L400](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L400):
   ```fortran
   call initialise_equilibrium(node_list, element_list, bnd_node_list, bnd_elm_list, iregrid, ierr)
   ```
   `jorek2_main.f90` **never checks `ierr` after `initialise_equilibrium`**, proceeding straight into time-stepping with uninitialized/failed boundary $\Psi$ (`exit = 0`)!

### 1.3 Unconstrained Bi-Quintic (`n_order >= 5`) Curvature DOFs `index(5:6)` & Divertor Boundary Types `boundary > 3` (`model180` & `model183`)

In both [models/model180/mod_boundary_conditions.f90:L385-L418, L542-L552](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model180/mod_boundary_conditions.f90#L385-L418) and [models/model183/mod_boundary_conditions.f90:L123-L186](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model183/mod_boundary_conditions.f90#L123-L186):
- Only `boundary == 1` (`index(1), index(2)`), `boundary == 2` (`index(1), index(3)`), and `boundary == 3` (`index(1), index(2), index(3)`) are handled. Extended/island divertor meshes with `boundary` types `4, 5, 9, 11, 12, 15, 19–21` fall through **100% unconstrained**.
- Even on `boundary == 1, 2, 3`, bi-quintic (`n_order >= 5`) second-derivative tangential boundary DOFs `index(5)` ($\partial_{ss}$ on `boundary == 1, 3`) and `index(6)` ($\partial_{tt}$ on `boundary == 2, 3`) are never penalized with `zbig`, leaving tangential curvature DOFs free on Dirichlet walls.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_012`).

---

## 3. Fix Proposals

1. Multiply derivative basis functions `H(2, iv)` (and `H(3, iv)` for `n_order >= 5`) by `bnd_element%size(iv, 1)` (and `size**2`) in both the Gauss-point geometry evaluation (`L214-L249`) and Galerkin boundary projection (`L459-L501`) of `model180/mod_boundary_conditions.f90`.
2. Require odd `m_pol_bc` (or include the Nyquist cosine mode `m = m_pol_bc/2` when `m_pol_bc` is even), replace bare `stop` with `MPI_Abort`, and check `if (ierr /= 0)` after `initialise_equilibrium` in `jorek2_main.f90:400`.
3. Add `index(5)` / `index(6)` tangential curvature penalties for `n_order >= 5` and support divertor boundary types `> 3` in `model180` and `model183`.
