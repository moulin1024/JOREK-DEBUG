# FMHD-010: `LIVE DEFAULT` All 4 Full-MHD Models (`710–750`) Zero `var_uR` (`4`) Instead of `var_A3` (`1`) Outside Separatrix & in PFRs During 3D Initialization + `model710` OpenMP Global Races

| Field | Value |
|---|---|
| **Bug ID** | `FMHD-010` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` Across All 4 Full-MHD Models in Every Diverted/SOL 3D Perturbation Run: Unzeroed $-\text{amp}\cdot\psi_n^2$ Vector Potential Across Entire SOL & PFRs, Missing $-2\psi_{ns}\psi_{nt}$ Cross-Derivative, & `model710` OpenMP Data Races)** |
| **Category** | Full-MHD 3D Perturbation Initialization & Thread Safety (`models/model{710,711,712,750}/`) |
| **Affected File(s)** | [models/model710/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/initial_conditions.f90#L142-L162); [models/model711/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model711/initial_conditions.f90#L158-L178); [models/model712/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model712/initial_conditions.f90#L175-L195); [models/model750/initial_conditions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model750/initial_conditions.f90#L199-L219); [models/model710/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L64-L65), [L364-L370](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/mod_elt_matrix_fft.f90#L364-L370) |
| **Affected Models** | **All 4 Full-MHD tokamak models:** `model710`, `model711`, `model712`, `model750` (Bugs 1–2); `model710` (Bug 3) |
| **Trigger Conditions** | **Live Default:** Every 3D Full-MHD simulation (`n_tor > 1`) initialized with `amplitude(in) /= 0` on any grid extending past $\psi_n = 1$ or containing an X-point (Bug 1) or non-zero mixed derivative $\psi_{ns}\psi_{nt}$ (Bug 2); every OpenMP-threaded `model710` run (Bug 3) |
| **Git Provenance** | [`80eba13d2`](https://github.com/iterorganization/JOREK/commit/80eba13d26dbcd77d7eea674693b01348913b8b7) (2022-10-25, `model710–712/initial_conditions.f90`) & [`1a3d38441`](https://github.com/iterorganization/JOREK/commit/1a3d38441c09d6012e28a64e83ce31dcd3868cc7) (2023-04-12, `model750/initial_conditions.f90`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `LIVE DEFAULT`: 3D Perturbation Zeroing Outside Separatrix & in PFRs Zeroes `var_uR = 4` Instead of `var_A3 = 1`
In Full-MHD (`model710`–`model750`), the variable ordering is `var_A3 = 1` ($A_\phi^* = R A_\phi = \psi$), `var_AR = 2`, `var_AZ = 3`, **`var_uR = 4`**, `var_uZ = 5`, `var_up = 6`, `var_rho = 7`. During 3D perturbation seeding (`amplitude(in) /= 0`), [models/model710/initial_conditions.f90:L149-L161](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model710/initial_conditions.f90#L149-L161) (and identical lines in `model711:L165-L177`, `model712:L182-L194`, `model750:L206-L218`) writes the parabolic perturbation $f(\psi_n) = A_{\text{in}}(1 - \psi_n^2)$ into variable `1` (`var_A3`), and then attempts to zero it in the SOL ($\psi_n > 1$) and lower/upper private flux regions (PFRs):
```fortran
! models/model710/initial_conditions.f90:150-160 (identical in model711, model712, model750!)
node_list%node(i)%values(in,1,1) = amplitude(in) * (1.d0 - psi_n**2)
node_list%node(i)%values(in,2,1) = amplitude(in) * (-2.d0*psi_n*psi_ns)
node_list%node(i)%values(in,3,1) = amplitude(in) * (-2.d0*psi_n*psi_nt)
node_list%node(i)%values(in,4,1) = amplitude(in) * (-2.d0*psi_n*psi_nst)             ! BUG 2: missing - 2*psi_ns*psi_nt!

if (psi_n .gt. 1.d0) node_list%node(i)%values(in,1:4,4) = 0.d0                       ! BUG 1: zeroes var `4` (var_uR) instead of `1` (var_A3)!!
if (xpoint .and. (node_list%node(i)%x(1,1,2) < ES%Z_xpoint(1)) ) &
  node_list%node(i)%values(in,1:4,4) = 0.d0                                          ! BUG 1: zeroes var `4` instead of `1` (and misses upper PFR)!
```
*(In RMHD models `303`/`600`, lines `149-160` perturbed `var_w = 4`, so `values(in, 1:4, 4) = 0.d0` zeroed vorticity; when ported to Full-MHD, `150-153` were changed to variable `1` (`var_A3`) while `156` and `159` were left at `4` (`var_uR`, which is already `0.d0`)!)*

**Physical & Numerical Consequences:**
1. **Unbounded SOL & PFR magnetic perturbation:** Across the entire scrape-off layer ($\psi_n > 1$) and both lower and upper PFRs ($\psi_n < 1$ outside core), `var_A3` is **never zeroed**: $A_{3,\text{in}} = A_{\text{in}}(1 - \psi_n^2) < 0$ grows quadratically to the wall (and reaches $+A_{\text{in}}$ in the PFR), while Dirichlet boundary conditions clamp boundary nodes back to `0` across a single boundary element — creating an artificial $\mathcal{O}(A_{\text{in}} / \Delta R)$ current sheet $\delta\mathbf{J}$ along the entire first wall and divertor targets at $t = 0$!
2. **Broken $C^1$ mixed derivative (`DOF 4`, `L153`) & bi-quintic omission:** By the product rule,
   $$\frac{\partial^2}{\partial s\,\partial t}\bigl[A_{\text{in}}(1 - \psi_n^2)\bigr] = A_{\text{in}}\bigl(-2\psi_n\psi_{n,st} \mathbf{- 2\psi_{n,s}\psi_{n,t}}\bigr).$$
   Omitting `-2.d0 * psi_ns * psi_nt` breaks mixed-derivative consistency at every mesh node (e.g. for $\psi_n = s t$ at $s = t = 1/\sqrt{2}$, coded $-2\psi_n\psi_{nst} = -1.0$ vs exact $-2.0$, **50% error**), and DOFs `5:9` are left `0.d0` for `n_order >= 5`.

### 1.2 OpenMP Data Races on Shared Module & Implicit-`SAVE` Variables in `model710/mod_elt_matrix_fft.f90` (`L64-L65, L364-L370`)
Inside `element_matrix_fft` (executed concurrently across elements by `!$omp do` in `construct_matrix_mod.f90:530`):
- Lines `64-65` declare `integer :: ViscType = 2, VmsType = 2` and `real*8 :: CoefAdv = 1.d0` **with inline initializers**, giving all three variables the Fortran **implicit `SAVE`** attribute (shared static storage across all OpenMP threads), and lines `367-370` write to `ViscType`, `VmsType`, and `CoefAdv` on every element!
- Line `364` writes `rho_min = 0.005` directly to the shared `phys_module::rho_min` global inside the OpenMP loop (simultaneously racing across threads and silently overriding the user's namelist `rho_min`!).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_fmhd_010`).

---

## 3. Fix Proposals

1. Across `models/model{710,711,712,750}/initial_conditions.f90`:
   - Change variable index `4` to `var_A3` (`1`) on the `psi_n > 1.d0` and PFR zeroing lines (and add upper-PFR zeroing `(xcase /= LOWER_XPOINT) .and. (Z > ES%Z_xpoint(2))` plus `1:n_degrees`).
   - Add `- 2.d0 * psi_ns * psi_nt` to `values(in, 4, var_A3)` (or replace $(1 - \psi_n^2)$ with smooth compactly supported $(1 - \psi_n^2)^2$ so $\partial_{\psi_n} f(1) = 0$, avoiding a $C^1$ slope kink at the separatrix $\psi_n = 1$).
2. In `models/model710/mod_elt_matrix_fft.f90`: remove inline `= 2` / `= 1.d0` initializers from `ViscType`, `VmsType`, `CoefAdv` at `L64-L65` (so they are thread-private stack locals), and delete `rho_min = 0.005` at `L364`.
