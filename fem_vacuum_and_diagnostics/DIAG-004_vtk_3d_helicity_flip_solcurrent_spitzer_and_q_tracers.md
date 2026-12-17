# DIAG-004: Flagship VTK & Field-Line Diagnostics — `jorek2vtk` ($4.83\times 10^{22}$ `Ionis_Jm-3`, Stale `BigR` Joule, `Vsound/Btot`, OOB `i_tor`, `mod_poloidal_currents` $7\times$), `jorek2vtk_3d` Flipped Helicity ($q \to -q$), `jorek2_SOLcurrent` ($1.96\times$ Spitzer), & `q_fmhd`/`q_stel`/`fast_camera`

| Field | Value |
|---|---|
| **Bug ID** | `DIAG-004` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Postprocessor / `make most`: $4.83\times 10^{22}$ Ionization Energy, Reversed 3D Magnetic Helicity $q \to -q$, $1.96\times$ Spitzer Conductivity, $\Delta q = \pm 1$, & $2\times$ Fast-Camera $T_e$)** |
| **Category** | VTK, Poloidal-Current, SOL-Current, Field-Line, & Synthetic Diagnostics (`diagnostics/`, `models/mod_poloidal_currents.f90`) |
| **Affected File(s)** | [diagnostics/jorek2vtk.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk.f90#L699-L715), [L1224-L1358](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk.f90#L1224-L1358), [L1483-L1492](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk.f90#L1483-L1492), [L1682-L1684](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk.f90#L1682-L1684), [L1939](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk.f90#L1939); [models/mod_poloidal_currents.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_poloidal_currents.f90#L87-L88); [diagnostics/jorek2vtk_3d.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_3d.f90#L129), [L192-L202](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_3d.f90#L192-L202), [L224-L284](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_3d.f90#L224-L284); [diagnostics/jorek2_SOLcurrent.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_SOLcurrent.f90#L275), [L469-L527](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_SOLcurrent.f90#L469-L527), [L739](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_SOLcurrent.f90#L739); [diagnostics/q_fmhd.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/q_fmhd.f90#L128-L155), [L222](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/q_fmhd.f90#L222); [diagnostics/q_stel.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/q_stel.f90#L201-L219), [L340-L375](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/q_stel.f90#L340-L375); [diagnostics/jorek2_poincare.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_poincare.f90#L295-L411); [diagnostics/jorek2_fast_camera.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2_fast_camera.f90#L795-L801); [diagnostics/CARIDDI_wall_curr.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/CARIDDI_wall_curr.f90#L213-L217) |
| **Affected Models** | Flagship `make most` (`jorek2vtk`, `jorek2vtk_3d`, `jorek2_poincare`, `CARIDDI_wall_curr`) & standalone diagnostics (`jorek2_SOLcurrent`, `q_fmhd`, `q_stel`, `jorek2_fast_camera`) — **Postprocessor-only** |
| **Trigger Conditions** | Running any of the affected VTK / field-line / synthetic postprocessor executables |
| **Git Provenance** | Flagship & standalone diagnostic suite ([`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 `diagnostics/jorek2vtk.f90` + `models/mod_poloidal_currents.f90`
1. **`Ionis_Jm-3` off by $4.83\times 10^{22}$ (`L1606, 1682, 1939`):** Divides $\frac{2}{3}\mu_0 u_{\text{ion}}$ by `K_BOLTZ * MU_ZERO` instead of `(2.d0/3.d0) * MU_ZERO`, inflating output by $\frac{2/3}{k_B} = \mathbf{4.8287\times 10^{22}}$!
2. **Stale `BigR` in `Joule` / `Joule_Wm-3` + uninit `rho` (`L1483, 1492, 1684`):** Node loops never update `BigR` (stuck on final boundary element!), corrupting $\eta(j/R_i)^2$ by $(R_i/R_{\text{last}})^2 \sim \mathbf{2\text{–}5\times}$ across HFS–LFS; `L1483` passes uninitialized `rho` to `coulomb_log_ei`.
3. **`include_neo` (`L700-715, 1300`):** `Vsound = sqrt(GAMMA*T0)/Btot` makes `Vsound_km/s` too low and `Mach_pol` too high by **$B_{\text{tot}}$ ($3\text{–}5\times$)**; `if (grad_psi /= 0)` tests `grad_psi` *before* `L1300` computes it (zeroing all 10 `include_neo` fields for single-harmonic plots!).
4. **Stellarator / GVEC (`L1224-1269, 1356-1358`):** Passes post-loop `i_tor = n_tor + 1` (OOB!) to `interp_gvec` (`L1231, 1269`), omits `* HZ_coord` on `BPg` (`L1250`), and leaves `u_p = 0` (`L1356-1357`).
5. **`include_fluxes` (`L1303, 1318, 1324`):** Under `SI_units`, multiplies `Vpar` by `Btot` **twice** (and hardcodes `5, 6, 7` reading `Te` as `Vpar` in 2T!).
6. **`mod_poloidal_currents.f90:87-88` (`include_Jpol` in 3D 2T):** Hardcodes harmonic `1` for `var_Ti`/`var_Te` inside `do i_tor = 1, n_tor`, multiplying $T_{n=0}$ by $1 + \sum_{n=1}^{N}(\cos n\phi + \sin n\phi)$ (**$7\times$ (+600%) at $\phi = 0$** for $n = 0..6$!).

### 1.2 `diagnostics/jorek2vtk_3d.f90`: Uninit `HZ_p`, Flipped Helicity ($q \to -q$), & OOB `var_Vpar` ([L129, L192-L202, L224-L284](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/diagnostics/jorek2vtk_3d.f90#L250-L285))
1. `HZ_p` is allocated (`L129`) and **never assigned**, corrupting stellarator `ps_p` and `u_p`.
2. When `RphiZ_coords = .true.` (`angle_sign = -1`, $(X,Y,Z)=(R\cos\phi, -R\sin\phi, Z)$), exact unit vectors are $\mathbf{e}_R = (\cos\phi, -\sin\phi, 0)$ and $\mathbf{e}_\phi = (-\sin\phi, -\cos\phi, 0)$, so $V_X = V_R\cos\phi - V_\phi\sin\phi$ and $V_Y = -V_R\sin\phi - V_\phi\cos\phi$. Putting `angle_sign` on `sin` in $V_X$ and omitting it on `cos` in $V_Y$ (`L265-283`) **negates $B_\phi$ and $v_\phi$ everywhere**, flipping 3D streamline helicity ($q \to -q$)!
3. `L256` writes `scalars(inode, var_Vpar)` into 7-column `scalars`: OOB column `0` when `with_Vpar = .false.` (`model180`) and OOB column `8` in 2T models!

### 1.3 `jorek2_SOLcurrent`, `q_fmhd`, `q_stel`, `jorek2_poincare`, `jorek2_fast_camera`, & `CARIDDI_wall_curr`
- **`jorek2_SOLcurrent.f90:275, 469, 527, 739`:** `nu_ei` already includes `0.51 *` (Stangeby eq. 9.23) AND `L527` multiplies again by `lambda11 = 1.975` $\implies$ **$\sigma_\parallel$ inflated by $1/0.51 = 1.9608\times$**! `dfdj` (`L739`) omits `* gamma_fact` (breaking Newton convergence), and `L275` uses `cycle` instead of `exit` (**infinite loop**).
- **`q_fmhd.f90:128-155, 222`:** Wrapping `phi` by $\mp 2\pi$ while leaving `phiold` unwrapped creates a discontinuous jump **$\Delta q = +(1 - \text{frac}) \in (0, 1)$** whenever a field line crosses $Z = Z_{\text{axis}}$ on the wrap step; `L222` divides by `Rold` instead of midpoint `RR`.
- **`q_stel.f90:201-219, 340-375, 548`:** Always adds `+1` to `polturns` even when `t_global < 0` (flipping sign of $q$ for $\iota < 0$), drifts `t_global` on boundary crossings, passes `v_s0_t1` instead of `v_s1_t0` (`L371`), and leaves `(RR, ZZ)` stale after `find_new_element`.
- **`jorek2_poincare.f90:295-411` & `find_axis3D.f90:166`:** Grazing boundary crossings overwrite `delta_s/t` without advancing `(s, t, p)` while still incrementing `delta_phi_local`; `find_axis3D:166` lacks `if (ielm == 0)` guard (OOB).
- **`jorek2_fast_camera.f90:427-430, 576-595, 795-801, 834-857`:** `0.5 *` factor is **inverted** between 2T (`0.5 * var_Te` $\to 0.5\,T_e$) and 1T (`var_T` $\to 2.0\,T_e$!), wall normal mixes rotated/unrotated angles, PEC lookup skips `< PEC_dens(1)` and fails at upper bound, and MPI drops trailing `mod(n_pix, n_mpi)` pixels.
- **`CARIDDI_wall_curr.f90:213-217`:** Overwrites `xyz_e(:)` inside vertex loop instead of summing, using vertex 8's angle instead of element centroid in `jphi`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_diag_004`).

---

## 3. Fix Proposals

1. In `jorek2vtk.f90`: divide `iimp(1)` by `(2.d0/3.d0)*MU_ZERO`; use `dble(xyz(1,i))` and `r0_real8` in Joule loops; fix `Vsound = sqrt(GAMMA*T0)` and `if (psi_abs /= 0)`; pass `1` to `interp_gvec`, multiply `BPg` by `HZ_coord`, accumulate `u_p`; avoid double `Btot` in `include_fluxes`. In `mod_poloidal_currents.f90:87-88`, pass `i_tor`.
2. In `jorek2vtk_3d.f90`: populate `HZ_p`, use `Vx = Vr*cos - Vphi*sin` and `Vy = angle_sign*(Vr*sin + Vphi*cos)`, and index `scalars(inode, 7)`.
3. Remove double `0.51`/`lambda11`, add `* gamma_fact`, and use `exit` in `jorek2_SOLcurrent.f90`; track unwrapped `phi` and midpoint `RR` in `q_fmhd.f90`; fix `polturns` sign, `t_global`, and `v_s1_t0` in `q_stel.f90`; swap `0.5 *` between `L797`/`L800` in `jorek2_fast_camera.f90`; zero & sum `xyz_e` in `CARIDDI_wall_curr.f90`.
