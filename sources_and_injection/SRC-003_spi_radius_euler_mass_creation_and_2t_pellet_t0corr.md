# SRC-003: SPI Explicit-Euler Radius Mass Creation ($+6.8\%$ to $+330\%$), Multi-Injector Spiral Reversal, & 2T Pellet Uninitialized `T0_corr` Infinite Mass

| Field | Value |
|---|---|
| **Bug ID** | `SRC-003` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Severe SPI Mass Non-Conservation up to $4.3\times$, Reversed Multi-Injector Trajectories, & Infinite 2T Pellet Ablation)** |
| **Category** | Pellet & SPI Injection (`models/pellet_module.f90`, `models/mod_source_shape.f90`, `diagnostics/mod_integrals3D.f90`) |
| **Affected File(s)** | [models/pellet_module.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L152-L172), [L252-L315](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L252-L315), [L586-L588](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L586-L588), [L1242-L1243](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L1242-L1243); [diagnostics/mod_integrals3D.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L505), [L752-L770](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L752-L770), [L1361-L1370](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1361-L1370); [models/mod_source_shape.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_source_shape.f90#L32-L34) |
| **Affected Models** | All SPI-enabled (`model500`, `model501`, `model502`, `model600`, `model712`, `model750`) and 2T pellet-enabled models (`WITH_TiTe`) |
| **Trigger Conditions** | **Live Opt-In:** `using_spi = .true.` (Bug A, default `.false.`); `using_spi = .true., spi_tor_rot = .true., n_inj > 1` (Bug B); `use_pellet = .true.` with `WITH_TiTe` (Bug C); `spi_plume_file` / unwrapped `ns_phi < 0` (Bug D) |
| **Git Provenance** | SPI shard ablation & `mod_integrals3D` 2T port ([`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 SPI Fragment Radius Explicit-Euler Mass Creation & Uncapped Burnout ([pellet_module.f90:L298-L315](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L298-L315))
```fortran
pellets(i_p)%spi_radius = pellets(i_p)%spi_radius - t_norm * tstep * &
                          (pellets(i_p)%spi_abl / (4.d0 * PI * pellets(i_p)%spi_radius**2.d0 * &
                          spi_density_tmp * 1.d20))
```
Exact volume/mass conservation for a spherical shard with atomic number density $n_p = \texttt{spi\_density\_tmp}\times 10^{20}\,\text{m}^{-3}$ requires $r_{k+1}^3 = \max\!\left(r_k^3 - \frac{3\,\Delta t\,\dot{N}_k}{4\pi n_p},\,0\right)$. Explicit Euler on $r$ gives $r_{k+1} = r_k(1 - \varepsilon)$ with $\varepsilon = \frac{\Delta N_{\text{inj}}}{3 N_k}$, so the shard mass actually removed is:
$$\Delta N_{\text{removed}} = N_k\bigl[1 - (1 - \varepsilon)^3\bigr] = \Delta N_{\text{inj}} - 3\varepsilon^2 N_k + \varepsilon^3 N_k < \Delta N_{\text{inj}}!$$
Every step creates $+3\varepsilon^2 N_k(1 - \varepsilon/3)$ of unphysical mass; even when $\Delta N_{\text{inj}} = 1.5\,N_k$ ($\varepsilon = 0.5$), $r_{k+1} = 0.5\,r_k > 0$ so the shard *survives* after injecting 150% of its mass! Moreover, `spi_abl` is never capped to $N_{\text{rem}}/\Delta t$ before `mod_injection_source`/`mod_neutral_source` inject it, and `L307-312` accumulates `xtime_spi_ablation` outside `if (spi_radius > 0)`.
- **Parks $\text{D}_2$ quantification** ($n_p = 5.958\times 10^{28}\,\text{m}^{-3}$, $n_e = 10^{20}\,\text{m}^{-3}$, $\Delta t = 5\,\mu\text{s}$):
  - $r_0 = 1.0\,\text{mm}, T_e = 2\,\text{keV}$: **$+6.84\%$** excess mass.
  - $r_0 = 1.0\,\text{mm}, T_e = 5\,\text{keV}$: **$+30.41\%$** excess mass.
  - $r_0 = 0.5\,\text{mm}, T_e = 5\,\text{keV}$: **$+96.37\%$** excess mass.
  - $r_0 = 0.5\,\text{mm}, T_e = 10\,\text{keV}$ (ITER core): **$+330.36\%$** excess mass (**$4.30\times$** shard mass injected!).

### 1.2 Multi-Injector `spi_tor_rot` Increments Global `ns_phi_rotate` $N_{\text{act}}$ Times Per Step ([pellet_module.f90:L252-L273, L586-L588](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L586-L588))
`core/mod_jorek_timestepping.f90:417-421` calls `update_spi` once per active injector $i = 1..n_{\text{inj}}$, and each call increments global `ns_phi_rotate += 2*pi*f*dt`. Thus `spi_delta_phi = spi_phi - (spi_phi_init + ns_phi_rotate)` drifts by $-(N_{\text{act}} - 1)\cdot 2\pi f t$, rotating $(v_R, v_\phi)$ continuously in the horizontal plane. For $n_{\text{inj}} = 2, f = 1\,\text{kHz}$, in $0.5\,\text{ms}$ `spi_delta_phi` drifts by $-\pi$, **reversing $v_R$ by $180^\circ$** and flying shards back out of the plasma!

### 1.3 2T Pellet Ablation Passes Uninitialized `T0_corr` in `mod_integrals3D` $\to$ Infinite Pellet Mass + Unchecked `find_RZ` Segfault ([mod_integrals3D.f90:L505, L752-L770, L1361-L1365](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/diagnostics/mod_integrals3D.f90#L1361-L1370); [pellet_module.f90:L167-L168](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L167-L168))
Under `#ifdef WITH_TiTe`, OpenMP-private `T0_corr` (`L505`) is **never assigned** (`L752-756` only set `Ti0_corr`, `Te0_corr`, `T_or_Te_corr`), yet `L1364` passes `T0_corr/2.d0` to `pellet_source2`. Because `update_pellet` (`pellet_module.f90:152, 163`) uses `total_pellet_particles` to deplete `pellet_particles`, zero/negative uninitialized `T0_corr` makes `total_pellet_particles == 0` so **the pellet never depletes (infinite mass!)** — or crashes/NaNs on garbage stack memory. Additionally, `pellet_module.f90:167-168` calls `interp(..., i_elm, ...)` without checking `ifail` from `find_RZ` (OOB segfault once the pellet exits the mesh), and `L99, 104` hardcodes `pellet_atomic = 2.d0` inside `sqrt(A_bg)` ($+41.4\%$ error in H plasmas).

### 1.4 Single-Wrap `dphi` Truncates Cloud Across $\phi = 0/2\pi$ ([mod_source_shape.f90:L32-L34](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_source_shape.f90#L32-L34), [pellet_module.f90:L1242-L1243](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/pellet_module.f90#L1242-L1243))
`init_spi_plume_file` sets `spi_phi = -spi_phi_tmp(i)` without wrapping to $[0, 2\pi)$, while `source_shape` does only a single wrap `if (dphi > PI) dphi = 2*PI - dphi`. For `ns_phi = -5.5 rad` at `phi = 6.0 rad` (true angular separation $1.066\,\text{rad}$), `dphi = -5.217 rad`, collapsing $\exp(-(d\phi/\Delta\phi)^2)$ from $10^{-2}$ to $10^{-48}$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_src_003`).

---

## 3. Fix Proposals

1. Update shard volume exactly: `r3_new = max(spi_radius**3 - 3.d0*t_norm*tstep*spi_abl/(4.d0*PI*spi_density_tmp*1.d20), 0.d0); spi_radius = r3_new**(1.d0/3.d0)`, cap `spi_abl <= (4.d0/3.d0)*PI*spi_radius**3*spi_density_tmp*1.d20/(t_norm*tstep)` when computing ablation (`L568`), and guard `xtime_spi_ablation` with `if (spi_radius_old > 0.d0)`.
2. Update global `ns_phi_rotate` once per fluid step outside the `do i = 1, n_inj` loop (or track per-injector `ns_phi_rotate(i_inj)`).
3. Pass `Te0_corr` at `mod_integrals3D.f90:1364` (and in `diagnostics/integrals_3D.f90`, floor `Te0 = T0_corr / 2.d0` at `L309` and `corr_neg_temp1(2.d0*eq_g(mp,var_Te,ms,mt))/2.d0` at `L305` before passing `Te0` at `L380`), guard `if (ifail == 0)` before `pellet_module.f90:168`, and use `central_mass` inside `sqrt(A_bg)`.
4. Replace `mod_source_shape.f90:32-33` with `dphi = abs(modulo(phi - ns_phi + PI, 2.d0*PI) - PI)` and wrap `spi_phi`/`spi_phi_init` in `pellet_module.f90:1242-1243`.
