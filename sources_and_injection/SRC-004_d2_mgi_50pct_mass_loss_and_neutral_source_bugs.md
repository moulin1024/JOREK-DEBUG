# SRC-004: 50% $\text{D}_2$ MGI Mass Loss (Unused `mol_atom`), Neon Molar Mass in `mod_neutral_source` `ASDEX_MGI` ($2.11\times$ Too Slow), Wrong `L_tube/(3*c0)` Shift, & Uninitialized `spi_vol_tmp_drift`

| Field | Value |
|---|---|
| **Bug ID** | `SRC-004` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Exact $-50\%$ $\text{D}_2$ MGI Inventory Loss, $2.11\times$ Too-Slow Valve Rate, Early Injection Shift, & Uninitialized Volume)** |
| **Category** | Massive Gas Injection (`models/mod_injection_source.f90`, `models/mod_neutral_source.f90`) |
| **Affected File(s)** | [models/mod_injection_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L102-L128), [L162](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L162), [L208-L258](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L208-L258), [L404-L431](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L404-L431); [models/mod_neutral_source.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L95), [L127-L147](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L127-L147) |
| **Affected Models** | `model500`, `model501`, `model502`, `model600`, `model750` *(distinct from `SRC-001`'s `exp(-dt/(2*gam))` bug)* |
| **Trigger Conditions** | **Live Opt-In:** `JET_MGI = .true.` or `ASDEX_MGI = .true.` with $\text{D}_2$ (`mol_atom = 2`); `drift_distance /= 0` with non-SPI MGI |
| **Git Provenance** | [`c445e08a52`](https://github.com/iterorganization/JOREK/commit/c445e08a52130a84ea5fdbbfe176d70f294c6945) (`mol_atom`), [`3e6ab4e32f`](https://github.com/iterorganization/JOREK/commit/3e6ab4e32f3adb0237bd257ba1897ae6e60bffe5) (`spi_vol_tmp_drift`) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### 1.1 Exact 50% $\text{D}_2$ Mass & Atom Loss in `JET_MGI` and `ASDEX_MGI` ([mod_injection_source.f90:L102-L107, L208-L217, L249-L256, L431](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L208-L258))
```fortran
case('D2')
  n_gas = 5; A_gas = 4.; mol_atom = 2.; mass_gas = A_gas*ATOMIC_MASS_UNIT ! mol_atom NEVER USED!
...
ns_drhon_dt = ns_dNinj_dt * (P_Dmv * 1.d5/(K_BOLTZ * 293)) * V_Dmv * mass_gas
rhon_source = (MU_ZERO)**(0.5d0)*(central_mass*ATOMIC_MASS_UNIT*central_density*1.d20)**(-0.5d0) * ns_drhon_dt * ns_shape / V_ns
rhon_source = rhon_source * (central_mass * ATOMIC_MASS_UNIT / mass_gas)  ! BUG: missing * mol_atom!
```
Ideal-gas reservoir volume $P_{\text{Dmv}} V_{\text{Dmv}} / (k_B T)$ counts **$\text{D}_2$ molecules** (`mass_gas = 4 u`). Line 214 (and L253) computes the exact JOREK mass-density rate $\frac{t_{\text{norm}}}{m_0 n_0}\frac{\dot{N}_{\text{mol}}(4 u)\,s}{V_{\text{ns}}} = \frac{t_{\text{norm}}}{n_0}\frac{2\dot{N}_{\text{mol}}\,s}{V_{\text{ns}}}$. Line 217/256 then multiplies by $A_{\text{bg}} m_u / (4 m_u)$ without multiplying by `mol_atom = 2`, converting to **molecular** number density instead of **atomic** D density. Every caller (`model501/502/600/750`) then divides by `mass_ratio = A_bg / 2` (atomic D) at `L431`, yielding:
$$S_{\rho_{\text{imp}}} = \frac{A_{\text{bg}}/4}{A_{\text{bg}}/2}\,S_{\text{true}} = \mathbf{0.50}\,S_{\text{true}} \quad (\textbf{exact $-50\%$ mass \& particle inventory loss!}).$$

### 1.2 Neon Molar Mass (`20.2`) & Missing `* 2.d0` in `mod_neutral_source.f90` `ASDEX_MGI` ([L127-L144](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L127-L147))
In the Deuterium neutral source module:
- `L127-128` hardcode **`mnum = 20.2d0, kst = 1.666d0`** (Neon!) instead of diatomic $\text{D}_2$ (`mnum = 4.0282`, `kst = 1.4`), yielding choked speed $y_y = 252.15\,\text{m/s}$ instead of $\text{D}_2$'s $532.49\,\text{m/s}$ (**$2.11\times$ too slow**, stretching pulse duration by $2.11\times$!). *(Similarly `mod_injection_source.f90:224` hardcodes `kst = 1.666d0` for $\text{D}_2$, giving $+6.41\%$ error in $y_y$.)*
- `L144` computes `ns_drhon_dt = ns_dNinj_dt * central_mass * ATOMIC_MASS_UNIT`, omitting the factor of `2.d0` atoms per $\text{D}_2$ molecule (present in `JET_MGI` at `L117`) $\implies$ **exact $-50\%$ mass loss**!

### 1.3 Wrong `L_tube / (3 * c0)` Shift & Uninitialized `spi_vol_tmp_drift` ([mod_injection_source.f90:L162, L404-L418](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_injection_source.f90#L404-L418); [mod_neutral_source.f90:L95](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_neutral_source.f90#L95))
1. `mod_injection_source.f90:162` shifts `t_loc += L_tube / (3*c0_gas)` **before** `if (JET_MGI)`, starting `ASDEX_MGI` and constant MGI early by up to $\sim 3\,\text{ms}$; and for diatomic $\text{D}_2$ (`n_gas = 5`) in Bozhenkov NF 51 (2011) Eq. (8), rarefaction arrival is $L_{\text{tube}} / (5 c_0)$ ($0.866\,\text{ms}$ at $L = 4\,\text{m}$), NOT $L_{\text{tube}} / (3 c_0)$ ($1.444\,\text{ms}$), causing a discontinuous jump at $x = 5/3$.
2. In the non-SPI `else` branch of `total_imp_source` (`L402-418`), `spi_vol_tmp_drift` is **never initialized** before being passed as `source_volume` to `inj_source` at `L418` (`if (source_volume > 0.) V_ns = source_volume`), corrupting `V_ns` with stack garbage whenever `drift_distance(i_inj) /= 0.d0`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_src_004`).

---

## 3. Fix Proposals

1. In `mod_injection_source.f90`: multiply by `mol_atom` at `L217, L256`; move `if (t_loc >= 0.d0) t_loc = t_loc + L_tube / (dble(n_gas)*c0_gas)` inside `if (JET_MGI)` (preserving the `t_loc < 0` pre-trigger guard so `JET_MGI` does not start `L_tube/(n_gas*c0)` before `ns_t_start`); set `kst = (n_gas + 2.d0)/n_gas` at `L224`; initialize `spi_vol_tmp_drift = 0.d0` at `L404`.
2. In `mod_neutral_source.f90`: use `L_tube / (5.d0*c0_D)` at `L95`; set `mnum = 2.d0*central_mass` and `kst = 1.4d0` at `L127-128`; multiply `L144` by `2.d0`.
