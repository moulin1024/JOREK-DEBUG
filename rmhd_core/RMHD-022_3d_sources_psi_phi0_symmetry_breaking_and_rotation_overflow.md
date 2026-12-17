# RMHD-022: `LIVE DEFAULT` 3D Nonlinear Runs Evaluate Axisymmetric Sources & Equilibrium Profiles at $\psi(\phi=0)$ (Breaking Toroidal Symmetry) + `velocity()` `cosh**4` Overflow

| Field | Value |
|---|---|
| **Bug ID** | `RMHD-022` |
| **Status** | Open (Confirmed in `upstream/develop` [`e0b2b812d`](https://github.com/iterorganization/JOREK/commit/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e)) |
| **Severity** | **Critical — Tier 1 (`LIVE DEFAULT` in Every 3D Nonlinear `model600`/`model303` Run: Breaks $\phi \to \phi + \phi_0$ Toroidal Rotation Invariance; `cosh**4` `Inf/Inf=NaN` on Sharp Rotation Pedestals)** |
| **Category** | Core Reduced-MHD Sources & Equilibrium Subtraction (`models/model600/`, `models/model303/`) |
| **Affected File(s)** | [models/model600/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L400-L418), [L457-L501](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L457-L501); [models/model303/mod_elt_matrix_fft.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_elt_matrix_fft.f90#L326-L354); [models/model600/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_sources.f90#L150-L176); [models/model303/mod_sources.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_sources.f90#L91-L117) |
| **Affected Models** | `model600`, `model303` *(Full-MHD `model710–750` clean via `psi_axisym` reconstructed from `in = 1` only)* |
| **Trigger Conditions** | **Live Default** in every 3D nonlinear (`n_tor > 1`) simulation with `keep_current_prof`, heat/particle/velocity sources, `bootstrap = .true.`, or `NEO + num_neo_file`; Bug 2 whenever `abs(V_0) >= 1e-12`, `num_rot = .false.`, and $|(\psi_n - \psi_b)/\sigma_n| > 177.5$ |
| **Git Provenance** | [`cb03c07212`](https://github.com/iterorganization/JOREK/commit/cb03c07212f23076a565581b7bb07ea55cad74bc) (2021-05-18) / [`8ee2929770`](https://github.com/iterorganization/JOREK/commit/8ee2929770f1b608793bfff03c8ffea2f593e75e) (2013-06-11) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### Bug 1 (`LIVE DEFAULT`): Axisymmetric Sources & Equilibrium Profiles Evaluated at $\psi(\phi = 0)$ Instead of $\psi_{n=0}$
At [models/model600/mod_elt_matrix_fft.f90:L400-L418](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L400-L418), `eq_g(mp, var_psi, ms, mt)` is summed over **all** toroidal harmonics `in = 1, n_tor`:
$$\texttt{eq\_g}(1, \texttt{var\_psi}, m_s, m_t) = \psi(R, Z, \phi = 0) = \psi_{n=0}(R,Z) + \sum_{k=1}^{K_{\max}} \psi_{\cos,k}(R,Z).$$
Then, at [L457-L501](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_elt_matrix_fft.f90#L457-L501) (and identically at [models/model303/mod_elt_matrix_fft.f90:L326-L354](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_elt_matrix_fft.f90#L326-L354)), **outside** the toroidal-plane loop `do mp = 1, n_plane`, the code evaluates ALL axisymmetric source/equilibrium functions at `eq_g(1, var_psi, ms, mt)`:
- `current(...)` $\to$ `current_source(ms,mt)` (`L461`)
- `sources(...)` $\to$ `particle_source(ms,mt)`, `heat_source_i/e(ms,mt)`, `heat_source(ms,mt)` (`L464, L467`)
- `velocity(...)` $\to$ `V_source(ms,mt)`, `dV_dpsi_source(ms,mt)`, `dV_dz_source(ms,mt)` (`L473`)
- `density(...)`, `temperature_i/e(...)`, `temperature(...)` $\to$ `eq_zne`, `eq_zTi`, `eq_zTe`, `eq_zT` used for equilibrium bootstrap subtraction `Jb_0` (`L477-L488`)
- `neo_coef(...)` $\to$ `amu_neo_prof(ms,mt)`, `aki_neo_prof(ms,mt)` (`L493`)

and applies those `ms,mt`-only values **uniformly across every toroidal plane `mp = 1..n_plane`**.

**Mathematical Proof & Impact:**
Consider an axisymmetric tokamak equilibrium perturbed by a single $n \ge 1$ mode with amplitude $\delta\psi$ and toroidal phase $\alpha$: $\psi(R,Z,\phi) = \psi_0(R,Z) + \delta\psi(R,Z)\cos(n\phi - \alpha)$. Because $S$ is evaluated at $\phi = 0$:
$$S\bigl(\psi(\phi=0)\bigr) = S\bigl(\psi_0 + \delta\psi\cos\alpha\bigr) \approx S(\psi_0) + S'(\psi_0)\,\delta\psi\cos\alpha \quad \text{applied to ALL } \phi \in [0, 2\pi)!$$
- **Exact breaking of toroidal rotation invariance ($\phi \to \phi + \phi_0$):** Rotating the initial perturbation by $\Delta\alpha = \pi/2$ changes the toroidally averaged $n = 0$ source/current/bootstrap profiles by $S'(\psi_0)\,\delta\psi$ (e.g., a $5\%$ pedestal flux perturbation across a $\sigma = 0.05$ pedestal changes the $n = 0$ source by $\pm 50\%$ for $\alpha = 0$ vs $0\%$ for $\alpha = \pi/2$, and reverses sign for $\alpha = \pi$!).
- In nonlinear ELM, RMP, tearing-mode, and disruption simulations with large $\psi_{n>0}$, the $\phi = 0$ magnetic island/perturbation continuously biases the $n = 0$ current profile, heat/particle sources, and subtracted bootstrap current around the entire torus.
- *(Contrast Full-MHD `models/model750/mod_elt_matrix_fft.f90`, which explicitly reconstructs `psi_axisym(ms,mt)` from harmonic `in = 1` only.)*

### Bug 2: Unclamped `cosh((psi_n - psi_barrier)/sig_n)**4` Overflow (`Inf/Inf = NaN`) in `velocity()`
Unlike `density.f90:33,55` and `temperature.f90:34,56`, which clamp `psi_star = min(max((psi_n - psi_barrier)/sig_n, -40.d0), 40.d0)`, `velocity()` in [models/model600/mod_sources.f90:L150-L171](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model600/mod_sources.f90#L150-L171) and [models/model303/mod_sources.f90:L91-L112](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model303/mod_sources.f90#L91-L112) passes unclamped `psi_n` directly into:
```fortran
d3atn = - 1.d0/cosh((psi_n - psi_barrier)/sig_n)**4 / (sig_n**3) &
      * (-2.d0 + cosh(2.d0*(psi_n-psi_barrier)/sig_n) ) / (psi_bnd - psi_axis)**3
```
Since IEEE-754 `double` overflows at $\cosh(x)^4 > 1.7977\times 10^{308} \iff |x| > \frac{1}{4}\ln(2^4 \cdot 1.7977\times 10^{308}) = \mathbf{178.15}$ (and $\cosh(2x)$ overflows at $|x| > 355.2$), any sharp rotation pedestal (`sig_n = 0.005`, `psi_barrier = 0.95`, at axis `psi_n = 0` gives $|x| = 190 > 178.15$) produces `1.0 / Inf * Inf = 0.0 * Inf = NaN` (for $|x| > 355.2$) or `SIGFPE` under `-ffpe-trap=overflow` for $|x| > 178.15$.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_rmhd_022`).

---

## 3. Fix Proposals

1. Reconstruct the axisymmetric poloidal flux `psi_axisym(ms,mt)` from harmonic `in = 1` only (matching `model750`) and pass `psi_axisym(ms,mt)` instead of `eq_g(1,var_psi,ms,mt)` to `current`, `sources`, `velocity`, `density`, `temperature*`, and `neo_coef` in both `model600` and `model303` (or evaluate local `ps0` inside the `mp` loop where 3D flux-surface tracking is intended).
2. Clamp `psi_star = min(max((psi_n - psi_barrier)/sig_n, -40.d0), 40.d0)` in `velocity()` in `model600/mod_sources.f90` and `model303/mod_sources.f90` (matching `density.f90` and `temperature.f90`).
