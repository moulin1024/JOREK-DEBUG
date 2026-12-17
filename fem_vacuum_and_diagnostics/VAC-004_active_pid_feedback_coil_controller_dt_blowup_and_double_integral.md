# VAC-004: Free-Boundary Active PID Coil Controller Accumulates Full PID Output Every Step & Newton Iteration ($1/\Delta t$ Blow-Up, Unstable Double Integral, & `pos_FB_response` Bounds Overflow)

| Field | Value |
|---|---|
| **Bug ID** | `VAC-004` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Critical — Tier 1 (Active Vertical/Radial Magnetic Position Control Blows Up as $1/\Delta t$, Turns $K_I$ Into an Unstable $-180^\circ$ Double Integral, Mutates `SAVE` State $N_{\text{Newton}}\times$ per Step, & Overflows `pos_FB_response`)** |
| **Category** | Free-Boundary Vacuum & Active PF-Coil Feedback Control (`vacuum/vacuum_response.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1961), [L2432-L2497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2432-L2497); [docs/physics/model_extensions/freebound/freebnd_tools.md](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/model_extensions/freebound/freebnd_tools.md#L53-L67), [L111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/model_extensions/freebound/freebnd_tools.md#L111) |
| **Affected Models** | **All free-boundary JOREK models** using STARWALL/CARIDDI active vertical (`pos_FB_Z`) or radial (`pos_FB_R`) magnetic position feedback (`freeboundary = .true.`) |
| **Trigger Conditions** | Any active magnetic position-control simulation (`pos_FB_Z = .true.` or `pos_FB_R = .true.`) |
| **Git Provenance** | [`d95ee6e18`](https://github.com/iterorganization/JOREK/commit/d95ee6e18f7d8f3f4ce444200c7e4c3e06ce294f) (2026-08-21, `vacuum_response.f90`) & [`e6a19b417`](https://github.com/iterorganization/JOREK/commit/e6a19b41778292036940ed9a2a04ab85eae72e21) (2026-11-04, `freebnd_tools.md`) |

---

## 1. Detailed Bug Cluster & Mathematical Proofs

### 1.1 Accumulating `delta_Icoils_0 = delta_Icoils_0 + PID` Turns PID Control Into $(P/I/I^2)/\Delta t$
The official JOREK free-boundary control specification ([docs/physics/model_extensions/freebound/freebnd_tools.md:L53-L67](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/model_extensions/freebound/freebnd_tools.md#L53-L67)) defines a standard positional PID controller:
$$I_{\text{coil},i}(t_n) = I_{\text{trace},i}(t_n) + \Delta I_{\text{rst},0,i} + A_i\left[K_P e_n + K_D \frac{e_n - e_{n-1}}{\Delta t} + K_I \sum_{k=1}^n e_k\,\Delta t\right], \qquad e_n \equiv Z(t_n) - Z_0.$$

Instead, `coil_current_source` in [vacuum/vacuum_response.f90:L2432-L2497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2432-L2497) stores the restart offset in a persistent `SAVE` array `delta_Icoils_0` (`L2432-2440`) and **accumulates the full positional PID output into `delta_Icoils_0` on every call** (`L2469, L2483`) without multiplying by $\Delta t$:
```fortran
! vacuum/vacuum_response.f90:2456-2470 (identical for radial control at L2473-2484)
dZ_axis_integral = dZ_axis_integral + (ES%Z_axis - Z_0) * dt_SI
sr%pos_FB_response(index_now, 1) = pos_FB_Z_KP * (ES%Z_axis - Z_0)
sr%pos_FB_response(index_now, 2) = pos_FB_Z_KD * (ES%Z_axis - Z_p) / dt_SI
sr%pos_FB_response(index_now, 3) = pos_FB_Z_KI * dZ_axis_integral
...
delta_Icoils_0(i) = delta_Icoils_0(i) + sum(sr%pos_FB_response(index_now, 1:3)) * pos_FB_Z_amp(i)
...
sr%I_coils(i) = I_trace + delta_Icoils_0(i)   ! L2496: sums full PID over all steps k = 1..n!
```

**Exact Closed-Form Proof:**
After $n$ steps of physical step size $\Delta t = \texttt{dt\_SI}$ ($t_n = n\Delta t$), summing `pos_FB_response(k, 1:3)` over $k = 1\dots n$ yields:
1. **"Derivative" gain $K_D$ collapses by telescoping sum into proportional control $\propto 1/\Delta t$:**
   $$\sum_{k=1}^n K_D \frac{Z_k - Z_{k-1}}{\Delta t} = \mathbf{\frac{K_D}{\Delta t}\bigl(Z(t_n) - Z_0\bigr)} \quad \text{(zero damping of } \dot{Z} \text{!)}.$$
2. **"Proportional" gain $K_P$ turns into integral control $\propto 1/\Delta t$:**
   $$\sum_{k=1}^n K_P e_k = \frac{K_P}{\Delta t}\sum_{k=1}^n e_k\,\Delta t \approx \mathbf{\frac{K_P}{\Delta t}\int_0^{t_n} e(t)\,dt}.$$
3. **"Integral" gain $K_I$ turns into an unconditionally destabilizing double integral $\propto 1/\Delta t$:**
   $$\sum_{k=1}^n K_I \left(\sum_{j=1}^k e_j\,\Delta t\right) \approx \mathbf{\frac{K_I}{\Delta t}\int_0^{t_n}\!\!\int_0^{\tau} e(s)\,ds\,d\tau} \quad (-180^\circ\text{ phase lag!}).$$

Halving the simulation timestep $\Delta t \to \Delta t / 2$ **doubles ($2\times$) the physical coil current** at fixed physical time $t$ — directly explaining the unresolved warning noted in [freebnd_tools.md:L111](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/docs/physics/model_extensions/freebound/freebnd_tools.md#L111) (*"feedback results depend on time step size"*). Even for a pure step offset $e = \text{const}$ over $n = 100$ steps, the coded $K_P$ term is $100\times$ larger than specified, the coded $K_D$ term remains locked at $K_D e/\Delta t$ instead of decaying to $0$, and the coded $K_I$ term grows quadratically as $\frac{n+1}{2} K_I T e = \mathbf{50.5\times}$ the true integral response!

### 1.2 In-Place Mutation Inside `construct_matrix` Corrupts Newton Iterations & Step Retries (`L1961, L2451-L2486`)
`coil_current_source` is invoked directly inside `vacuum_matrix_build` (`L1961`) on **every** matrix assembly. Under `use_newton = .true.` (`N_Newton` assemblies per timestep) or failed/retried GMRES timesteps:
- `dZ_axis_integral`, `dR_axis_integral`, and `delta_Icoils_0` are incremented $N_{\text{Newton}}$ times per physical timestep with no rollback.
- `Z_p = ES%Z_axis` and `R_p = ES%R_axis` (`L2471, L2485`) are overwritten on Newton iteration 1, making `(ES%Z_axis - Z_p) == 0` on Newton iterations $2\dots N_{\text{Newton}}$!

### 1.3 `sr%pos_FB_response(index_now, :)` Out-of-Bounds Write (`L2451, L2456-L2460`)
`sr%pos_FB_response` is allocated as `(1 : index_start + nstep, 6)`. If `coil_current_source` is called during equilibrium/initialization (`index_now == 0`) or when variable-timestep scheduling (`tstep_n`/`nstep_n`) advances `index_now > index_start + nstep`, `sr%pos_FB_response(index_now, :)` writes **out of bounds**.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_vac_004`).

---

## 3. Fix Proposals

1. Keep `delta_Icoils_0` strictly immutable as the initial restart offset $\Delta I_{\text{rst},0}$, and compute instantaneous coil current directly from the positional PID sum:
   `sr%I_coils(i) = I_trace + delta_Icoils_0(i) + pos_FB_Z_amp(i)*sum(pid_Z(1:3)) + pos_FB_R_amp(i)*sum(pid_R(1:3))`.
2. Separate committed step-end state (`Z_prev`, `R_prev`, `dZ_int_prev`, `dR_int_prev`) from trial evaluation inside `construct_matrix` so Newton iterations and step retries are idempotent and $\Delta t$-convergent.
3. Guard `index_now >= lbound(sr%pos_FB_response, 1) .and. index_now <= ubound(sr%pos_FB_response, 1)` (reallocating on demand when adaptive stepping exceeds `index_start + nstep`).
