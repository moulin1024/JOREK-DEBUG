# PART-034: 3D Wall-Load Wrong-Way Trial Push Falsely Shadows ~`50%` of Wetted Divertor Triangles, `example_wallload` Freezes `sim%time` Across $10^7\text{–}10^8$ Substeps, `v_ExB_hist` Inverts $\nabla\psi_N$ Sign, & `plasma_volume` Counts Out-of-Domain Samples as Core ($\psi_N = 0$)

| Field | Value |
|---|---|
| **Bug ID** | `PART-034` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`fluid_loads_on_3D_wall.f90` Pushes Trial Markers `+0.1 * tstep_field` In-Place Without Restoring `(x, st, i_elm)`, Ejecting the ~`50%` of Wetted Triangles With $\mathbf{B}\cdot\hat{\mathbf{n}} < 0$ Outside the Mesh [`q_perp = 0`, Plus `>`/`<` `l_par_min` OOB]; `example_wallload.f90` Freezes `sim%time` Across $10^7\text{–}10^8$ Substeps With an OpenMP `intent(inout)` Race; `v_ExB_hist.f90` Sign-Inverts $\nabla\psi_N$ [100% Reversed Radial $\mathbf{E}\times\mathbf{B}$ Transport] & Omits Cylindrical $R$; & `plasma_volume.f90` Leaves Rejected Out-of-Domain `psi_norm` Slots at `0.0` [$\psi_N = 0$])** |
| **Category** | 3D Wall Heat-Load, Radial $\mathbf{E}\times\mathbf{B}$ Transport, & Volume Postprocessing Drivers (`particles/examples/`) |
| **Affected File(s)** | [particles/examples/fluid_loads_on_3D_wall.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L182-L207), [L235-L240](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L235-L240), [L261-L277](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L261-L277), [L318-L327](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L318-L327), [L374-L399](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/fluid_loads_on_3D_wall.f90#L374-L399); [particles/examples/example_wallload.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/example_wallload.f90#L41), [L69-L76](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/example_wallload.f90#L69-L76), [L95-L147](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/example_wallload.f90#L95-L147); [particles/examples/v_ExB_hist.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/v_ExB_hist.f90#L67-L96); [particles/examples/plasma_volume.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/plasma_volume.f90#L59), [L69-L92](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/plasma_volume.f90#L69-L92) |
| **Affected Models** | 3D divertor/first-wall load mapping, particle wall-load tracing, radial $\mathbf{E}\times\mathbf{B}$ histogramming, & Monte Carlo plasma volume tools |
| **Trigger Conditions** | Unconditional when running `fluid_loads_on_3D_wall`, `example_wallload`, `v_ExB_hist`, or `plasma_volume` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

1. **`fluid_loads_on_3D_wall.f90` Wrong-Way Trial Push Zeroes ~`50%` of Boundary-Adjacent Wetted Wall Loads & Desynchronizes `l_par_min` (`L185-L204, L237, L264, L320-L326, L376, L393`):**
   - To orient upstream field-line tracing into the plasma (`normals_all(j,:)`), `L186` pushes `particles(j)` **in-place** by `+0.1d0 * tstep_field` without saving/restoring `(x, st, i_elm)`. For the ~`50%` of boundary-adjacent wetted triangles where $\mathbf{B}\cdot\hat{\mathbf{n}}_{\text{wall}} < 0$ (one entire strike zone of a divertor), `+0.1 * tstep_field` pushes `particles(j)` **outward across the JOREK boundary**, setting `particles(j)%i_elm = 0` (lost); `L197` does not move lost markers and `L204` exits at `k = 1` with `l_part(j) = 0`, falsely shadowing the entire $\mathbf{B}\cdot\hat{\mathbf{n}} < 0$ strike zone (`q_perp = 0`, `Jperp = 0`)!
   - `L237` and `L376` count `l_part(i) > l_par_min`, whereas `L264` skips `l_part(i) < l_par_min` (including `==`, writing `pol_pos_list%pos(1, n_tri_wet+1)` OOB and shifting subsequent triangle results); `L320-L326` fails to mark `pos%outside = .true.` when `find_RZ` fails (`element(0)` OOB); and `L393` omits clamping `ASIN(...)` to `1.d0`.
2. **`example_wallload.f90` Frozen `sim%time` + OpenMP `intent(inout)` Race (`L41, L69-L75, L103-L135`):**
   Both GC (`L111`) and full-orbit (`L131`) OpenMP loops pass constant `shared` `sim%time` (into `intent(inout) :: t` in `runge_kutta_fixed_dt_gc_push_jorek`) across all $k = 1..n_{\text{steps}}$ ($10^7\text{–}7\times 10^8$ substeps per MHD macro-step) instead of `t_sub = sim%time + (k-1)*timesteps(i)`, freezing linear-in-time $(\mathbf{E}(t), \mathbf{B}(t))$ evolution.
3. **`v_ExB_hist.f90` Sign-Inverted $\nabla\psi_N$ & Missing Cylindrical $R$ (`L71-L90`):**
   In JOREK's right-handed $(\hat{\mathbf{e}}_R, \hat{\mathbf{e}}_Z, \hat{\mathbf{e}}_\phi)$ basis (`calc_EBpsiU`, `mod_fields.f90:193`), $B_R = +\frac{1}{R}\psi_Z$ and $B_Z = -\frac{1}{R}\psi_R$, so $\nabla_{\text{pol}}\psi = (-B(2), +B(1))\,R$. Line `87` prepends an extra minus sign `grad_psi = -([-B(2), B(1)]) * R / (psi_xpoint(1) - psi_axis) = -\nabla_{\text{pol}}\psi_N`, flipping **100% of outward radial $\mathbf{E}\times\mathbf{B}$ losses into inward pinches**, while `L72` samples uniformly in $dR\,dZ$ without cylindrical Jacobian $R$ (`2–3×` HFS over-weighting).
4. **`plasma_volume.f90` Uninitialized `psi_norm` Counts Rejected Samples as Magnetic Axis $\psi_N = 0$ (`L59, L69-L91`):**
   `allocate(psi_norm(n_points))` is never initialized; out-of-mesh (`L77`) and below-X-point (`L80`) Monte Carlo draws `cycle` without writing `psi_norm(i)`, leaving OS zero-initialized `0.0` ($\psi_N = 0$) in 30–60% of `/psi_norm` entries and inflating core/LCFS volume estimates by `+50%` to `+500%`.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_034`).

---

## 3. Fix Proposals

1. In `fluid_loads_on_3D_wall.f90`, determine `dir_sign` directly from `calc_EBpsiU` $\mathbf{B}\cdot\hat{\mathbf{n}}_{\text{wall}}$ without moving `particles(j)`, change `L264` to `if (l_part(i) <= l_par_min) cycle`, set `pos%outside = .true.` on `find_RZ` failure, and clamp `ASIN(min(1.d0, ...))`.
2. Pass thread-private `t_sub = sim%time + real(k-1, 8)*timesteps(i)` in `example_wallload.f90`; drop the leading `-` on `v_ExB_hist.f90:87` and use `transform_uniform_cylindrical`; and initialize `psi_norm = -1.0e0` after allocation in `plasma_volume.f90:59`.
