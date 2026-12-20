# PART-040: Particle diagnostics move the resistivity reference and misstate electrostatic energy, and optional full-orbit initialisation reverses pitch

| Field | Value |
|---|---|
| **Bug ID** | `PART-040` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Medium — T3**. The moving reference affects the resistive terms reconstructed by `E_diagnostic`. The examples are outside the default build and the production pusher paths. Direct electric-field samples are unaffected by this reconstruction. |
| **Category** | 3D Orbit, Runaway-Avalanche & Electric-Field Particle Example Drivers (`particles/examples/{orbits_3d,test_bump,E_diagnostic}.f90`) |
| **Affected File(s)** | [particles/examples/orbits_3d.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/orbits_3d.f90#L95-L215), [L280-L495](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/orbits_3d.f90#L280-L495); [particles/examples/test_bump.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/test_bump.f90#L110-L390); [particles/examples/E_diagnostic.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/E_diagnostic.f90#L60-L265) |
| **Affected Subsystem** | Standalone 3D orbit tracer (`orbits_3d`), bump-on-tail / runaway-electron collision benchmark (`test_bump`), and parallel electric-field diagnostic (`E_diagnostic`) |
| **Trigger Conditions** | Building (`make orbits_3d`, `make test_bump`, `make E_diagnostic` or `make all`) and running the programs by hand. Unconditional for the `orbits_3d` energy printout and for `E_diagnostic`; the `test_bump` items need hard-coded switches changed (`full_orbit = .true.`, L210; `jorek_data = .true.`, L211). |
| **Git Provenance** | `orbits_3d`: ψ perturbation without g″ [`564ab221f`](https://github.com/iterorganization/JOREK/commit/564ab221fe2f55d874dfe23da943df04137a313c) (2026-02-02); U perturbation and `- qom * U` [`ac552bb72`](https://github.com/iterorganization/JOREK/commit/ac552bb727692054b954bc023c4c5c28d1e3e90a) (2026-02-04); start-time call inherited from `orbits.f90` [`abe20b318`](https://github.com/iterorganization/JOREK/commit/abe20b3185efc74eea7c213d5a3dd993d8593f89) (2020-12-18); `write(113)` [`03aa09424`](https://github.com/iterorganization/JOREK/commit/03aa09424f2d4fceec1be8b57efce666a0e96c50) (2021-02-22), `write(114)` [`3c7bb6072`](https://github.com/iterorganization/JOREK/commit/3c7bb60722bb13060d267afbfb6cdc24c5e0bb80) (2021-05-10). `test_bump`: full-orbit initialisation and `0.d0` pitch [`8340c309f`](https://github.com/iterorganization/JOREK/commit/8340c309f0d2039470d538a35b3e8e827266ac59) (2022-12-16); `deallocate(ni)` [`0782cbcee`](https://github.com/iterorganization/JOREK/commit/0782cbceeb8d39257098f68a7aabce9b9234a741) (2022-12-16); conditional `ni` allocation [`a092bc322`](https://github.com/iterorganization/JOREK/commit/a092bc32221a1a3b9a48c2416c40ef1a64320b99) (2024-03-18). `E_diagnostic`: `T_ref`, `eta_T` and `J_phi − J_0` [`f8162dbf3`](https://github.com/iterorganization/JOREK/commit/f8162dbf3810039e135968e100f1553ba43dd03b) (2018-08-02, as a `.bak` file; renamed in [`f3616f210`](https://github.com/iterorganization/JOREK/commit/f3616f210be411b8ac56da7de4c7e860693c77da), 2019-05-01). |

---

## 1. Findings and scope

### Ohm’s-law reconstruction

`E_diagnostic` resets `T_ref` to the axis temperature on each snapshot (61–64). At line 114 the Spitzer multiplier is $(T_{\rm axis}(t)/T)^{3/2}$. The [model600 reference](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/model600/mod_elt_matrix_fft.f90#L1130-L1147) is fixed. With a 100-fold reduction in axis temperature relative to that reference, the moving-reference coefficient is one thousandth of the fixed-reference value at the same local T. This scales the resistive terms in `E_phi2`, `E_par2` and `E_par3`. The total field depends on the other terms as well.

The comments at lines 59 and 100 document the use of `J_phi − J_0` in the `J_phi` output. Limiter and upper-X-point cases have explicit `stop 1` guards at lines 220–228.

### Orbit energy and perturbation shape

In the [reduced field calculation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/mod_fields.f90#L177-L194), `calc_EBpsiU` already returns `U = P(2)/t_norm`. Since $\mathbf E_{\rm es}=-F_0\nabla U$, the specific potential energy is `+qom*F0*U`. The `orbits_3d` expression `-qom*U` has ratio $-1/F_0$ to that term. It enters the energy printouts and `error_W_*` at lines 236, 265, 284, 320, 373 and 395. The pushers use the field directly.

For the [parabolic perturbation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/examples/orbits_3d.f90#L95-L113) $g=A\psi_n(1-\psi_n)$, the mixed derivative is $g'\psi_{st}+g''\psi_s\psi_t$ with derivatives of $g$ taken with respect to $\psi$. Lines 102 and 112 omit the second term for the flux and potential. This changes their interpolated shape. The reduced magnetic field $(\psi_Z,-\psi_R,F_0)/R$ remains divergence-free because the mixed spatial derivatives cancel.

Line 279 passes `particle_start_time` before its assignment at line 294. A constant `sim%time` is benign for the static field. Writes to unconnected units 113 and 114 can create implicit files such as `fort.113` and `fort.114`.

### Optional `test_bump` settings

In the uniform-field full-orbit branch, `prt%p` at line 117 is Cartesian. At $\phi=0$, the positive toroidal basis points along $-\hat y$. With positive $B_\phi$, the initialized component $p_y=\xi p$ gives pitch $-\xi$, while the guiding-centre branch uses $+\xi$. The driver hard-codes `full_orbit = .false.`. The effect on an evolved distribution was not measured.

The full-orbit `jorek_data` path passes zero initial pitch at line 93. With OpenMP and `jorek_data` enabled, line 432 can deallocate an unallocated `ni` after writing HDF5 output. Separately, the full-orbit `part_screen` path at line 399 can divide by zero when `norm2(bperp)` vanishes.

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py`. `verify_part_040` checks the energy ratio for two time normalizations, fixed and moving Spitzer factors, and the optional uniform-field pitch at zero toroidal angle.

## 3. Fix Proposals

1. Supply the reference temperature used for the simulated resistivity and compare the resistive reconstruction over multiple snapshots with fixed local test data.
2. Use `+qom*F0*U` throughout the reduced-model energy diagnostics, restore both mixed derivative terms and set `particle_start_time` from the simulation time before the initial call.
3. Construct the Cartesian momentum in a field-aligned basis, pass the intended pitch in both full-orbit paths, handle zero perpendicular norm explicitly and test allocation before releasing `ni`.
