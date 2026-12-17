# PART-025: Coupled Kinetic–Fluid `epf` Hardcoded `charge = 1` (`2×` Fusion-$\alpha$ Error) & `n_phi_planes = 1` $\delta(\phi)$ Collapse, Multi-Patch `mod_edge_elements` Heap OOB Read & Clockwise Negative `s_edge`, and `mod_uncoupled_projection` OpenMP Race

| Field | Value |
|---|---|
| **Bug ID** | `PART-025` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1 (`LIVE` Coupled Kinetic–Fluid Pipeline `kinetic_main`: Flagship `epf` Init Hardcodes `charge = 1` [`2×` Error in $\Omega_c, \rho_L, \mathbf{v}_D$ for Fusion $\alpha$-Particles $\text{He}^{2+}$] and Collapses 100% of Markers to Single Plane $\phi = 2\pi$ When `n_phi_planes = 1`; Multi-Patch `tools/mod_edge_elements.f90` Triggers Guaranteed Heap OOB Read `this%patch(i)%xyz(:, j)` for Patch `i >= 2` + Non-Conformable Slice + Swapped `n_rows`/`n_cols` + Clockwise Negative `s_edge`; `mod_uncoupled_projection` Accumulates Shared `integral_weights(index_rhs)` Inside OpenMP Without `atomic`)** |
| **Category** | Coupled Kinetic–Fluid `epf` Initialization, Wall Edge-Element Mesh, & OpenMP Projection (`particles/`, `tools/mod_edge_elements.f90`) |
| **Affected File(s)** | [particles/initialisers/mod_particle_group_init.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_particle_group_init.f90#L131-L135); [particles/initialisers/mod_import_experimental_dist.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_import_experimental_dist.f90#L285); [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1029-L1036), [L1181-L1186](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1181-L1186), [L1354](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1354); [tools/mod_edge_elements.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_edge_elements.f90#L262), [L324](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_edge_elements.f90#L324), [L346](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_edge_elements.f90#L346), [L381](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_edge_elements.f90#L381); [particles/diagnostics/mod_uncoupled_projection.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L852), [L1049](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/diagnostics/mod_uncoupled_projection.f90#L1049) |
| **Affected Models** | All coupled kinetic–fluid (`kinetic_main` `epf`/`ncs`/`ics`) simulations *(strictly distinct from `PART-007`, `PART-008`, `PART-011`, `PART-012`, & `DIAG-001`)* |
| **Trigger Conditions** | **Bug 1:** Flagship `kinetic_main` `epf` with $Z \neq 1$ (fusion $\alpha$-particles $\text{He}^{2+}$ / $^3\text{He}^{2+}$) or `n_phi_planes = 1`. **Bug 2:** Multi-patch wall VTK/projection (`n_patches >= 2`: double-null, divertor dome, `discont_corner = .true.`) or clockwise wall elements (`direction == -1`). **Bug 3:** Multi-thread OpenMP uncoupled particle projection |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

### 1.1 Flagship `kinetic_main` `epf` Initialization: Hardcoded `charge = 1` & `n_phi_planes = 1` $\delta(\phi)$ Collapse (`mod_particle_group_init.f90:L131-L135`, `mod_import_experimental_dist.f90:L285`, `mod_initialiser_functions.f90:L1029-L1036, L1181-L1186, L1354`)
1. **Hardcoded `charge = 1` (`mod_particle_group_init.f90:L134`, `mod_import_experimental_dist.f90:L285`):**
   Both the Maxwellian `epf` path (`charge = 1`) and experimental distribution import (`L285`) ignore `config%Z` completely! For fusion $\alpha$-particles ($\text{He}^{2+}, Z = 2$) or $^3\text{He}^{2+}$ ICRH minorities, **100% of markers are initialized with $q = +1e$ instead of $+2e$** — introducing a **`2×` error** in cyclotron frequency $\Omega_c$, Larmor radius $\rho_L$, magnetic drift $\mathbf{v}_D \propto 1/q$, and TAE/fishbone resonance frequencies!
2. **100% $\delta(\phi)$ collapse for `n_phi_planes = 1` (`mod_particle_group_init.f90:L135`, `mod_initialiser_functions.f90:L1030, L1183, L1354`):**
   `L135` unconditionally passes `n_phi_planes_in = config%n_phi_planes`. Inside `initialise_particles_maxwell_phiplanes`, `present(n_phi_planes_in)` forces `init_phiplanes = .true.` even when `n_phi_planes = 1`, which restricts the base random angle to `[0.d0, 0.d0]` and adds `TWOPI / 1` once — collapsing **100% of energetic-particle markers onto the single poloidal plane $\phi = 2\pi$** instead of uniform $[0, 2\pi)$!

### 1.2 Multi-Patch `tools/mod_edge_elements.f90`: Guaranteed Heap OOB Read, Non-Conformable Slice, Swapped `n_rows`/`n_cols`, & Clockwise Negative `s_edge` (`L262, L324, L346, L381`)
1. **Guaranteed multi-patch heap OOB read (`L346`):** Inside `write_vtk_projection`, the loop `do j = nnos + 1, nnos + nnos_i` indexes **`this%patch(i)%xyz(:, j)`** instead of `j - nnos`! On **every** patch `i >= 2` (double-null, divertor dome, or `discont_corner = .true.`), `j` exceeds `size(this%patch(i)%xyz, 2)` and reads past the end of the heap array (`SIGSEGV` / garbage coordinates).
2. **Non-conformable array slice (`L324`):** `L324` omits `nnos_i +` in the upper slice bound when packing connectivity across patches, triggering a non-conformable array assignment (`-fcheck=bounds` abort / heap corruption).
3. **Swapped dimensions (`L381`):** `L381` uses `n_rows` where `n_cols` is required.
4. **Clockwise negative local coordinate (`L262`):** For clockwise wall elements (`direction == -1`), `L262` sets `s_edge = -s_edge < 0` instead of `1.d0 - s_edge`, producing a negative `i_elm_edge` index on wall hits!

### 1.3 OpenMP Data Race on Shared `integral_weights` (`particles/diagnostics/mod_uncoupled_projection.f90:L852, L1049`)
Inside the `!$omp parallel do` element loop (`L852`), multiple threads concurrently accumulate into the shared nodal array `integral_weights(index_rhs)` (`L1049`) at shared mesh vertices **without `!$omp atomic`**, causing non-deterministic lost updates in particle projection normalization weights.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_part_025`).

---

## 3. Fix Proposals

1. Pass `charge = config%Z` at `mod_particle_group_init.f90:134` and `config%Z` into `mod_import_experimental_dist.f90:285`; set `init_phiplanes = (n_phi_planes > 1)` in `mod_initialiser_functions.f90:1030`.
2. In `tools/mod_edge_elements.f90`: set `s_edge = 1.d0 - s_edge` (`L262`), include `nnos_i +` in the upper slice bound (`L324`), index `this%patch(i)%xyz(:, j - nnos)` (`L346`), and replace `n_rows` with `n_cols` (`L381`).
3. Guard `integral_weights(index_rhs) = integral_weights(index_rhs) + ...` at `mod_uncoupled_projection.f90:1049` with `!$omp atomic update`.
