# VAC-005: Free-boundary equilibrium can overrun sparse storage, misaddress PF currents and reuse a positioned file

| Field | Value |
|---|---|
| **Bug ID** | `VAC-005` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **Severe — T1** |
| **Category** | Free-Boundary Equilibrium & STARWALL/CARIDDI Coupling (`vacuum/vacuum_equilibrium.f90`, `core/mod_startup_teardown.f90`) |
| **Affected File(s)** | [models/mod_poiss.f90:123-217](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L123-L217), [vacuum/vacuum_equilibrium.f90:28-75](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L28-L75), [vacuum/vacuum_equilibrium.f90:222-337](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L222-L337), [vacuum/vacuum_equilibrium.f90:354-367](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L354-L367) |
| **Affected Models** | Tokamak free-boundary equilibrium using STARWALL or COIL_FIELD |
| **Trigger Conditions** | Free-boundary equilibrium with explicit eight-point cubic quadrature, a shifted PF block, repeated COIL_FIELD reads without reconnection, or uninitialized worker geometry. |
| **Git Provenance** | [`2200cc5fe2`](https://github.com/iterorganization/JOREK/commit/2200cc5fe2e4aea8172eb98b9590234b2fbb1dcd) (2012-04-17), [`82ff7f30d1`](https://github.com/iterorganization/JOREK/commit/82ff7f30d17939ab6a03b4ff5a0b7c63e6f00908) (2017-03-30), [`7fb3eecf98`](https://github.com/iterorganization/JOREK/commit/7fb3eecf98342346a0402ee70b4df1658959defb) (2017-11-29), [`544eb3d4a3`](https://github.com/iterorganization/JOREK/commit/544eb3d4a3f183a23f81e4ffd4996df75a7e410d) (2018-08-02) |

---

## 1. Findings

### 1.1 Quadrature storage

[Grad–Shafranov assembly](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L458-L470) appends to the actual volume count. For $E$ boundary elements, $B$ listed boundary nodes and $g$ Gauss points, [the nested loops](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L245-L324) insert $4g\times4\times2B$ triplets per element. The [reserve](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L185-L188) is $128B^2$. Unrefined tokamak elements fill their volume allocation, including both extra blocks for Newton. [Skipped parents](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/mod_poiss.f90#L271-L277) can leave slack and [boundary nodes can repeat](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/grids/mod_boundary.f90#L198-L209).

With $E=B=100$ and no slack, four points fit. Eight require 1,280,000 additional slots per array, 10.24 MB for values alone. A bounds-checked extraction of the eight loops with $E=B=4$ filled 2,048 slots at four points and failed at index 2,049 at eight.

[The build](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/defaults.mk#L228-L232) normally selects eight points above cubic order. However, [vacuum initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L516-L518) enables `freeboundary` for `freeboundary_equil` [before checks](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L245-L283). [Startup rejects higher order](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_startup_teardown.f90#L188-L197) even with the former flag initially false. Explicit `GAUSS_ORDER=8` with cubic basis bypasses this order test.

### 1.2 Coil mapping

[Initialization](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L154-L169) and [field evaluation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L222-L231) use the PF offset. [Feedback](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_equilibrium.f90#L354-L367) writes local index $i$ for amplitudes above $10^{-6}$ in magnitude. With two PF coils starting at slot 2, updating both overwrites slot 1 and assigns coil 2's result to coil 1. Disjoint blocks miss all changes. The [response supplies offsets](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L626-L650). No specific nonunit regression offset is established. The PF block starts at 1 for COIL_FIELD. [Feedback factors](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L331-L348) update during scheduled Picard iterations.

### 1.3 Reopening unit 60

Fresh axisymmetric COIL_FIELD runs can [import during setup](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L398-L449) and [again before stepping](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/jorek2_main.f90#L502-L508). Unit 60 remains positioned after the Psi data. [Wall output](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2333-L2339) normally reuses it but skips under `vacuum_min` or `CARIDDI_mode`. A GNU Fortran 15.2 formatted-file probe ending at the last record returned read statuses 0 then −1 after reopening, then 0 after closing and reopening.

### 1.4 MPI

[Initial grid construction](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/core/mod_initial_grid.f90#L43-L77) runs on root. [Allocation](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/data_structure.f90#L225-L258) leaves worker geometry and indices undefined before [node broadcast](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/models/equilibrium.f90#L759-L761). All ranks evaluate geometry, but only root uses the prefactor. Traps are possible. [Matrix nnz defaults to zero](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/datatypes/mod_sparse_matrix.f90#L25).

## 2. Repair

Size from actual loop bounds or sum quadrature before insertion. Map PF indices, close the input and retain collective reductions while restricting geometry to root.

## 3. Git history

[`2200cc5fe2`](https://github.com/iterorganization/JOREK/commit/2200cc5fe2e4aea8172eb98b9590234b2fbb1dcd) (2012-04-17) introduced the unclosed reader. [`82ff7f30d1`](https://github.com/iterorganization/JOREK/commit/82ff7f30d17939ab6a03b4ff5a0b7c63e6f00908) (2017-03-30) corrected the PF slice but left vertical feedback unshifted. [`7fb3eecf98`](https://github.com/iterorganization/JOREK/commit/7fb3eecf98342346a0402ee70b4df1658959defb) (2017-11-29) removed root guards. [`544eb3d4a3`](https://github.com/iterorganization/JOREK/commit/544eb3d4a3f183a23f81e4ffd4996df75a7e410d) (2018-08-02) enabled eight points with the existing reserve. [`acff3445cc`](https://github.com/iterorganization/JOREK/commit/acff3445cc0b8cdf242c2159e6c4978e4c8ef5f5) (2021-12-01) repeated the indexing for radial feedback.
