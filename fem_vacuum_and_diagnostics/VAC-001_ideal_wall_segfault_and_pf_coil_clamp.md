# VAC-001: Free-Boundary PF Coil Clamping Sign Flip & Ideal-Wall Guaranteed SIGSEGV (`vacuum/`)

| Field | Value |
|---|---|
| **Bug ID** | `VAC-001` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — Tier 1 (Silent Sign Flip in Active PF Control; Guaranteed Crash in Ideal-Wall Mode)** |
| **Category** | Free-Boundary STARWALL / CARIDDI Vacuum Coupling (`vacuum/`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2492-L2497), [L2935-L3001](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2935-L3001), [L432](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L432); [vacuum/vacuum.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum.f90#L402); [vacuum/mod_vacuum_fields.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/mod_vacuum_fields.f90#L700-L709) |
| **Trigger Conditions** | **Bug A:** Free-boundary PF active feedback coil hitting `I_coils_max(i)`. **Bug B:** `freeboundary = .true.` with `resistive_wall = .false.` (ideal wall). **Bug C:** Vacuum-region synthetic diagnostics (`vacuum_plasma_fields`) |
| **Git Provenance** | [`9059e01c8`](https://github.com/iterorganization/JOREK/commit/9059e01c87d8287f3ab78ad3ac34245e199ad896) (2020-11-18 — coil clamp); [`990f95de0`](https://github.com/iterorganization/JOREK/commit/990f95de02b504b9a883b430d80e01b342a3d4a0) (2024-08-14 — `vacuum_plasma_fields`) |

---

## 1. Detailed Bug Descriptions & Mathematical Proofs

### Bug A: Active PF Coil Current Limit Clamping Flips Sign & Violates `I_coils_max` ([vacuum/vacuum_response.f90:L2492-L2497](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2492-L2497))
```fortran
! vacuum/vacuum_response.f90:2492-2497 (BUGGY!)
do i=1, n_coils
  if ( abs( I_coils(i) + delta_Icoils_0(i)) .gt. I_coils_max(i) ) &
      delta_Icoils_0(i) = ( I_coils(i) + delta_Icoils_0(i) ) / abs( I_coils(i) + delta_Icoils_0(i)) &
                          * I_coils_max(i) - ( I_coils(i) + delta_Icoils_0(i) )   ! BUG: subtracted delta_Icoils_0(i) too!
  I_coils(i) = I_coils(i) + delta_Icoils_0(i)
end do
```

**Algebraic Proof:** Let $I = \texttt{I\_coils(i)}$, $\delta = \texttt{delta\_Icoils\_0(i)}$, $I_{\text{new}} = I + \delta$, and $s = \text{sign}(I_{\text{new}}) \in \{-1, +1\}$. When $|I_{\text{new}}| > I_{\max}$:
- Required increment to clamp $I_{\text{clamped}} = I + \delta_{\text{clamped}} = s I_{\max}$:
  $$\delta_{\text{clamped}} = s I_{\max} - I.$$
- What `L2494-L2495` actually sets:
  $$\delta_{\text{bug}} = s I_{\max} - (I + \delta) = s I_{\max} - I - \delta.$$
- Plugging into `L2496` (`I_coils(i) = I + delta_bug`):
  $$I_{\text{final}}^{\text{bug}} = I + (s I_{\max} - I - \delta) = \mathbf{s I_{\max} - \delta} \neq s I_{\max}!!$$
- **Concrete example:** $I = 0$, $\delta = +5000\,\text{A}$, $I_{\max} = 1200\,\text{A}$ ($s = +1$):
  - Expected: $I_{\text{final}} = +1200\,\text{A}$.
  - Actual: $I_{\text{final}}^{\text{bug}} = 1200 - 5000 = \mathbf{-3800\,\text{A}}$ (**opposite sign** and **$3.17\times$ above `I_coils_max`**!).
  - Worse: in active vertical-position control, flipping the coil sign turns negative feedback into **positive feedback**, accelerating a VDE!

### Bug B: Guaranteed SIGSEGV in Ideal-Wall Free-Boundary Mode ([vacuum/vacuum_response.f90:L2935-L3001](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2935-L3001))
`response_m_e` and `response_m_j` are allocated only inside `matrix_multiplication` (`L991`), which is called only in `if (resistive_wall)`. In the `else ! (Ideal wall)` branch (`L2990–L2999`), both unallocated allocatables are assigned, sliced, and passed to `MPI_Allreduce` $\implies$ immediate SIGSEGV on step 0.

### Bug C: MPI Type Width Mismatches & Boundary Triangle Indexing
- `vacuum_response.f90:L432`: broadcasts 64-bit `MPI_OFFSET_KIND` `disp` (`L369`) as 32-bit `MPI_INTEGER` (non-root ranks keep matching high 32 bits when adding array sizes at `L501`, so it only fails if a 4 GiB boundary falls inside a root-only header read; still should be `MPI_OFFSET`).
- `vacuum.f90:L402`: broadcasts 4-byte `integer :: axis_position_ts%len` (`L180`) as 8-byte `MPI_DOUBLE_PRECISION` (on x86_64 the extra 4 bytes land in alignment padding before the 8-byte-aligned allocatable descriptor so there is no practical corruption today, but still UB/worth fixing).
- `mod_vacuum_fields.f90:L706-L707`: uses `node%x(1, i_bas, 1:2)` instead of `direction(i_vertex, i_bas)` when constructing boundary triangles (`direction(:,2) = 3` on even sides).

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_vac_001`).

---

## 3. Impact Analysis

- **Affected studies (`2020–2026`):** Free-boundary active vertical-position control / VDE mitigation runs **only if** PF coil current limits `I_coils_max` were actually exceeded during the run; post-Aug-2024 synthetic magnetic diagnostics using `vacuum_plasma_fields`. Ideal-wall crash is loud (cannot silently corrupt results).

---

## 4. Fix Proposal

```diff
--- a/vacuum/vacuum_response.f90
+++ b/vacuum/vacuum_response.f90
@@ -2492,6 +2492,6 @@
     do i=1, n_coils
       if ( abs( I_coils(i) + delta_Icoils_0(i)) .gt. I_coils_max(i) ) &
           delta_Icoils_0(i) = ( I_coils(i) + delta_Icoils_0(i) ) / abs( I_coils(i) + delta_Icoils_0(i))&
-                                  *I_coils_max(i) - ( I_coils(i) + delta_Icoils_0(i) )
+                                  *I_coils_max(i) - I_coils(i)
       I_coils(i) = I_coils(i)  + delta_Icoils_0(i)
     end do
```
Also allocate `response_m_e`/`response_m_j` before the `if (resistive_wall)` split, change `MPI_INTEGER` $\to$ `MPI_OFFSET` at `vacuum_response.f90:L432`, change `MPI_DOUBLE_PRECISION` $\to$ `MPI_INTEGER` at `vacuum.f90:L402`, and index `node%x(1, direction(i_vertex, i_bas), 1:2)` in `mod_vacuum_fields.f90:L706-L707`.
