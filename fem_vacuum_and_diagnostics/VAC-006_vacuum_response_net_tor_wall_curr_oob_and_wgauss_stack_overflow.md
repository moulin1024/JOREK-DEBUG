# VAC-006: `vacuum/vacuum_response.f90` Unconditional `MPI_ALLReduce` on `net_tor_wall_curr(index_now)` Outside `if (index_now > 0)` & `wgauss_copy(4)` Stack Overflow for `GAUSS_ORDER = 6/8`

| Field | Value |
|---|---|
| **Bug ID** | `VAC-006` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Critical — T0 (`LIVE` Free-Boundary Wall-Current NULL Dereference / Index-0 Out-of-Bounds `MPI_ALLReduce` Write + Deterministic `gfortran` Stack Buffer Overflow in `wgauss_copy(4)` Whenever `GAUSS_ORDER = 6` or `8`)** |
| **Category** | Free-Boundary STARWALL/CARIDDI Vacuum Coupling (`vacuum/vacuum_response.f90`) |
| **Affected File(s)** | [vacuum/vacuum_response.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1938-L1940), [L1995-L2005](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L1995-L2005), [L2085-L2096](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2085-L2096), [L2592-L2604](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/vacuum/vacuum_response.f90#L2592-L2604) |
| **Affected Models** | **All JOREK models** coupled to STARWALL (`freeboundary = .true.`, `.not. CARIDDI_mode .and. .not. vacuum_min`) |
| **Trigger Conditions** | **Bug 1:** Any STARWALL free-boundary equilibrium/initialization pass with `index_now == 0` (e.g. `nstep == 0` or pre-step evaluation). **Bug 2:** Any free-boundary run compiled with `gfortran` (`__GFORTRAN__`) and `n_order >= 5` (`GAUSS_ORDER = 6` or `8`). |
| **Git Provenance** | STARWALL vacuum-response coupling (`vacuum/vacuum_response.f90`, [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |

---

## 1. Detailed Bug Analysis & Proofs

### 1.1 Unconditional `MPI_ALLReduce` on `net_tor_wall_curr(index_now)` Placed Outside `if (index_now > 0)` (`L2592-L2603`)
```fortran
! vacuum/vacuum_response.f90:2593-2603
 2593:     if ( (.not. allocated(net_tor_wall_curr)) .and. (index_start+nstep >0) ) then
 2594:       allocate( net_tor_wall_curr(index_start+nstep) )
 2595:       net_tor_wall_curr(:) = 0.d0
 2596:     end if
 2597:     if (.not. CARIDDI_mode .and. .not. vacuum_min) then
 2598:       if (index_now>0) then
 2599:         k2 = sr%ncoil + 1
 2600:         net_tor_wall_curr(index_now) = sum(sr%s_ww%loc_mat(k2,:) * wall_curr(sr%s_ww%ind_start:sr%s_ww%ind_end))
 2601:       endif
 2602:       call MPI_ALLReduce(MPI_IN_PLACE, net_tor_wall_curr(index_now),1 ,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 2603:     endif
```
The author explicitly guarded the local wall-current write with `if (index_now > 0)` (`L2598-2601`), yet placed `MPI_ALLReduce(MPI_IN_PLACE, net_tor_wall_curr(index_now), ...)` **one line below `endif` (`L2602`)**!
- **Case A (`index_start + nstep == 0`, e.g., equilibrium-only `nstep = 0` run):** `net_tor_wall_curr` is **never allocated** (`L2593` is false), so `L2602` passes a **NULL / unallocated pointer** to `MPI_ALLReduce` $\to$ immediate `SIGSEGV`!
- **Case B (`index_start + nstep > 0` and `index_now == 0`):** `net_tor_wall_curr` is 1-based (`1:index_start+nstep`), so `net_tor_wall_curr(0)` passes an **out-of-bounds address 8 bytes before the heap allocation** to `MPI_ALLReduce(MPI_IN_PLACE, ...)` $\to$ deterministic Fortran bounds crash under `DEBUG=1` and silent heap-metadata corruption (glibc/malloc header overwrite) in release builds!

### 1.2 Hardcoded `wgauss_copy(4)` Stack Buffer Overflow for `GAUSS_ORDER = 6` or `8` Under `__GFORTRAN__` (`L1938-1940`, `L1999`, `L2090`)
```fortran
! vacuum/vacuum_response.f90:1938-1940
#ifdef __GFORTRAN__
    real*8 :: wgauss_copy(4)
#endif
! L1999 (and identically L2090):
    wgauss_copy = wgauss
```
The global quadrature weight array `wgauss` has length `n_gauss` (`4` for `n_order = 3`, `6` for `n_order = 4/5`, `8` for `n_order = 5/7` with `-DGAUSS_ORDER=8`), whereas `wgauss_copy` is hardcoded to static stack size `4`! Whenever JOREK is compiled with `gfortran` (`__GFORTRAN__`) and `n_gauss > 4` (`GAUSS_ORDER = 6` or `8`), `wgauss_copy = wgauss` writes **16–32 bytes past the end of the stack array `wgauss_copy(4)`** (stack-smashing adjacent locals `i_start_pf`, `i_end_pf`, `i_resp_old`, or aborting immediately under `-fcheck=bounds`!). *(Companion to [VAC-005](VAC-005_vacuum_equil_gauss8_heap_overflow_vfb_coil_offset_eof_and_uninit.md)'s `vacuum_equilibrium.f90` `GAUSS_ORDER=8` heap overflow.)*

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_vac_006`), which verifies both the `index_now == 0` NULL/index-0 violation at `L2593-2603` and the `n_gauss = 6, 8 > size(wgauss_copy) = 4` stack overflow.

---

## 3. Fix Proposals

1. Move `call MPI_ALLReduce(MPI_IN_PLACE, net_tor_wall_curr(index_now), ...)` (`L2602`) **inside** `if (index_now > 0)` (and assert `allocated(net_tor_wall_curr)` and `index_now <= size(net_tor_wall_curr)`).
2. Change `real*8 :: wgauss_copy(4)` (`L1939`) to `real*8 :: wgauss_copy(n_gauss)` (matching `wgauss(n_gauss)` for all `GAUSS_ORDER` values).
