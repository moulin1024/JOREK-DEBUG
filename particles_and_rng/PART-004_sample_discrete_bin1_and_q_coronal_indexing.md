# PART-004: `sample_discrete` Unreachable Bin 1 + `q_coronal` 0-Index/1-Index Charge-State Shift and Missing `central_density`

| Field | Value |
|---|---|
| **Bug ID** | `PART-004` |
| **Status** | Open (Confirmed in `upstream/develop` `963d5790a`) |
| **Severity** | **Low/Medium — Latent Code Defect (All 3 Defects Real, But No In-Tree Caller Passes Optional `cor`)** |
| **Category** | Sampling Utility & Kinetic Impurity Initialization (`tools/`, `particles/`) |
| **Affected File(s)** | [tools/mod_sampling.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_sampling.f90#L384-L406); [particles/initialisers/mod_initialiser_functions.f90](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1758-L1777) |
| **Trigger Conditions** | **Latent in-tree:** `q_coronal` is only entered when optional argument `cor` is passed (`mod_initialiser_functions.f90:865, 1291`). **No in-tree caller passes `cor`** (`mod_particle_group_init.f90:131`, `seed_particles:33`, `test_generalised...:128`), and `sample_discrete` has no other callers. Triggers immediately if any caller wires up `cor` or calls `sample_discrete` with `size(p) >= 3`. |
| **Git Provenance** | [`88f871fd0`](https://github.com/iterorganization/JOREK/commit/88f871fd0a87daa178a38a1e0069df722c5c2dd6) (2020-10-08) |

---

## 1. Detailed Bug Description

There are **three compounding bugs** when sampling impurity charge states via `q_coronal`:

### Bug A: `sample_discrete` never returns index `1` for `size(p) >= 3` ([tools/mod_sampling.f90:L384-L406](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/tools/mod_sampling.f90#L384-L406))
```fortran
! tools/mod_sampling.f90:390-405 (BUGGY!)
split = u*c(size(p,1))
i_min = lbound(p,1)       ! Always 1 for assumed-shape dummy array p(:)
i_max = ubound(p,1)       ! = N
do i=1,size(p,1)
  i_try = (i_min + i_max)/2
  if (split .gt. c(i_try)) then
    i_min = i_try
  else
    i_max = i_try
  end if
  if (i_max - i_min .le. 1) then
    i_out = i_max         ! BUG: when i_min=1 and i_max=2, ALWAYS returns 2 — NEVER checks split <= c(1)!
    return
  end if
end do
```

### Bug B: `q_coronal` passes 0-indexed `q(0:n_Z)` to 1-indexed `sample_discrete` ([mod_initialiser_functions.f90:L1758, L1776](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/particles/initialisers/mod_initialiser_functions.f90#L1758-L1777))
```fortran
! particles/initialisers/mod_initialiser_functions.f90:1758, 1766, 1775-1776 (BUGGY!)
real*8 :: q(0:cor%n_Z)          ! 0-indexed: q(0)=neutral, q(1)=+1, ..., q(n_Z)=fully stripped
...
local_Ne = P(1) * 1d20          ! BUG C: missing `* central_density`!
...
call cor%interp(log10(local_Ne), log10(local_Te), q)
q_coronal = int(sample_discrete(q, u), 1)   ! BUG B: sample_discrete returns 1..n_Z+1, NOT 0..n_Z!!
```

---

## 2. Mathematical Derivation & Proof

### 2.1 Proof That `sample_discrete` Never Returns `1`
Let $N = \text{size}(p) \ge 3$, $c_k = \sum_{j=1}^k p_j$, and suppose $u = 0$ so `split = 0 <= c(1)`.
- Initially `i_min = 1`, `i_max = N >= 3`.
- Because `split <= c(i_try)` at every step, `i_min` stays `1` while `i_max` monotonically shrinks via `i_max = (1 + i_max)/2`.
- The loop reaches `i_min = 1, i_max = 3` $\to$ `i_try = (1+3)/2 = 2` $\to$ `i_max = 2`.
- Now `i_max - i_min = 2 - 1 = 1 <= 1` $\implies$ **`i_out = i_max = 2`**, and the function returns immediately!
- Thus **for every $u \in [0, 1]$, `sample_discrete` returns `i_out >= 2`**! All probability mass $p_1$ is silently merged into bin `2` ($P(\text{out} = 2) = p_1 + p_2$, $P(\text{out} = 1) = 0$).

### 2.2 Compounding Effect in `q_coronal`
In Fortran, passing `q(0:n_Z)` to assumed-shape `real*8, intent(in) :: p(:)` resets lower bound to `lbound(p,1) = 1`!
- So `p(1) = q(0)` (neutral), `p(2) = q(1)` (charge $+1$), ..., `p(n_Z + 1) = q(n_Z)` (charge $+Z$).
- `sample_discrete` returns an index in $\{2, 3, \dots, n_Z + 1\}$.
- Assigning it directly to `q_coronal` without `- 1`:
  1. **Every sampled charge state $q \ge 1$ is shifted UP by $+1$** ($q_{\text{true}} = 1 \to 2$, ..., $q_{\text{true}} = Z \to \mathbf{Z + 1}$ — a physically impossible charge state exceeding the nuclear atomic number $Z$, causing out-of-bounds ADAS table lookups in `mod_particle_evolution`!).
  2. **Neutral charge state $q_{\text{true}} = 0$ is mapped to $q = 2$** (shifted by $+2$!), making both $q = 0$ and $q = 1$ permanently impossible to sample!
- Meanwhile, `L1766` computes `local_Ne = P(1) * 1d20` omitting `* central_density`, shifting the density argument to `cor%interp` whenever `central_density /= 1.0`.

---

## 3. Minimal Reproduction

1. Run `python3 verification/verify_all_derivations.py` (test `verify_part_004`).
2. For Neon (`n_Z = 10`) in a cold edge plasma where $q(0) = 0.99, q(1) = 0.01, q(2..10) = 0$: `q_coronal` returns `2` with **100% probability** instead of `0` (99%) / `1` (1%)! For hot core Neon where $q(10) = 1.0$: `q_coronal` returns **`11`** ($> Z_{\text{Ne}} = 10$)!

---

## 4. Impact Analysis

- **Current production impact:** **None in-tree (latent)** — no caller in `upstream/develop` (or git history) passes the optional `cor` argument to `initialise_*`, and `sample_discrete` has no other callers.
- **Risk if activated:** Should be fixed before any caller wires up `cor` or reuses `sample_discrete` (would systematically shift sampled charge states up by $+1/+2$ and produce out-of-bounds $q = Z+1$).

---

## 5. Fix Proposal

### Fix 1: `tools/mod_sampling.f90` (`sample_discrete`)
```diff
--- a/tools/mod_sampling.f90
+++ b/tools/mod_sampling.f90
@@ -388,16 +388,19 @@
     end do
 
     split = u*c(size(p,1))
-    i_min = lbound(p,1)
-    i_max = ubound(p,1)
-    do i=1,size(p,1) ! upper bound on number of steps
+    if (split .lt. c(1)) then
+      i_out = 1
+      return
+    end if
+    i_min = 1
+    i_max = size(p,1)
+    do while (i_max - i_min .gt. 1)
       i_try = (i_min + i_max)/2
       if (split .gt. c(i_try)) then
         i_min = i_try
       else
         i_max = i_try
       end if
-      if (i_max - i_min .le. 1) then
-        i_out = i_max
-        return
-      end if
     end do
-    i_out = size(p,1) ! it must be the last one?
+    i_out = i_max
   end function sample_discrete
```

### Fix 2: `particles/initialisers/mod_initialiser_functions.f90` (`q_coronal`)
```diff
--- a/particles/initialisers/mod_initialiser_functions.f90
+++ b/particles/initialisers/mod_initialiser_functions.f90
@@ -1763,7 +1763,7 @@
   call interp_PRZ(node_list,element_list,i_elm,[5,6],2,s,t,phi,P,P_s,P_t,P_phi,R,R_s,R_t,Z,Z_s,Z_t)
 #endif
 
-  local_Ne = P(1) * 1d20                           ! plasma density [1/m^3]
+  local_Ne = P(1) * central_density * 1d20         ! plasma density [1/m^3]
   local_Te = P(2)/(2.d0*MU_ZERO*central_density*1.d20)/K_BOLTZ
 #ifdef WITH_TiTe
   local_Te = local_Te*2.d0
@@ -1773,6 +1773,6 @@
     q_coronal = 0_1
   else
     call cor%interp(log10(local_Ne),log10(local_Te),q)
-    q_coronal = int(sample_discrete(q, u),1)
+    q_coronal = int(sample_discrete(q, u) - 1, 1)  ! q is 0-indexed (0..n_Z); sample_discrete returns 1..n_Z+1
   endif
```
*(Also verify `WITH_TiTe` variable index `[5, 8]` at `L1761` against `var_rho, var_Te` for `model600`!)*
