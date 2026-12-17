# STEL-001: Code-Generator Operator Precedence Bug Drops $B_v^2$ From `vpar2` & `v2` in `model183` ($-82\%$ to $-96\%$ Advection Loss & 100% Mirror-Force Loss)

| Field | Value |
|---|---|
| **Bug ID** | `STEL-001` |
| **Status** | Open (Confirmed in `upstream/develop` `e0b2b812d`) |
| **Severity** | **Critical — Tier 1 (Unconditional $-82\text{–}96\%$ Parallel Advection Attenuation, Lost Mirror Force, & Broken Energy Conservation)** |
| **Category** | Stellarator JOREK3D Code Generator (`models/mod_semianalytical.f90`, `models/model183/`) |
| **Affected File(s)** | [models/mod_semianalytical.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_semianalytical.f90#L796-L809); [models/model183/mod_equations.f90](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_equations.f90#L209-L227) |
| **Affected Models** | `model183` (every simulation with `with_vpar = .true.` or `INCLUDE_ADDITIONAL_TERMS`) |
| **Trigger Conditions** | Unconditional in `model183` whenever `with_vpar = .true.` (active in 4 of 6 W7-A `model183` regtests: `w7a_interchange_vpar_183`, `w7a_interchange_2T_vpar_183`, `w7a_sbc_dirichletT_183`, `w7a_sbc_localT_dT_183`; no W7-X regtests exist in-tree) |
| **Git Provenance** | [`bdded7fe41`](https://github.com/iterorganization/JOREK/commit/bdded7fe41b19cff09cdbfbb8392e8c20c6ea62c) (2020-01-28) |

---

## 1. Detailed Bug Description

In [models/mod_semianalytical.f90:L796-L809](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/mod_semianalytical.f90#L796-L809), `gencode` emits `expr%factcode` and `expr%addcode` **without enclosing parentheses**:

```fortran
! models/mod_semianalytical.f90:804-809 (BUGGY on L807-808!)
  res = "(" // trim(gencode(expr%operand1,varname)) // expr%oprtr // trim(gencode(expr%operand2,varname)) // ")"
endif
if (allocated(expr%factcode)) res = expr%factcode // "*" // res
if (allocated(expr%addcode))  res = res // " + " // expr%addcode   ! BUG: NO PARENTHESES!
```

Then in [models/model183/mod_equations.f90:L209, L212, L224, L227](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_equations.f90#L209-L227):
```fortran
vpar2      = vpar0*vpar0*(Bv2*(1.0 + inprod(Psi0,Psi0)))
vpar2_vpar = 2.d0*vpar0*vpar*(Bv2*(1.0 + inprod(Psi0,Psi0)))
```

---

## 2. Mathematical Derivation & Proof

1. `1.0 + inprod(Psi0, Psi0)` calls `addnexpr`, attaching `addcode = "0.100000E+01"` to the `inprod` node.
2. `gencode` returns `(<inprod>) + 0.100000E+01` without outer parentheses.
3. Multiplying by `Bv2` emits:
   ```fortran
   (eq(var_Bv2,0,0,0,:)*(<inprod>) + 0.100000E+01)
   ```
   Because `*` binds tighter than `+` in Fortran, this evaluates to:
   $$\texttt{vpar2}_{\text{bug}} = v_\parallel^2\left(B_v^2 |\nabla_\perp \Psi_0|^2 + \mathbf{1.0}\right) \neq v_\parallel^2 B^2 = v_\parallel^2 B_v^2\left(1 + |\nabla_\perp \Psi_0|^2\right)!!$$
4. In the parallel momentum equation (`mod_equations.f90:480-488`), the time derivative $\rho B^2 \partial_t v_\parallel$ uses the exact precomputed `B2 = Bv2 + Bv2*inprod(Psi0,Psi0)`, while the entire nonlinear advection and mirror-force Bernoulli term $\frac{1}{2}\rho\mathbf{B}\cdot\nabla(\texttt{vpar2})$ uses buggy `vpar2`!
5. For $\Psi_0 = 0$ (where $B = B_v$ and physical parallel speed is $u_\parallel = v_\parallel B_v$), the exact parallel momentum equation in $v_\parallel$ is
   $$\rho B_v \frac{\partial v_\parallel}{\partial t} + \rho B_v^2 v_\parallel \frac{\partial v_\parallel}{\partial s} + \frac{1}{2}\rho v_\parallel^2 \frac{\partial (B_v^2)}{\partial s} + \frac{\partial p}{\partial s} = 0,$$
   whereas the buggy code (`vpar2_bug` $= v_\parallel^2$) solves
   $$\rho B_v \frac{\partial v_\parallel}{\partial t} + \rho v_\parallel \frac{\partial v_\parallel}{\partial s} + \frac{\partial p}{\partial s} = 0$$
   (equivalently, for constant $B_v$, $\rho\partial_t u_\parallel + \frac{1}{\mathbf{B_v^2}}\rho u_\parallel\partial_s u_\parallel + \partial_s p = 0$ instead of $\rho\partial_t u_\parallel + \rho u_\parallel\partial_s u_\parallel + \partial_s p = 0$)!
   - **W7-A ($B_v \approx 2.36\,\text{T}$, $B_v^2 \approx 5.58$):** nonlinear parallel advection attenuated by **$-82.1\%$** ($0.179\times$).
   - **W7-X ($B_v = 2.5\,\text{T}$, $|\nabla_\perp\Psi|^2 = 0.01$):** `vpar2` $= 1.0625$ vs $6.3125$ (**$-83.2\%$**).
   - **At $5\,\text{T}$:** attenuated by **$-96.0\%$** ($0.04\times$)!
   - **Vacuum magnetic mirror force** $\propto \mathbf{B}\cdot\nabla(B_v^2)$ is **100% lost** ($\mathbf{B}\cdot\nabla(1) \equiv 0$)!
   - **Energy conservation violated** by $-\frac{1}{2}\int v_\parallel^2 (B_v^2 - 1)\mathbf{B}\cdot\nabla(\rho v_\parallel)\,dV \neq 0$!

---

## 3. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_stel_001`).

---

## 4. Impact Analysis

- Affects **100% of JOREK3D `model183` stellarator simulations** with parallel flows (`with_vpar = .true.`, including W7-A and W7-X nonlinear interchange/ballooning/SOL studies since 2020).

---

## 5. Fix Proposal

```diff
--- a/models/mod_semianalytical.f90
+++ b/models/mod_semianalytical.f90
@@ -804,6 +804,6 @@
       res = "(" // trim(gencode(expr%operand1,varname)) // expr%oprtr // trim(gencode(expr%operand2,varname)) // ")"
     end if
-    if (allocated(expr%factcode)) res = expr%factcode // "*" // res
-    if (allocated(expr%addcode)) res = res // " + " // expr%addcode
+    if (allocated(expr%factcode)) res = "(" // expr%factcode // "*" // res // ")"
+    if (allocated(expr%addcode))  res = "(" // res // " + " // expr%addcode // ")"
```
Also replace `(Bv2*(1.d0 + inprod(Psi0,Psi0)))` with the already-precomputed `B2` in [models/model183/mod_equations.f90:L209, L212, L224, L227](https://github.com/iterorganization/JOREK/blob/e0b2b812d24a8abdd69353fac54f3fc97d3ce68e/models/model183/mod_equations.f90#L209-L227).
