# NUM-013: Symbolic `equation_codegen` Toroidal Channel Misclassification (`atoms()` & Unexpanded Brackets), Unregistered `ExternalFunction` Spatial Derivatives, `check_model199 --keep-BigR-x` / `GAMMA` Bugs, & `plot_grids.sh` Infinite Loop

| Field | Value |
|---|---|
| **Bug ID** | `NUM-013` |
| **Status** | Open (Confirmed in `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be)) |
| **Severity** | **High — T2 (`channels.py` Uses Deduplicated `atoms()` Sets [Misclassifying $(\partial_\phi v)^2$, $(\partial_\phi\delta u)^2$, & $1/\partial_\phi\delta u$ Into First-Order `"k"`/`"n"`] and Routes `100%` of Unexpanded $\partial_\phi[v, T_0\delta\rho]$ Into `"kn"` [Where Exact `"kn" == 0`]; `ExternalFunction.derivative_call` Emits Unregistered SymPy Calls Printing Nonexistent Fortran `"deta_dT_p"` & Crashing 2nd Variations; `check_model199.py --keep-BigR-x` Fails [`exit 1`] & `model199.py` Splits `GAMMA`/`gamma`; & `util/plot_grids.sh -o` Loops Forever)** |
| **Category** | Symbolic PDE Linearization/Channel Codegen & Grid Plotting CLI (`util/equation_codegen/`, `util/plot_grids.sh`) |
| **Affected File(s)** | [util/equation_codegen/src/jorek_equations/channels.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/channels.py#L21-L61); [util/equation_codegen/src/jorek_equations/external.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/external.py#L13-L17), [L77-L80](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/external.py#L77-L80); [util/equation_codegen/src/jorek_equations/linearization.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/linearization.py#L55-L59), [L71-L96](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/linearization.py#L71-L96); [util/equation_codegen/src/jorek_equations/equations.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/equations.py#L55-L76), [L93-L102](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/equations.py#L93-L102); [util/equation_codegen/src/jorek_equations/model199.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/model199.py#L36-L37), [L55-L62](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/model199.py#L55-L62), [L165-L170](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/src/jorek_equations/model199.py#L165-L170); [util/equation_codegen/examples/check_model199.py](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/examples/check_model199.py#L30-L34), [L45-L50](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/equation_codegen/examples/check_model199.py#L45-L50); [util/plot_grids.sh](https://github.com/iterorganization/JOREK/blob/963d5790afd65acc1ee8d770ae205dab9f04b2be/util/plot_grids.sh#L44-L50) |
| **Affected Models** | Symbolic `equation_codegen` (`model199`, `model600`, & custom PDE codegen) and `util/plot_grids.sh` |
| **Trigger Conditions** | Calling `split_toroidal_channels` on powers/brackets, differentiating linearized `ExternalFunction` calls, running `check_model199.py --keep-BigR-x`, or passing `-r`/`-o` without an argument to `util/plot_grids.sh` |
| **Git Provenance** | Confirmed at `upstream/develop` [`963d5790a`](https://github.com/iterorganization/JOREK/commit/963d5790afd65acc1ee8d770ae205dab9f04b2be) |

---

## 1. Detailed Bug Cluster & Proofs

*(100% zero-overlap with [NUM-009](NUM-009_equation_codegen_vpar_double_dt_b2_metric_zero_frozen_prec_and_neo_wipe.md) and [NUM-012](NUM-012_util_shell_workflow_scripts_restart_deletion_infinite_loops_swallowed_ci_and_octal_bugs.md): none of these 7 files were cited there.)*

1. **Toroidal Channel Misclassification of Quadratic/Reciprocal Powers & Bracketed Derivatives (`channels.py:L21-L61`):**
   - `_term_channel` counts `phi`-derivatives over `term.atoms(SpatialDerivative)` — a deduplicated Python `set` that strips `Pow` exponents! Thus `(dphi(v))**2`, `(dphi(trial(u)))**2`, and `1 / dphi(trial(u))` each yield `len == 1` (`test_order = 1` / `trial_order = 1`) and are **silently misclassified into 1st-order `"k"` or `"n"`** instead of raising `ValueError`.
   - `split_toroidal_channels` (`L55`) calls `expand_derivatives` without `expand_brackets`: on $\partial_\phi[v, T_0\delta\rho]$ (`dphi(bracket(v, T0 * trial(rho)))`), `_term_channel` sees both `TestFunction` and `FieldRole.TRIAL` inside `dphi(...)` and **routes 100% of the term into `"kn"` ($\partial_\phi v\,\partial_\phi\delta\rho$)**, even though the exact Leibniz expansion $[\partial_\phi v, T_0\delta\rho] + [v, (\partial_\phi T_0)\delta\rho] + [v, T_0\partial_\phi\delta\rho]$ has **`"kn" == 0` identically**!
2. **Unregistered `ExternalFunction.derivative_call` Corrupts Spatial Gradients & Crashes 2nd Variations (`external.py:L13-L17, L77-L80`; `linearization.py:L55-L59, L71-L96`):**
   `derivative_call` returns an unregistered `sp.Function(self.derivatives[argument])(*values)` (`definition_for_call` returns `None`). Linearizing any spatial gradient such as `variation(dphi(eta(T)), T)` produces `dphi(deta_dT(T0) * trial(T))`, whose chain-rule expansion fails `definition_for_call` and emits the **nonexistent Fortran identifier `"deta_dT_p"`** instead of `d2eta_d2T * T0_p`, while any 2nd variation crashes with `UnsupportedExpressionError` (and `LinearizationPolicy.PIECEWISE_ACTIVE` is treated identically to `ACTIVE`).
3. **`check_model199.py --keep-BigR-x` Failure, Split `GAMMA`/`gamma` Symbols, `equations.py` Duplicate-Field History Double-Counting, & `plot_grids.sh` Infinite Loop:**
   - `check_model199.py --keep-BigR-x` (`L30-L34`) fails (`exit 1`) on `rhs_ij_2`, `amat_22`, and `amat_25` because `model199.py:55-56` hardcodes `dR(R) == 1` instead of symbolic `BigR_x` (`eps_cyl = 0` slab limit); `model199.py:36-37, 165, 170` also defines two distinct case-sensitive symbols `GAMMA` and `gamma` for Fortran `GAMMA`.
   - `EvolutionEquation.linearize` (`equations.py:55-75`) sums BDF2 `history` over `fields` without deduplicating while `amat` uses a `dict` comprehension, and ignores unknown keys in `amat_variation_overrides`.
   - `util/plot_grids.sh:44-50` executes `shift 2` on `-r` / `-o` without checking `$# -ge 2`; when invoked with a trailing `-o` (`$# == 1`), Bash `shift 2` fails without changing `$#`, spinning `while [ $# -gt 0 ]` at 100% CPU forever.

---

## 2. Minimal Reproduction

Run `python3 verification/verify_all_derivations.py` (test `verify_num_013`).

---

## 3. Fix Proposals

1. Expand `dphi` across `PoloidalBracket` before channel splitting and inspect multiplicative monomial factors (rejecting exponents $\neq 1$ or nested `phi`-derivatives) in `channels.py`.
2. Register derivative `ExternalFunction` specs (including 2nd derivatives) in `external.py` / `linearization.py`; unify `gamma -> GAMMA` and retain symbolic `BigR_x` in `model199.py`; validate unique `fields` and `amat_variation_overrides` keys in `equations.py`; and guard `[ $# -ge 2 ]` before `shift 2` in `util/plot_grids.sh`.
