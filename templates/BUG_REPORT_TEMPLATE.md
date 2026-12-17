# <BUG-ID>: <Concise Descriptive Title>

| Field | Value |
|---|---|
| **Bug ID** | `<BUG-ID>` |
| **Status** | Open (Confirmed in `upstream/develop` `<commit-sha>`) |
| **Severity** | **Critical (T0) / Severe (T1) / High (T2) / Medium (T3) / Low (T4) (<short impact label>)** |
| **Category** | <Subsystem / PDE Equation> |
| **Affected File(s)** | `<path/to/file.f90:Lstart-Lend>` |
| **Affected Models** | `<model list>` |
| **Trigger Conditions** | `<exact namelist flags / compilation macros / physical regimes>` |
| **Git Provenance** | [`<commit-sha>`](https://github.com/iterorganization/JOREK/commit/<full-sha>) (`<YYYY-MM-DD>`) |

---

## 1. Detailed Bug Description

Describe the exact erroneous implementation, include the minimal verbatim code snippet with line references, and explain how it contrasts with adjacent or reference implementations.

---

## 2. Mathematical Derivation & Proof

Derive the exact equation or identity from first principles, contrast it with the implemented expression, and compute the closed-form error factor or conservation violation.

---

## 3. Minimal Reproduction

1. **Analytical / Numerical Verification:** Add `verify_<bug_id>()` to `verification/verify_all_derivations.py` and run `python3 verification/verify_all_derivations.py`.
2. **JOREK Minimal Test:** Provide the smallest possible JOREK configuration / 0D or unit test and exact expected vs. observed outputs.

---

## 4. Impact Analysis

- **Affected studies / regimes:** Quantify physical impact across relevant regimes (core, pedestal, SOL, divertor, ST vs. conventional tokamak, etc.).
- **Unaffected regimes:** State explicitly which configurations are unaffected to avoid overstating impact.
- **Historical window:** Note when the bug was introduced and which publications/workflows could be affected.

---

## 5. Fix Proposal

Provide a minimal unified diff (`diff`) covering both the RHS / physics code and any matching Jacobian (`amat`), boundary-condition, or cross-model occurrences, followed by a concrete verification plan.
