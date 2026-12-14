# Conditional Chowla–Milnor and algebraic relations of Hurwitz zeta values

**The general theorem is conditional; this is not a full resolution of the conjecture.** This note studies Hurwitz zeta values ζ(k,a/q) at integers k≥2 and reduced rational arguments. It proves a dependency-transparent implication to the **strong Chowla–Milnor conjecture**, gives exact linear dimensions over number fields across several moduli, and describes the polynomial relation ideal for arbitrary finite selections across moduli and weights.

## Dependency status: prior theorem, provisional proof, or open conjecture

An AI-authored theorem with a checked proof is cited as a **proved
dependency**, not as an open conjecture. A preprint that supplies an
argument we have not independently verified is a different category
from a conjecture assumed without a proof. Both the dependency and
the downstream deduction have their own verification status.

| Scope | Status of the mathematical input |
|---|---|
| Odd k, q∈{2,3,4,6} | Deduction from the exact independently replayed OpenAI HoffmanBasis Lean theorem; no D or A–C and no open conjecture assumed. Our downstream deduction is mathematical, not Lean-formalized. |
| Full general rank and ideal results | Conditional on D, a claimed preprint theorem not independently established here. |
| Alternative full-scope route | Conditional on the specific A–C dependency chain; the general OpenAI orbit claim A and the comparison and injectivity inputs B–C are not justified by the HoffmanBasis replay. |
| Even k, q=2 | Classical result from Euler’s evaluation of even zeta values. |

## Inputs and new deductions

- **Main proof, assumption D:** π and all noncritical primitive Dirichlet L-values at integer weights k≥2 are jointly algebraically independent over the algebraic numbers. This is claimed in [Dave Goel's preprint v1.03](https://github.com/david44hello/paper_catalans-constant-and-its-cousins-are-transcendental), Theorem 1.1. We do not independently establish that input.
- **Alternative route, assumptions A–C:** The stronger Goel theorem need not be used as a black box. The [ordinary-path supplement](ORDINARY_PATH_ORBIT.md) reduces the required input to [OpenAI's period-orbit bound](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf) and specified comparison and 2-adic injectivity inputs. Those inputs are stated separately and are not proved here. [OpenAI's Lean scope note](https://github.com/openai/math/blob/main/lean/docs/382.md) does not cover the general period-orbit theorem or the comparison machinery wholesale.
- **A narrower dependency:** For odd k and q=2,3,4,6, the argument needs only π and odd Riemann zeta independence. The precise upstream HoffmanBasis declaration is listed in [Andrew Sutherland's replay](https://math.mit.edu/~drew/leopoldt/#hoffmanbasis), not a replay of the full general argument in either note. The classical even-k, q=2 case needs no new input.

[Main proof and exact rank/kernel formulas](CONDITIONAL_HURWITZ.md) · [Ordinary-path proof and dependency ledger](ORDINARY_PATH_ORBIT.md) · [中文说明](README.zh.md)

The distinction between linear and polynomial relations matters: the rank result is linear; polynomial relations across different weights can occur through powers of π. Over rational or other smaller coefficient fields, the polynomial ideal is obtained by contraction from the algebraic-number coefficient field.

## Exact arithmetic cross-checks

Use Python 3 with SymPy (tested on Python 3.12.16 and SymPy 1.14.0):

```sh
sha256sum -c SHA256SUMS
python3 -B verify_cyclotomic.py
python3 -B verify_orbit_steps.py
```

The checks cover cyclotomic ranks, Euler and Gauss factors and interpolation identities. They are not tests of algebraic independence, numeric special-value estimates, or a formalization of the period assumptions. The notes credit the classical Chowla–Milnor literature and previous conditional implications; no absolute priority or formal peer review is claimed.

Keywords: Chowla–Milnor conjecture; Hurwitz zeta function; Dirichlet L-values; algebraic independence; primitive characters; number-field rank; polynomial relation ideal; mixed Tate periods; arithmetic tensor geometry; period-orbit bound.
