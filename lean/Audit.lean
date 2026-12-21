/-
Axiom audit module for all proved KS headline theorems.

CI (`lean/scripts/check_axioms.py`) builds this file and fails if any `#print axioms`
output lists an axiom outside `{propext, Classical.choice, Quot.sound}` (which catches
`sorryAx`, `Lean.ofReduceBool`, `Lean.trustCompiler`, and custom axioms).

As Leanstral closes targets (starting with T0 / N-L1), each proved headline theorem
is added below with `#print axioms <TheoremName>`.
-/
import KS
