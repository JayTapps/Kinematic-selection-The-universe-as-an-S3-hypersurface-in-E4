/-
Axiom audit module for all proved KS headline theorems.

CI (`lean/scripts/check_axioms.py`) builds this file and fails if any `#print axioms`
output lists an axiom outside `{propext, Classical.choice, Quot.sound}` (which catches
`sorryAx`, `Lean.ofReduceBool`, `Lean.trustCompiler`, and custom axioms).

As Leanstral closes targets (starting with T0 / N-L1), each proved headline theorem
is added below with `#print axioms <TheoremName>`.
-/
import KS
import KS.MB

-- G-41: Proved MB (v5.2) Tier-1 & Tier-2 theorems (13 active challenges, 28 theorems)
#print axioms KS.Challenge.mb_prop515_diagonal_eigenvalues
#print axioms KS.Challenge.mb_prop515_double_eigenvalue
#print axioms KS.Challenge.mb_prop518_einstein_density
#print axioms KS.Challenge.mb_prop518_myers_cubic_eq
#print axioms KS.Challenge.mb_prop518_myers_density_eq
#print axioms KS.Challenge.mb_cor520a_af_deficit
#print axioms KS.Challenge.mb_theorem32_farthest_point_core
#print axioms KS.Challenge.mb_theorem32_sphere_equality
#print axioms KS.Challenge.mb_cor33_jung_bound
#print axioms KS.Challenge.mb_prop81_steiner_derivs
#print axioms KS.Challenge.mb_prop81_newton_identities
#print axioms KS.Challenge.mb_milnor_ric_and_M
#print axioms KS.Challenge.mb_thurston_table_rows
#print axioms KS.Challenge.mb_e2_and_e11_closed_forms
#print axioms KS.Challenge.mb_cor46_unimodular_rank_le_one
#print axioms KS.Challenge.mb_example49_sol
#print axioms KS.Challenge.mb_example411_berger_M
#print axioms KS.Challenge.mb_example411_berger_codazzi
#print axioms KS.Challenge.mb_su2_milnor_bridge
#print axioms KS.Challenge.mb_bianchi_ix_convexity_threshold
#print axioms KS.Challenge.mb_example54_berger_J_formula
#print axioms KS.Challenge.mb_example54_berger_J_max
#print axioms KS.Challenge.mb_example54_berger_J_critical
#print axioms KS.Challenge.mb_example62_curvatures
#print axioms KS.Challenge.mb_example62_indefinite_iff
#print axioms KS.Challenge.mb_theorem520_no_indefinite_branch
#print axioms KS.Challenge.mb_theorem520_J_le_two_pi_sq
#print axioms KS.Challenge.mb_prop521_chern_simons_range
