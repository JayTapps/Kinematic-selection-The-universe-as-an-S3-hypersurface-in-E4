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
import KS.MA.Adjugate
import KS.MA.AdjugateDiff
import KS.MA.TheoremA
import KS.MA.TheoremA5Sig
import KS.MA.PolyForms
import KS.MA.Chiral
import KS.MA.Symbol
import KS.MA.Shells
import KS.MA.SymbolProlong
import KS.Constants.Zeta
import KS.Constants.LastBit
import KS.Constants.Tension
import KS.Constants.FisherLadder
import KS.Constants.S3Volume
import KS.Constants.ZetaTT
import KS.Spectra.S3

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

-- G-43: Proved MA (v6.1) T0, T1, and T3 theorems (21 active challenges, 63 theorems)
#print axioms KS.Challenge.ma_det_adjugate
#print axioms KS.Challenge.ma_adjugate_adjugate
#print axioms KS.Challenge.ma_hasDerivAt_adjugate
#print axioms KS.Challenge.ma_dAdjugate_injective
#print axioms KS.Challenge.ma_dAdjugate_singular
#print axioms KS.Challenge.ma_gate
#print axioms KS.Challenge.ma_det_smul_one
#print axioms KS.Challenge.ma_hyperbolic_fails_gate
#print axioms KS.Challenge.ma_adjugate_Ktilde
#print axioms KS.Challenge.ma_branch
#print axioms KS.Challenge.ma_adjugate_eq_iff
#print axioms KS.Challenge.ma_posDef_iff_Ktilde
#print axioms KS.Challenge.ma_adjugate_posDef_iff
#print axioms KS.Challenge.ma_not_negDef
#print axioms KS.Challenge.ma_indefinite_signature_M
#print axioms KS.Challenge.ma_indefinite_signature_Ktilde
#print axioms KS.Challenge.ma_prop81_polyT_eq
#print axioms KS.Challenge.ma_prop81_polyR_eq
#print axioms KS.Challenge.ma_prop81_equiv_on_U
#print axioms KS.Challenge.ma_prop81_trace_zero
#print axioms KS.Challenge.ma_prop81_cyclic_identity
#print axioms KS.Challenge.ma_prop81_dualW
#print axioms KS.Challenge.ma_prop82_rank_adjugate
#print axioms KS.Challenge.ma_prop82_rank2_not_adjugate
#print axioms KS.Challenge.ma_prop82_rank_le_one_silent
#print axioms KS.Challenge.ma_prop82_rank2_condition
#print axioms KS.Challenge.ma_theorem86_rivertz_span_W
#print axioms KS.Challenge.ma_theorem91_chiral_ideals
#print axioms KS.Challenge.ma_theorem91_chiral_flatness
#print axioms KS.Challenge.ma_cor92_equal_and_opposite
#print axioms KS.Challenge.ma_prop93_normal_flip_swaps_chiral
#print axioms KS.Challenge.ma_lemma41_sigma2DM
#print axioms KS.Challenge.ma_lemma41_sigma2DM_gauge
#print axioms KS.Challenge.ma_lemma41_adj2_involutive
#print axioms KS.Challenge.ma_lemma41_dAdjPoly
#print axioms KS.Challenge.ma_lemma41_dAdj_outer
#print axioms KS.Challenge.ma_lemma41_codSymbol_ker
#print axioms KS.Challenge.ma_theoremB_rank
#print axioms KS.Challenge.ma_theoremB_ker
#print axioms KS.Challenge.ma_theoremB_TT_injective_iff
#print axioms KS.Challenge.ma_theoremB_umbilic_iff
#print axioms KS.Challenge.ma_cor42_ker_immersions
#print axioms KS.Challenge.ma_cor42_sliceS
#print axioms KS.Challenge.ma_cor42_TT_compl_iff
#print axioms KS.Challenge.ma_cor42_TT_char_iff
#print axioms KS.Challenge.ma_cor42_convex_TT_admissible
#print axioms KS.Challenge.ma_lemma73_unit_normal
#print axioms KS.Challenge.ma_lemma73_chart_flow
#print axioms KS.Challenge.ma_prop76_hyperboloid
#print axioms KS.Challenge.ma_prop76_metric
#print axioms KS.Challenge.ma_prop76_conformal_factor
#print axioms KS.Challenge.ma_prop76_timelike_curve
#print axioms KS.Challenge.ma_prop76_nesting_iff
#print axioms KS.Challenge.ma_prop71_prefactor_identity
#print axioms KS.Challenge.ma_prop71_stationary_iff
#print axioms KS.Challenge.ma_prop71_constant_ratio_family
#print axioms KS.Challenge.ma_theorem78_round_shell_metric
#print axioms KS.Challenge.ma_theorem78_not_in_hyperplane
#print axioms KS.Challenge.ma_theorem78_curve_unit_speed
#print axioms KS.Challenge.ma_theorem78_metric_ru
#print axioms KS.Challenge.ma_theoremC2_rank5
#print axioms KS.Challenge.ma_theoremC3_ker_eq_immersions
#print axioms KS.Challenge.ma_theoremC3_cartan_test

-- G-44 Item 1: Proved constants and counts (8 active challenges, 36 theorems)
#print axioms KS.Challenge.ks_riemannZeta_neg_one
#print axioms KS.Challenge.ks_riemannZeta_neg_one_re
#print axioms KS.Challenge.ks_ceiling_family_entropy_zeta
#print axioms KS.Challenge.ks_charged_ceiling_entropy
#print axioms KS.Challenge.ks_evaporation_end_ratio
#print axioms KS.Challenge.ks_last_bit_entropy
#print axioms KS.Challenge.ks_last_bit_mass_ratio
#print axioms KS.Challenge.ks_last_bit_bits_bounds
#print axioms KS.Challenge.ks_tension_planck_units
#print axioms KS.Challenge.ks_tension_general_units
#print axioms KS.Challenge.ks_tension_forces_G_Lambda_sq
#print axioms KS.Challenge.ks_tension_wall_moments
#print axioms KS.Challenge.ks_fisher_ladder_sq_iff
#print axioms KS.Challenge.ks_fisher_ladder_product_iff
#print axioms KS.Challenge.ks_fisher_ladder_pullback_iff
#print axioms KS.Challenge.ks_fisher_metric_origin_values
#print axioms KS.Challenge.ks_fisher_ladder_first_five
#print axioms KS.Challenge.ks_homog_poly_count_four
#print axioms KS.Challenge.ks_s3_scalar_count_identity
#print axioms KS.Challenge.ks_s3_scalar_eigenvalue
#print axioms KS.Challenge.ks_homog_poly_finrank_four
#print axioms KS.Challenge.ks_harmonic_poly_finrank_four
#print axioms KS.Challenge.ks_s3_tt_count_chiral_split
#print axioms KS.Challenge.ks_s3_tt_pos_iff
#print axioms KS.Challenge.ks_s3_tt_york_balance
#print axioms KS.Challenge.ks_s3_tt_first_values
#print axioms KS.Challenge.ks_s3_tt_shell_sum
#print axioms KS.Challenge.ks_b4_volume
#print axioms KS.Challenge.ks_b4_volume_toReal
#print axioms KS.Challenge.ks_s3_volume_hasDerivAt
#print axioms KS.Challenge.ks_s3_volume_unit
#print axioms KS.Challenge.ks_riemannZeta_zero
#print axioms KS.Challenge.ks_riemannZeta_neg_two
#print axioms KS.Challenge.ks_zeta_TT_zero
#print axioms KS.Challenge.ks_zeta_TT_zero_re
#print axioms KS.Challenge.ks_dim_so41
