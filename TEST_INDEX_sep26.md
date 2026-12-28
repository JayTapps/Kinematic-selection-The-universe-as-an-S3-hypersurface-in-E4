# Test index

What each numbered test checks, and where it is. The tests are the archive's verification layer: a numbered test with
explicit pass criteria outranks any prose statement of its result. The status of each result is in
`STATUS_LEDGER.md`, whose rows name their tests; the deposits are listed in `README_sep26.md`.

**Where the scripts are.** `scripts/main suite/` holds tests 15–355, 622–672 and 678–734 with the libraries they import; `scripts/gemini/` holds
Gemini's tests, numbered from 3001, with their `RUN_LOG.txt`;
`scripts/referee_tests/` holds 180–190; the MA and MB bundles (`papers/maths/MA/scripts/`,
`papers/maths/MB/scripts/`) hold their papers' tests; each physics paper holds its own (600–621) in
`papers/physics/<ID>/scripts/`; the Pappas note's bundle holds 673–677 with Gemini's 3065, 3066, 3068 and 3069
(`working docs/current/kerr_pappas_14dec26/pure_gr_note/scripts/`); the scripts written before September 2026 are in
`scripts/pre sep 2026 scripts_superseded/`, the retired ones in its `retired/`.

**How to read an entry.** Most scripts print PASS or FAIL against criteria stated before the check and exit 1 on a
failure. The older ones carry an exit-code wrapper that turns their printed verdict into an exit code and exits 1 on a
crash or on a nonzero `sys.exit`; thirty of them carry G-11's checks (marked "gated"). Every script in the main suite
loads its libraries under `python3 -I` from any folder. Those
that print no verdict are exploratory, replaced or retired, and are listed with their status in
`scripts/main suite/_SILENT_SCRIPTS.txt`; for them an entry here is not a passing result. A test whose claim failed names its entry in `RETRACTIONS_sep26.md`; a test replaced by
another names the one that replaces it ("Tests that replace others", below). Each paper's own appendix or test
manifest is the authoritative claim-to-test map for that paper.

**Order.** Run `test_123` before `test_124` and `test_126a` before `test_126b` (through `/tmp`), and `test_157` before
`test_158`, from the same folder. `test_122` writes `tt.pkl` to the system temp folder; `test_105` runs its three cases in
about ninety seconds (one case per call with an argument). Long runs on two cores (8 December): `test_159` about five minutes,
`test_159b` about four, `test_161b` about twelve, `test_115` and `test_161c` more than 55; the bundles' run logs give
`test_327` 485 s and `test_348` 585 s.

## Paper V set — cited in Paper V's appendix

| Script | One-line claim |
|---|---|
| test_68_homogeneous_residual.py | Homogeneous residue law on the flat patch: per-mode DC exact, distinct-mode cross-beats vanish, directional random walk √(2/3)⟨\|∇f\|²⟩/√N |
| test_69_s3_constant_projection.py | Closed-leaf sharpening: per-mode shadow 0.20⟨\|∇f\|²⟩; multiplet cancellation exact pointwise |
| test_70_sigw_kernel.py | Radiation-era kernel pinned: Ω_GW/A_s² = 0.8222, C = 2.11; hierarchy and crossover rerun |
| test_71_gauge_matched_split.py | Gauge-matched split: locked quadratic family vs free wave; corrugation amplitude slicing-invariant to 10⁻¹⁴; misattribution control |
| test_72_closed_kernel.py | Closed-background collapse law ĉ\|Ω_K\|; homogeneous TT tensors are the tensor tower's bottom rung (eigenvalue −6) |
| test_73_general_second_order_deformation.py | Every second-order deformation is, through O(ε²), a reparametrization of a radial graph with the same normal scalar; sensitivity control |

## Paper IV set — cited in Paper IV's appendix

| Script | One-line claim |
|---|---|
| test_63a_second_order_scalar.py | Second-order scalar sector of the radial graph: the graph's traceless resource is tracefree(∂f⊗∂f) |
| test_63b_sigw_amplitude.py | Order-of-magnitude scalar-induced corrugation hierarchy (pinned later by test 70) |
| test_64_intrinsic_discriminator.py | Squashed-sphere principal curvatures split by the squash parameter: round S³ the unique isotropic leaf |
| test_65_causal_ceiling.py | Induced metric goes null at slope = light cone: the one hard amplitude wall |
| test_66_gauss_cancellation.py | Gauss-sector cancellation supporting the regularity statement |
| test_67_homogeneous_TT.py | The five constant (Bianchi) transverse-traceless tensors; homogeneous TT does not average away |

## Paper II set — cited in Paper II and its appendix

| Script | One-line claim |
|---|---|
| test_44_embedding_recipe_certification.py | The embedding recipe certified against exact benchmarks |
| test_47_bianchi_embedding.py | The Bianchi exclusion: anisotropic homogeneous geometries are not leaves |
| test_50_eigenvalue_tracking.py / test_51_roundtrip_gauss.py / test_52_exact_benchmarks.py | Eigenvalue tracking, Gauss round-trip, and exact benchmark battery for the embedding machinery |
| test_53_zero_mode_anisotropy.py | Zero-mode protection in the anisotropy sector |
| test_57_conformal_obstruction_artifact.py | The KO-era "scalar Codazzi obstruction" is an ansatz artifact (see RETRACTIONS F2) |
| test_58_radial_graph_embedding.py | The radial-graph criterion: g = (1+u)²γ + du⊗du embeds exactly, all orders |
| test_60_tensor_boundary.py | First-order boundary: general deformations give conformal+gauge only; TT excluded natively (the sympy.simplify false-negative lesson lives here) |
| test_33_embedding_class.py / test_49_E4_sign_robustness.py | Embedding class and E⁴ sign robustness checks |

## Paper III set — cited in Paper III

| Script | One-line claim |
|---|---|
| test_45_page_curve.py / test_46_boundary_evolution.py | Page-curve consistency; collapse-family boundary evolution (Paper III's strong-field scope; the collapsing family is derivation §29) |
| test_48_big_bang_dual.py | The big-bang dual construction |
| test_54_wormhole_advance_normal.py / test_55_topology_holonomy.py / test_56_ctc_causality.py | Wormhole, topology and causality filters under the advance |
| test_hawking_temperature.py | The Hawking-temperature script (cited in Paper III v2) |
| test_34_kerr_scope_localisation.py | Kerr scope localisation supporting Paper III's scope statements |

## Paper I set

| Script | Status | One-line claim |
|---|---|---|
| test1_time_dilation.py, test2_velocity_addition.py | CITED (Paper I) | The four-speed budget delivers velocity time dilation |
| test3_composition_analysis.py | CITED (Paper I, as a negative result) | Proper-velocity composition is not fixed at the single-worldline level |
| test5_one_directionality.py, test_39_constrained_advance_phase_space.py | CITED (Paper I) | One-directionality; the particle four-speed surface is SO(4), not the Lorentz group: dilation at the single worldline, the boosts from the reconstruction (Proposition 4.3) |
| test_40_reflection_positivity_advance.py | CITED (Paper I) | Reflection positivity of the free advance sector (OS invocation on flat E⁴) |
| test4_wick_and_alternatives.py, test_35_wick_minimal_action.py | SUPPORTING | Wick/analytic-continuation structure behind the signature statement |
| test_25_signature_and_lambda_structure.py, test_29_lambda_constancy_w.py | SUPPORTING | Signature and Λ structure; w = −1 constancy |
| test_38_TmV_signature_relocation.py, test_21_homogenisation_lemma.py, test_22_minimal_brane_action.py | SUPPORTING | Signature relocation; homogenisation lemma; minimal-action comparison (the optional dynamical brane, not adopted) |
| test_59_residual_budget_estimate.py | CITED (Paper I §7) | Order-of-magnitude wrinkle-budget estimate; Paper V's test 70 pins the number, and the budget is a capacity, not a ceiling (RETRACTIONS F4) |

## Gauge resolution of the wave — supporting Papers II and IV

| Script | One-line claim |
|---|---|
| test_61_gw_ppwave_polarizations.py | Brinkmann/pp-wave gauge: flat transverse 3-metric, both polarizations in the lean |
| test_62_gw_propertime_slice.py | Rosen/TT (matter proper-time) slice: the wave sits TT in the intrinsic 3-metric; same wave, two gauges |

## KO-era compatibility and consistency suite — supporting, historical

Standard-results compatibility checks that informed Papers I–III; no KS-series claim rests solely on any of them. `test_scope_01`–`12` (Reissner–Nordström, Unruh, de Sitter, PPN γ, gravitoelectromagnetism, lensing, TOV, CPT, Kerr–Newman ×4); `test_christodoulou_rovelli.py`, `test_gw_polarisations.py`, `test_equivalence_principle.py`, `test_bh_entropy.py`, `test_kerr.py`, `test3_extended_gw.py`, `test5_extended_holography.py`, `test9_de_sitter_temperature.py`, `test_36_brane_matter_acoustic.py`, `test_41_weakfield_picture_B.py`, `test_26_kuiper_bending_divergence.py`, `test_28_collapse_boundary_insulation.py`.


## Tests 74–106

| # | script | one line | status |
|---|---|---|---|
| 74 | test_74_szekeres_local_embedding.py | Quasi-spherical Szekeres slice: local radial-graph embedding | PASS |
| 75 | test_75_szekeres_mechanism.py | Mechanism of Szekeres dipole absorption into the graph | PASS |
| 76 | test_76_szekeres_constructive_embedding.py | Constructive $E^4$ embedding of a Szekeres slice | PASS |
| 77 | test_77_os_collapse_foliation.py | Oppenheimer–Snyder collapse: foliation and per-point advance | PASS |
| 78 | test_78_third_order_deformation.py (+ test_78_generic_coeffs.py) | Third-order deformation closure; generic coefficients | PASS |
| 79 | test_79_linearized_codazzi_kernel.py | Linearised Codazzi kernel on TT eigenmodes | PASS |
| 80 | test_80_df_closed_form_tower.py | $DF$ closed form on the TT tower; $m(\lambda)$ | PASS |
| 81 | test_81_vector_sector.py | Vector-sector first-order status | PASS |
| 82 | test_82_random_field_genericity.py | Genericity of the exclusion on random fields | PASS |
| 83 | test_83_closed_range_symbol.py | Symbol lower bound on symbol-TT (the bound stands; the exact identity is sharper) | PASS |
| 84 | test_84_placement_law.py | Placement law $W_0$ by least slip | PASS |
| 85 | test_85_vortical_foliation.py (+ test_85_mutation_selfcheck.py) | Vortical foliation criterion; threading theorem for dust; mutation harness | PASS |
| 86 | test_86_frame_dragging_threading.py | Lense–Thirring $O(J)$: drag costs slip, not shape | PASS |
| 87 | test_87_irrotational_congruence_construction.py | $O(J^2)$ irrotational geodesic congruence (Hamilton–Jacobi) | PASS |
| 88 | test_88_canal_tie_general_moebius.py | Canal tie for generic Möbius data; per-$\ell$ exclusion | PASS |
| 89 | test_89_delta0_radial_graph_threshold.py | Base-dependent radial-graph threshold $\delta_0$ (Szekeres dipoles) | PASS |
| 90 | test_90_van_stockum_exclusion.py | van Stockum rotating dust: exact strong-field exclusion | PASS |
| 91 | test_91_delta0_regular_base.py | $\delta_0$ on regular bases | PASS |
| 92 | test_92_irrotational_congruence_uniqueness.py | Uniqueness of the $O(J^2)$ congruence | PASS |
| 93 | test_93_static_family_advance_gate.py | Static-family advance gate | PASS |
| 94 | test_94_corrugation_zero_average.py | Corrugation zero-average property | PASS |
| 95 | test_95_t87_leaf_tensor_content.py | Tensor content of the t87 leaf | PASS |
| 95a | test_95a_t87_leaf_tensor_content.py | The same computation as test 95, without the exit-code harness | ungated: read the output |
| 95b | test_95b_szekeres_tt_content.py | The quasi-spherical Szekeres leaf carries no TT content: its angular structure is $\ell \le 1$ (test 88), and TT needs $\ell \ge 2$; the contrast with test 95's pure $\ell = 2$ term | ungated: read the output |
| 96 | test_96_convexity_gate.py | $\mathbb M>0$ gate survey across the exclusion set | exploratory: read the output |
| 97 | test_97_rotating_leaf_falloff.py | Rotating-leaf falloff | replaced by `test_604_kerr_free_fall_no_drift` |
| 98 | test_98_operator_identity_noneigenmode.py | $DF|_{TT} = \mathrm{Cod}\circ\frac{-\Delta+2}{2}$ on non-eigenmode data | PASS |
| 99 | test_99_canal_tie_general_base.py | General-base full residual; kernel iff $\ell\in\{0,1\}$; mutation harness | PASS |
| 100 | test_100_second_order_dipole.py | $\ell=1$ second order: pure $\ell=2$; two removals (merged findings) | PASS |
| 101 | test_101_york_decomposition_OJ.py | York decomposition at $O(J)$ | PASS (gated) |
| 102 | test_102_york_decomposition_OJ2.py | York decomposition at $O(J^2)$ | retired: RETRACTIONS F5 (Kerr has no meridional drift, `test_604`) |
| 103 | test_103_l1_gauge_status.py | $\ell=1$ gauge status: equivalence profile $\neq$ admissible drift | replaced by `test_339_second_order_round_base` |
| 104 | test_104_horizon_cap_periodicity.py | Cap identity $\kappa_{\text{profile}} = \kappa_{\text{sg}}$ exact (Schw + RN); $\beta = 8\pi M$ limit | replaced by `test_218_horizon_cap_general` |
| 105 | test_105_second_order_general_base.py | Drift-class lock $\beta = -\Phi A^2\lambda/\Phi'$ on a non-round base: the predicted drift removes the $O(\epsilon^2)$ Codazzi residual, zero and half drift do not | PASS; replaced by `test_340_second_order_general_bases` |
| 106 | test_106_perturbed_normal_flow.py | Perturbed normal flow disposition | exploratory: read the output |

## Tests 107a–107e — Theorem E on general bases

> *These runs hold the drift's $\beta$ and $\mu$ fixed at $r_0$, so the transversal zero and the second root they report belong to that frozen parametrisation; with the drift's own functions every family has a double root on every base (`test_340`; Corollary 24.4b). Their scripts pass values through `nsimplify`, which can substitute a nearby algebraic number, and they need `bijet.set_point`.*

These share a common library and are listed under the programme naming convention, with their working filenames given so the archived scripts can be located.

| # | script (working name) | one line | status |
|---|---|---|---|
| 107a | `test_107a_second_base.py` (t107d.py) | Second-order drift class on non-round base B2 ($A = 1+r^2/4$, $\Phi = r-r^3/12$); one $(r,s)$ per invocation | PASS |
| 107b | `test_107b_third_base.py` (t107e.py) | Same on base B3 ($A = 2+r^2$, $\Phi = r+r^2/5$); even term in $\Phi$ breaks the parity of the others, arithmetic in $\mathbb Q(\sqrt{161})$ | PASS |
| 107c | `test_107c_multibase_driver.py` (t107f.py) | Driver over three bases $\times$ three radii; extracts the second root of the $\mathfrak D$ family and tabulates against $Q/P$ and $\Phi'/A$ | PASS; the second root belongs to the frozen parametrisation, not to the drift (`test_340`) |
| 107d | `test_107d_mu_independence.py` (t107g.py) | Rescales the $O(\varepsilon^2)$ lapse companion by $2$, $\tfrac12$, $0$; the whole quadratic is unchanged, confirming that spherically symmetric second-order terms cannot obstruct | PASS |
| 107e | `test_107e_angular_sampling.py` (t107h.py) | Same base at three rational points on the circle; roots angle-independent and the angular factors $\sin\theta\cos\theta$, $\sin^2\!\theta$, $\sin^3\!\theta\cos\theta$ reproduced exactly | PASS |

## Tests 108–110 — the $\mathfrak D$ prefactor

| # | script | one line | status |
|---|---|---|---|
| 108 | `t108_D_prefactor.py` | Symbolic, general base: derives $\mathfrak D$'s form and the curvature identity, against a dimensionally inhomogeneous form that does not vanish on the round base (P1–P9) | PASS |
| 109 | `t109_theoremE_constant_ratio.py` | Theorem E on constant-ratio bases, with $\beta$, $\mu$ frozen at $r_0$ (18 criteria, 7 configurations) | PASS as a frozen-coefficient run; with the drift's own $\beta(r)$, $\mu(r)$ the zero is a double root on these bases too (`test_340`) |
| 110 | `t110_D_bijet.py` | Full nonlinear chain in exact-rational jets: $f$, $j$ and $\mathfrak D$ read directly off the chain on four disjoint bases, nothing inherited upstream; confirms $C_{rab}$ has no trace part (66 criteria) | PASS; replaced for MA by `test_337` |

**Shared library — `bijet.py`.** Exact-rational $(\varepsilon, x, u)$-jet arithmetic, used by all of 107a–107e. Each quantity is carried as an explicit array of rational coefficients in $\varepsilon$, $x = r-r_0$ and $u = \theta-\theta_0$, expanded about a **rational point on the unit circle** ($\cos\theta_0 = 3/5$, $\sin\theta_0 = 4/5$ by default, settable via `set_point`). Because no expression in $\varepsilon$ is ever formed, there is nothing to mis-truncate: the failure mode of calling `.coeff(eps, k)` on an unexpanded rational, cannot occur. Derivatives are index shifts, so none is taken symbolically. The library self-tests at import against known series and the Pythagorean identity, and each script asserts its background ($R = 6$ or $M_0 = \mathrm{diag}(Q,P,P)$) before using any derived quantity. Runtime is about a second per evaluation, against symbolic attempts that exhausted memory.

*Supporting scripts, unnumbered: `verify_families.py` / `vf2.py` (validation of the $\delta\tilde K$ variation formula and $\tilde h_{r\theta}$ against direct differentiation on a non-round base, backing the general-base derivation); the audit-2 reproduction set (b0–b5); crux_issue1 ($\ell=1$ adjudication); p1_D ($\mathfrak D$ structure and $(Q-P)$ non-proportionality).*

## Tests 111–156 — the degree functional, the TT sector, spectral geometry

*Findings: `working docs/superseded/KS_beyond_paper7_and_mathspaper1_aug26.md`. Verification records:
`KS_phase2_verification_aug26.md` and `KS_phase3_verification_aug26.md` in `verification_NEED_SEP_AUDIT/aug 2026/`.*

**Three of the numbers in this range are libraries, not tests: 118, 127 and 151 became
`ks_jlib.py`, `ks_speclib.py` and `ks_pathlib.py` respectively.** All three carry
`if __name__ == "__main__"` guards, so importing them has no side effects, and every
dependent script uses a normal import.

### The degree functional J

| # | script | one line | status |
|---|---|---|---|
| 111 | `test_111_degree_identity_corrugation.py` | signed integral is topological (holds to 1.8e-16 at min κ_mer = −23); unsigned flips iff 2kA > 1 | replaced by `test_347_degree_identity` |
| 112 | `test_112_conformal_sector.py` | conformal cancellation; quartic onset on four non-zonal perturbations against a zonal control; branch test by positive-definiteness | replaced by `test_348_second_variation_conformal` |
| 113 | `test_113_szekeres_dipole_degree.py` | quasi-spherical Szekeres closed leaf, degree test | replaced by `test_603_szekeres_doppler` |
| 114 | `test_114_szekeres_vs_graph_pair.py` | Szekeres against a matched radial-graph control, pole-regular profile; J − 2π² = −0.0064ε⁴ | replaced by `test_328_swept_spheres_and_the_tilt` |
| 115 | `test_115_radial_graph_control.py` | radial graph, symbolic determinant, realizable by construction | replaced by `test_58_radial_graph_embedding` |
| 116 | `test_116_stationarity_ellipsoid.py` | stationarity at ellipsoidal realizable backgrounds | replaced by `test_355_J_stationary_quartic_sign_isolated_onset` |
| 117 | `test_117_stationarity_nonround.py` | scalar direction at non-round convex backgrounds | replaced by `test_355_J_stationary_quartic_sign_isolated_onset` |
| 119 | `test_119_TT_content_probe.py` | which perturbations carry a TT part (ε² vs ε⁴) | exploratory: read the output |
| 120 | `test_120_transverse_nonround.py` | δ²J < 0 transverse, at non-round backgrounds including c = 2 (the general-background proof fails: RETRACTIONS M10) | replaced by `test_348_second_variation_conformal` |
| 121 | `test_121_york_decomposition_shell.py` | York decomposition of a shell-harmonic tensor | replaced by `test_348_second_variation_conformal` |

### Transverse-traceless sector and δ²J

| # | script | one line | status |
|---|---|---|---|
| 122 | `test_122_TT_construction.py` | TT tensor construction; trace and divergence asserted zero | replaced by `test_348_second_variation_conformal` |
| 123 | `test_123_TT_laplacian_norms.py` | tensor Laplacian and the three norms. **Writes `/tmp/pred.npy`; run before 124** | replaced by `test_348_second_variation_conformal` |
| 124 | `test_124_delta2J_TT_measurement.py` | measured δ²J against the law. Requires 123 | replaced by `test_348_second_variation_conformal` |
| 125 | `test_125_TT_tower_eigenmodes.py` | TT tower spectrum by generalised eigenproblem; writes `/tmp/c4_{N}.npy` | replaced by `test_348_second_variation_conformal` |
| 126a | `test_126a_delta2J_law_predict.py` | predicted coefficients from the tensor Laplacian; writes `/tmp/c4pred.npy`; run before 126b | replaced by `test_158_reduction_vs_J` |
| 126b | `test_126b_delta2J_law_measure.py` | measured, independent pipeline. Requires 126a | replaced by `test_158_reduction_vs_J` |

### Spectral geometry

| # | script | one line | status |
|---|---|---|---|
| 128 | `test_128_gauge_null_test.py` | pure-gauge perturbations give zero shift (1e-13 or better) | PASS (gated) |
| 129 | `test_129_admissibility_signature.py` | signature matrix on degenerate multiplets; m² drops out | exploratory: read the output |
| 130 | `test_130_trace_law.py` | trace law, packed evaluation | PASS (gated) |
| 131 | `test_131_structural_identity.py` | δEᵗˡ = −2Nᵗˡ − Pᵗˡ | PASS (gated) |
| 132 | `test_132_deltaR_identity.py` | curvature response, **correct contraction** | PASS (gated) |
| 133 | `test_133_trace_law_curvature_coupling.py` | trace law with ξ over 18 configurations, ratio 1.000000; ξ = 1/8 gives the Yamabe spectrum. **§[A] is replaced by 132; quote §[B] only** | PASS (§[B]; gated) |

### Heat-kernel invariants

| # | script | one line | status |
|---|---|---|---|
| 134 | `test_134_a1_embedding_bound.py` | a₁³ ≥ 4π⁴a₀; classical (Alexandrov–Fenchel), with content | replaced by `test_136_a2_no_constraint` (the bound is gated in P2–P4) |
| 135 | `test_135_a2_wrinkle_visibility.py` | a₁ blind ∝ 1/k²; a₂ sees, coefficient converging to 7/60 | PASS (gated) |
| 136 | `test_136_a2_no_constraint.py` | a₂ adds nothing beyond a₁ | PASS (clean negative; gated) |
| 137 | `test_137_a2_not_a_budget.py` | a₂ is UV-dominated, cannot be an intrinsic budget | PASS (negative; question mis-posed; gated) |
| 138 | `test_138_a1_sign_discriminator.py` | F positive on scalar, negative on TT | PASS (gated) |

### The multiplier table

| # | script | one line | status |
|---|---|---|---|
| 139 | `test_139_F_scalar_multiplier.py` | (λ−3), measured exactly zero at the translation mode | PASS (gated) |
| 140 | `test_140_F_TT_multiplier.py` | (μ−2) on constructed TT tensors | PASS (gated) |
| 141 | `test_141_G_scalar_measurement.py` | G scalar, analytic derivatives | PASS (gated) |
| 142 | `test_142_G_scalar_derivation.py` | (λ−3)(7λ−20) derived. **Presentation script: its measured values come from 141** | exploratory: read the output |
| 143 | `test_143_G_TT_derivation.py` | (μ−2)² derived and verified | PASS (gated) |
| 144 | `test_144_adjK_newton_parity.py` | adj(K) = T_{n−1}; ᴹ = −G = T₂; coincide only at n = 3; intrinsic iff n odd | replaced by `test_155_adjK_verification` |

### The canal tie as a variational statement

| # | script | one line | status |
|---|---|---|---|
| 145 | `test_145_canaltie_variational.py` | drift dial, pole-regular profile | PASS (gated) |
| 146 | `test_146_canaltie_quartic_law.py` | J at the tie to 5e-14; **quartic** detuning law, coefficient scaling as δ⁴ | replaced by `test_348_second_variation_conformal` |
| 147 | `test_147_branch_pole_artefact.py` | interior grids; the negative det ᴹ minimum is a quadrature artefact | exploratory: read the output |

### Structural

| # | script | one line | status |
|---|---|---|---|
| 148 | `test_148_fermionic_RP.py` | A1–A5, independent build, six random (p,m); forward PSD always, backward never | PASS (gated) |
| 149 | `test_149_twistor_levi_form.py` | branch condition as uniform strict pseudoconvexity. **§C8 is replaced by 148** | PASS (§C10.2; gated) |
| 150 | `test_150_D_prefactor_forms.py` | three candidate forms of D against each other | replaced by `test_337_shell_metrics_first_order` |

### Path curvature

| # | script | one line | status |
|---|---|---|---|
| 152a | `test_152a_path_curvature_stacking.py` | the dilation family; forced vs pole-pinned stacking | PASS (gated) |
| 152b | `test_152b_path_curvature_stacking.py` | step-size certificate; can one W₀ straighten all worldlines? | PASS (no; gated) |
| 153 | `test_153_path_curvature_compactness.py` | scaling against compactness; weak-field limit | PASS (gated) |

### Verification-phase scripts

| # | script | one line | status |
|---|---|---|---|
| 154 | `test_154_J_degree_verification.py` | independent re-derivation: det ᴹ = (det K)², the revolution reduction, the corrugation threshold | PASS |
| 154b | `test_154b_J_degree_ellipsoids.py` | J = 2π² on genuine ellipsoids of revolution, adaptive quadrature, 3.6e-15 | PASS |
| 155 | `test_155_adjK_verification.py` | independent check of adj(K) = T_{n−1} and the n = 3 coincidence | PASS |
| 156 | `test_156_conformal_cancellation.py` | numerical verification of the conformal cancellation identity, 5e-9 pointwise | PASS (gated) |

### Libraries

`ks_jlib.py` (compile_metric / evaluate / J), `ks_speclib.py` (S³ harmonics and quadrature),
`ks_pathlib.py` (E⁴ path curvature). **`ks_speclib` builds its grid at import and `ev()` and
`I()` close over the module globals, so a dependent must call `set_grid(n)` rather than
rebinding `CC, TT, PP, WV` locally.**

### Suite-wide

Scripts in this range either print gated checks and exit 1 on a failure, or are exploratory or replaced
(`_SILENT_SCRIPTS.txt`); every one exits 1 on a crash. Tests 123–126b pass data through `/tmp`, so each pair runs in
order on one machine.


## Tests 157–190 — the referee tests and the physics beyond Paper VII

*Scripts in `referee_tests.zip`, `extensions_scripts.zip`, `paper2_scripts.zip`,
`paper3_scripts.zip`. Gated: each prints PASS/FAIL and exits 0 or 1, apart from the replaced ones their rows name
(listed in `_SILENT_SCRIPTS.txt`).*

| # | script | what it settles |
|---|---|---|
| 157 | `test_157_R2_D2_targets.py` | tr 𝕄 = R/2 pointwise to 9.6e-16. **Its own diagnostic for tr(𝕄²) = \|G\|² is implemented wrongly and reports a large error; the identity is exactly true and that line should be disregarded** |
| 158 | `test_158_reduction_vs_J.py` | the δ²J reduction against direct evaluation, ratios 0.99930–0.99685 on three TT profiles |
| 159 | `test_159_cross_column_probe.py` | the mixed term $B(\mathrm{TT}, \mathrm{conf})$ of $\delta^2J$, probed on the ambient-translation and zonal $\ell = 2$ conformal directions; the zonal column's slope $+0.342$ is extraction contamination (159b, 159c). Replaced by `test_159c` |
| 159b | `test_159b_cross_column_refine.py` | the zonal column at half the $\epsilon$ pair: slope $+0.068$, shrinking with the scale. Replaced by `test_159c` |
| 159c | `test_159c_quarter_pin.py` | cross-column extraction: B(TT, conf) = 0 to floor; ladder 0.3416 → 0.0679 → 0.0152, ~4.5× per halving. **Single-scale extraction of mixed second derivatives against a conformal partner provably lies** — Richardson-extrapolate or use exact jets |
| 160 | `test_160_placement_gauge_law.py` | the placement transformation law, three gates |
| 161 | `test_161_pincer_template.py` | the three-leg pincer (the gate $\det\mathbb M < 0$, Chern–Lashof, sharp Alexandrov–Fenchel) on tri-axial Bianchi IX metrics, in the left-invariant frame, with the round and Berger gates. Replaced by `test_161d` |
| 161b | `test_161b_adjudicator.py` | two Ricci pipelines for Bianchi IX (Euler coordinates and the frame) compared on the round and Berger anchors: the coordinate pipeline meets the Berger gate up to its normalisation's factor 4, the Milnor-algebra one misses it, so the script prints OVERALL: FAIL and exits 0. Replaced by `test_161d` |
| 161c | `test_161c_pincer_scan.py` | the pincer scan in the coordinate pipeline, scale-corrected; its gates pass. Replaced by `test_161d` |
| 161d | `test_161d_milnor_scan.py` | tri-axial Bianchi IX in Milnor's closed forms: round (1,1,1) the unique survivor |
| 162 | `test_162_conformal_quartic.py` | the exact quartic coefficient of $J[e^{2u}\gamma]$ on the round $S^3$ |
| 163 | `test_163_zonal_blind_spot.py` | the zonal blind spot, pole-safe |
| 164 | `test_164_feasibility_map.py` | the feasibility map of the zonal conformal line $g_e = e^{2eu}\gamma$, $u = \cos^2\chi$, at the revolution construction's edge. Replaced by `test_164b_the_wall` |
| 164b | `test_164b_the_wall.py`, `test_164b_anatomy.py` | the $\det\mathbb M = 0$ event on the zonal conformal line, located and characterised (`the_wall`); `anatomy` is replaced by it |
| 165 | `test_165_nil_sol_pincer.py` | **ungated.** Its Nil³ half stands; its Sol half is replaced by 179 (Sol is $E(1,1)$, unimodular) |
| 166 | `test_166_dirac_rp.py` | Dirac: gap 3/2 exact, CM verified, RP PSD, 0 violations in 10⁴ |
| 167 | `test_167_thermal_leaf.py` | **withheld** on a factor of 2. β = 2π/κ is set by the leaf's geometry, the 2π being the full turn of the advance plane (Corollary 30.2) |
| 168 | `test_168_maxwell_rp.py` | Maxwell RP given b₁ = 0 |
| 169 | `test_169_yamabe.py` | Yamabe spectrum = trace-law operator at ξ = 1/8. **Definitional, not a coincidence** — 6ξ *is* ξR on the unit S³ |
| 170 | `test_170_corrugation_quantization.py` | the corrugation measure, stage 1 |
| 171 | `test_171_realizer_gauge_volume.py` | the realizer's gauge volume: the fibre measure is $\Gamma(M, \sigma^2)$ exactly |
| 172 | `test_172_weyl_count_induced.py` | the induced coefficient's continuum structure, the Sakharov reading: $M(\Lambda) \sim \Lambda^{3/2}/3$ |
| 173 | `test_173_tensor_completion.py` | the tensor completion of the induced term; rotation covariance at $p = 2$ |
| 174 | `test_174_p3_tt_spectrum.py` | the $S^3$ scalar and TT spectra |
| 175 | `test_175_p3_wishart.py` | the $p = 3$ stretch-tensor battery on $S^3$: rotation covariance, gated on the measured KS decay at rate $M^{-0.53}$ |
| 176 | `test_176_placement_spread_invariant.py` | the orbit is 2-dimensional, span{q, 1}: restackings with $\dot V \ne 0$ move the spread, $\dot V = 0$ leaves it exactly, label ratios are stacking-independent; 4 checks |
| 177 | `test_177_placement_residual_exact.py` | the residual, exact derivatives: converged to 5e-28, invariant to 1.2e-47, monotone in compactness |
| 178 | `test_178_slice_diagonality.py` | **restacking is an ADM lapse-and-shift change**; h_ij unchanged; kinetic scalar 2π²a³(ȧ² + V̇²) |
| 179 | `test_179_sol_codazzi.py` | **Sol³ excluded by the criterion**: the invariant norm $C_{ijk}C^{ijk}$ is 16 (the coordinate-component sum is $16\cosh4z$). Carries a positive control against the `expand_trig` trap |
| 180 | `test_180_eos_ladder.py` | w_k = −1 + k/3; the defect-network correspondence; the renormalization audit |
| 181 | `test_181_sl2r_gate.py` | SL̃₂(ℝ): det 𝕄 = −7/64. Three controls. Bonus: Ẽ(2) has det 𝕄 = 0 |
| 182 | `test_182_maxwell_b1_condition.py` | the Maxwell condition is b₁ over ℝ, not H¹(·;ℤ) — torsion is invisible to Hodge theory |
| 183 | `test_183_H_rung_corrugation.py` | ∫R dV **exactly** invariant; ∫H dV excess ∝ A². **Two pre-registered predictions refuted and recorded, not re-fitted** |
| 184 | `test_184_degenerate_branch_compact.py` | **the farthest-point theorem.** Unit sphere saturates the bound |
| 185 | `test_185_photon_worldline.py` | **its claim fails (RETRACTIONS F31):** it attributes the leaf's advance to the photon, against Corollary 2.5 |
| 186 | `test_186_peculiar_decay.py` | **its claim fails (RETRACTIONS F32):** its identification caps γv at c, hence v at 0.707c |
| 187 | `test_187_friedmann_budget.py` | the budget reading of the Friedmann equation, declined |
| 188 | `test_188_redshift_same_law.py` | **its claim fails (RETRACTIONS F32):** it rests on 186 |
| 189 | `test_189_prop4a1_expanding.py` | RP on an expanding leaf by the dilation's conformal map: ξ = 1/6 and m = 0. Masses go through the turn and the inflaton through de Sitter's weight (`test_652`; derivation Props 4a.2e–g) |
| 190 | `test_190_referee_verification.py` | 𝔇 curvature form on three bases; Sol residual; and the signed/unsigned J distinction |

**Three scripts pass their own gates and are wrong.** 185, 186 and 188 carry banners saying so, and the reasons are
in RETRACTIONS F31–F32: a test that passes and is still wrong is worth having on file.


## KO-era consistency checks and exploration — historical

`test_30_monopole_dipole.py`, `test_31_dipole_axis_consistency.py`, `test_32_anisotropy_discriminator.py` (the KO-era dipole/axis consistency checks, explicitly labelled "consistency checks, not predictions" in the KO record); `test_23_wrinkle_gravitation.py`, `test_24_rar_shape.py` (rotation-curve-adjacent exploration); `test_15_embedding_rigidity.py`, `test_16_void_bulge_threshold.py`, `test_17_void_reconciliation.py`, `test_27_detM_void_smoothing.py` (void-era det-M exploration; the radial-graph criterion replaces it, RETRACTIONS F1); `test6`–`test8`, `test10`–`test14`, `h0_estimate.py` (pre-KS lineage exploration: drag, cooling/expansion, tautology check, microphysics, correlated predictions, geometry mismatch, group-level continuation, LIV bounds, H₀ estimate).

## The June 2026 session scripts — the discovery record

`ko_sigma.py`, `ko_voids.py`, `ko_flat.py`, `ko_flat_compensated.py`, `ko_obstr_check.py`, `ko_order2.py`, `ko_order2_ang.py`, `ko_angular.py`, `ko_embed.py`, `ko_probe2.py`, `verify.py` — the working scripts of the June 2026 embedding resolution, in which the conformal-ansatz artefact was found and the radial-graph criterion established; tests 57 and 58 and the derivation state the results, and these are the discovery record. `ko_bigbang_eta.py`, `ko_fermion_reflection.py` — session scripts for the big-bang dual and the chirality thread (derivation §4b).



---

## Tests 191–272

*Each states its claims before testing them and exits non-zero on failure. Titles follow the scripts'.*

**⚠ Read `RETRACTIONS_sep26.md` with this range.** *Its entries F29, F30, M1, M6, M7, M8 and M10 name the tests here
whose claims fail; the table "Tests that replace others" below says which test replaces which.*

| test | what it addresses |
|---|---|
| `test_191_ghy_k1_rung` | test_191 -- IS THE k=1 RUNG THE GIBBONS-HAWKING-YORK TERM? The rung scales as $a^2$, has $w = -2/3$, is the only rung **odd** in $K$, and $\int H\,dV$ is the first variation of volume under normal deformation |
| `test_192_stretch_spans_TT` | test_192 -- DOES THE CORRUGATION STRETCH TENSOR SPAN THE TT SECTOR? THE QUESTION, AND WHY IT IS THE… |
| `test_193_corrugation_polarization_map` | test_193 -- THE CORRUGATION-TO-POLARIZATION MAP, ITS AMPLITUDE LAW, AND ITS JACOBIAN test_192… |
| `test_194_emergent_gaussianity` | test_194 -- EMERGENT GAUSSIANITY OF THE CORRUGATION-INDUCED WAVE, AND THE SIZE OF THE DEPARTURE… |
| `test_195_zeropoint_vs_ceiling` | test_195 -- DOES THE GRAVITON ZERO-POINT AMPLITUDE FIT INSIDE THE CAUSAL CEILING? THE QUESTION |
| `test_196_where_einstein_hilbert_sits` | test_196 -- WHY ln det G GIVES A MASS TERM, AND WHERE EINSTEIN-HILBERT ACTUALLY SITS IN THE… |
| `test_197_a1_induced_newton` | test_197 -- THE a_1 COEFFICIENT, THE SIGN, AND THE INDUCED NEWTON CONSTANT test_196 located… |
| `test_198_no_4d_EH_and_tension` | test_198 -- THERE IS NO FOUR-DIMENSIONAL EINSTEIN-HILBERT TERM TO RECOVER, AND WHAT THAT MEANS FOR… |
| `test_199_nonunimodular_bianchi` | test_199 -- VERIFYING THE CLAIMED EXCLUSION OF ALL NON-UNIMODULAR BIANCHI TYPES An external… |
| `test_200_external_claims_batch` | test_200 -- BATCH VERIFICATION OF THE REMAINING EXTERNAL CLAIMS Every item still marked TO VERIFY in… |
| `test_201_external_claims_22_25` | test_201 -- VERIFICATION OF THE NEW EXTERNAL CLAIMS, SECTIONS 22-25 Four new sections in the updated… |
| `test_202_weinberg_witten` | test_202 -- DOES WEINBERG-WITTEN FORBID THE CORRUGATION GRAVITON? |
| `test_203_third_external_doc` | test_203 -- VERIFICATION OF THE THIRD EXTERNAL DOCUMENT A different external model, September 2026 |
| `test_204_dimensional_audit` | test_204 -- DIMENSIONAL AUDIT OF THE INDUCED NEWTON CONSTANT |
| `test_205_4d_corrugation_heat_kernel` | test_205 -- THE FOUR-DIMENSIONAL CORRUGATION HEAT KERNEL, WITH THE POLARIZATIONS COUNTED AND THE… |
| `test_206_gate_is_euler_characteristic` | test_206 -- WHAT THE REALIZABILITY GATE IS, AND WHY THE LADDER IS THE LOVELOCK SERIES THE QUESTION |
| `test_207_neckpinch_obstruction` | test_207 -- DOES THE CRITERION OBSTRUCT A NECKPINCH? An external analysis claims that as a leaf… |
| `test_208_regge_wheeler_parity_refuted` | test_208 -- THE CLAIMED REGGE-WHEELER PARITY SELECTION IS FALSE An external analysis claims that on a… |
| `test_209_global_meagerness_claim` | test_209 -- THE CLAIMED GLOBAL MEAGERNESS PROOF: WHAT HOLDS AND WHERE IT FAILS A delegated derivation… |
| `test_210_second_variation_convex` | test_210 -- THE TERM THAT COULD NOT BE DROPPED IS CONTROLLED BY STRICT CONVEXITY test_209 found that… |
| `test_211_retraction_and_reformulation` | test_211 -- test_210's CLAIM FAILS, AND THE CORRECT FORMULATION… |
| `test_212_T2m_is_lovelock` | test_212 -- T_{2m} IS THE m-TH LOVELOCK TENSOR, AND IS THEREFORE INTRINSIC This closes the one step… |
| `test_213_lemma21_refuted` | test_213 -- LEMMA 2.1 IS FALSE, AND THE CORRECT STATEMENT IS WEAKER The delegated derivation's Lemma… |
| `test_214_contractibility` | test_214 -- CONTRACTIBILITY OF THE CONVEX REALIZABLE MODULI SPACE W4 |
| `test_215_nonunimodular_proof` | test_215 -- NO NON-UNIMODULAR BIANCHI GEOMETRY IS REALIZABLE: A PROOF test_199 supported the… |
| `test_216_xcf_route_to_W3` | test_216 -- THE CROSS CURVATURE FLOW AS A ROUTE TO W3, AND WHAT IT SHOWS Three attempts to establish… |
| `test_217_ceiling_is_spacelike` | test_217 -- THE CAUSAL CEILING IS NOT A POSTULATE |
| `test_218_horizon_cap_general` | test_218 -- THE HORIZON CAP IDENTITY IS GENERAL, AND Z IS THE EUCLIDEAN CAP RADIUS The corpus records… |
| `test_219_nothing_closes_and_horizon` | test_219 -- "NOTHING CLOSES" AGAINST THE OBJECT THAT DOES, AND WHAT A HORIZON IS IN ADVANCE TERMS… |
| `test_220_conventions_and_maxwell` | test_220 -- THE TWO BLOCKING CONVENTION DISCREPANCIES, AND MAXWELL NUMERICS Two items were flagged as… |
| `test_221_starobinsky_placement` | test_221 -- STAROBINSKY INFLATION SITS IN THE SAME EXPANSION AS LAMBDA AND G The inflaton problem has… |
| `test_222_advance_and_bunch_davies` | test_222 -- ADVANCE IS THE PARALLEL BODY, AND BUNCH-DAVIES IS FORCED IN SCOPE Two questions, both… |
| `test_223_quantum_stress_targets` | test_223 -- QUANTUM STRESS-ENERGY AGAINST THE SELECTION RULE: THREE TARGETS Paper VIII's Section 7.3… |
| `test_224_matter_corrugation_coupling` | test_224 -- THE COUPLING IS DERIVED, NOT INSERTED, AND IT IS NOT A SOURCE test_223 narrowed Section… |
| `test_225_kernel_anisotropy` | test_225 -- THE KERNEL ANISOTROPY: PHYSICAL, UNOBSERVABLE, AND ABSORBABLE test_224 derived the… |
| `test_226_support_function_structure` | test_226 -- THE FRAMEWORK IN SUPPORT-FUNCTION COORDINATES Support functions have now paid out twice… |
| `test_227_global_meagerness_symbol` | test_227 -- GLOBAL MEAGERNESS CLOSES, BY THE PRINCIPAL SYMBOL Three attempts at maths paper 2's Open… |
| `test_228_full_symbol_ellipticity` | test_228 -- THE FULL PRINCIPAL SYMBOL, AND THE KERNEL IS K-DEPENDENT… **Its ellipticity claim fails as stated (RETRACTIONS M7): the symbol is TT-injective iff $\xi^{\mathsf T}(\sigma_1g - K)\xi \ne 0$, and injective modulo the immersions everywhere (`test_325`, `test_332`).** |
| `test_229_symbol_consequences` | test_229 -- THREE THINGS THE SYMBOL GIVES THAT NOBODY ASKED IT FOR test_227 used the symbol to close… |
| `test_230_bgy_literature_scope` | test_230 -- THE BRYANT-GRIFFITHS-YANG LITERATURE DOES NOT COVER OUR CASE test_229 flagged… |
| `test_231_cartan_characters` | test_231 -- CARTAN CHARACTERS OF THE REALIZABILITY SYSTEM… **Its characters fail (RETRACTIONS M8): they stack single covectors, not Cartan's flag; Cartan's test is `test_325`'s.** |
| `test_232_involutivity` | test_232 -- THE INVOLUTIVITY TEST, AND test_229's COUNT… **Its P2 rank 15 fails (RETRACTIONS M8): the prolongation carries a spurious multiplicity factor; the rank is 12, and Cartan's test holds (`test_325`).** |
| `test_233_degenerate_boundary_symbol` | test_233 -- THE SYMBOL AT THE DEGENERATE BOUNDARY… **Its P3, the rank rising to 3, fails (RETRACTIONS M1). Its P4 holds at covectors orthogonal to the vanishing principal direction, where the smallest TT singular value stays bounded; at the others both grow like $1/k_3$ (`test_341` P3).** |
| `test_234_so4_weinberg_witten` | test_234 -- THE SO(4) COUNTING FOR WEINBERG-WITTEN Weinberg-Witten was flagged twice this corpus as… |
| `test_235_two_quantum_no_pole` | test_235 -- THE TWO-QUANTUM STATE: NO GRAVITON POLE, AND WHAT THAT COSTS test_234 settled the SO(4)… |
| `test_236_nine_quarters_control` | test_236 -- THE 9/4 CONTROL: COINCIDENCE, NOT STRUCTURE The leaf tension came out sigma = 9/4 in… |
| `test_237_degenerate_interface` | test_237 -- THE TWO HANDLES ON THE DEGENERATE BRANCH DO NOT RECONCILE Two independent descriptions of… |
| `test_238_least_slip_renormalisation` | test_238 -- LEAST SLIP AS A RENORMALISATION: WHAT IT DOES AND DOES NOT DO A guess raised in session:… |
| `test_239_scoping_N` | test_239 -- SCOPING N, AND n_s IS THE WRONG OBSERVABLE test_221 placed Starobinsky… |
| `test_240_tensor_spectrum_convolution` | test_240 -- THE TENSOR SPECTRUM IS A CONVOLUTION, AND THAT IS WHERE r WOULD DIFFER test_239… |
| `test_241_rp_not_the_obstruction` | test_241 -- RP IS NOT THE OBSTRUCTION, AND THE EXPANDING-LEAF SETUP Two things, prompted by the… |
| `test_242_blue_tensor_tension` | test_242 -- THE CORRUGATION TENSOR SPECTRUM COMES OUT BLUE |
| `test_243_tt_projection` | test_243 -- TT PROJECTION DOES NOT RESCUE THE TENSOR SPECTRUM test_242 found the corrugation tensor… |
| `test_244_two_flows` | test_244 -- THE TWO FLOWS, ACTUALLY RUN The ledger cites XCF and Huisken's volume-preserving mean… |
| `test_245_sigma_forced` | test_245 -- sigma = 9/4 IS FORCED, NOT FITTED Two independent conditions on the leaf tension, neither… |
| `test_246_P_variable_and_symbol` | test_246 -- THE BRANCH-FREE VARIABLE P AND ITS SYMBOL Scripting two results that existed only in… |
| `test_247_first_law` | test_247 -- THE FIRST LAW FALLS OUT OF THE LADDER'S CHAIN RULE The narrow entry to the thermodynamics… |
| `test_248_legendre` | test_248 -- THE FACTOR OF TWO IS THE LEGENDRE TRANSFORM, AND THE LADDER CARRIES THE WHOLE… |
| `test_249_thermodynamic_selection` | test_249 -- THERMODYNAMIC CONSISTENCY *IS* ALEXANDROV-FENCHEL, AND IT SELECTS THE ROUND SPHERE… |
| `test_250_self_consistency` | test_250 -- THE SELF-CONSISTENCY LOOP: THE EUCLIDEAN HALF, AND WHERE IT CLOSES |
| `test_251_three_items` | test_251 -- THREE ITEMS, KEEPING THE FRAMEWORK WHOLE (its P1, P2, P4 and P5 are replaced by `test_256`; its docstring's general claims by `test_267`) |
| `test_252_second_law` | test_252 -- THE SECOND LAW IS MONOTONE HADWIGER, AND HUISKEN DOES NOT VIOLATE IT A3 questions 1 and 2 |
| `test_253_entanglement_and_eos` | test_253 -- THE AREA LAW IS NOT AN INPUT, AND THE LADDER HAS AN EQUATION OF STATE Two questions… |
| `test_254_both_gates` | test_254 -- BOTH TRACTABLE GATES, LIFTED Two of the three gated items turn out to be answerable, and… |
| `test_255_closed_leaf_indefinite` | test_255 -- ON A CLOSED LEAF, THE INDEFINITE BRANCH ONLY OCCURS BEHIND A DEGENERATE LOCUS. det 𝕄 > 0 everywhere forces 𝕄 > 0; re-derives the known peanut/dumbbell result for one radial-graph family… |
| `test_256_kernel_defines_metric` | test_256 -- THE KERNEL DEFINES THE METRIC, EXACTLY . Replaces `test_251` P1, P2, P4 and P5… |
| `test_257_tension_regulator_one_field` | test_257 -- THE TENSION THROUGH THE OS AXIS, THE FORCED REGULATOR, AND ONE FIELD. Every quantity labelled [E4], [OS] or [M]… |
| `test_258_native_G_S3_stack` | test_258 -- G FROM THE MEASURE ON THE S³ STACK: ONE FIELD, THE SLOPE WALL, THE ENERGY RUNG. $G = 6\pi/\Lambda^2$, $\sigma = 9/4$ natively… |
| `test_259_G_with_matter` | test_259 -- G WITH MATTER IN THE KERNEL, IN THE LEAF-BY-LEAF MEASURE. $G_T/G = 2\sqrt\gamma/(1+\gamma)$: unchanged for isotropic matter and vacuum energy, unchanged at first order for any matter… |
| `test_260_pinch_family` | test_260 -- THE PINCH FAMILY: WHAT STOPS A LEAF PINCHING. The criterion stays satisfied; $W_3 = 2\pi^2$ is pinned; two lobes need $4\pi^2$… |
| `test_261_spherical_branch_map` | test_261 -- THE BRANCH MAP OF A SPHERICAL LEAF. The horizon is the profile's turning point (not degenerate; indefinite branch); the degenerate sphere is its inflection, where the advance–normal overlap peaks; statically convex where $\rho > \bar\rho/3$; a lump on the bubble flips at $R_*^3 = Ma^2$, GR's static radius at $\Lambda = 3/a^2$.… |
| `test_262_primordial_tensor_conformal_stack` | test_262 -- THE PRIMORDIAL TENSOR SECTOR ON THE S³ STACK. Flat $E^4$ in $u = \ln a$ is $a^2$ times the cylinder, so the corrugation is conformally coupled; its TT composite needs $\ell_1+\ell_2 \ge L+2$ and through OS is a two-corrugon continuum from $L+4$, above the graviton level; never amplified, negligible at CMB scales.… |
| `test_263_primordial_lift_S3_stack` | test_263 -- THE PRIMORDIAL LIFT ON THE S³ STACK: WHAT THE PHASE CHANGE HAS TO SUPPLY. A uniform lift is a dilatation of the stack; a lift with no built-in scale is flat on $S^3$, $\Delta^2 = n^2/(n^2-1)$; the tilt must be a drift of the birth amplitude, $-0.035$ per e-fold near $a\approx10^3\ell_p$; modes are born inside the Hubble radius below the wall scale… |
| `test_264_cap_energy_fluctuations` | test_264 -- ENERGY FLUCTUATIONS IN CAPS OF THE LEAF: AREA LAW IN THE VACUUM, VOLUME LAW IN HEAT. Ward controls exact; vacuum cap variance $\propto$ boundary area $\times L_{\max}^4$ (flat lift spectrum); heat adds a volume law (red); vacuum amplitude $\sim 3\times10^7\times$ observed… ⚠ *Its P4's flat vacuum and P5's amplitude fail (RETRACTIONS F8; `test_271`)* |
| `test_265_round_stack_and_bounce_leaf` | test_265 -- HOW ROUND THE STACK GETS, AND THE RIPPLES ON A BOUNCE LEAF. Below $\Lambda a = \sqrt8$ only gauge modes fit, so the first leaves are round; lumpiness peaks near $\zeta_{\rm rms} = 0.4$ and fades as $\sqrt2/\Lambda a$; the stack forgets lumps as $(a'/a)^{\ell+1}$; a bounce leaf's Jacobi operator is $-\nabla^2 - 3/a^2$ and its ripples are blue… |
| `test_266_flat_lift_measure_and_ladder_spacing` | test_266 -- THE MEASURE THAT MAKES THE LIFT FLAT, AND THE 122 ORDERS AS A LADDER SPACING. On the stack $r^4\Delta^2 = (-\partial_u^2+\ell^2)(-\partial_u^2+(\ell+2)^2)$, no factor of $a$; on a leaf it gives $1/(4n\lambda)$, the log field, flat; a tilt is a scaling dimension; the tension and energy rungs differ by $(\Lambda a)^2/2$, and what that leaves on the leaf is the curvature term… |
| `test_267_radial_graph_meridional_curvature` | test_267 -- A RADIAL GRAPH'S MERIDIONAL CURVATURE IS NOT $\psi'$, AND EMBEDDED RADIAL GRAPHS CAN BE INDEFINITE. $k_{\rm mer} = (r^2+2r'^2-rr'')/(r^2+r'^2)^{3/2}$ equals $\psi'(s)$ only on the round leaf; $r = 1+\varepsilon\cos2\chi$ is embedded and indefinite for $\varepsilon > 1/5$; mathematics paper 5 §6.1b's corollary does not hold… |
| `test_268_rung_crossover_tilt_runs` | test_268 -- A TILT MADE BY TWO RUNGS CROSSING OVER RUNS AT TWICE ITS SIZE. With the tension's stiffness and $\Delta^2$ together, read at each mode's birth leaf, the spectrum tilts red; running/tilt $\to 4q-2 \ge 2$; where the tilt is $-0.035$ the running is $-0.069$, 9.6σ from Planck… |
| `test_269_ladder_log_rung_casimir` | test_269 -- THE LADDER'S SCALE-FREE TERM: THE LEAF'S CASIMIR ENERGY, $31/(240a)$. `test_258`'s dropped $O(1/a)$: $\zeta(-3)$ plus the slope wall's $1/4$, the same for every wall; textbook $1/(240a)$ plus $(1/576\pi^2)\int R^2\,dV$; the action grows by $31/240$ per e-fold… |
| `test_270_lumpy_leaf_casimir_stiffness` | test_270 -- WHAT THE CASIMIR TERM DOES TO A LUMPY LEAF. A lump in mode $\ell$ raises $\int R^2 dV$ by $(16\lambda^2-78\lambda+18)\varepsilon^2/a$; the tension's cost is $(\lambda+9)a^3\varepsilon^2/2$; on the birth leaf the Casimir share is 2.1% at $\ell=2$, $\sim0.9/\lambda$ beyond… |
| `test_271_matter_dent_and_area_law` | test_271 -- HOW MATTER DENTS THE LEAF, WHY A DENT CARRIES NO FIRST-ORDER TENSOR, AND WHY AN AREA LAW IS NOT A FLAT SPECTRUM. $\delta R = 4(\lambda-3)\zeta/a^2$; $R = 2Q+4P$; $\zeta_\ell = 4\pi Ga^2\delta\rho_\ell/(\lambda-3)$; first-order dents only rescale the metric; sharp caps show an area law for HZ and vacuum-like lumps alike; the vacuum's lumps dent blue… |
| `test_272_stack_four_sphere_frame` | test_272 -- DE SITTER RUN BACK THROUGH OS, ON THE STACK. *Read with the script's note; the file name is as run.* De Sitter's time reflection is reflection through the leaf $r = \ell$ (inversion), and its boosts are that leaf's $\ell = 1$ tilts, the foliation's centre moving; these maps keep the weight $\Omega = 2\ell^2/(\ell^2+r^2)$, with which the stack is the round $S^4$ of radius $\ell$ and the reflection leaf its equator, the only zero-bending leaf with the weight; P2's metric continuation is a cross-check only; $\Delta^2$ is the weight's Paneitz operator $D(D+2)$ = (minimal) × (conformal = the corrugation); the inflaton, minimally coupled with the weight, is on the stack the corrugation plus a reflectionless well $-2\,\mathrm{sech}^2\sigma$ on the reflection leaf; leaf Green functions $1/(2n)$, $1/(4n(n^2-1))$, $n/(2(n^2-1))$, so $G_{\min} = G_{\rm conf} + 2G_P$; $n = 1$ diverges at $m = 0$ exactly (Allen's zero mode; any mass lifts it, `test_652` P7) |

### Tests that replace others

| | |
|---|---|
| `test_211` | shows `test_210`'s claim fails (RETRACTIONS M10) and gives the correct formulation |
| `test_215` | replaces `test_199`'s numerical support with a **proof** |
| `test_227` | proves meagreness **by the principal symbol**; the $\delta^2J$ route fails (RETRACTIONS M10) |
| `test_232` | **corrects `test_229`'s count** |
| `test_325` | **replaces `test_231`'s characters and `test_232` P2's rank** (12, not 15, and Cartan's test holds: RETRACTIONS M8), and **`test_228`'s ellipticity** (RETRACTIONS M7) |
| `test_340` | **Corollary 24.4b's double root on every base**: the frozen-coefficient runs t107d–h and t109 report a transversal zero and a second root that belong to freezing $\beta$, $\mu$ |
| `test_341` | **bounds `test_233` P4** to covectors orthogonal to the vanishing principal direction |
| `test_328` | **the canal tie's amplitude half fails** (RETRACTIONS M6: Paper 6 §3.2's iff, test 75's iff); the angular half stands (Theorem 22.1) |
| `test_245` | replaces the one-quantum ceiling proxy with $\Lambda_{\rm ceiling} = (16\pi^2\sigma)^{1/4}$ |
| `test_246` | **replaces `test_233` P3** (RETRACTIONS M1) |
| `test_248` | resolves the factor of two `test_247` flagged |
| `test_249` | answers the caution `test_248` carried |
| `test_251` | corrects `test_250`'s framing |
| `test_254` | lifts two of the three gates |
| `test_256` | **replaces `test_251`** P1, P2, P4 and P5: P1 tests 2×2 matrix inversion rather than Laplace–Beltrami, and P2, P4 and P5 cannot fail. `test_251` stays as run |
| `test_258` | **replaces `test_257` D1's value and gives $\sigma = 9/4$ natively**: on the $S^3$ stack, one field with the hard wall on the leaf slope gives $G = 6\pi/\Lambda^2$ through the energy rung, so $N = 2$ is not needed |
| `test_257` | **replaces `test_205` P3**: the corrugation is one field, so one heat kernel and $G = 12\pi/\Lambda^2$ in proper time; and it shows that `test_245`'s route rests on $N = 2$ and on a proper-time $G$, whose cutoff is not reflection positive (`test_258` gives the value natively) |
| `test_262` | **replaces `test_242` P3 and P5**: P3 amplifies the corrugation by putting a Lorentzian de Sitter $a(t)$ into the Euclidean action, and on the $S^3$ stack the corrugation is conformally coupled, so nothing is amplified; P5's "real tension" goes with it. P4's $k^3$ tail stands, at negligible amplitude. `test_242` stays as run |
| `test_271` | **replaces `test_264` P4's flat vacuum and P5's amplitude** (RETRACTIONS F8): the cap area law is the caps' edges, and the vacuum's large-scale lumps dent the leaf blue. P0–P3 and P4's heat half stand. `test_264` stays as run |
| `test_267` | **shows the general claims in `test_251`'s docstring fail** — $k_{\rm mer} = \psi'(s)$ for a radial graph, and "no embedded indefinite realizable leaf is known" — with mathematics paper 5 §6.1b's corollary (RETRACTIONS M3): an embedded radial graph can be indefinite (`test_255`'s family). The 16-sphere verdict stands (RETRACTIONS M2). `test_251` stays as run |

### The blue-tilt sequence

*`test_239` → `test_240` → `test_242` → `test_243` form one chain: computed with a Lorentzian $a(t)$, the corrugation
tensor spectrum comes out blue, and TT projection does not change that. `test_262` completes the chain through the OS
flip of the composite $\langle hh\rangle$: on the $S^3$ stack the corrugation is conformally coupled, so `test_242`
P3's amplified spectrum does not arise, and the $k^3$ white-noise tail stands at negligible amplitude. The scalar
spectrum's source is the inflaton, which is hosted (ledger rows 46, 137).*


## Tests 273–355

*Self-contained, each pre-registering its claims and exiting non-zero on any failure. The run log is `working docs/current/scripts_15oct26/RUN_RESULTS_15oct26.txt`. MA's bundle (325–327, 329–344 and 354, with the library `ratjets.py`) and MB's (345–353 and 355) carry their own run logs, `papers/maths/MA/RUN_LOG.txt` and `papers/maths/MB/RUN_LOG.txt`. 273–280 come from `working docs/current/intake_15oct26/`; 291 and 292 are Gemini's. The working write-up the entries cite is `working docs/current/KS_extensions_writeup_oct26.md`.*

| script | what it shows |
|---|---|
| `test_273_working_ledger_foundations` | test_273 -- WORKING-LEDGER FOUNDATIONS. *Derivation §§40.4, 41.1, 44.2.* |
| `test_274_ym_ns_liouville_identities` | test_274 -- GAUGE GAP, INSTANTON NUMBER, CEILING-FLAMM AND THE STACK FACTORISATION,. *Derivation §§40.1–40.2, 42.1; Remark 34j.10.* |
| `test_275_tilt_running_diagnostic` | test_275 -- WHAT THE RUNNING SAYS ABOUT THE TILT'S MECHANISM. *Working write-up H1–H2 (the tilt); derivation §45.3.* |
| `test_276_embedding_maxwell_liouville_split` | test_276 -- LIFT AND SLIP AS THE GRAVITOELECTRIC AND GRAVITOMAGNETIC POTENTIALS. *Derivation §42.4.* |
| `test_277_monopole_exclusion_vs_ym_winding` | test_277 -- WHAT THE LEAF'S TOPOLOGY ADMITS. *Derivation §40.2.* |
| `test_278_worldline_bundle_coherence` | test_278 -- WORLDLINE BUNDLES: COHERENCE, THE TWIST WALL, AND A WAVEPACKET'S SEAM. *Derivation §§39.4, 43.1.* |
| `test_279_sbrana_cartan_rank1_bianchi_and_willmore` | test_279 -- THE CUBIC CURVATURE BOUND AND THE RANK-ONE EINSTEIN TENSOR. *Derivation §§39.1–39.2.* |
| `test_280_main_derivation_and_papers_closures` | test_280 -- MAIN-DERIVATION AND PAPERS CLOSURES (P5 by the frequency argument, an mpmath check and the k = 1 counter-case). *Derivation §§39.2, 39.5.* |
| `test_281_cubic_bound_nonconvex` | test_281 -- THE CUBIC CURVATURE BOUND NEEDS NO CONVEXITY. *Derivation §§39.2, 39.5.* |
| `test_282_degenerate_branch_free_block` | test_282 -- ON THE DEGENERATE BRANCH, GAUSS LEAVES TWO FUNCTIONS FREE. *Derivation §39.1.* |
| `test_283_lump_seams` | test_283 -- EVERY LUMP HAS A SEAM: THE DEGENERATE BRANCH IS GENERIC. *Derivation §39.4.* |
| `test_284_kernel_caps` | test_284 -- WHAT THE KERNEL CAPS. *Derivation §40.3.* |
| `test_285_instanton_anomaly_sign` | test_285 -- DOES THE TRACE ANOMALY SOFTEN OR STIFFEN THE KERNEL AT AN INSTANTON CORE?. *Derivation §40.4.* |
| `test_286_rigid_rotations_on_S3` | test_286 -- RIGID ROTATIONS OF THE LEAF NEVER DECAY. *Derivation working write-up C4 (Navier–Stokes; not in canon).* |
| `test_287_rh_structure_on_the_stack` | test_287 -- WHAT THE STACK CARRIES OF THE ZETA FUNCTION. *Derivation §44.* |
| `test_288_lift_counterterm_carries_the_zeros` | test_288 -- THE LIFT COUNTERTERM CARRIES THE ZEROS RATHER THAN REMOVING THEM. *Derivation §44.4.* |
| `test_289_shared_sum_of_cubes` | test_289 -- WHY THE c = 1 STRING AND THE LEAF SHARE -1/240. *Derivation §42.2.* |
| `test_290_evaporation_endpoint` | test_290 -- WHERE EVAPORATION MEETS THE CEILING. *Derivation §41.5.* |
| `test_291_op6_codazzi_block_system` | test_291 -- THE CODAZZI BLOCK SYSTEM ON THE RANK-ONE BRANCH, THROUGH THE SBRANA–CARTAN CLASSES. *Derivation §39.1.* |
| `test_292_evaporation_endpoint_no_remnant` | test_292 -- THE EVAPORATION ENDPOINT: A FINAL BURST, NO REMNANT (Gemini's script, verbatim). *Derivation §41.5.* |
| `test_293_node_lift_green_function` | test_293 -- THE NODE-TO-LIFT MAP ON THE LEAF: THE GAUSS-LAW GREEN FUNCTION. *Derivation §42.1.* |
| `test_294_kernel_cap_floor_and_weak_cp` | test_294 -- THE INSTANTON FLOOR FROM THE KERNEL, AND WEAK CP IN A POSITIVE MEASURE. *Derivation §§40.3–40.5.* |
| `test_295_chiral_frame_connections` | test_295 -- REALIZABILITY IS FLATNESS OF BOTH CHIRAL FRAME CONNECTIONS. *Derivation §38.* |
| `test_296_node_lift_jacobian` | test_296 -- THE JACOBIAN OF THE NODE-TO-LIFT MAP IN THE E4 MEASURE. *Derivation §§42.2, 43.1.* |
| `test_297_inflaton_reversed_through_os` | test_297 -- THE MEASURED SPECTRUM, REVERSED THROUGH OS: WHAT HAS TO EXIST IN E4. The forward projector keeps one state per chirality block; chord powers keep their tilt through OS; the ladder's $R^2$ (Remark 34j.9) puts a Starobinsky scalaron at $M = \Lambda$, $1.7\times10^6$ too heavy for the CMB; the inherited inflaton's tilt is the depth of the Pöschl–Teller well of Prop 4a.2d, red exactly when the homogeneous bound state is below zero. *Derivation §4a.2c–4a.2d, Remarks 31.3, 34j.9–34j.10; write-up H5.* P7's $r < 0.036$ bound on $H$ is standard inflation's; in KS primordial tensors are second order (Remark 37.2), and the amplitude bound ($H/\Lambda < 2\times10^{-5}$) gives the same conclusions (write-up H5). |
| `test_298_closed_leaf_poisson_and_jeans` | test_298 -- THE CLOSED-LEAF POISSON LAW IS GR'S, ITS l = 1 ZERO IS GAUGE, AND THE QUANTUM JEANS SCALE CARRIES NO CURVATURE FACTOR. The dent law computed from the metric; Obata's identity for $\ell = 1$; GR's closed-FRW density growth local (no $\lambda$, no $K$); the Schrödinger–Poisson Jeans threshold on $S^3$; the closed-leaf Diósi–Penrose form against the flat one. *Derivation Remark 31.3, Remark 34k.5, §4a.2c; write-up G7.* |
| `test_299_os_step_computed` | test_299 -- THE OS STEP AND THE LEAF SPECTRUM, COMPUTED RATHER THAN QUOTED. Tightens `test_297`, whose reflection-leaf chord line is a tautology: the $S^4$ Green function's homogeneous mode $1/\mu$ and its late-slice slope $-\Delta_-$; the leaf spectrum by quadrature; Starobinsky from its potential. *Derivation §4a.2c–4a.2d; write-up H5.* |
| `test_300_photon_has_no_clock` | test_300 -- WHY THE PHOTON HAS NO CLOCK: u_w = 0 FROM CONFORMAL INVARIANCE ON THE STACK. The budget is the mass shell; only the 4D 2-form Hodge star is scale-blind; the leaf's curl eigenforms and Maxwell on the cylinder; a Proca mass picks up $e^{2\sigma}$; the two helicities are self-dual and anti-self-dual modes on the leaf's two $SU(2)$s. *Derivation §2 (Corollary 2.5), §4a.2, Remark 34j.7, §38; write-up G8.* |
| `test_301_wall_keeps_the_leaf_smooth` | test_301 -- WHY THE WHOLE LEAF CANNOT BE FLEXIBLE: THE WALL KEEPS EVERY CONFIGURATION SMOOTH, AND ONLY DECAYING CONTENT HIDES IN CORRUGATIONS. Derivative variances finite to every order with the wall, divergent without it; a corrugation's averaged metric gain fixed by slope while its curvature grows with frequency; Theorem 18.2's ball average vanishing for $p > 0$ and not for $p = 0$. *Derivation Remark 17.5a (17 October), §34j Route 2, Theorem 18.2, §38.5.* |
| `test_302_bianchi_ix_by_algebra_and_least_slip` | test_302 -- BIANCHI IX EXCLUDED BY ALGEBRA ALONE, AND LEAST SLIP AS HAMILTON'S PRINCIPLE. Milnor's Ricci from the frame connection; the constant-diagonal Codazzi system of rank 2 with umbilic kernel off Heron's exceptional set, where $R = 0$ and $\det\mathbb M < 0$; umbilic means round; the Flamm slope, tilt and weak-field Lagrangian. *Derivation Theorem 15.1(a′), Remark 25.8 (17 October).* |
| `test_303_master_brief_checked` | test_303 -- THE 17 OCTOBER MASTER BRIEF, CHECKED: THE GAUGE SECTOR LEAVES G ALONE, A MINIMAL SCALAR'S WELL IS EINSTEIN-HILBERT SHAPED, THE CASIMIR TERM BY EULER-MACLAURIN, AND THE SHORTCUTS. Theorem 15.1(a′)'s exceptional set is real ($K = \mathrm{diag}(-2,1,0)$ at $\lambda = (1,4,9)$); $31/240$ by Euler–Maclaurin for any wall; the photon's multiplicity $2\lambda_m$ leaves no Einstein–Hilbert term under the one wall; the Pöschl–Teller well's $\Lambda^2/16\pi^2\ell^2$, half the rung; $\mathcal G$ by partial fractions; the collar's slots; real $K$ gives Jarlskog zero. *Write-up Part L (L2–L7); derivation Remark 34j.9, Props 4a.2d, 4b.2, 4b.6, 40.1, 40.3, 42.1, Theorem 15.1(a′).* |
| `test_304_explicit_formula_on_the_stack` | test_304 -- THE EXPLICIT FORMULA ON THE STACK: THE ZEROS SEE THE IGNITIONS, THE LEVEL COUNT IS RIEMANN'S THETA, AND WHICH POSITIVITY RH NEEDS. Landau's sum over 200 zeros dips at the prime-power ignition steps with von Mangoldt depths; the level count fixed by Prop 44.1's reflection through $a = 1/\Lambda$ has the completed zeta as its Mellin transform, $\Gamma$ factor included (the $\Gamma$ factor is the stage operator's heat trace, and the wall is the step: §54.4, §62); Riemann's one-sided integral; $\xi'/\xi$ as the mean advance and Lagarias's sign; the free positivity and what the continuum subtraction costs. *Write-up Part L (L9); derivation §44, §42.1, Remark 34j.10.* |
| `test_305_shannon_and_dyson_on_the_stack` | test_305 -- SHANNON AND DYSON ON THE STACK: THE QUANTUM PRESSURE IS ENTROPY PRODUCTION, HEISENBERG FROM THE JACOBIAN, THE MEASURE AND THE WALL FROM MAXIMUM ENTROPY, THE LAST QUANTUM CARRIES THE LAST BIT, AND THE PANEITZ KERNEL IS THE FOUR-DIMENSIONAL COULOMB GAS. de Bruijn's identity on $S^3$; Cramér–Rao and $\Delta x\,\Delta p \ge \hbar/2$ from the Fisher term; Gaussian measure and Gibbs wall as maximum-entropy laws; the walled leaf's finite, volume-like dimension and exact sampling; one nat, one bit, then the last quantum; $\ln r$ for $\Delta^2$ in 4D, the chord, Vandermonde = Slater; Lee–Yang zeros on the circle for a ferromagnetic ring. *Write-up L13; derivation Theorems 42.2, 43.1, Props 4a.2d, 41.5, Remark 34l.2.* |
| `test_306_wall_shape_heat_trace_and_the_lift_as_curvature_perturbation` | test_306 -- THE WALL IS THE STEP, RIEMANN'S GAMMA IS THE HEAT TRACE, THE END OF EVAPORATION SITS AT -zeta(-1), AND THE LIFT IS COSMOLOGY'S CURVATURE PERTURBATION. $G$ depends on the wall's shape ($G\Lambda^2 = 6\pi\sqrt{m_3}/m_1$), and canon's step gives $6\pi$ and $\sigma = 9/4$; maximum entropy under a hard bound is the step; $\Gamma$ as the Mellin transform of the stage operator's heat trace; $M_{\rm end}/T_{\rm end} = -\zeta(-1)$ with the step; the dent law as the curvature-perturbation identity. *Write-up L16–L18; derivation §34j Route 2, Remark 5.5, Props 41.5, 42.1, 4a.2d, Remark 31.3.* |
| `test_307_penrose_first_leaves_jost_charged_throat_firewall` | test_307 -- THE PENROSE ROUTE IS A BOUNDARY TERM, THE FIRST LEAVES HAVE NO SHAPE, THE COMPLEX BOOST IS A REAL ROTATION, THE CURVATURE SHIFT IS THE HEAT KERNEL'S R/6, THE CHARGED THROAT GOES FLAT AT EXTREMALITY, AND A FIREWALL CANNOT SIT ON ITS HORIZON. A graph leaf's $R$ is Lam's flat divergence, Flamm saturates Penrose; below $\Lambda a = \sqrt8$ only $E^4$'s dilation and translations are born, and closed FRW is Weyl-flat; Jost's $i\pi$ boost as the rotation in L1's plane; $a_1 = R/6$; the Reissner–Nordström throat's vertex curvature is its surface gravity; a ceiling-density layer outweighs its hole by $6\Lambda M$; 45 checks. *Write-up L16, L19; derivation Prop 34b.1a, Prop 30.1, Remark 31.3, Theorem 4b.3, Props 41.5, Remark 34j.10, Remark 40.2a, Remark 5.6.* |
| `test_308_matrix_rederivation_checked` | test_308 -- THE MATRIX'S FORTY-ONE CELLS, REDERIVED (GEMINI AND GPT), CHECKED INDEPENDENTLY. The Gaussian seam's $\gamma$ identity; Proposition 4b.6's exact $\eta(0) = -6\zeta(-1) = \tfrac12$; the exact shape count; the radial quantum potential and the closed-leaf Fisher identity; the lift's Fisher functional; Fisher and KL forms of the slope measure; Gauss-map entropy; the charged throat at fixed charge and on the ceiling family; the conformal curvature functional; band limits and the 52-region counterexample; dispersion; 41 checks. *Write-up L20; derivation Prop 4b.6, Remark 4b.7, Remark 28.4, Props 34k.1, 41.5, 42.1, Theorem 43.1.* |
| `test_309_remaining_cells_worked_checked` | test_309 -- THE REMAINING CELLS WORKED (GEMINI AND GPT, 19 OCTOBER), CHECKED INDEPENDENTLY. The Paneitz lift through the Gauss map to $Q$; the Gaussian seam as a nondegenerate fold with a one-bit branch limit; Route 2's one-leaf precision $2\sigma a^2\sqrt{D_0}$; the BPST one-leaf Fisher metric by a finite-difference solve; the action density's hyperbolic metric; the collar's $\eta_t = t/2 - 2t^3/3$ and rank-two crossing; the Higgs mass as $\gamma^nM$; 39 checks. *Write-up L21; derivation Props 4a.2d, 42.1, 39.6, 4b.6, Remark 4b.7, Theorem 4b.3, §34j Route 2, B6.* |
| `test_310_closing_the_matrix` | test_310 -- CLOSING THE MATRIX: THE LAST OPEN CELL, THE LEADS, AND THE REMAINING SPECIFICATIONS. Only the leaf-mean pressure moves the spectral zeta at first order; the one-leaf entropy $-\zeta(3)/8\pi^2$; $\deg\nu = CS(A^+) - CS(A^-)$; the Hopf fibration's Landau levels and the $\beta = 2$ plasma; Voiculescu's free entropy; the jellium; $A_P = 8\pi^2A_s$; the closed leaf's second fold; 25 checks. *Write-up L22; derivation Props 34k.1, 44.2, 42.1, Corollary 34k.2, Theorem 38.1, §34f, Remarks 40.2a, 31.3, 28.4, Route 2.* |
| `test_311_native_17.8_shape_fisher_polya` | test_311 -- 17.8 ON THE NATIVE MEASURE, THE SHAPE-SPLITTING FISHER LAW, THE CONFORMAL FISHER LADDER, AND POLYA'S KERNEL ON THE STACK (GEMINI, 20 OCTOBER), CHECKED. Vacuum energy rescales the one-leaf spectrum and $\rho + p$ deforms it; Fisher $\tfrac23n^2$ per level; $d^2/(d+1)$ with $\tfrac94$ at $d = 3$; Pólya's kernel corrected and the convolution split; 15 checks. *Write-up L24; derivation §34j Route 2, Prop 40.3, Corollary 34k.2, Prop 44.3, L17.* |
| `test_312_conformal_fisher_and_sigma` | test_312 -- THE CONFORMAL FISHER 9/4 AND THE TENSION'S 9/4: ONE LEAF, ONE NUMBER. Route 2's rungs on the $S^d$ stack; $\sigma G^2 = \tfrac92M_1/M_0^2$, so $\sigma\ell_p^4 \ge 9/4$ with equality only for the step (bathtub); $\sigma$ in Planck units rational only at $d = 3$, and $d^2/(d+1) = (d/2)^2$ only there; the native one-leaf measure conformally invariant (weight one), orbit information $\sigma$-free; the tilt's two informations; 15 checks. *Retitled 22 October (was "Is the conformal Fisher 9/4 the tension's 9/4? Two quantities, one minimum"): P4–P5 are conformal invariance on one leaf, as E4 requires, and the identity is P6, the tilt's information through the corrugation and through the leaf's measure; E4 conformal maps, not boosts. Write-up L26; derivation §34j Route 2, Theorem 34j.3, Prop 4a.2c, Prop 4b.6, L17, L21.3, L24.3.* |
| `test_313_censorship_dust_collapse` | test_313 -- COSMIC CENSORSHIP IN KS: THE CAP, CEILING-FLAMM, AND THE NAKED-SINGULARITY DUST COLLAPSE. Ceiling–Flamm in mean-density form, $2M/R = (\Lambda R)^2$ at the ceiling; marginally bound LTB dust with a centrally peaked profile, globally naked in GR for small clouds and covered for a large one; with the cap the centre reaches $\sigma$ before the crash, every shell untrapped; 5 checks. *Write-up L29; derivation §76, Prop 40.3, Remark 34j.10.* |
| `test_314_rows_31_37` | test_314 -- ROWS 31-37 OF THE MATRIX: ONE STAGE OPERATOR UNDER EVERY ROW. Branson's $P_1 = \sqrt{D_0}$ and $P_3 = \sqrt{D_0}(D_0-1)$, with the dent, sharp-Sobolev and critical-Liouville second variations sharing the kernel $\sqrt{D_0} = 2$; the conformal family $u^3$ as sharp-Sobolev and critical-Liouville extremal, its 9/4 Fisher metric the pullback of $P_1$; the shell's $\tfrac43$ hyperbolic Fisher metric and its speed $\tfrac43\lvert W\rvert^2$; the advance as OU, Mehler kernel and oscillators $d\Gamma(\sqrt{D_0})$, interleaf information $\tfrac12\ln Z(2u)$ with its Stefan–Boltzmann limit; the dent operator as the area Jacobian; $\ln\det_\zeta = 0.76861544\ldots$; the joint shape Fisher; placement information between leaves; folds in $J_{\rm abs}$ (leafgeom); restricted spinors; 18.7's rate $n$; the four-ball Poisson kernel; 29 checks. *Write-up L31; derivation §78, the matrix rows 31–37.* |
| `test_315_five_blanks` | test_315 -- FIVE BLANKS OF ROWS 31-37: THE TT SECTOR'S P_3, THE COUNT OF TEN, AND PLACEMENT AND SHELLS IN QFT AND HOLOGRAPHY. A level-3 TT tensor on the unit $S^3$ (leafgeom) with $\mathrm{Cod}^*\mathrm{Cod} = 2(\mu+3)$, so the realizability obstruction has $DF^*DF = P_3^2/2$ on TT; $J$'s TT Hessian is $-P_1P_3/16$; regularized mode counts $+10$ on TT ($\dim SO(4,1)$) and $-5$ on the scalar shape sector, with $\ln\det_\zeta P_3\vert_{TT} = -14.0371968\ldots$; leaves correlated as $(a_</a_>)^n$; the space of leaves as $dS_5$, the concentric stack of most advance; each Szekeres shell a unit vector of $\mathbb R^{1,3}$; 13 checks. *Write-up L32; derivation §79.* |
| `test_316_leaf_space_information_and_ladder_cooling` | test_316 -- WHAT TWO LEAVES SHARE DEPENDS ONLY ON THEIR DISTANCE IN THE SPACE OF LEAVES; THE LADDER ALONG THE ADVANCE: COOLING, HEAT AND A BATH THAT STAYS IN STEP. Nested pairs Möbius-equivalent to concentric ones with ratio $e^{\Delta\tau}$; the full field's interleaf information, computed directly for displaced pairs in every $SO(3)$ sector, equals $I(\Delta\tau)$ at finite displacement; its quadratic coefficient is GPT's placement sum over every level (off 7–22% on the shape band); concentric placement as most advance, least shared information and least slip; the ladder's $T = 1/2\pi a$, $S$, $E$, $F = E/2$ and $dE = T\,dS$ along any parallel family; a bath of evenly spaced modes cooling by dilution, $S = (\pi/45)(T/T_{\rm ladder})^3$; the shell dipole silent at first order (leafgeom); 9 checks. *Write-up L33, L34; derivation §80, §81.* |
| `test_317_uniform_star_interior` | test_317 -- THE UNIFORM STAR: THE LEAF IS GR'S EXACTLY; THE RIGID-STACK LAPSE IS GR'S ONLY WHERE rho + p = 0. The leaf as a round cap of radius $\sqrt{3/8\pi\rho}$ glued to the Flamm funnel, $1/\Lambda$ at the ceiling; the rigid static stack's tilt lapse reconstructing de Sitter inside and Schwarzschild outside; the identity $(\ln N^2g_{rr})' = 8\pi r g_{rr}(\rho + p)$; Schwarzschild's interior with TOV pressure, its lapse $(3\cos\chi_R - \cos\chi)/2$ and Buchdahl; the dent law as Newton inside matter, the tilt as an outward force twice Newton's; growth plus restacking as the interior lapse; 8 checks. *Write-up L35; derivation §82, Remark 25.8, §47; with `test_318`.* |
| `test_318_lapse_inside_matter` | test_318 -- THE LAPSE INSIDE MATTER: THE TILT TIMES THE FOCUSING OF RADIAL LIGHT (JACOBSON'S NULL EQUATION); ON THE ROUND LEAF, GROWTH PLUS RESTACKING, AND BUCHDAHL AS GROWTH BEATING RESTACKING. Radial light: $d^2r/d\lambda^2$ and $R_{kk}$ both $(\ln N\sqrt{g_{rr}})'$ with $R_{kk} = 8\pi(\rho + p_r)E^2/N^2$; Newton inside a body as the inner mass's $-m/r$ plus the outer shells'; static lapses on a round leaf affine, the normal speeds of $E^4$'s 15 conformal motions (rank 5); $(\rho + p)N = A/4\pi\mathcal A^2$, de Sitter and Einstein static as the two pure cases, $d\ln F/d\chi = (A/N)\tan\chi$; Weyl zero, optical leaf of curvature $(A^2 - B^2)/\mathcal A^2$ and its Möbius chart; Buchdahl as $K > 0$; $C_{\hat t\hat r\hat t\hat r} = \tfrac23(P - Q)$; Tolman VII by TOV at $2M/R = 0.3$; 8 checks. *Write-up L36; derivation §83.* |
| `test_319_radiative_sector` | test_319 -- THE RADIATIVE SECTOR: ONLY THE CORRUGATION'S TWO MODES RADIATE, AT c, WITH NEWTON'S G; THE QUADRUPOLE FORMULA AND THE BINARY PULSARS. Vacuum plane waves (gauge only off the light cone, two TT on it); lift, leaf scalar and slip constrained, only $G^{TT}$ a wave operator; helicity 2; Isaacson's flux from the second-order Einstein tensor; the quadrupole formula and Peters–Mathews $f(e)$; PSR B1913+16 (Weisberg & Huang 2016) and PSR J0737−3039 (Kramer et al. 2021); GW170817; 7 checks. *Write-up L37; derivation §84.* |
| `test_320_rotating_sector` | test_320 -- THE ROTATING SECTOR: THE MOMENTUM CONSTRAINT, FRAME DRAGGING AS THE CURL OF THE SLIP, DRAGGING INSIDE MATTER CARRIED BY rho + p, AND GRAVITY PROBE B AND LAGEOS/LARES 2. Kerr's $O(a)$ far field; the static congruence's vorticity as $-\Omega_{LT}$; Hartle's equation with $j = 1/F$; the uniform star's $I/MR^2$; GP-B's 6606.1 and 39.2 mas/yr; the summed nodes, 61.3 mas/yr; 6 checks. *Write-up L37; derivation §84.* |
| `test_321_cosmological_sector` | test_321 -- THE COSMOLOGICAL SECTOR: THE CONCENTRIC STACK WITH MATTER IS CLOSED FRW. Friedmann, isotropic pressure, $\dot H - 1/a^2 = -4\pi(\rho + p)$; dust, radiation, de Sitter; Weyl zero and the Euclidean stack as $(a^2/r^2)\delta$; $R_{kk} = 8\pi(\rho + p)(u\cdot k)^2$; 4 checks. *Write-up L37; derivation §84.* |
| `test_322_ks_cosmology_refit` | test_322 -- THE REFIT: KS'S LATE UNIVERSE (w = -1, -0.0045 < Omega_k < 0) AGAINST DESI DR2 BAO AND THE PLANCK 2018 DISTANCE PRIORS. Data embedded; the pipeline reproduced ($r_d$, $z_*$, flat ΛCDM); the $w_0w_a$ preference; the window's best fit at its flat edge with both prior sets; $\Omega_k = -0.0045$ excluded at $\Delta\chi^2 \ge 14$; the floor $\lvert\Omega_k\rvert < 0.0023$ and radius $\ge 1.7\times10^{62}\,\ell_p$; $H_0$ unchanged; 6 checks. The supernova combinations: `working docs/current/refit_24oct26/`. *Write-up L38; derivation §85.* |
| `test_323_shared_information_expansion` | test_323 -- THE INFORMATION TWO LEAVES SHARE, EXACTLY: STEFAN-BOLTZMANN, THE ONE-LEAF ENTROPY'S FINITE PART AND THE ADVANCE'S CASIMIR ENERGY ARE ITS THREE TERMS. The Lambert series and its Mellin transform $\tfrac12\Gamma(s)2^{-s}\zeta(s+1)\zeta(s-2)$; the expansion stops after three terms, remainder $O(u^{-2}e^{-2\pi^2/u})$; the terms as cells 8.6, 26.7, 8.3/27.3; the shape band's logarithms; the near–far duality $I'(u) - 1/240 = (\pi/u)^4[I'(\pi^2/u) - 1/240]$, every order of the remainder, Ramanujan's $\zeta(3)$ formula as its twice-integrated form, and the heat trace's prefactor (P5–P9); 9 checks. Found through the matrix graph. *Write-up L39; derivation §86.* |
| `test_324_atlas_worked_connections` | test_324 -- SEVEN CELLS OF ROWS 31-37. 32.8: the bare Laplacian's zeta has $\mathrm{Res}_{1/2} = \int R/48\pi^2$, so $T = 1/(8\pi\,\mathrm{Res}_{1/2})$, checked on a computed non-round spectrum; 34.4 and 34.8: the shells' angular $Q$ and round spectra; 36.6: a folded family's $T$, $J_{\rm abs}$ and branch entropy by leaf-side integration, the $\delta^{1/2}$ and $\delta^{3/2}$ onset and the cubic normal form's constant; 37.5: the critical Dirac spinor; 31.4 and 36.4; 8 checks. *Write-up L40; derivation §87.* |
| `test_325_realizability_symbol` | test_325 -- THE REALIZABILITY OPERATOR'S PRINCIPAL SYMBOL AT EVERY NONDEGENERATE POINT: ITS KERNEL, WHERE IT IS ELLIPTIC (THE FIRST NEWTON TENSOR), ITS FOUR IDENTITIES, AND CARTAN'S TEST. Rank 2 and kernel gauge $\oplus$ $PKP$, exactly; TT-injective iff $\xi^{\mathsf T}(\sigma_1g - K)\xi \ne 0$, with $\mathrm{diag}(2,3,-3)$ as the exact counterexample; rank $\tau_3 = 5$ with the four identities; rank $\tau_4 = 12$ and Cartan's test $78 = 55 + 19 + 4$, involutive; four functions of three variables; the identities exact, including $d_\nabla\mathrm{Cod}\,K = R\cdot K = 0$ under Gauss; 6 checks. *Write-up L41; derivation §88.* |
| `test_326_symbol_module_is_immersions` | test_326 -- THE REALIZABILITY SYMBOL MODULE IS THE IMMERSIONS' MODULE, AT EVERY SPECIAL SHAPE OPERATOR TESTED; AND THE TWO LEMMAS BEHIND THE SYMBOL THEOREM, EXACTLY. $\sigma_2(D\mathbb M)(\xi)h = -\tfrac12\mathrm{adj}_2(PhP)$ and $D\,\mathrm{adj}_K(\xi\xi^{\mathsf T}) = \mathrm{adj}_2(PKP)$ for every symmetric $K$; $M_K^q = \{\partial\odot\omega + \varphi K\}$ of dimension $(q+2)(2q+5)$ inside $g_q$; Cartan's test with equality and $g_q = M_K^q$ ($q \le 5$) at fifteen special $K$, the umbilic one included; the Kulkarni–Nomizu determinant $2(\det K)^2$; 4 checks. *Write-up L41.6; derivation §88.6.* |
| `test_327_round_sphere_conformal_path` | test_327 -- THE ROUND SPHERE, EXACTLY, WITH THE FULL NONLINEAR OPERATOR: THE KERNEL, THE STRAIGHT CONFORMAL PATH AGAINST THE RADIAL LIFT, THE SCALAR-CURVATURE DETECTOR, AND THE COUNT OF TEN. $F$ as exact rational jets at a point of $S^3$; radial graphs give zero through $t^2$; $DF_\gamma$ kills $2u\gamma$ and $\mathcal L_X\gamma$; $F(e^{2tf}\gamma) = -t^2DF_\gamma(df\otimes df) + O(t^3)$ with a nonzero coefficient while the radial lift gives zero; $\delta R = -4(\Delta+3)u$, the dipole's $5\lambda/26$; $\zeta(0) = 10$; 5 checks. *Write-up L42; derivation §89.* |
| `test_328_swept_spheres_and_the_tilt` | test_328 -- HYPERSURFACES OF E^4 SWEPT BY ROUND 2-SPHERES: THE RADIAL COEFFICIENT IS H^2 PLUS A FREE OUT-OF-PLANE TERM, SO THE CANAL TIE'S AMPLITUDE HALF IS FALSE; THEOREM E's "ROUTE 1" IS THE TILT. An explicit embedding (free tilt and out-of-plane speed) reproduces the metric to $10^{-10}$; the tilt-only family with no chart drift satisfies $F = 0$ exactly on the convex branch, axisymmetric included; the general family and the Szekeres subfamily; route 1 = the tilt on the round base; drift and tilt enter independently at first order; 6 checks. *Write-up L43; derivation §90.* |
| `test_329_degenerate_locus` | test_329 -- THE POLYNOMIAL (THOMAS) FORM OF REALIZABILITY AT THE DEGENERATE LOCUS: NOT VACUOUS WHERE rank M = 2, IDENTICALLY ZERO ON REALIZABLE rank M <= 1, AND THE RANK-ONE EINSTEIN TENSOR'S BIANCHI SPLIT. 4 checks. *Write-up L44; derivation §91.* |
| `test_330_ma_small_identities` | test_330 -- THE SMALL DISPLAYED IDENTITIES OF THE LOCAL MATHS PAPER (MA): $\det D\,\mathrm{adj}_K = -2(\det K)^2$; Theorem A(2) on the indefinite branch; the Flamm hypersurface's curvatures, $\mathbb M$, $\det\mathbb M$ at the throat and $T_1$; the count $n(n-3)(n+1)(n+2)/12$; $E'/E = -\vec W\cdot\hat n$; the Lorentz model of a shell; 6 checks. *MA Appendix V.* |
| `test_331_contracted_polynomial_form` | test_331 -- A LOWER-DEGREE POLYNOMIAL FORM OF THE REALIZABILITY OPERATOR: $\sqrt{\det\mathbb M}\,F\cdot\mathbb M$, QUADRATIC IN THE CURVATURE AND LINEAR IN ITS DERIVATIVE (THE BIDEGREE OF RIVERTZ'S SIX EQUALITIES). Exact jets; agreement with an independently differentiated $F$ on a generic metric; zero on two realizable metrics; the audit's rank-2 point; the trace and cyclic identities; 6 checks. *Write-up L45; derivation §92.3; MA Proposition 8.1.* |
| `test_332_theorem_C_exact` | test_332 -- THEOREM C MADE EXACT: FIVE CONDITIONS AT EVERY NONDEGENERATE SHAPE OPERATOR (SYMBOLIC MINORS), CARTAN'S TEST IN EXACT ARITHMETIC AT SIXTEEN SHAPE OPERATORS (RANKS MODULO $2^{31}-1$ WITH TWO-SIDED BOUNDS), AND THE SLICE $S_\xi$ ON WHICH THE SYMBOL IS ALWAYS INJECTIVE; the kernel is gauge $+\,\mathrm{span}\{K\}$; 3 checks. *Write-up L45; derivation §92.1–92.2; MA Theorem C, Corollary 4.2.* |
| `test_333_zeta_count_scope` | test_333 -- THE COUNT OF TEN: $\zeta(0) = 10$ ON TT FOR MULTIPLIERS WITH AN EVEN-POWER EXPANSION, AND NOT OTHERWISE ($n^3 + n^2$ gives $112/9$, $n^3 + 2$ gives $26/3$); continuation checked against direct sums; 4 checks. *Write-up L45; derivation §92.4; MA Remark 6.1.* |
| `test_334_spinors_and_the_chiral_form` | test_334 -- GENERALIZED KILLING SPINORS AND THE TWO HALVES OF THE so(4)-CONNECTION. The half-spin representations of $\mathfrak{so}(4)$ restricted to $\mathfrak{so}(3)$ (complementary kernels, invertible images); the Dirac identity $\sum e_i\cdot K(e_i) = -\mathrm{tr}\,K$; the spinor curvature of $\nabla \mp \tfrac12K\cdot$ is the image of $F_{A^\pm}$, its blocks Gauss and Codazzi computed separately; the paraboloid in $\mathbb R^4$ flat in both chiralities, $1.1K$ curved; on $S^3$, $K = \mathrm{Id}$ flat and $K = 2\,\mathrm{Id}$ not; 6 checks. *Write-up L46.1; derivation §93.1; MA Proposition 9.4.* |
| `test_335_reduction_and_symbol_against_F` | test_335 -- THE ALGEBRAIC REDUCTION, AND THE PRINCIPAL SYMBOL CHECKED AGAINST THE FULL OPERATOR. Theorem A symbolically; the $O(\varepsilon)$ part of the full $F$ along $\varepsilon(\xi\cdot x)^3h_0/6$ equals the symbol formula (4.1) at $\mathbb M(0) = \mathrm{diag}(1,2,3)$ and $\mathrm{diag}(2,-1,-3)$, the first check of (4.1) against $F$ itself; 5 checks. Replaces 96 and `test_227` for MA. *Write-up L46.3; MA Theorem A, (4.1).* |
| `test_336_round_sphere_linearisation` | test_336 -- THE LINEARISATION OF F AT THE ROUND S^3. $DF_\gamma h = \mathrm{Cod}(\tfrac12(-\Delta+2)h)$ as an operator identity at a point on three random TT jets (70 free coefficients after 50 constraints), with a control that fails it; at level 3 $\lvert\nabla h\rvert^2 = 6\lvert h\rvert^2$, $\lvert\mathrm{Cod}\,h\rvert^2 = 18\lvert h\rvert^2$, $-\Delta h = 6h$; the augmented symbol; $\zeta(0) = 10$ and $\ln\det = -14.0371968383834$ two ways; the shell dipole's decomposition; 5 checks. Replaces 79, 80, 83, 98, the TT parts of 315 and the audit's b2 for MA. *Write-up L46.3; MA Theorem E, Remark 6.1, Proposition 6.2.* |
| `test_337_shell_metrics_first_order` | test_337 -- SHELL METRICS AT FIRST ORDER: THE THREE FAMILIES, THE PREFACTOR D, AND THE KERNEL. In `ratjets`, on the round base and five non-round bases at $\ell = 0..3$; the second family $C_{\theta\phi\phi} = -\tfrac{\Lambda-2}{2}\,\frac{Z'}{A\Phi P}\sin^2\theta\,\partial_\theta Y$; the $r$-dependent $\ell = 1$ amplitude and the off-diagonal $\beta(r)$ term in the kernel; the symbolic $\mathfrak D$ forms and the values $-17/47$, $-73/122$, $314163\sqrt{161}/14168$, $-25911\sqrt{455}/902720$, $0$; 9 checks. Replaces 88, 99, t108, t110 and the audit's b1 for MA. *Write-up L46.3; MA Theorem F, Proposition 7.1.* |
| `test_338_swept_spheres` | test_338 -- HYPERSURFACES OF R^4 SWEPT BY ROUND 2-SPHERES: THE METRIC, THE TILT, THE DRIFT, FIRST ORDER. `test_328` and `test_324` P3 ported: the embedding, the tilt-only family, the general family, route 1 as the tilt; general $\alpha$ with $\delta A/A_0 = \Phi(\Phi'W + \alpha b)\cdot\hat n/A_0^2$; the shells are round, $K = 1/\Phi^2$; the drift in shell coordinates, $g_{r\theta} = -c'\Phi\sin\theta$; 8 checks. *MA Propositions 7.4, 7.6, Corollary 7.5.* |
| `test_339_second_order_round_base` | test_339 -- SECOND ORDER AT l = 1 ON THE ROUND BASE: THE OBSTRUCTION AND ITS TWO REMOVALS. Theorem G's components at $r_0 = \arctan\tfrac43$, $\arctan\tfrac{12}5$ and two angles; route 1 (the tilt) and route 2 (the drift, $\mu$-independent) each remove every component through $O(\varepsilon^2)$; 6 checks. Replaces 100, 103 and the audit's b5 for MA. *MA Theorem G.* |
| `test_340_second_order_general_bases` | test_340 -- SECOND ORDER AT l = 1 ON NON-ROUND BASES: THE DRIFT FAMILY, ITS ROOT, AND THE MULTIPLICITIES. With the drift's own $\beta(r) = s\beta_{\rm pred}(r)$, $\mu(r) = \mu_{\rm pred}(r)$, every component has a **double** root at $s = 1$ on three non-round bases, eight base–radius pairs, three angles and two constant-ratio bases. With $\beta$, $\mu$ frozen at $r_0$ (the archive's runs) the $\mathfrak D$ family has a simple root and a base-dependent second root, because $\beta'$ enters only the $\mathfrak D$ family; $\mu$ rescaling changes nothing; 11 checks. Corollary 24.4b's double root holds on every base. Replaces 105, t107d–h and t109 for MA. *Write-up L46.2; derivation §93.2; MA Observation 7.7.* |
| `test_341_polynomial_form_and_the_degenerate_symbol` | test_341 -- THE POLYNOMIAL (THOMAS) FORM $\mathcal T = 2\det(\mathbb M)\,\mathrm{Cod}(\mathbb P) - d(\det\mathbb M)\wedge\mathbb P$, $\mathbb P = \mathrm{adj}\,\mathbb M$; AND THE SYMBOL AS $\det K \to 0$. The $\mathbb P$ algebra; $\mathcal T = 2(\det\mathbb M)^{3/2}F$ at a point on both branches; rank 2 as $k_3 \to 0$, the largest TT singular value $\sim 1/k_3$ at every covector, the smallest bounded only at covectors orthogonal to the vanishing principal direction; 3 checks. Bounds `test_233` P4. Replaces 246 and `test_233` P1, P4 for MA. *Write-up L46.3; MA Proposition 8.1, §8.2.* |
| `test_342_rank_one_branch` | test_342 -- THE RANK-ONE BRANCH: THE BIANCHI SPLIT AND THE CODAZZI BLOCK SYSTEM. `test_279` P2–P3 and `test_291` P1–P6 ported, with the programme's labels removed; 18 checks. *MA Proposition 8.3, Theorem 8.4, Corollary 8.5.* |
| `test_343_chiral_form` | test_343 -- GAUSS AND CODAZZI AS THE FLATNESS OF TWO su(2) CONNECTIONS. The split $\mathfrak{so}(4) = \mathfrak{su}(2)_+\oplus\mathfrak{su}(2)_-$; Theorem 9.1 on a generic metric; the paraboloid and $1.1K$; Corollary 9.2 on a diagonal non-flat metric, comparing $\mathfrak{su}(2)$ labels; normal reversal; 5 checks. Replaces `test_295` for MA. *MA Theorem 9.1, Corollary 9.2, Proposition 9.3.* |
| `test_344_second_read_checks` | test_344 -- FOUR STATEMENTS OF MA MADE EXPLICIT. The chart's rotation in the swept-sphere construction, $\rho = (u_2', -u_1', 0)/u_3$; Theorem F's $\delta\mathbb M$ as coordinate components, lowered symmetric; $\mathcal T$ and $\mathcal R$ vanish pointwise where $\mathrm{rank}\,\mathbb M \leq 1$, with rank two nearby; the flag bounds $\dim g_{3,1} \geq 19$, $\dim g_{3,2} \geq 4$ from the linearised immersions; 4 checks. *Write-up L46.4; derivation §93.4; MA Theorem C, Propositions 7.4, 8.2.* |
| `test_345_compact_realizations` | test_345 -- CLOSED HYPERSURFACES OF R^4: THE FARTHEST-POINT BOUND, ITS INTRINSIC FORM, THE DEGENERATE GEOMETRIES, AND WHERE DEFINITENESS IS LOST. The ellipsoid's vertex curvatures $a_1/a_j^2 \geq 1/a_1$, the round sphere the equality case (exact); the bound at the farthest point of three random non-convex star-shaped hypersurfaces (40 digits); Jung's constant $\sqrt{2/5}$ in $\mathbb R^4$; $\det\mathbb M \equiv 0$ on $S^2\times S^1$, $H^2\times S^1$, $T^3$; on $\rho = 1 + \varepsilon\cos2\chi$ definiteness is lost exactly where $\det K$ first vanishes, at the equator at $\varepsilon = 1/5$; 7 checks. *MB §3.* |
| `test_346_homogeneous_geometries` | test_346 -- HOMOGENEOUS THREE-METRICS AS HYPERSURFACES OF R^4: THE THEOREM, THE LEFT-INVARIANT CLASSIFICATION, AND THE THURSTON GEOMETRIES AS CHECKS. A Lie-algebra engine from Koszul's formula against Milnor's; the Milnor rows ($S^3$ $\tfrac14\mathrm{Id}$, $\widetilde{SL}_2$ $-7/64$, Nil $-3/64$, Sol $+1$); Sol in coordinates ($C_{xzx} = 2e^{2z}$, $C_{yzy} = -2e^{-2z}$, coordinate sum $16\cosh4z$, invariant norm 16) with positive controls on $S^3$ and MA's Flamm metric; the Minkowski–Hsiung formulas on a convex and an indefinite radial graph (40 digits); the Berger obstruction $r^3(r^2-1)$ in closed form; Bianchi IX by linear algebra (minors $\pm H/4$, Heron); $\widetilde E(2)$ and $E(1,1)$ ($\det\mathbb M = -(\lambda_1-\lambda_2)^4(3\lambda_1+\lambda_2)(\lambda_1+3\lambda_2)/64$); the degenerate left-invariant metrics (unimodular: flat; class B: $H^2\times\mathbb R$, with a parallel field); test_215's class-B algebra from the engine; 500 random left-invariant metrics in exact arithmetic, every one of the 279 with $\det\mathbb M > 0$ having a nonzero residual; $H^2\times\mathbb R$ and the cylinder; 22 checks. *MB §4.* |
| `test_347_degree_identity` | test_347 -- TOTAL ABSOLUTE CURVATURE: SIGNED AGAINST UNSIGNED, THE REVOLUTION REDUCTION, AND J ON THE BERGER FAMILY. For $d\sigma^2 + \rho^2\hat\gamma$ with arbitrary $\rho$, $\mathbb M = \mathrm{diag}((1-\rho'^2)/\rho^2, -\rho''/\rho, -\rho''/\rho)$ from the metric, and principal curvatures $\psi'$, $\sin\psi/\rho$ from the embedding (symbolic); the corrugated profiles $\psi = \sigma + A\sin2k\sigma$ at seven amplitudes: signed integral $2\pi^2$ always, $J = 2\pi^2$ iff $2kA \leq 1$, $\det\mathbb M = 0$ where $\psi' = 0$ (outside $\mathcal U$), intrinsic $J$ = unsigned integral (40 digits); $J = 2\pi^2r^3\sqrt{4-3r^2}$ on the Berger family, maximal only at $r = 1$; scale invariance; 8 checks, with the quadrature nodes at the kinks of $\lvert\psi'\rvert$. *MB §5.1.* |
| `test_348_second_variation_conformal` | test_348 -- J AT THE ROUND SPHERE: THE SECOND VARIATION BY DIRECT EVALUATION, ITS RADICAL, THE CONFORMAL SECTOR, AND THE DEFICIT ALONG MA's CONFORMAL PATH. An exact polynomial curvature engine on the unit quaternions (left-invariant fields linear on $\mathbb R^4$; integrals over $S^3$ by monomial moments). TT eigentensors $\mathrm{Re}(z_1^a\bar z_2^d(\theta^2 - i\theta^3)^2)$ at levels 3–7 and a mirror; $J(\gamma + th)$: $J' = 0$ and $Q/\lVert h\rVert^2 = -(\mu+2)(\mu+3)/16$ exactly ($-9/2, -15, -75/2, -315/4, -147$); $\mathbb M^{(1)} = -(\mu+2)h/2$, $\int R^{(2)} = -(\mu-2)\lVert h\rVert^2/4$; the radical (Lie, conformal, mixed terms); the conformal formula exactly; $c_1, c_2, c_3$ as identities and integrating to zero; the Newton identity $\mathrm{div}\,T_2 = -T_1\nabla f$; quartics $-1/24, -3/160, -25/384$, zonal zero; along $e^{2tf}\gamma$ through the full engine $J/2\pi^2 = 1 - t^4/24$, the radial path $1 + O(t^5)$; 11 checks. *MB §§5.2–5.4.* |
| `test_349_embedded_indefinite` | test_349 -- EMBEDDED NON-CONVEX REALIZATIONS: SO(3)-SYMMETRIC LEAVES, THE RADIAL GRAPHS $r = 1 + \varepsilon\cos2\chi$, AND A REALIZABLE PATH THROUGH THE DEGENERATE LOCUS. Hypersurfaces of revolution: $k_{\rm mer} = -\rho''/\sqrt{1-\rho'^2}$, $k_{\rm sph} = \sqrt{1-\rho'^2}/\rho$, so indefinite exactly where $\rho'' > 0$ (symbolic); radial graphs: intrinsic $\mathbb M = \mathrm{diag}(k_{\rm sph}^2, k_{\rm mer}k_{\rm sph}, k_{\rm mer}k_{\rm sph})$ for every $r(\chi)$; the family exactly: $k_{\rm sph}$ numerator $1 - \varepsilon + 6\varepsilon z$, $k_{\rm mer}$ numerator $N(z)$ concave with $N(0) = (1-\varepsilon)(1-5\varepsilon)$, one root past $\varepsilon = 1/5$ (band, two degenerate spheres, convex caps); the band is a neck; the path $\varepsilon = 3t/10$: convex, degenerate at $t = 2/3$, indefinite, with $J$; 6 checks. *MB §6.1.* |
| `test_350_fold_birth` | test_350 -- THE BIRTH OF A FOLD OF THE GAUSS MAP: THE CUBIC NORMAL FORM, THE EXACT EXCESS OF ABSOLUTE CURVATURE, AND THE $\delta^{3/2}$ LAW. $\beta = \chi - \arctan(r'/r)$, $\beta' = k_{\rm mer}\,ds/d\chi$, $\det K\,dV = 4\pi\sin^2\beta\,d\beta$ (symbolic); $a_1 = (1-5\varepsilon)/(1-\varepsilon)$, $a_3 = 8\varepsilon(6\varepsilon^2+\varepsilon+1)/3(1-\varepsilon)^3$, Whitney's cusp conditions; $J - 2\pi^2 = 8\pi[G(\beta(a)) - G(\beta(\pi-a))]$ against quadrature at three amplitudes (L40.3's values); $x_0 \sim (5/\sqrt{18})\delta^{1/2}$, $\Delta\beta \sim (125/9\sqrt2)\delta^{3/2}$, $J/2\pi^2 - 1 \sim (500/9\sqrt2\pi)\delta^{3/2}$ with $O(\delta)$ corrections; 4 checks. *MB §6.2.* |
| `test_351_convex_branch` | test_351 -- THE CONVEX BRANCH: SUPPORT FUNCTIONS, THE EQUIVARIANT CONTRACTION, HUISKEN'S MODE RATES, THE CROSS-CURVATURE THRESHOLD ON BIANCHI IX, AND THE REVOLUTION CLASS. $X_b(x_h) = \sum_a(L_h)_{ab}X_a$ as an exact polynomial identity; $\mathbb M(g_h) = L_h/\det L_h$ through the curvature engine; the straight line to $h = 1$: positivity, centring, $O(4)$-equivariance; $\mathrm{tr}\,L^{-1} = 3/R + \varepsilon(\ell(\ell+2) - 3)Y_\ell/R^2$ at $\ell = 1..4$; $\mathbb M > 0$ on $\mathrm{diag}(1+e, 1, 1-e)$ iff $\lvert e\rvert < (\sqrt2-1)/2$, exactly; the revolution class convex in $u = \rho^2$, from the round sphere to a neck; 6 checks. *MB §7.* |
| `test_352_round_characterisations` | test_352 -- CHARACTERISATIONS OF THE ROUND SPHERE: PARALLEL HYPERSURFACES, STEINER'S FORMULA, ALEXANDROV-FENCHEL IN SCHNEIDER'S NORMALISATION, MINKOWSKI, THE CUBIC BOUND, AND THE CORRUGATED CHAIN. $H(0) = p_1$, $H'(0) = -p_2$, $H''(0) = 2p_3$ and Newton; $\sigma_k$ of parallel surfaces (Steiner); $W_0 = 4V_1$, $W_1 = 12V_2$, $W_2 = 12V_3$, $W_3 = 4V_4$, the capsule's $64\pi^2t^2$; Minkowski on the ball and capsule; AM–GM and $\int\lvert A\rvert^3 \geq 6\sqrt3\pi^2$ on convex and non-convex radial graphs; $\int\sigma_2 = 6\pi^2$ under corrugation at every amplitude, $W_1$'s $A^2$ coefficient $-4\pi^2k^2(4k^2-3)/(4k^2-1)^2$; 6 checks. *MB §8.* |
| `test_353_quartic_axis_preimages_poles` | test_353 -- THE QUARTIC CONFORMAL COEFFICIENT, AXIS AVOIDANCE FOR THE CORRUGATED PROFILES, THE PREIMAGE COUNT BEHIND THE EXACT EXCESS, THE POLES OF THE RADIAL GRAPHS, AND THE ALGEBRA OF THEOREM 5.5'S PROOF. $c_1, \ldots, c_4$ of $\sqrt{\det[(1 - tq)I + tH - t^2pp^{\mathsf T}]}$ for general $H$, $p$, with $c_4 = \tfrac12q(\det H + H(p,p)) - \tfrac18(\sigma_2(H) + \lvert p\rvert^2)^2 - \tfrac12\lvert Hp\rvert^2$; the quartic coefficients $-\tfrac1{24}, -\tfrac3{160}, -\tfrac{25}{384}, -\tfrac{19}{40}$ again, through $\int c_4$ and exact moments, with zonal controls at 0; the corrugated profiles stay off the axis for $\lvert A\rvert < 2/\pi$ (symmetry symbolic, bound sampled); for $r = 1 + \varepsilon\cos2\chi$, $\beta \in (0, \pi)$, two turning points and exactly one $\det K < 0$ preimage on the belt (four amplitudes); the poles of the radial graphs in the $(\zeta, u)$ description; the algebra of the direct proof of $Q = -(\mu + 2)(\mu + 3)/16$; 6 checks. *MB §§5–7.* |
| `test_354_symbol_module_every_K_and_general_bases` | test_354 -- THEOREM C AT EVERY SHAPE OPERATOR, THEOREM 7.7 ON EVERY BASE, AND THE SCOPE EXAMPLES OF MA. $\sigma_2(D\mathbb M)(\xi)K = -\tfrac12D\,\mathrm{adj}_K(\xi\otimes\xi)$, $D\,\mathrm{adj}_K$ and its inverse, and the $\omega$ and Hessian potentials (symbolic); every element of an exact basis of $g_3$ written as $\partial\odot\omega + \varphi K$ at $\mathrm{diag}(2,3,-3)$ and a non-diagonal $K$; $\dim g_3, g_{3,1}, g_{3,2}, g_4 = 55, 19, 4, 78$ at three shape operators outside the sixteen, in non-principal frames; the fifteen functionals of rank 15; Theorem 7.7's combined drift–tilt family; the local trace-free Codazzi tensor $\nabla^2f + f\gamma$, $f = \cos2r/\sin r$; the tilt's $R = 146/25$; a TT kernel at a characteristic covector for every $t$; scalar $B$ leaves two parameters; 6 checks. *MA §§4, 6–8.* |
| `test_355_J_stationary_quartic_sign_isolated_onset` | test_355 -- $J$ IS STATIONARY AT EVERY REALIZABLE METRIC; THE CONFORMAL QUARTIC COEFFICIENT IS NEVER POSITIVE; AN ISOLATED FIRST LOSS OF CONVEXITY; AND THE SCOPE EXAMPLES OF MB. $\mathrm{tr}(T_iT_jT_k) = -\epsilon_{ijk}/4$, $\mathrm{tr}(b^3) = -\tfrac32\det\tilde K\,dV$, the Chern–Simons transgression and variation formulas (symbolic); $Q(df\otimes df)/2\pi^2 = -\tfrac1{24}$ for $x_0x_1$ and 0 for $x_0^2$ on test_348's engine; the $\delta^{5/2}$ coefficient $32\sqrt2\pi/15$; convex-and-degenerate at $\varepsilon = 1/5$, the tube $S^2\times S^1$, a flattened pole, $2k\lvert A\rvert$, the axis hit at $A = 3$; 4 checks, all pass. *MB §§3, 5–9.* |

*`ratjets.py` (`scripts/libraries/`) is the library of 337, 339 and 340: exact $(\varepsilon, x, u)$-jets about rational points on the circle, with the chain $g \to \Gamma \to \mathrm{Ric} \to \mathbb M \to \tilde K \to \mathrm{Cod}$ and `set_point`, and without `nsimplify`. Tests 325–327, 329–344, 354, 625–627 and 629 and `ratjets.py` are deposited with MA (concept DOI 10.5281/zenodo.23765514, version 5.1); the bundle's README lists the archive scripts they replace for that paper.*

## Tests 600–640 — the physics papers and the November review

*Self-contained, each pre-registering its checks and exiting non-zero on a failure. 600–621 ship with the papers that
use them, each with a `RUN_LOG.txt` beside its `scripts/`; 622–640 are in `scripts/main suite/`, and MA's and MB's
(624–629) also in their bundles.*

| test | where | what it checks |
|---|---|---|
| `test_600_static_lapse_factorisation` | R2 | the lapse of any static spherical star is the tilt of Flamm's embedding times the focusing of radial light; $N/N_{\rm tilt}$ is constant iff $\rho + p_r = 0$, and 1 when it vanishes out to the normalisation (P7: a hollow shell, flat inside with $N < 1$); Newton as inner mass plus outer shells; the tidal field as the embedding's departure from umbilicity |
| `test_601_uniform_star` | R2 | the uniform star in closed form: a round cap glued to Flamm's paraboloid; the lapse as tilt times focusing; Buchdahl's bound as the sign of the optical curvature; Newton's split |
| `test_602_tolman_vii` | R2 | Tolman VII in closed form: tilt times focusing on a non-uniform star; the centre's redshift is all focusing; the weak-field limit is Newton's inner-plus-outer split |
| `test_603_szekeres_doppler` | R1 | Szekeres's $E$ is a Doppler factor: each quasi-spherical shell is an observer of an auxiliary Minkowski space, its angular metric that observer's celestial sphere, $E'/E$ the Doppler dipole of the boost from shell to shell; no shell crossing is a rapidity bound |
| `test_604_kerr_free_fall_no_drift` | R3 | in Kerr the zero-angular-momentum congruence falling from rest at infinity has no meridional drift at any order in the spin; an $O(J^2)$ drift comes only from a metric truncated at $O(J)$ (RETRACTIONS F5) |
| `test_605_ladder_thermodynamics` | G1 | the quermassintegrals of a closed convex hypersurface of $\mathbb R^4$: Lovelock's densities, Steiner's chain as a first law along the parallel flow, the ladder temperature as the inverse mean support function, Smarr's relation as the Alexandrov–Fenchel equality |
| `test_606_one_operator` | S1 | on the round $S^3 \subset \mathbb R^4$, $B = \sqrt{-\Delta + 1}$ is the half-sum of its two Dirichlet-to-Neumann maps; the ambient Green functions of $\Delta$ and $\Delta^2$ restrict to $(2P_1)^{-1}$ and $(4P_3)^{-1}$; the Jacobi operator, Branson's $P_1$, $P_3$ and the conformal family |
| `test_607_two_spheres_share` | S2 | what two nested round spheres share under the free massless field: canonical correlations $e^{-n\tau}$ (multiplicity $n^2$) with $\tau$ the inversive distance; half a thermal partition function at $\beta = 2\tau$; three terms (Stefan–Boltzmann, the one-sphere entropy, the Casimir energy) and Ramanujan's $\zeta(3)$ |
| `test_608_one_logarithm` | S4 | the biharmonic propagator of flat $\mathbb R^4$, restricted to its round $S^3$, a great $S^2$ and a great circle: a log-correlated field, Dyson's circular ensemble, free fermions, Voiculescu's free entropy and Haldane's lowest Landau level |
| `test_609_collective_field` | S5 | the closed-sphere Gauss law as a collective field: nodes, density and potential as three descriptions of one configuration on the round $S^3$, joined by two changes of variables |
| `test_610_quantum_potential` | Q1 | the quantum potential on an embedded hypersurface: one Jacobian and three standard consequences (quantum pressure, entropy production, uncertainty); exact graphs, shells with a Doppler dipole, folds that are not nodes, and the dent channel |
| `test_611_one_wall` | W1 | induced gravity from one field and one wall on a stack of round three-spheres: the ceiling; the vacuum energy along the advance (tension, Einstein–Hilbert, $31/240a$); $G = 6\pi/\Lambda^2$; $\sigma G^2 = (9/2)M_1/M_0^2 \ge 9/4$, with equality only for the hard wall |
| `test_612_time_from_reconstruction` | W4 | time from reconstruction: a positive generator along the advance gives reflection positivity and the arrow; the four-speed budget; the tilt angle as the Gudermannian of rapidity; the quarter turn; mass as reach along the advance |
| `test_613_closed_leaf_cosmology` | W5 | a closed leaf's late universe: $w = -1$ from the tension; the lift as the closed-slice curvature perturbation; the tensor composite, the free pairs' continuum, above the one-graviton level (the pole itself, with $r = 16\varepsilon$, is `test_707`'s and `test_708`'s); the ladder ratio; the $10^{-122}$ as $1/(\Lambda\ell)^2$; the leaf's size from curvature data; a fundamental axion excluded (P9) |
| `test_614_bridge_one_leaf` | W7 | the Einstein–Rosen bridge as one smooth leaf: the Flamm profile through both sheets; the throat as the only closed minimal surface; the two saddles' exchange at $M_0/\sqrt2$, the reversible limit (the turnover with greybody factors is $0.796\,M_0$, `test_654` and `test_707`); the thermofield double at $\beta = 8\pi M$; the topological bar on pinch-off |
| `test_615_censorship_ceiling` | W6 | censorship from the causal ceiling: the kernel's caps; ceiling-Flamm in mean-density form; general relativity's naked-singularity dust cloud (Eardley–Smarr, Christodoulou), whose pointwise density meets $\sigma$ before its crash; the Kretschmann supremum $192\pi^2\sigma^2$ (P6–P7) |
| `test_616_weyl_from_ceiling` | W2 | the Weyl curvature hypothesis from the wall: below $\Lambda a = \sqrt8$ only the dilation and the four translations fit, so the first leaves have no shape; the round stack is closed FRW, whose Weyl tensor vanishes for any $a(t)$ |
| `test_617_no_remnants` | W3 | no remnants: evaporation ends at the ceiling ($M_{\rm end} = 1/4\Lambda$, $S = 1/24$, $M/T = 1/12 = -\zeta(-1)$); M = T at $2\sqrt3\,M_{\rm end}$; Reissner–Nordström's vertex curvature and infinite throat at extremality; the weak-gravity ratio of the electron |
| `test_702_complete_emission_at_the_ceiling` | W3 | the end is a final burst: no throat below $M_{\rm end}$, so the band $(M - M_{\rm end}, M]$ of the spectrum ends the hole (61% at $M = T$, all at $M_{\rm end}$); the ending rate's positive minimum; 200000 sampled histories all end in a burst; controls: band refused (stall at the ceiling), $M = T$ alone (0.39 partial), no ceiling (unbounded emissions) |
| `test_703_walled_cap_behind_a_horizon` | W6 | the walled cap is reached only behind a horizon: the walled trace on a sphere, the lowest sector's exact $\sigma/6$, untrapped spherical dust takes at most $0.173\sigma$ of the advance stiffness from every walled mode, the kernel fails only once a sphere of radius about $4.5\pi\ell$ is trapped; GR's naked cloud keeps the measure through its crash time (0.81% of $\sigma$), the walled cloud passes the centre, a heavy cloud meets the cap behind a horizon; controls: the pointwise reading, the hypothesis |
| `test_618_collapse_closed_leaf` | W8 | collapse on a closed leaf: the Diósi–Penrose energy as the Dirichlet energy of two lifts; the $\ell = 1$ mode as a diffeomorphism (Obata); the quantum Jeans scale with local gravity |
| `test_619_hartle_thorne_drift` | R3 | around a slowly rotating star (the Hartle–Thorne exterior at $O(J^2)$), dust falling freely from rest at infinity with zero angular momentum drifts meridionally in proportion to $Q - Q_{\rm Kerr}$ and to nothing else; for Kerr, none |
| `test_620_hartle_j_is_inverse_focusing` | R3 | Hartle's frame-dragging weight is the reciprocal of the focusing factor of radial light, $j = 1/F$ |
| `test_621_exact_kerr_leaf` | R3 | the exact Kerr proper-time leaf at every spin: no drift, three squares, $R = -4Ma^2rP_2/\Sigma^3$, not conformally flat (derivation §32) |
| `test_622_advance_forced` | main suite | the monotone advance is forced (Theorem 3.1): the checkable steps of each route |
| `test_623_gemini_extensions_one` | main suite | the derivation's results from the November review, batch one: positive mass near infinity (P1); the fifth generation gate (P2); $W_2(\rho^2\gamma)$ and Bohm's $Q$ (P3); Alexandrov–Fenchel as concavity (P4); the throat's vacuum energy and today's leaf (P5); Thomas–Fermi on the leaf (P6); $E^3/V \ge 27\pi/16G^3$ (P7) |
| `test_624_nonzonal_tt_free` | main suite; MB | conformal factors with $(df\otimes df)^{TT} = 0$ beyond the zonal ones: restrictions of functions with Hessian of rank at most one |
| `test_625_dF_equals_dC` | main suite; MA | at the round $S^3$ the linearised realizability operator is the linearised Cotton operator, pointwise on $\mathrm{Sym}^2$ |
| `test_626_rivertz_dualisation` | main suite; MA | the nine components of $\mathcal R$ reduce to a symmetric tensor $W$ with $\mathrm{tr}(W\mathbb P) = 0$ |
| `test_627_zeta_tt_count` | main suite; MA | $\zeta_{TT}(0) = +10$ as a theorem: the regularised counts of the unit $S^3$'s trace-free sector, three ways |
| `test_628_o2_sector_developable` | main suite; MB | in the $O(2)$-invariant sector, $(df\otimes df)^{TT} = 0$ iff the graph of $F$ is developable |
| `test_629_branson_intertwiner` | main suite; MA | $2{\star}DF_\gamma$ on TT is Branson's third-order intertwiner, with eigenvalues $\pm n(n^2 - 1)$ |
| `test_630_maxwell_on_the_advancing_leaf` | main suite | Maxwell and gravitoelectromagnetism on the advancing leaf (derivation §40a) |
| `test_631_gemini_extensions_two` | main suite | the November review's batch two, as stated in the derivation: $i$ in $\mathrm{Cl}(4,0)$ (P1); the round leaf's chiral pair (P2); the collar's Steiner volume (P3); the $\zeta$-trace and the complementary sectors (P4); PPN (P5); the Standard Model fibre algebra (P6); triality (P7) |
| `test_632_mobius_light_cones` | main suite | the Möbius light cones of derivation §77.6 (a)–(c) |
| `test_633_flat_ambient_forced` | main suite | the flat ambient forced: the space-form Steiner chain, the top rung constant only in $E^4$, leaves similar only there, the first law's temperature geometric only there (derivation §94) |
| `test_634_charge_sum_from_neutrality` | main suite | $N_cy_Q + y_L = 0$ from the closed leaf's neutrality and the admitted sectors; the same as $\mathrm{tr}(B-L) = 0$ (derivation §95) |
| `test_635_lift_kernel_spectral_dimension` | main suite | the lift's fourth-order kernel has spectral dimension 2; the stage operator gives 3, then 0 (derivation §96) |
| `test_636_higgs_quartic_at_the_wall` | main suite | a measurement: the Standard Model quartic at the wall by validated two-loop running, $-0.0099 \pm 0.0036$ (derivation §97) |
| `test_637_triality_not_generations` | main suite | triality under space $\times$ internal: matter, mirror matter and a vector, rank at most 2 (derivation §98; RETRACTIONS F33) |
| `test_638_leaf_free_energy_prior_art` | main suite | the leaf's free energy in closed form against Anninos–Denef–Law–Sun and Klebanov–Pufu–Safdi (derivation §99) |
| `test_639_conformal_codazzi_closed_form` | main suite | $DF_\gamma(df\otimes df) = \mathrm{Cod}_\gamma(-\mathrm{adj}_\gamma L_f + \tfrac12\sigma_2(L_f)\gamma)$: MB Proposition 5.14, §9 #7 as a Codazzi condition; the expansion on the conformal ray; Ferus's form for the zonal $x_0^2$ (derivation §100) |
| `test_640_rivertz_span` | main suite | Rivertz's six equalities span MA's $W$ on the generic 3-jet; hypersurface controls; Schur's lemma alone does not decide it (derivation §101; MA Theorem 8.6) |
| `test_651_tripod_rate_is_the_fisher_ladder` | main suite | OpenAI's tripod rate $D_* = \sum a - (\sum a^{-1})^{-1}$ on $d$ legs gives the ratio $d^2/(d+1)$ exactly, maximal only at equal arms; $d = 3$ is their $\omega = 9/4$ (cross-check X37) |
| `test_652_massive_positivity_the_turn` | main suite; W4 bundle | reflection positivity for every mass: in the turn of the plane of the advance the mass is Liouville's wall $\mu^2e^{2u}$ on the leaf (Kontorovich–Lebedev, the full-turn kernel $K_0(\mu d)/2\pi$, the 4D kernel); inversion through a leaf is positive only at $m = 0$; the quarter turn gives the Milne massive modes; de Sitter's weight with a mass keeps the reflection well even (derivation Props 4a.2e–g) |
| `test_653_the_tension_does_not_gravitate` | main suite | ledger row 59, derivation Proposition 34k.7: the tension does not gravitate. A stress constant in $E^4$ only rescales the kernel and the metric it defines (a non-constant control curves it). The tension's sweep, $\sigma\int W_0\,da$, counts $E^4$ distance and is a boundary term in the history; in $E^4$'s own label the history gives $H^2 + 1/a^2 = (8\pi G/3)\rho$ without $\sigma$, and the proper-time reading of §5 puts it back. The other readings: volume fixed frees a constant, $w = -1$; lapse fixed frees $C/a^3$. The null equation is blind to $g_{ab}$ terms. Radiation leaves the volume element unchanged at first order, and dust does not. The throat's $3/8\pi G\ell^2 = \sigma/(\Lambda\ell)^2$. 12 checks |
| `test_654_the_page_turnover` | main suite | ledger row 122: the Page turnover $M_{\rm Page} = \sqrt{\beta/(1+\beta)}\,M_0$ (P1); $\beta > 1$ mode by mode, $s(\Gamma n) > \Gamma nx$ for bosons and fermions, and blackbody $\beta = 4/3$ (P2–P3); greybody factors for $s = 0, \tfrac12, 1, 2$ computed here, with flux conservation, the area limit and the capture cross-section (P4); Page's fluxes and ratios reproduced (P5); the leaf's photons and one corrugation field, against GR's $1.4847$, $0.773\,M_0$, $0.5381\,\tau$ (P6), and with massless neutrinos (P7), without the stretch quantum's channel, which `test_707` P9 adds: $\beta = 1.7305$, $0.7961\,M_0$, evaporation $0.335$ of GR's; 11 checks (derivation Prop 41.3) |
| `test_655_the_conditional_wavefunction` | main suite | ledger rows 26 and 124: the node reading forced by no signalling, against a gravitating collapsing bundle's $\tfrac14(F_L - F_R)^2$ (P1); deterministic nodes from $\lvert\psi_0\rvert^2$ give Born's frequencies and never cross (P2); effective collapse, the conditional wavefunction one branch (P3); no fundamental rate, $t_c = (w/\lambda)\sqrt{\ln(\lvert c_-/c_+\rvert/\epsilon)}$ (P4); no spontaneous noise, a localising map heating at $L/2r^2$ against the leaf's unitary evolution (P5); 9 checks (derivation §43.3) |
| `test_656_the_hurwitz_lattice` | main suite | ledger rows 163 and 132: $W(B_4)$ and $W(F_4)$ with the advance reflection, the quarter turn and $-I$ (P1); invariant tensors by characters and Molien, $W(F_4)$ equal to $O(4)$ through rank 4 with one symmetric extra at rank 6, $W(B_4)$ with non-symmetric extras at rank 6 (P2); the Hurwitz units a 5-design and not a 6-design (P3); the dispersion, hypercubic $\eta$ at the wall against the cosmic-ray bound, Hurwitz isotropic through $p^4$ (P4); the Hurwitz lattice as $D_4$, triangles in adjacent layers, the isotropic triangle action, the free scalar reflection positive (P5); 8 checks (derivation §109.4) |
| `test_657_fermions_on_the_hurwitz_lattice` | main suite | ledger row 163's open part: Wilson's hypercubic fermion reflection positive at $r = 1$, link and open-site (P1, with two controls); 71 doublers on the Hurwitz lattice with indices summing to zero, all lifted to $2/a$–$2.67/a$ in the $D_4$ roots' coordinates, $4/a$–$5.33/a$ in bond lengths (P2); the Hurwitz Wilson–Dirac operator $O(4)$-covariant through $a^3$ (P3); no $W(F_4)$-symmetric Wilson-type action reflection positive through a layer, one shell or two, either orientation of the advance (P4); 6 checks (derivation §109.4) |
| `test_658_the_quarter_turn_of_the_budget` | main suite | ledger rows 82 and 3: the tilt continues to the rapidity, $\alpha = -i\eta$, $\cos\alpha = \gamma$, $v = c\tanh\eta < c$ (P1); the unit circle to $u\cdot u = -1$ and $\mathrm{diag}(1,1)$ to $\mathrm{diag}(-1,1)$ (P2); rotations to boosts, tangent addition to Einstein's (P3); the complex null cone to the light cone (P4); the mass shell as the budget, $u_w = m/E$ (P5); the advance kernel's positive frequency (P6); the ceiling and the stack's cone (P7); the ratio circle's $\theta = \mathrm{gd}(\eta)$ against the tilt, $\cos\theta\cos\alpha = 1$ (P8); 10 checks (derivation Prop 2.1a) |
| `test_659_the_count_gives_G` | main suite | ledger row 165: the step-cutoff count on $\mathbb R\times S^3(a)$ is $X^4/16a$, one term (P1–P2); its $\Lambda^2$ term gives $G = 6\pi/\Lambda^2$ (P3); $E = 2F$ (P4); the heat-kernel form and Remark 34j.9's $1/8a$ (P5); no $X^2$ term from discreteness (P6); zero-point/count $= \pi/((d+1)B(d/2,3/2))$ against the ladder's $E/F = d - 1$, equal at $d = 3$ only (P7–P8) (derivation Remark 34j.11; from Fable's x10 A, x14 B) |
| `test_660_the_gap_harmonics` | main suite | ledger rows 166 and 167: what two leaves share as one-leaf free energies over the gap's harmonics, the $k = 0$ term, §86.4's $\sigma_3$ remainder, Stefan–Boltzmann as the volume rung summed, $\sigma_3$ as harmonic × winding (P1–P4); the stack Markov along the advance, forward × backward, the variance $2\sinh\sinh/\sinh$ (P5–P7) (derivation §99, §80.4; from Fable's x05) |
| `test_661_the_steiner_quartic` | main suite | ledger row 168: the advance shifts the quartic's zeros (P1); Alexandrov–Fenchel is its Newton inequalities, equalities iff a fourfold zero, in canon's notation $3W_0^2 \ge 4VW_1$, $W_1^2 \ge 3W_0W_2$, $W_2^2 \ge 3W_1W_3$ (P2); the round leaf (P3); zonal deformations open a complex pair linearly (P4); the 4-cube, its parallel bodies and two boxes have four real zeros (P5); two dimensions as control (P6) (derivation Remark 34g.6; from Fable's x19, extended) |
| `test_662_lift_and_corrugation` | main suite | ledger row 169: the radial graph's metric and volume element at two orders (P1); the second variation at fixed four-volume is the dent operator (P2); $n^2 - s^2$ helicity-$s$ modes per chirality (P3); the scalar ladder the multiplicative one, $\zeta(w-2) - s^2\zeta(w)$ (P4); the diagonal $SU(2)$ control (P5) (derivation §34ca; from Fable's x23 C) |
| `test_663_the_lift_levy_measure` | main suite | ledger row 170: $(\ln\xi)''$ as pairs plus ignitions minus the continuum (P1); the Lévy measure (P2); the pair kernel as the two-leaf formula at level one (P3); Proposition 44.3's offset, reversed, as the trivial zeros' term $I_1(\ln x)$ (P4–P5); the $\Gamma$ part's kernel as the squared transfer (P6); Abel–Plana (P7) (derivation §54.10; from Fable's x24, x23 H, x22 A1) |
| `test_664_polya_kernel_positive_direction` | main suite | ledger row 171: $P(\Phi, f) = 2A(\Phi)A(f)$ on nine profiles from pairs and ignitions alone, to $10^{-43}$ (P1); $P(\Phi,\Phi) = \tfrac12$ (P2); the split along $\Phi$ (P3); about two minutes (derivation §69.4; from Fable's x26 K1–K2) |
| `test_665_wall_vacuum_and_hosted_masses` | main suite | ledger row 61: the count mass-blind, the zero-point sum's $\mu^2N^2/8$ and $-(\mu^4/16)\ln N$ (P1); `test_636`'s validated running (P2); Veltman's combination and the quartic combination at the wall (P3–P4) (derivation §97; from Fable's x15 F, x09 B) |
| `test_666_R_nonnegative_TT_elliptic` | main suite | ledger row 172: on $\det\mathbb M > 0$, $R \ge 0$ makes $T_1$ definite, symbolically (P1) and by random search (P2); two controls (P3); static leaves with $\rho \ge 0$, Schwarzschild, Plummer and a uniform ball, TT-elliptic wherever $\det\mathbb M > 0$ (P4) (derivation §88.2; from Gemini's draft, Part I.4) |
| `test_667_rotation_curve_seam` | main suite | ledger row 173: $\mathbb M = -G = \mathrm{diag}(Q, P, P)$ from the static leaf's metric (P1); $Q = 2v^2/r^2$, $P = (v^2)'/r$ (P2); rising convex, falling a funnel, turning rank one (P3); Proposition 39.6's seams as rotation-curve peaks (P4) (derivation §39.4; from Gemini's draft, Part I.8) |
| `test_668_skyrme_gauss_map` | main suite | ledger row 174: the strain $K^2$ and its invariants (P1); on an ellipsoid of $E^4$, the strain by finite differences and degree one (P2); the completed square and Faddeev's bound through $J$ (P3); equality only on the round leaf (P4); canon's round-leaf coefficients, $\Lambda\ell_s = \sqrt{31/60}$ (P5) (derivation Remark 34g.7; from Gemini's draft, Extension III) |
| `test_669_action_to_einstein` | main suite | ledger row 175: Hilbert's variation of $\sqrt g\,R$ on the general spherically symmetric Euclidean metric gives $-\sqrt g\,G^{ab}$ (P1); the tension's sweep a total derivative, the lapse giving Friedmann's equation with $\sigma$ absent, the proper-volume reading as control (P2); the reflection leaf's well as $\Lambda_{\rm obs} = 3/\ell^2$ on $S^4(\ell)$ (P3); the coefficients and Steiner's chain (P4); $I_E = -iS_L$ and Friedmann's equation by the continuation (P5); Gauss–Bonnet a total derivative, $R^2$ and ${\rm Ric}^2$ varying to zero on $S^4$ and Euclidean Schwarzschild, the correction $R/\Lambda^2 \approx 6\times10^{-80}$ at nuclear density (P6) (derivation Theorem 34k.10 and the action at a glance; from Gemini's 2 December action) |
| `test_670_bunch_davies_is_the_measures_vacuum` | main suite | ledger row 183: on the round $S^4$ the Bunch–Davies function solves the equation off the diagonal for masses in both series (P1), has unit Hadamard strength (P2), is finite at the antipode (P3) and is the spectral inverse of $-\Delta + M^2$ (P4); the solutions regular at the antipode form a line (P5); every $\alpha$-vacuum diverges at the antipode (P6); the conformal point gives the conformal vacuum (P7) |
| `test_671_m9_chern_simons_and_bfz_sol` | main suite | M9 (working draft): the Chern–Simons invariant of a left-invariant $SU(2)$ metric from its Milnor frame, normalised to MB 5.21 (P1); exactly $-20$ on Cartan's family $\lambda = (p^2, q^2, (p+q)^2)$ (P2); the Berger closed form (P3); Bryant–Florit–Ziller's $f_{-1}$ from their (15) is Sol, Ricci $\{0,0,-2\}$, principal curvatures $\sqrt2e^{\pm t}$ (P4–P6); controls: Berger $r = 3/2$ non-integral, their Corollary 15 and stated curvatures disagree (C1–C3). 12 checks |
| `test_672_ext_theorem38_zeta_tt_odd_spheres` | main suite | the extensions' Theorem 38: Rubin–Ordóñez TT multiplicities (P1 at $n = 3$) give $\zeta_{TT}^{(n)}(0) = \dim SO(n+1,1)$ = 10, 21, 36, 55 at $n = 3, 5, 7, 9$ (P2), independently of `test_3040`; controls: a shifted level and a dropped prefactor fail (C1–C2). 7 checks |
| `test_673_freefall_multipole_closed_form` | Pappas note bundle (`working docs/current/kerr_pappas_14dec26/pure_gr_note/scripts/`) | E = 1, L = 0 free fall past a static $\ell$-pole on Schwarzschild, Regge–Wheeler gauge: $\Delta\theta_\ell = M_\ell\partial_\theta P_\ell/[\ell(2\ell-1)Mr^\ell]\,[1 + \frac{\ell(\ell+5)(2\ell-1)}{(\ell+1)(2\ell+1)}\frac Mr]$ for $\ell = 2$–$6$, $u_\theta$'s factor $\frac{(\ell+5)(2\ell-1)}{2\ell+1}$ (P1); 14/5 and 28/5 (P2). 6 checks |
| `test_674_pappas_printed_metric_hierarchy` | Pappas note bundle | on Pappas (2017)'s printed metric with its own series code: Kerr's separated potentials (K1); the dust $u_\theta$ hierarchy through $r^{-9/2}$ (D1); the $\pm L$ drift $10\Delta S_3 - 3a\Delta M_2$ (D2); $\delta\Omega_{\rm dust}$ (D3); the Hartle–Thorne bridge (D4); $\Delta\theta$ through $r^{-5}$ with Picard bending (D5); the principal-null photon hierarchy through $R^{-5}$ with the Jacobi term (P1). 7 checks |
| `test_675_photon_jacobi_term_numeric` | Pappas note bundle | full geodesics: the $a^2\Delta M_2$ photon coefficient at $R^{-5}$ is $-0.208$ (prediction with the Jacobi term $-0.2025$; without it $-0.1215$). 1 check |
| `test_676_gamma6_and_table2` | Pappas note bundle | $\gamma_6$ from Pappas's eqs. (11)–(12) with his printed $f$, $\omega$: unique, $\gamma_5 = 0$ (G1); Table 2's FPS photon $0.4731^\circ$ with it (G2). 2 checks |
| `test_677_tables_1_2_4_spot_checks` | Pappas note bundle | independent integrator: Table 1's FPS dust $0.5491^\circ$ (N1); Table 2 on the printed metric (N2); Table 4's Kerr (exact Boyer–Lindquist) and FPS orbits, 16.26, 10.68, 11.06 Hz (N3); control: $u^t$'s $\omega$-term sign (C1). 5 checks |
| `test_678_row47_drifting_throat_os` | main suite | ledger row 47: $z = \mathrm{sech}^\nu$ gives the reflectionless well with ground state $n^2 - 1$ (P1); $\sigma = iT$ to the closed-slicing Mukhanov–Sasaki equation, Hankel index $\tfrac32 + \delta$, $n_s - 1 = -2\delta$ (P2); the Gamma-ratio leaf spectrum against an independent ODE integration (P3); even wells rank one and positive (P4); the monotonic drift's first-order change antisymmetric, the throat correlator even (P5); any perturbation negative only at second order (P6); control: reflecting off the throat fails (C1). 7 checks |
| `test_679_row80_kerr_leaves_at_fast_horizons` | main suite | ledger row 80, Kerr's two leaves at a fast horizon: the infalling leaf's section at $r_+$ is Smarr's metric (P1), and it is outside the Gauss gate at $r_+$ at every spin (P2); the bridge's throat is totally geodesic with Smarr's curvature on its plane (P3); at the throat $\det\mathbb M = \tfrac14K_S^2(K_S - R)$, $K_S^3/4$ at the poles (P4); the gate over the bridge, inside for $a < (\sqrt3/2)M$, a polar cap leaving it above (P5); the $O(a^2)$ split about Flamm's embedding, one function left, $M(8M - 3r)/r^4$ (P6); controls: lift plus relabelling leaves nothing, a trace-free piece leaves something, no lift leaves the trace (C1–C3); 9 checks, Gemini's `test_3061` in `scripts/gemini/` (derivation Prop 32.7) |
| `test_680_row70_gw_energy_kwedgek_defect` | main suite | ledger row 70, gravitational-wave energy as the weak-limit defect of $K\wedge K$: $2\sigma_2(D^2f)$ is a null Lagrangian (P1); the corrugation's curvature at second order in slope, $c$ derived by hand, $\langle c\rangle = 1/32$ on a test profile (P2); the full average at $\varepsilon = 10^{-3}$, finite at $\alpha = \tfrac12$, $\varepsilon/32$ at $\tfrac34$, growing as $\varepsilon^{-0.6}$ at 0.35 (P3); a TT wave outside the Gauss gate, $\det\mathbb M = -|h''|^2|h'|^2/16$, $\langle\mathbb M\rangle = \tfrac18\langle|\partial h|^2\rangle\,\mathrm{diag}(-1,-1,1)$ (P4); after the turn $\langle R\rangle = \langle2\sigma_2(K^{(4)})\rangle = -\tfrac14\langle|\partial h|^2\rangle$, half of Isaacson's $t_{00}$ each (P5); the trace-reversed defect is Isaacson's stress, crossed waves too (P6); controls: one- and two-variable corrugations carry none (C1–C2); 8 checks, Gemini's `test_3062` in `scripts/gemini/` (derivation Prop 38.7) |
| `test_681_row73_fnl_from_the_lift` | main suite | ledger row 73, $f_{\rm NL}$ from the lift: $r = ae^\zeta$ is the de Sitter slice $t = \tau + \zeta/H$ (P1); the three cubic vertices integrated in-in in closed form with Bunch–Davies modes, the $1/\tau_0$ and log terms cancelling, give Maldacena's bracket with $H^4/32\varepsilon$ (P2); squeezed $\tfrac5{12}(1 - n_s)$, equilateral $+\tfrac{25}{36}\varepsilon$, folded $+\tfrac1{12}\varepsilon$ (P3); 0.0146 at $n_s = 0.9649$, Starobinsky at $N = 55$ 0.01577, 0.01594, 0.01579, inside Planck 2018 IX (P4); KS's own corrections below $4\times10^{-10}$ (P5); controls: the vertices are not interchangeable, a non-Bunch–Davies admixture grows toward the folded shape (C1–C2); 7 checks, Gemini's `test_3063` in `scripts/gemini/` (derivation Prop 63.1) |
| `test_682_c11_couplings_at_the_wall` | main suite | card C-11 (ledger rows 42, 50, 61), the couplings at the wall: $b = (41/10, -19/6, -7)$ (P1); compositeness gives $1/\alpha(M_Z) = (26.69, -20.62, -45.57)$ (P2); the wall's count $1/g^2 = 2f_0/\pi^2 = 0.203$ against the measured $4.344$ (P3); the 16-plet's $\sin^2\theta_W = 3/8$ against $0.4816$ at the wall (P4); the Hurwitz Laplacian isotropic through $k^4$ (P5); its matching constant $6.06$ ($\mathbb Z^4$: 3.79), a shift of $\lambda(\Lambda)$ by $6.8\times10^{-4}$ (P6); controls: the hypercubic $k^4$ term is anisotropic, the wall's count cannot split the couplings (C1–C2); 8 checks, Gemini's `test_3060` in `scripts/gemini/` |
| `test_683_shared_bit_price_is_the_ladder_energy` | main suite | ledger row 184: OpenAI's normalisation, $\sqrt{2\pi}\,\mathbb E\max\langle g, s\rangle$ a segment's length, half a triangle's perimeter, $V_1$ in $\mathbb R^4$ (P1); on an ellipsoid leaf, from its fundamental forms alone, $W_2/4\pi = V_1$, the price of a shared bit is the ladder energy (P2); shape is free, $E = 3\pi/2$ with finite $\ell = 2, 3$ content, $W_1$ moving (P3); $dE/da = 3\pi/2$, $dE = T\,dS$, $TE = 3/4$ (P4); $2GM$ on a time-symmetric leaf (P5); Fisher in scale $d^2/(d+1)$, the tripod's $9/4$, $D_* = L - R_{\rm eff}$ (P6); controls: the ordinary mean width is off by $3\pi/4$, a Euclidean placement gives 2 (C1–C2); 8 checks (derivation Prop 34f.8) |
| `test_684_the_price_is_heard` | main suite | ledger row 184 (G2 v1.1): the price is heard, $\mathrm{Res}_{s=1/2}\,\zeta = 1/4 = (3\pi/2)/6\pi$ on the unit $S^3$ from its eigenvalues and the heat trace's $t^{-1/2}$ coefficient; $\tfrac1{8\pi}\int R\,dV$ from the induced metric $= V_1$ on two ellipsoids; the double bubble's price $3\pi/2 + 1$ against $GE = 2\pi - \sqrt3/4$ (also the rounded bubble's intrinsic limit); the resistor star's tip-to-tip resistances $a_i + a_j$ and Kirchhoff index; the stack's middle-leaf variance as $2n$ times the massive two-leg Green function; $E = 3/4GT$, negative heat capacity, $S \le 2\,\text{price}^2/3G$ (8 checks) |
| `test_685_matrix_cols_9_13_remaining_cells` | main suite | ledger row 131, the matrix's columns 9–13, the cells no other script checked: cell 24.12's nine $n = 3$ modes share $-\tfrac92\ln(1 - e^{-6u}) = \tfrac92\ln\tfrac1{6u} + O(u)$ (P1); cell 13.12's squeezing $\tanh r = e^{-4\pi M\omega}$ at $\beta = 8\pi M$, the twistor density matrix pure at zero slope (P2); cells 31.9 and 31.11, a Levi-flat twistor direction exists exactly when the TT symbol has a characteristic covector, on 2000 random $K$ (P3); cells 13.10 and 25.10, $R_{ss} = -f'/r$ rises outside the horizon from $-2\kappa/r_+$ at the neck, Flamm and Reissner–Nordström (P4); controls: the draft's $\ln\tfrac1{2u}$ leaves the offset $-\tfrac92\ln3$, a strictly 2-convex $K$ has neither (C1–C2); 6 checks |
| `test_686_three_in_four` | main suite | paper S6, why three in four: Gauss's count $n(n+1)/2 = n^2(n^2-1)/12$ only at $n = 3$, and there $\mathrm{adj}\,M/\sqrt{\det M}$ recovers $K$ (P1); $G = -T_2(K)$ in every dimension, $\mathrm{adj}\,K = -G$ only at $n = 3$ (P2); $\sigma_2(K)\,dV = \sigma_{n-2}(K^{-1})\,d\nu$, additive in the support function only at $n = 3$ (P3); $\mathfrak{so}(n)$'s adjoint commutant is two-dimensional only at $n = 4$, the self-dual and anti-self-dual halves commute and close, the 2-form star is scale-free only at $D = 4$ (P4); $\Delta^2\ln r = -2(D-2)(D-4)/r^4$ and $-\ln r/8\pi^2$ is $\Delta^2$'s Green function at $D = 4$ (P5); the Hurwitz units form a group and $(1 + i)$ carries them onto $D_4$'s 24 roots (P6); $d^2/(d+1) = (d/2)^2$ only at $d = 3$ (P7); the Dirichlet-to-Neumann half-sum on $S^d$ is $B_d$ in every dimension (P8); controls at $n = 4$ and $D = 3, 5$ (C1–C2); 10 checks |
| `test_687_further_explore_independent_checks` | main suite | §112, Claude's own routes to four of the extensions' claims: Kerr's Doran leaf has $d\tilde\phi$ as an eigen-1-form of $\mathbb M$ and $\partial_{\tilde\phi}$ is not an eigenvector (P1, Theorem 32.4a's wording); the Dirichlet-to-Neumann half-sum's first heat coefficient $(n - 3)[\lvert K^{\rm tf}\rvert^2/4(n + 2) - R/12n]$ on ten cylinders by Debye's expansions (P2, Theorem 112.7); Sol in $\mathrm{AdS}_4(-1)$ (P3); the odd-sphere Casimir energies and the $S^9$ $\zeta(7)$ coefficient (P4); controls C1–C2 |
| `test_688_d_star_tensor_ladder` | main suite | §69.3, rows 130, 184, 195: the $d$-star shared-label rate is Zhou's quadratic mass, $L - (d-2)^2R_{\rm eff}$ in the interior with short arms dropping out, OpenAI's $D_* = L - R_{\rm eff}$ only at $d = 3$; complete-graph ratio $d^2/4$ against the resistor ladder $d^2/(d+1)$, crossing only at $d = 3$ (7 checks, 2 controls) |
| `test_689_kerr_doran_ceiling_adapted_base` | main suite | §32, Proposition 32.8, rows 12, 80: Claude's blind check of Gemini's Step 1 (test_3064) from the derivation alone. The $(r, \tilde\phi)$ block of Proposition 32.2's leaf over the adapted flat base, $\det = 1 + b^2$ and $(\lambda_1 - 1)(\lambda_2 - 1) = b^4\kappa^2(1 - \kappa^2)/(1 + b^2)$ to 50 digits at 200 points (P1); the full leaf strictly short over the base on $r_+ \le r \le 60M$ at eight spins to $0.999M$, the slope $s \le a/r_+$ attained at the horizon's equator (P2); $b^2(r_+) = a^2/r_+^2$, $s = 1/\sqrt3$ at Smarr's spin and 1 only at $a = M$ (P3); controls: no twist, not short (C1); Theorem 112.2's uniformly scaled base, $s = 1.81$ against $0.63$ at $a = 0.9M$ (C2) |
| `test_690_freefall_leaf_multipole_tower` | main suite | §33, Proposition 33.5, row 176: Claude's blind check of Gemini's Step 4 (test_3067) by the full Ricci scalar of the perturbed leaf. $R^{(M_\ell)} = 6\ell(\ell - 1)M_\ell P_\ell/(2\ell - 1)r^{\ell + 3}$ for $\ell = 1, 2, 3, 4, 6$ (P1); the spin dipole's Ricci tensor zero, $S_3$ scalar-flat with nonzero Ricci (P2); without the slip $\ell = 4$ gives $-24$, not $\tfrac{72}7$ (C1) |
| `test_691_zeta_tt_exact_shift_rule` | main suite; M4 bundle | M4 Theorem 3.1(2): the exact rule $\zeta_{TT,\lambda}(0) = 10 + (8c_1 - 2c_3)/p$ on $TT(S^3)$, $c_j$ the coefficients of $\ln(\lambda_n/cn^p)$. Continuation against the direct sum at $s = 2$ (P1); odd powers beyond $n^{-3}$ alone leave 10 (P2); $4c_1 = c_3$ leaves 10 (P3); a mixed multiplier gives $173/16$ (P4); Theorem 3.1(2)'s families $112/9$, $26/3$ recovered (P5); control: without the $k = 1$ pole term P4 misses (C1) |
| `test_692_kerr_doran_slice_curvature_sign` | main suite; R3 bundle | R3 Theorem 3.4 and Remark 3.4a: the scalar curvature of the Kerr free-fall slice computed from Bini, Geralico and Jantzen's own induced metric (arXiv:1408.5259, eq. (45)) is $-4Ma^2rP_2/\Sigma^3$, minus their eq. (37). Convention check $R(S^3(2)) = 3/2$ (P1); exact at three points (P2); equals minus (37) (P3); control: dropping the cross term changes $R$ (C1) |
| `test_693_rh_index_and_reconstruction` | main suite | §54.8, §69.5, rows 53, 199, 200 (from `c03`, Opus 5.6, with the RH draft): the Stieltjes ladder has exactly $\kappa$ negative rungs of each parity with $\kappa = 0$–3 quartets planted among 60 zeros (P1; control C1, a zero moved along the line leaves all 52 rungs positive); the turned correlator from $\xi$ alone equals the zeros' sum to $7\times10^{-37}$ (P2), its Gram matrix positive definite (P3); the reconstruction returns 14.13472514, 21.02203964, 25.01085796, 30.43033786 (errors $7.2\times10^{-19}$ to $5.5\times10^{-3}$, P4; C2 the leaf's correlator returns 1, 2, 3); $\kappa$ negative squares (P5); odd profiles $P = -2BB^T - W$, no positive eigenvalue (P6); the circle's $2\kappa$ (P7); $\Phi$ from the heat trace, $H_0 = \Xi(z/2)/8$ (P8); the leaf's own ladder exact (P9); winding and the sieve (P10, P11) |
| `test_694_sign_of_the_induced_action` | main suite | Theorem 34k.10's proof, Prop 34f.2, row 201 (from `o01`): one nat per mode under the wall (P1); $\ln Z$'s curvature coefficient $+\tfrac12$ on $\mathbb R\times S^3$, $S^4$, $S^2\times S^2$ (P2) and the entropy's $+1$ (P3); zero-point $+\tfrac12$, frequencies under the wall $-1$ (P4); $TS = F$ and the closed leaf's action $-TS$ (P5); $\ln Z$ alone gives $12\pi$ and $\sigma = 9$ (P6); controls: the zero-point sum as the action has the plus sign, a wall on the unshifted $n^2$ gives no curvature term (6 checks, 2 controls) |
| `test_695_one_G_in_any_dimension` | main suite | Remark 34j.12, row 202 (from `o03`): the ladder's three ratios in $d$ dimensions, each one only at $d = 3$ (P1–P3); the wall's zero-point and count curvature terms against direct sums, $d = 2$–6 (P4); $w(d) = (d+1)/2(d-1)$ (P5); $G_{\rm action}/G_{\rm energy} = (d-2)(2d-3)r(d)/2d$ (P6); every other reading closes only at $d = 3$ (P7); Archimedes' $r(d)$ (P8); controls: $\ln Z$ alone closes nowhere, $d = 4$ fails every reading |
| `test_696_one_G_the_leftover_factor` | main suite | Remark 34j.12, row 202 (from `o04`): $g(d)$ as $d - 2$ shares of $R/6$ and one of $\lvert\rho\rvert^2$ (P1); $g = 1$ iff $\lvert\rho\rvert^2 = R/6$, the four factors at $d = 3$ (P2); the energy's curvature term on every shape, $g(d)R/6 - (d-3)\lvert K^{\rm tf}\rvert^2/4(d-1)(d+2)$ (P3); the normalisation and direct Bessel sums on five cylinders (P4); controls at $d = 4$ and without the shift |
| `test_697_three_in_four_one_root` | main suite | S6 §5, Remark 34j.12 (from `o02`, for the three-in-four note): turns and tilts equal in number only at $n = 3$ (P1); $\mathfrak{su}(2)\oplus\mathfrak{su}(2)$ and the boosts after the turn (P2); $\lvert\rho\rvert^2 = R/6$ only on $S^1$, $S^3$ (P3); $\zeta_{\mathcal B}$ has no pole at $s = 1$ on any closed hypersurface (P4); the first heat coefficient of $\mathcal B^2$ vanishes at $n = 3$ (P5); M5 Thm 4.2(3) rerun (P6); $I_d^{\min}(4\pi)$ irrational for odd $d \ge 5$ (P7); the Einstein–Hilbert rung of $\rho^2\gamma$ (P8); two controls |
| `test_698_linked_slip_gives_no_mass` | main suite | exploration (from `o05`), whether a twist of the slip or of gravity can give a fermion mass: a corrugation is contractible (P1); every slip has a leaf, $\lvert A\rvert \le \tfrac12$ (P2); the even slip's helicity is at most $\pi^2$ (P3); a spin-$\tfrac12$ slip links in whole numbers (P4); gravity's two hands carry $-1$ and $+1$ over a closed history, net zero, and a lump in flat space carries none (P5, P5b); up to the reflection leaf they differ by 1 (P6); one whole twist costs 314 (weak) and 343 (strong) at the wall (P7); control: a cone tip gives no whole charges. Reading: no twist of gravity swaps hands on balance, so it gives a chiral fermion no mass |
| `test_699_bare_spectrum_breaks_the_signature` | main suite | §69.5 "The levels matter", row 53 (the RH draft's §4.3; Fable's x26 K4 printed the counts and gated two or more): on the nine even profiles the pairs-and-ignitions form has one positive eigenvalue on the conformal levels, $P = 2AA^T - W$ to $9\times10^{-40}$ (P1); exactly five on the bare spectrum $\ln\sqrt{n^2 - 1}$, weights unchanged (P2); both counts unchanged with ignitions to 16000, smallest $\lvert\lambda\rvert$ 0.036 (P3); a second family gives one and four (P4); control: every ignition moved by 0.144 gives four (C1) |
| `test_700_the_overlap_on_the_hurwitz_lattice` | main suite | §109.4, row 163: the overlap Dirac fermion on the 24-unit Wilson kernel, with the advance along a Hurwitz unit, is reflection positive for $0 < M_0 < M_0^* = 0.58852587$. The $D_4$-axis Wilson obstruction in one line (P1); along a Hurwitz unit every crossing Celmaster triangle is its own mirror image and the free scalar is positive (P2); the branch-point cubic at $p = 0$ and $M_0^*$ (P3); the $D_4$-axis overlap indefinite at $p_* = (\pi/2, \pi/2, \pi/2)$ (P4); the free reflected Hankel positive across 612 leaf momenta at $M_0 = 0.3, 0.5, 0.58$ (P5), negative above $M_0^*$ (C1), the worst case positive at 40 digits (P6); the position-space torus (P7); every reflection-symmetric SU(2) background tried positive in test_657's pairing, calibrated on Wilson's hypercubic action (P8), the untransposed pairing failing that calibration (C2), the 24-unit Wilson action and the overlap above $M_0^*$ indefinite (C3). From the row-163 bundle (`working docs/current/row163_ai_studio_dec26/`), its fixed-background test corrected; 11/11 PASS, about 30 s |
| `test_701_kahler_dirac_on_the_hurwitz_cells` | main suite | §109.4, row 163: Kähler–Dirac fermions on the 72-cell complex of the 16-cell honeycomb with circumcentric Hodge weights $(1, 1/6, 1/4, 3/2, 3/4)$: staggered link-reflection control (2a); $d^2 = 0$, 16 harmonic modes and nothing light on the zone boundary (2b); the Clifford algebra on the harmonic modes and equal $k^4$ terms along three axes (2c); no next-nearest-layer coupling, no complex poles, the layer blocks' commutant one-dimensional (2d). Script 2 of the row-163 bundle with a header; 4/4 PASS |
| `test_704_the_corrugation_scalar_quantum` | main suite | §84.5, row 203: the action even in $f$ (P1); $\mathcal M = -tu/2\sigma$ (P2); $\sigma_{\rm tot} = s^3/3840\pi\sigma^2$ (P3); $\gamma = 12T^{12}/\pi^5\sigma^2$ by Gondolo–Gelmini and by the direct integral (P4); $\Gamma/H = (N/135)T^7$ and decoupling at $0.85$–$1.05\,M_{\rm Pl}$ (P5); the cap at $0.503\,M_{\rm Pl}$ (P6); $\Delta N_{\rm eff} < 10^{-4}$, thermal $0.027$ (P7); a binary's pairs at $(\hbar\Omega/M_{\rm Pl}c^2)^6$ (P8); control: no cap, equilibrium (C1) (from AI Studio's audit, 24 December) |
| `test_705_fock_huygens_and_the_16_plet` | main suite | §61 cells 26.4, 26.2, 10.3: the single layer on $S^3$ is $(2\sqrt{D_0})^{-1}$, Fock's hydrogen (F1); Huygens for $\partial_t^2 + D_0$ on $\mathbb R\times S^3$, a tail for $-\Delta$ (F2); one generation as $\Lambda^\bullet(\mathbb C^3\oplus\mathbb C)$, $Q = q - p/3$, $B - L = 1 - 2p/3$, Hodge as charge conjugation (F3) (from AI Studio's audit, 24 December) |
| `test_706_doran_block_at_extremality` | main suite | Remark 32.10, row 80 (a lead): the $\theta$-free twist (D1); $H(\beta)$, $\det H = 1$ (D2); Smarr's meridian, $27/16$ (D3); the rank-one floor $8019/4496$, slope $0.885$ (D4); the equator (D5); control: the flat base's slope 1 at $a = M$ (C1); the base's flatness equation is the step left (from AI Studio's Exploration 5, 24 December) |
| `test_707_the_metric_tensor_modes` | main suite | rows 44, 11, 122: the single-leaf metric's TT part is the composite (P1); two corrugons' TT weight grows as $s^2$, zero when collinear (P2); the composite cannot be GW170817's wave, $2\times10^{-43}$ of its weight in the window (P3), nor carry PSR B1913+16's power, $3\times10^{-282}$ (P4); pair exchange goes as $r^{-7}$ (P5); the induced action's TT part $+(1/64\pi G)(\partial h)^2$, pole $32\pi G/k^2$ (P6); the volume term is the only $k^0$ TT term, $m^2 = -16\pi G\sigma$ if the tension gravitated (P7); $r = 16\varepsilon$, $n_t = -2\varepsilon$ (P8); Proposition 41.3 with the stretch quantum, $\beta = 1.7305$, $M_{\rm Page} = 0.7961\,M_0$, lifetime $0.335$ (P9); controls C1–C3 |
| `test_708_the_stretch_quantum` | main suite | row 44, Remark 34k.4: the leaf's area is the Polyakov form's stationary value over the leaf's own metric, a minimum along its shape and a maximum along its scale (P1, C1); the leaf (P2); TT parts of the pinning $+\sigma/4$ and of a vacuum term $-c_v/4$ (P3); the TT mass $(\sigma - c_v)/4$, zero at $c_v = \sigma$, and in four dimensions the remainder has no TT part at any scale (P4); $m^2 = 16\pi G(\sigma - c_v)$, $10.6\,m_P$ at $c_v = 0$ (P5); the conformal factor has no stationary point, the advance and the lift (P6); controls C2, C3 |
| `test_709_the_entropy_of_a_dented_leaf` | main suite | §104, row 153 (from P8): the first law of a leaf with dents, $\Delta E = T\Delta S + E_G$ whatever is held fixed (P4), with $E_G/T$ constant along the advance (P8) |
| `test_710_cpt_and_statistics_from_the_turns` | main suite | §107, rows 37, 158 (from P9): the quarter turn is $i$, the half turn CPT and the full turn the exchange sign (A1–A3, D1–D3); on the lattice the half turn with the reflection is an exact antiunitary symmetry of the transfer matrix, $K^2 = (-1)^N$ |
| `test_711_the_count_of_modes_and_the_gap` | main suite | §86.2, rows 164, 167, 205 (from P11): $N = Z(0)$ is $0$ for the leaf's own field, $1$ for light and $10$ for gravity (P1–P4, P7); $\mathcal E$ strictly convex in $\ln u$, stationary only at $u = \pi$ (P5, P6, P8, P9); any number of positions share the sum over neighbours (P10) |
| `test_712_desi_cmb_one_number_and_the_required_term` | main suite | §5, §85.3, rows 5, 11, 81, 206, 209 (from P12): the three DESI–CMB leans vanish together at a 2.2% lower matter density (P2–P6); no number of fields crosses $w = -1$ (P7); $n_t \le 0$ (P13, P14); the cosmological term is required and positive (P15) |
| `test_713_fifteen_tests_and_black_hole_dark_radiation` | main suite | §37, §84.5, rows 122, 203 (from P13): which assumptions each test would take with it (P1); an era of holes leaves $\Delta N_{\rm eff} = 0.053$ to $0.113$ (P3–P5); lifetimes by what a hole can radiate (P6) |
| `test_714_placement_lemma_and_stars` | main suite | §83.4–83.5, §106, rows 135, 181 (from P14): a function's trace-free Hessian along a shell is the shell's own (P2, P4); the restacking is set by $\rho + 3p$; Buchdahl's bound is the light cone of $dS_5$ |
| `test_715_the_advance_as_a_shear` | main suite | Theorem 3.1, §94, rows 2, 143 (from P15): one matrix of determinant 1 moves the four rungs of any leaf, a shear in $E^4$, a turn in $S^4$, a boost in $H^4$ |
| `test_716_which_quanta_turn_over_and_the_logarithm` | main suite | §41, rows 122, 204 (from F1): the corrugon turns the Page curve over and light alone never does; the next term of the entropy at fixed mass, $\frac{71}{30}$ for gravity (P9, P10) |
| `test_717_the_graviton_and_the_sign` | main suite | §34k, rows 44, 201 (from F2): the TT mass$^2$ is $16\pi G\sigma\frac{d-3}{d-1}$, zero only at $d = 3$; the Einstein–Hilbert term's sign from the zero-point sum (P13) |
| `test_718_the_square_the_statistics_and_one_form` | main suite | §43, §108, rows 26, 124, 159, 160, 207 (from F3): the leaf's two sides make the weight $\lvert\psi\rvert^2$ (P1–P3, P13); exactly two statistics (P4); one form for $E_G$ and the entangling rate, and the time full entanglement needs (P5–P10) |
| `test_719_one_rotation_and_every_horizon` | main suite | §30, §46, rows 108, 111, 179, 180 (from F4): a steady observer is warm exactly when the path closes (P1, P2, P12); $\kappa = F\kappa_w$ for a leaf of any shape; the leaf and its horizon obey one law (P7–P11); 230 years at 1 $g$ to thermalise (P13) |
| `test_720_what_an_observer_sees` | main suite | §14, §34f, §76.3, §105.2, rows 25, 57, 111, 154, 196, 208 (from F5): the energy an observer sees is written on the horizons (P1–P4, P7); the hoop at rest (P5, P6, P12); no privileged observer means round (P8); the rungs are averages of the observers' horizons (P9–P11, P13) |
| `test_721_the_cap_from_the_shape` | main suite | §31, §34j, §40.3, rows 45, 109, 134 (from F6): every curvature of a leaf at rest is below $\Lambda$ (P1–P3); the density cap from the shape alone; no horizon at rest lighter than $2M_{\rm end}$; the first leaf is round with $1 < \Lambda a < \sqrt8$ (P8) |
| `test_722_the_two_ceilings_and_the_nine_fourths` | main suite | §34j, §71.5, rows 113, 130, 210 (from F7): the measure's ceiling and the shape's have the ratio $(2d-3)(d+1)^2/48$, one only at $d = 3$ (P2–P5); the two ladders' ratio $(d+1)/4$ (P6–P9) |
| `test_723_the_sign_is_i_squared` | main suite | Theorem 34k.10, Remark 34a.1, rows 110, 201: for any leaf the action's slope is Route 2's zero-point sum with one $i$ for each bend, at $G\Lambda^2 = 6\pi$ only |
| `test_724_what_can_set_the_rest_radius` | main suite | Proposition 5.8, Remark 5.9, rows 24, 209: the caps $\ell < 3\sqrt3\,GM$ and $\ell < 2\sqrt R$ (P6–P11); the bubble problem picks no size, and the count is 142 e-folds |
| `test_725_strong_cp_and_the_axions` | main suite | Proposition 40.5, rows 8, 9 (from P4): an elementary field that turns $\arg\det M$ gives the weight $\bar\theta$'s phase, KSVZ's and DFSZ's included (P2, P4); a bound-state pseudoscalar does not (C2) |
| `test_726_the_weak_step_and_the_spiral_slip` | main suite | §95, row 144 (from P1): a weak step makes one fermion per left-handed doublet, $uud\,e$ or $udd\,\nu$ (P1, C1); §40a.8, row 72: spiralling threads give round leaves a Hopf slip of helicity at most $\pi^2$ (P2, C2) |
| `test_727_one_lattice_on_the_closed_leaf` | main suite | §109.4, §74, rows 132, 163 (from P2): of Dade's nine maximal lattices only the Hurwitz lattice has $O(4)$'s invariants through rank 4 (P1, C1), with parity broken too (P2); it closes up on an $S^3$ and is reflection positive there (P3, P4, C2); the hypercubic lattice exceeds the cosmic-ray bound by 5.9 to 8.8 (P5); doubler masses $4$ to $5.33$ over the spacing (P6) |
| `test_728_one_length_heavy_partners_and_the_mass_sum` | main suite | §109.1, row 161 (from P5): the phase from the $E^4$ kernel and one affine length for flat space, stars and the universe (P1–P3); the wall against IceCube (P4); Proposition 40.5, row 211: heavy neutrinos' CP phase (P5–P7, P10, C2, C3); §110, row 74: the mass sum on the closed side (P8, P9, C4); Remark 14.4: what shows the leaf's curvature (P11) |
| `test_729_the_bridge_slope_is_a_speed` | main suite | Proposition 32.10, row 80: on both of Kerr's leaves the corrugation's slope is at most the free-fall speed times $a/r$; the meridian's stretch is a Lorentz factor squared; it fails between the horizons (C1) |
| `test_730_m6_signed_kubota_every_dimension` | main suite; M6 bundle | M6 Theorem 6.3, §112.7, rows 196, 197: the Newton–Schur generating identity $\det(I + tK)\langle(I + tK)^{-1}\hat w, K\hat w\rangle = \kappa_{\hat w}\det(I + tK_{\rm proj})$ for $n = 2$ to $6$ (P1a) and $\langle T_r\hat w, K\hat w\rangle = \kappa_{\hat w}\sigma_r(K_{\rm proj})$ (P1b); the lit average $|S^{n-1}|/(n|S^n|)$ (P2); the $S^{n-1}$ average $(r + 1)\sigma_{r+1}/n$ (P3); the constants $n|S^n|/((r + 1)|S^{n-1}|)$ on round spheres, $n = 2$ to $7$ (P4); the fold-excess constants (P5); Routes A and B agree (P6); controls: the other slot fails, the $n = 3$ constant misses $S^4$ (C1–C2). 9 checks |
| `test_731_m2_prop81_closed_lame_hypothesis` | main suite; M2 bundle | M2 Proposition 8.1, §112.6, rows 36, 147: Lagrange's identity $\sum 1/p'(\lambda_i) = 0$ (P1); the alternating signature (P2); $P(L) = \sum(-1)^{n-i}\eta^i\otimes\eta^i$ (P3); the counterexample $L = \mathrm{diag}(x, 0, 1)$, Codazzi with $P(L)$ curved, $R^y{}_{zyz} = 1/4x^2(x - 1)$ (P4), for which the closed-Lamé hypothesis fails (P5); control: constant coefficients are flat (C1). 6 checks |
| `test_732_sn9_heat_flow_keeps_the_convex_branch` | main suite | §113.1, rows 186, 187: Claude's independent check of side note 9's Theorem 1. $\mathbb M_u$ from the ambient formulas against the conformal change of $-G$ by finite differences (P1); 60 random conformal factors started at the boundary of $\mathcal U_+$ stay in it under the heat flow (P2), the least eigenvalue rising at once at rate $\ge \tfrac12$ (P3); control: the backward flow leaves (C1) |
| `test_733_sn14_quartics_are_zonal` | main suite | §113.2, row 192: Claude's independent check of side note 14, with its own Codazzi operator from the ambient formulas. Zonal quartics solve it (P1); the Jacobian on the 35 coefficients has rank 26 at all four zonal types (P2); searches from 16 random starts land only on zonal quartics (P3); control: a triaxial quartic does not solve it (C1) |
| `test_734_one_nat_ceiling_and_higher_spin_counts` | main suite | §113.7, rows 191, 201: the Möbius-bubble entropy ceiling is the Beta divergence (P1), exactly one nat on $S^3$ and on no other sphere (P2); the Yamabe density's rates, $\tfrac n2L - \ln L$ at $n = 4$ (the side note's coefficient corrected) and $nL$ at $n = 5$ (P3); the $TT_s$ multiplicities on $S^5$ (P4); $\zeta_{TT_s}(0)$ is the rank-$(s - 1)$ conformal Killing count on $S^5$ (P5) and on $S^3$ (P6), for every $s$; controls C1–C2 |
| `test_735_the_cap_out_of_the_leafs_own_integral` | main suite | §109.4, row 163: the overlap's determinant as local fields over hidden ones; the leaf's integral over the lift, whose cost goes to infinity as a node nears $\tfrac38\Lambda$, so states over it are not in the sum |
| `test_736_the_cut_written_out` | main suite | §109.4, row 163: each unit that jumps the cut gets a stop on it; with the cut's fields given the two sides are independent mirror images, exactly, in SU(3) fields (9 checks) |
| `test_737_light_states_in_every_gauge_field` | main suite | §109.4, row 163: the bound on the local hop form for every link field, the light levels' sign, the window with all three forces (13 checks; data `test_737_data_three_forces.npz`) |
| `test_738_the_hidden_partners_energy` | main suite | §109.4, row 163: the light states for every pole number $n$; where the field keeps its share; the partner's energy at first order against runs in moving fields, and the window's five lower edges (10 checks; data `test_738_data_moving_fields.npz`) |
| `test_739_the_kernel_sees_averages` | main suite | §109.4, row 163: the leaf's kernel in a state of definite energy sees averages over the gauge field, never negative at first order; every state with a hidden partner is over the cap (5 checks) |
| `test_740_the_band_sum_with_its_exact_phase` | main suite; W1 bundle | §34j, W1 Proposition 4.5: the sharp cut on a bumped leaf with the cut's exact phase; Hexagon's triangular-band example (remainder $-X/4 + 1/24 + V/8$, no $X^2$ term), generic $X$ and the parabolic band (5 checks) |
| `test_741_the_wall_in_the_commutator` | main suite; W4 bundle | W4 §4: the leaf-frame wall's spacelike commutator $-(i/4\pi^2r)[\sin\Lambda(r - t)/(r - t) - \sin\Lambda(r + t)/(r + t)]$, Hexagon's value $-i/6\pi^2$, and its smeared falloff faster than any power of $1/\Lambda L$ (4 checks) |
| `test_742_contact_is_not_a_stack` | main suite; W7 bundle | §41.4, W7 §5: Hexagon's family of embeddings with bounded curvature whose poles meet is not a stack (its time has no gradient at the contact); a stack stays embedded (4 checks) |
| `test_743_the_product_determinant_directly` | main suite; M4 bundle | M4 Theorem 4.2: the determinants of $P_1$, $P_3$ and $P_1P_3$ on $TT(S^3)$ from their own zeta functions; the comparison with Dowker (2015), whose log terms come from weighting each factor's missing terms by its first multiplicity (3 checks) |
| `test_744_the_count_is_the_gauge_kernel` | main suite; M4 bundle | M4 Theorem 5.2 on the whole convex cone: the Schur complement of $G^*G$ elliptic exactly at rank 3; $C^*$ maps $\mathcal W$ into $\mathcal S(g_0)$, exactly; the adjugate identity; the trace identity $\zeta_{\mathcal S}(0) = \dim\ker G$ in a flat model (holds in odd dimension, fails in even by the local term); the round-sphere end, Hurwitz $\zeta_{TT}(0)$ against the kernel of $G_\gamma$ (9 checks) |

## Tests 3001–3033 — Gemini's extensions

*Gemini's scripts from branch `gemini-extensions-19nov26`, in `scripts/gemini/` with their
`RUN_LOG.txt` (all 33 exit 0, 357 `[PASS]`, no `[FAIL]`). They follow the `[PASS]`/`[FAIL]` standard
(`.agents/skills/ks-scripts/SKILL.md`), each with controls that must fail (card G-06, 26 November). Where an entry says "cross-checks", its result is an item of
`working docs/current/KS_cross_checks.md`.*

| test | where | checks |
|---|---|---|
| `test_3001_item1_J_gradient` | gemini | jets of $\delta G$ and $\nabla J$ on $\mathcal U$; the library the others import (§102.1) |
| `test_3002_check_delta_G` | gemini | the double-curl form of $\delta G_{mn}$ and $\tilde K_{cd}\Delta^{cd} = 0$ (cross-checks) |
| `test_3003_ext1_milnor_J` | gemini | left-invariant metrics: no indefinite branch, $J \le 2\pi^2$, the round metric the only critical point; $\nabla_b(\nabla J)^{bi} = 0$ in degree-5 jets (§102.1–102.2) |
| `test_3004_item2_open_prob7` | gemini | the double-eigenvalue theorem and $\mathrm{Cod}_\gamma S_f = d\psi\wedge(L_f - \psi\gamma)$ (§102.3) |
| `test_3005_item2_l2_classification` | gemini | quadratic $f$: Family 1 only (§102.3) |
| `test_3006_ext2_open_prob7_jets_and_l3` | gemini | the jet system of MB problem 7 and $\ell = 3$ (§102.3) |
| `test_3007_ext2b_cartan_open_prob7` | gemini | the symbol, six characteristic covectors, Cartan's test with $s_1 = 6$ (§102.3) |
| `test_3008_ext2c_global_l3` | gemini | the four-axis cubic: six cross terms of full rank (§102.3) |
| `test_3009_item3_k_adapted_elliptic` | gemini | MA problem 4: ellipticity in the $\tilde K$-adapted gauge (cross-checks) |
| `test_3010_check_gram_formula` | gemini | MA problem 4: the Gram determinant (cross-checks) |
| `test_3011_ext3_gram_formula` | gemini | MA problem 4: the $SO(3)$-invariant Gram closed form, the interlacing bound, the seam scaling (cross-checks) |
| `test_3012_item4_round_shells` | gemini | MA problem 2: $X_\omega$, round shells not extrinsically round, on the convex branch (§103) |
| `test_3013_ext4_orthogonal_shells` | gemini | MA problem 2: the Lagrange cancellation in the drifting Möbius chart (§103) |
| `test_3014_item5_kerr_doran_realizability` | gemini | the Kerr leaf's $\mathbb M$ and $\det\mathbb M < 0$ (§32) |
| `test_3015_derive_exact_kerr_M` | gemini | the closed form of the Kerr leaf's $\mathbb M$ (§32) |
| `test_3016_ext5_kerr_BL_and_HT` | gemini | the Boyer–Lindquist slice and Smarr's pole (cross-checks); the free-fall leaf radially flat at $O(J^2)$ and the far leaf $Q\,\mathbb M_{\rm closed}$ at $O(1/r^5)$ (P5–P7: §33, Proposition 33.4, row 176) |
| `test_3017_items_6_to_13` | gemini | the cross-paper identities: the cubic $T(T^2 - 1)$, $B^2 - 4$, the star's seam, the step from Ceiling–Flamm (§104; P3: Remark 34j.10, row 134; P4: §79.1, row 40; cross-checks) |
| `test_3018_smarr_measure_bridge` | gemini | the Smarr–dent–measure bridge and $\sum n(n^2 - 4)$ (cross-checks) |
| `test_3019_ext6_cubic_AF_and_mellin` | gemini | the deficits at every amplitude; cell 35.8's lemniscatic values, the $\pi/1440$ rule and the completed-zeta identity (§104, §86.5) |
| `test_3020_ext7_noether_ladder` | gemini | Noether's laws on the ladder, $\mathcal C_2$, $\mathcal C_3$, $u_{\rm crit}$; Noether's second theorem for the entropy rung (P3–P5, row 177); the rungs' TT Hessians and the Alexandrov–Fenchel square (P6–P7, row 178); the deficit on left-invariant metrics (P8, §102.2, row 149); Wald and Komar (§104, §105.3) |
| `test_3021_ext8_unruh_rindler` | gemini | every stationary temperature a circumference: Unruh, Deser–Levin on the closed leaf, the hovering limit, detailed balance (P1, P3, P4: §46, row 179); the budget catenary (P2: the reconstruction note §4); Bisognano–Wichmann (P5: Props 4a.2e–g); Casini–Huerta–Myers (P6: §41, row 122); the walled detector (P7: Remark 4.3a, row 180) |
| `test_3022_ext9_cpt_so4` | gemini | CPT as a rotation of $E^4$, spin–statistics, the sector audit, the wall (§107) |
| `test_3023_ext10_multinode_bell_decoherence` | gemini | several nodes: superadditivity, Bell, signalling, W8's mechanism, the Diósi–Penrose identity, BMV (§108) |
| `test_3024_ext11_imcf_penrose_row57` | gemini | the Newton flux on any hypersurface, Penrose on the closed leaf, IMCF, the peanut leaf, Szekeres (§105.2) |
| `test_3025_ext12_aps_eta_chern_simons` | gemini | Chern–Simons and the $\eta$-invariants on Milnor and Berger metrics; row 72 (§102.2) |
| `test_3026_ext13_bms_memory_row75` | gemini | BMS from placement, Bondi and Christodoulou memory, the closed-leaf tail, the soft theorem (§106; rows 75, 181) |
| `test_3027_ext14_neutrino_budget_row74` | gemini | the oscillation phase from the budget, PMNS, MSW, the seesaw kernel's positivity, $\sum m_\nu$ with the closed window (§109.1, §110) |
| `test_3028_ext15_membrane_kss` | gemini | the membrane, $\eta/s = 1/4\pi$, the freeze-out at one nat (§105.4) |
| `test_3029_ext16_qnm_greybody_echoes_row75` | gemini | isospectrality, Leaver's modes, greybody factors, echoes (§105.5, §106) |
| `test_3030_ext17_smatrix_qed_wall` | gemini | QED on the walled leaf: amplitudes, the Ward audit, the loop anisotropy, $g - 2$, running (§109) |
| `test_3031_ext17b_4d_os_isotropy` | gemini | the four-dimensional isotropic lattice: Ward identity, isotropy, reflection positivity, $\sigma G^2$ (§109.4) |
| `test_3032_ext18_double_copy_berry` | gemini | the classical double copy and Berry phases, GP-B's split (cross-checks) |
| `test_3033_ext19_statmech_gsl` | gemini | kinetics, Tolman–Ehrenfest, the GSL (cross-checks); the brick wall at $\Lambda/2\pi$ (P6: §41.5, row 122); the ladder of stars at rest (P12: Proposition 29.4, row 182) |

## Tests 3034–3041 — the MA/MB extensions and M9

*From branches `gemini/ma-mb-extensions-07dec26` (the extensions of MA and MB, Volumes 1–3, audited by Gemini) and
`gemini/draft-m9-07dec26`, in `scripts/gemini/` with the run logs in
`working docs/current/gemini_extended_maths_07dec26/RUN_LOG.txt` and the M9 bundle. All eight exit 0 under
`python3 -I` (8 December: 96 and 15 `[PASS]`, no `[FAIL]`). The review is
`working docs/current/gemini_extended_maths_07dec26/REVIEW_08dec26.md`.*

| test | where | checks |
|---|---|---|
| `test_3034_ext_bc_variational_symbol_coercivity` | gemini | Volume 1: $J'$ through $\mathrm{curl}\,h$ and $Y$ (Propositions 3–4); Theorem 7's normal-variation identity on Bianchi IX, Berger (both normalisations) and a non-homogeneous $O(2)\times O(2)$ metric; the symbol of $\mathcal L_{g_0}$ ($\mathcal U_+$ only, Theorem 8(2)) and the $K$-adapted slice's sum of squares on both branches (Theorem 35). 17 checks |
| `test_3035_ext_a1_cubics_rank1_rigidity` | gemini | MB §9 item 7: $x_0x_1x_2$ obstructed on $S^3$ (Proposition 10); the linearisation at zonal solutions (Theorem 11); rank-one infinitesimal rigidity (Theorem 16); homogeneous cubics classified (Theorem 18). 15 checks |
| `test_3036_ext_a2_pythagorean_flat_h3_step7` | gemini | the flat Lorentzian $P(L)$ (Theorem 14), curl–Lamé (Theorem 19), flat-surface distance (Theorem 20), $H^3$'s two-parameter family (Theorem 21), the conformal-potential lock (Theorems 23–24), Proposition 25; Proposition 22 numerical. 12 checks |
| `test_3037_ext_d1_global_j_flow_ym` | gemini | $J \le 2\pi^2$ with its deficit on $O(2)\times O(2)$ metrics (Theorem 26); conformally round and $SO(3)$-symmetric metrics of $\mathcal U$ on the convex branch (Theorem 27); the symbol of $\partial_tg = -\tilde K$ and $dJ/dt$ (Theorem 28: degenerate parabolic, see the review); the Yang–Mills sandwich (Theorem 32). 13 checks |
| `test_3038_ext_d2_spaceforms_bianchi_thurston` | gemini | M9: the shifted identities and $J'_\kappa$, Chern–Gauss–Bonnet on balls of $S^4$, $SU(2)$ in $M^4(\kappa)$ with Cartan's family, Sol, Nil and $\widetilde{SL}_2(\mathbb R)$ (Theorems 29–31). 14 checks |
| `test_3039_ext_e_posR_spinors_seams_folds` | gemini | $R \ge 0$ and 2-convexity, Flamm's $J$ (Theorem 33); the chiral spinor identity (Theorem 34); the seam's 1-jet and the tube's $J = 4\pi^2$ (Theorem 36); the Codazzi-constrained jet count and the $A_{2m-1}$ onsets (Theorem 37). 13 checks |
| `test_3040_ext_f_odd_dims_helicity_regge` | gemini | odd spheres: $DF^{(n)}_\gamma = DC_\gamma$, the gaps, $\zeta_{TT}^{(n)}(0) = \dim SO(n+1,1)$ (Theorem 38; independently `test_672`); the chiral Chern–Simons sum and the Berger helicity (Theorem 39); the 16-cell and the Regge $J$ (Proposition 40). 12 checks |
| `test_3041_m9_explicit_embeddings_unimodular` | gemini | M9: Sol in $H^4(-1)$ explicitly, its rigidity and the congruence with Bryant–Florit–Ziller's $f_{-1}$; Cartan's $SO(3)$-orbits; $\widetilde E(2)$, $E(1,1)$; the product geometries; $J'_\kappa$'s sign. 15 checks |


## Tests 3042–3046 — the M-paper drafts (G-29)

*From branch `gemini/m-papers-dec26`, in `scripts/gemini/` and in the bundles of
`papers/maths papers/` (M8, M2, M1, M4, M5). All five exit 0 under `python3 -I` (9 December: 15, 9,
12, 5 and 7 `[PASS]`, no `[FAIL]`). Claude's polish notes are in `working docs/current/maths_drafts_dec26/handoffs/`.*

| test | where | checks |
|---|---|---|
| `test_3042_m8_dewitt_cones_and_flow_threshold` | gemini | M8: the DeWitt supermetric's signature and $G_{\rm DW}(K,K) = -R$; the three equatorial thresholds $\varepsilon = \tfrac15, \tfrac3{11}, \tfrac13$ on MB Example 6.2's radial graphs; the power-weighted cross-curvature symbols and the $\alpha = \tfrac12$ threshold; the contraction identity of Lemma 2.1, the slice intersection and the Codazzi kernel; the $13\times6$ Douglis–Nirenberg symbol of full rank |
| `test_3043_m2_ferus_ambient_lame_and_h3` | gemini | M2: the ambient Ferus system for the three rank-one families; the closed Lamé forms; the $H^3$ family $(Ax^2 + By^2)/2z$ |
| `test_3044_m1_topological_floors_and_tubes` | gemini | M1: the separated topological floors, the tubes and their $(P, N_-, J)$, parallel-motion invariance |
| `test_3045_m4_exact_determinants_and_duality` | gemini | M4: the exact zeta-determinants on $S^3$ and $S^5$, the zero multiplicative anomaly, the spin-2/spin-0 shell duality |
| `test_3046_m5_ladder_bathtub_and_uniqueness` | gemini | M5: the $d$-leg resistor extremum $d^2/(d+1)$ (the tensor ladder is $d^2/4$, `test_688`), the bathtub minimality of the sharp cutoff, the cylinder Weyl ratio's uniqueness at $d = 3$ |
| `test_3047_m6_signed_kubota_R4` | gemini | M6 research (G-30): the seven Kubota constants on $\mathbb R^4$, the contour identities, the signed non-convex Kubota theorem on a folded peanut, the fold excesses, the intrinsic sign across seams; 13 checks |
| `test_3048_m7_starshaped_sigma2_landscape` | gemini | M7 research (G-30): the $SO(3)$-symmetric proof, the star-shaped counterexamples with $W_2 < 0$, the mean-convex counterexamples to Formulation B, the smoothed minimal Clifford cone, the $R \ge 0$ case; 12 checks |
| `test_3049_m7_exact_hyperboloid_proofs` | gemini | M7 (G-31): exact Sturm certificates for global mean convexity of the two rational hyperboloids, the log-sum-exp smoothing identity in $\mathbb R^4$, the exact asymptotic quotients at $c = 1, \tfrac{23}{20}, \tfrac{201}{200}$, the Regime IIb identities and flow form $M \ge 0$, the slopes $c_A$ (exact) and $c_{\min}$ (numerical); 9 checks |

## Tests 3050–3058 and 3074 — the extensions of 11–13 December, and the Big Witt note

*From branch `gemini/further-explore-11dec26` (the nine extensions; write-ups in
`working docs/current/further_explore_11dec26/`, reviewed in its `REVIEW_20dec26.md`) and from
`gemini/matrix-cols-9-13-16dec26` (the Big Witt note, `working docs/current/big_witt_ene_bridge_16dec26/`), in
`scripts/gemini/`. Derivation §112; `test_687` recomputes four claims independently.*

| test | where | checks |
|---|---|---|
| `test_3050_kerr_doran_slice_E4` | gemini | §112.1: the Doran leaf as a unit-determinant shear, $\beta_{\max} = a/r_+$ (P1); $\mathbb M$ in the orthonormal coframe, $\det\mathbb M < 0$ (P2); Codazzi failure in $\mathbb R^{3,1}$ and for prolate Hartle–Thorne in $E^4$ (P3); the $O(a^2)$ York split and axial Cotton–York (P4–P5); the kernel pinched in $[\varphi^{-2}\sigma, \varphi^2\sigma]$ and the three-primitive short map (P6); Smarr's spin against the Doran leaf (P7); controls C1–C4 |
| `test_3051_lovelock_einstein_volume_odd_n` | gemini | §112.2: $J^{(n)}$'s off-shell first variation (P1); the round TT Hessian, $\zeta_{TT}^{(n)}(0)$ and the $S^5$ determinant (P2); the normal-variation square with its cubic Gauss defect (P3); the power-weighted flows (P4); the Lovelock–Skyrme bound (P5); controls C1–C3 |
| `test_3052_calabi_bgg_and_dtn_symbol` | gemini | §112.3: the curved Calabi–BGG complex on a triaxial convex leaf (P1); the odd-class parity and $\zeta_{\mathcal S(g_0)}(0) = 10$ (P2); the curved Dirichlet-to-Neumann symbols and the $(n - 3)$ heat coefficient (P3); cylinders by Riccati and Bessel (P4); controls C1–C3 |
| `test_3053_conformal_realizability_and_chiral_balance` | gemini | §112.4: the conformal reduction (P1); the six characteristics on both branches (P2); the critical scaling and prescribed Cotton (P3); chiral balance and the Chern–Simons coefficient (P4); controls C1–C3 |
| `test_3054_lorentzian_mirror_universe` | gemini | §112.5: the Ashtekar functional and $J^L$'s variation (P1); the expanding flow, the hyperbolic Hessian and the spinor identity (P2); $SU(2)$ rigidity (P3); the Lorentzian Thurston atlas and Sol in $\mathrm{AdS}_4(-1)$ (P4); controls C1–C3 |
| `test_3055_darboux_egorov_all_n` | gemini | §112.6: the Lagrange–Pythagorean tower (P1); the closed-Lamé syzygy, rank $n - 2$ (P2); $S_2(L)$ a companion only at $n = 3$ (P3); Darboux–Combescure, non-Egorov, Benenti (P4); the Dubrovin pencil (P5); controls C1–C3 |
| `test_3056_signed_kubota_and_simons_cones` | gemini | §112.7: the Newton–Schur identity (P1); the signed Kubota theorem and fold excess in every dimension (P2); the hyperboloid interpolation and waist ladder (P3); the thin-needle reversal (P4); the $(n - 2)$-convex barriers in $E^4$–$E^8$ (P5); controls C1–C3 |
| `test_3057_witten_spinors_and_grassmannian_skyrmions` | gemini | §112.8: the chiral boundary-mass identity and the Flamm parallel spinor (P1–P2); Codazzi curvature and the Brill–Witten mass (P3); the Grassmannian Skyrme–Gauss–Ricci identity (P4); the Bogomol'nyi bound and BPS spectrum (P5); controls C1–C3 |
| `test_3058_odd_spheres_eisenstein_mutual_info` | gemini | §112.9: odd-sphere multiplicities (P1); the $S^3$–$S^9$ table (P2); the Eisenstein duality (P3); Mellin and Ramanujan for $\zeta(3)$–$\zeta(9)$ (P4); the curved $d = 3$ cancellation (P5); controls C1–C3 |
| `test_3074_big_witt_ene_product_ks_bridge` | gemini | the Big Witt note: the ring's axioms and ghosts (P1); the eñe square and the two-sided Dirichlet energy (P2); the helicity sectors' ghosts $\sigma_3$, $2(\sigma_3 - \sigma_1)$, $2\sigma_3 - 8\sigma_1 + 6$ (P3); $\sigma_3(m)^2$'s Dirichlet series (P4); the tripod ratio $d^2/(d + 1)$ (P5); controls C1–C3 |

## Test 3093 — the Gemini app's blind check of the tripod route (A-01)

*From the Gemini app's outbox (card A-01, 21 December), in `scripts/gemini/`, with copies in the G2, M5 and S1 bundles,
whose Remarks 4.3, 3.1b and 5.1a cite it for the Thomson reason; its report and run log are in
`working docs/current/intake_gemini_app/A-01/`.*

| test | where | checks |
|---|---|---|
| `test_3093_d_star_blind_check` | gemini | §69.3's tripod route, written before test_688 was read: $Q_d^* = L - (d - 2)^2R_{\rm eff}$ symbolically for unequal arms (d = 2..7), with the exact KKT conditions; the drop-out at $(1, 1, 1, 1/10)$ and the threshold $(1, 1, 1, 1/3)$; $Q_2^* = L$, $Q_3^* = L - R_{\rm eff}$ on every arm vector, $Q_d^* < L - R_{\rm eff}$ for $d \ge 4$; a constrained simplex maximum on 120 random vectors; the wires $(d - 1)L$, the equal-arm ratios $d^2/4$ and $d^2/(d + 1)$, and both as global upper bounds; the single crossing at $d = 3$, at 9/4. Controls: the resistor formula as $Q_4^*$, the naive interior formula at a drop-out, unequal arms, the ladders off $d = 3$. 15 checks |

## Tests 3100–3102 — the downstream sweep to 21 December canon (G-35)

*From branch `gemini/downstream-sweep-21dec26` (merged 22 December, f074d0f); its handoff is
`working docs/current/downstream_dec26/G-35/HANDOFF.md`. 3100 is in `scripts/gemini/`; 3101 and 3102 are in the G2
and S6 bundles. All three pass under `python3 -I`.*

| test | where | checks |
|---|---|---|
| `test_3100_atlas_p16_integrity` | gemini | the matrix's catalogue P16 and the 13-column atlas: the S6 supplement is the working copy, or S6 1.1 as deposited, byte for byte (P1); the atlas's data is `graph_13col.json`, 481 cells, 462 filled, 19 blank (P2); no row reference past 37 and no split ledger rows (P3); no theorem numbers read as cells (P4); no false hubs (P5); the dark theme's five new field colours (P6); the fixes of 21 and 26 December present and none of the old wordings the ledger lists (P7); every cell of the atlas is §61's cell today, and P16's badges match (P8); controls: the validators catch injected row, cell and hub errors that the builder strips (C1–C3). 11 checks |
| `test_3101_g2_v2_checks` | G2 bundle | G2 version 1.2: $W_{n-2} = (n - 1)\kappa_{n-1}V_1$, with $GE/V_1 = \tfrac14, 1, \tfrac{3\pi}4, \tfrac{4\pi}3$ at $n = 3, 4, 5, 6$, so that $GE = V_1$ and $W_{n-2} = \tfrac12\int R\,dV$ hold together only at $n = 4$ (P1); the Bochner identity on the unit $S^3$ for Corollary 3.3(e) (P2); §5's Green function $G_n(0, 0) \to d_1d_2/(d_1 + d_2)$ and the conditional variance $2nG_n$ (P3); §2.2's area-law ratios on the round $S^3(a)$ (P4); the tips' Kirchhoff index $(d - 1)L$ against the full star's (P5); controls: other ambient dimensions, and the variance's limit (C1–C2). 7 checks |
| `test_3102_s6_v2_checks` | S6 bundle | S6 version 1.1: the probability measure in (5.2)'s Fisher identity, $9\delta_{ij}$ (P1); the Skyrme density exchange with its Jacobian $(\det L_h)^{-1}$ (P2); the two-level truncation's Choi eigenvalues (P3); the three $(d/2)^2$ ladders meeting $d^2/(d + 1)$ at $d = 3$ (P4); $W(F_4)$'s 1,152 elements and its Reynolds projector on rank-4 tensors (P5); controls: the Jacobian omitted, a backward advance, the raw volume measure, the hypercubic group (C1–C2). 7 checks |
| `test_3103_m2_rank_one_tangent_space` | M2 bundle | M2 Theorem 3.3(2) in full: the tangent space of rank $\le 1$ at a rank-one matrix is $PUP = 0$ (P1); the three ruled families have $D^2F_0 = \lambda NN^{\mathsf T}$ with $1/\lambda$ affine on slices (P2), $\tau|_{S^3}$ with exactly two nondegenerate critical points and round transverse spheres between (P3), $\alpha = \lambda(1 - h^2)$ (P6); the extension through the tangent rulings by Whitney's even functions, exact for family 1 (P4) and to $10^{-14}$ for families 2 and 3 (P5); the polarised Saint-Venant identity, all 21 components (P7); controls: a non-affine $u$ is missed, the one-sided formula blows up at $t_+$ (C1–C2). 9 checks |

## Tests 3071–3073 — the matrix's columns 9–13

*From branch `gemini/matrix-cols-9-13-16dec26` and Jay Thrussell's attachment of 16 December, in `scripts/gemini/`, reviewed in `working docs/current/matrix_cols_9_to_13_16dec26/REVIEW_16dec26.md`. All three exit 0 under `python3 -I` (17, 25 and 27 `[PASS]`, no `[FAIL]`). Their check names are the tags in the matrix's cells: `[T3071:P5]`, `[T3072:B1a]`, `[T3073:P3a]`; `test_685` checks the rest.*

| test | where | checks |
|---|---|---|
| `test_3071_matrix_cols_9_to_13_expansion` | gemini | columns 9–13's new cells: twistor cohomology on the first leaves, the $\mathbb{CP}^3$ Todd class (P1); the twistor support function and $SL(4,\mathbb C)$ placement (P2); the Flamm and Reissner–Nordström throats' meridional Ricci $-2\kappa/r_+$ (P3); the radial graph's linearised $W_2$ (P4); the RN throat's Reeb caustics and steady Euler flow (P5); the radial graph's Legendrian lift (P6); chiral Beltrami fields and Moffatt helicity $\pm4\pi^2$ on $SU(2)$ (P7); the Paneitz kernel as the kinematic-space $dS_2$ metric and the Pöschl–Teller well (P8); the oscillator mutual information and $\mathrm{Spin}(4)$ (P9); the elastic shell spectrum and Casimir pressure (P10); strong ellipticity $u < \sigma$, the half-collar $\theta$-term, RN neck softening (P11); six controls (C1–C6). 17 checks |
| `test_3072_matrix_cols_9_13_baseline` | gemini | the baseline (`baseline/new_matrix_scripts.py`, renumbered): the four mirrors, Penrose conjugation as the inversion $X \to X/|X|^2$ (WM1), the DeWitt position–normal exchange $-G_{\rm DW}(K,K)\,dV = 2\,\mathrm{tr}L_h\,d\nu$ (WM2), the Skyrme exchange $K \leftrightarrow L_h = K^{-1}$ (WM3), the Reeb flow as parallel advance (WM4); McCann's $W_2$ map and the $S^3$ KL divergence (M1); the qubit ceiling entropy and the Crofton–Kubota law (M2); fifteen cells across the five columns (B1a–B3e: the $\mathbb{CP}^3$ radial lift and Obata variance, Diósi–Penrose against $W_2$, the Flamm twistor fluid, the clock Fisher identity, Young–Laplace and Helfrich, Fubini–Study and Pöschl–Teller, the corrugated area excess, the Paneitz kernel as a point-vortex Green function, the code space, the $p$-neck, BPST, spherical Cauchy and the sharp log-Sobolev and Talagrand, the inversion as an anti-contactomorphism, Choi positivity, the biharmonic plate); controls C1–C4. 25 checks |
| `test_3073_twistors_soap_bubbles` | gemini | Batch 1 (Jay Thrussell's attachment `twistors_and_soap.py`, renumbered; a copy stays in `batch1/`): the soap film's Skyrme strain and DeWitt sign (P1a–b); the double bubble's Young–Laplace lock, $W_2$ ridge and $J$ (P2a–c); the exact twistor quarter turn, its Levi matrix $\det = -\tfrac14$, the Penrose operator, fibre averages (P3a–d); the corrugated CR density matrix with both helicities (P4a–c); EiBI as new massive gravity (P5); the general-$d$ Bohm potential and the sharp Heisenberg–CR at $9/4$ (P6a–b); the Hurwitz foam, its Hopf projection and row 163's one-line obstruction (P7a–c); the $E_4/E_2$ modular formulas and the spin-2 information (P8a–b); Flamm's Levi trace $= \kappa$, Kerr's shear and the extremal horizon in $E^4$ (P9a–c); controls C1–C4. 27 checks |

## Tests 3064, 3067 and 3070 — the KS side of the Kerr–Pappas programme

*From branch `gemini/kerr-pappas-hierarchy-14dec26` (merged 22 December), in `scripts/gemini/`, with copies in
`working docs/current/kerr_pappas_14dec26/` and its `ks_maths_addendum/`; reviewed in that folder's `REVIEW_22dec26.md`.
All three exit 0 under `python3 -I` (7, 7 and 7 `[PASS]`). In canon: Proposition 32.8 and Remark 32.9 (3064, with
`test_689`), Proposition 33.5 (3067, with `test_690`) and Remark 33.6 (3070). The pure-GR half (3065, 3066, 3068,
3069) is in the Pappas note's bundle above.*

| test | where | checks |
|---|---|---|
| `test_3064_pure_E4_S3_kerr_and_star_split` | gemini | Kerr's Doran slice over a round $S^3(a_c) \subset E^4$ base: the exact shortness identity $(\lambda_1 - 1)(\lambda_2 - 1) = b^4\kappa^2(1 - \kappa^2)/(1 + b^2) \ge 0$ and trace excess in $[0, b^2]$ (P1); the pure-gauge twist $w(r) \to a\sqrt{2M}r^{-5/2}$ and the monotone radial map (P2); the corrugation slope below $a/r_+ < 1$ for every sub-extremal spin, $1/\sqrt3$ at Smarr's spin (P3); a rotating star's split, the corrugation carrying the whole $Q$ and the drift $Q - Q_{\rm Kerr}$ (P4); controls: uniform scaling, no twist, prolate sign |
| `test_3067_ks_E4_S3_multipole_tensor_and_ceiling` | gemini | every mass multipole's free-fall leaf, $R^{(M_\ell)} = 6\ell(\ell - 1)M_\ell P_\ell/(2\ell - 1)r^{\ell + 3}$ for $\ell = 1, 2, 3, 4, 6$, with row 176's $\ell = 2$ determinant exactly (P1); the spin dipole pure gauge and $S_3$, $S_5$ non-gauge scalar-flat twist-shear, Einstein–Cotton exchange (P2); Condition 18.1's slope over Step 1's base and the minimum radius it gives (P3–P4, a lead: base-dependent); controls |
| `test_3070_ks_kerr_star_rivertz_ttwall_s3` | gemini | Kerr's equatorial $\mathbb M = (Ma^2/r^5)\,\mathrm{diag}(3, -3, 1)$ and the neutron star's split off the TT-characteristic wall on MA's Lorentzian branch (P1); the Rivertz tensors $W^{(16)}$ (total $Q^3$) and $W^{(17)}$ (zero for Kerr, reading $M Q^2\Delta M_2$) (P2); the round $S^3$ TT spectral chain with canon's normalisations (P3); the cosmological seam surface, rank 2, first at the poles at $(6\lvert Q\rvert R_0^2)^{1/5}$ (P4); controls |

## Test 3080 — placement, for P14

| test | where | checks |
|---|---|---|
| `test_3080_placement_adm_bms_ds5_markov` | gemini | §25a, §106, row 102: one leaf cannot see a rigid translation, and a restacking is an ADM lapse and shift (P1); BMS from placement; least slip as Hamilton's principle; $dS_5$ as the space of round leaves; Markov screening |

## Tests 3104–3117 — cards G-37 to G-39

*Each card has its write-up and Claude's review, with a check of its own, in `working docs/current/`:
`row163_two_seas_24dec26/`, `n1_ladder_smooth_law_25dec26/`, `row80_extremal_base_25dec26/`.*

| test | where | checks |
|---|---|---|
| `test_3104_row163_two_seas_slater` | gemini | row 163: the two seas' determinant identity and the exact reflections of the Hurwitz-unit overlap |
| `test_3105_row163_gauge_avg_mc` | gemini | row 163: reflection positivity in a dynamical average over Celmaster's triangle action |
| `test_3106_row163_projector_bridge_and_obstruction` | gemini | row 163: the projector bridge, the obstruction at finite spacing, and the distanced and domain-wall forms |
| `test_3110_polya_smooth_ladder_law` | gemini | N1: Pólya's $\Xi^*$ as a Bessel function and its exact counting function; the ladder's smooth law, with sphere and power-law controls |
| `test_3111_prime_ripple_discrete_transfer` | gemini | N1: the 140-rung ladders; why the continuum $J_0$ law fails as prime powers are added, and the discrete-transfer laws in its place |
| `test_3112_attacks_and_bridges` | gemini | N1: attacks on both, with $L(s, \chi_4)$ out of sample |
| `test_3115_extremal_doran_curved_base` | gemini | row 80, Remark 32.10: a smooth axisymmetric base in $E^4$ for extremal Kerr's infalling leaf |
| `test_3116_row80_bl_bridge_short_base` | gemini | row 80: the Boyer–Lindquist bridge's polar cap for every spin below extremal, and the logarithmic horn at $a = M$ |
| `test_3117_row80_attacks_and_bridges` | gemini | row 80: attacks on both |

## Tests 3118–3125 — the web-app side notes (12–21 December)

*Gemini web-app scripts from `rh/gemini_dec26/scripts/` (where they keep their `explore_` names), numbered here for
canon's §113; reviewed in `rh/gemini_dec26/REVIEW_27dec26.md`. All eight pass under `python3 -I` (57 checks).*

| test | where | checks |
|---|---|---|
| `test_3118_sn9_conformal_heat_flow_Uplus` | gemini | side note 9, §113.1: the conformal $\mathbb M_u$ and the zonal and $O(2)\times O(2)$ classes (P1); the commutator and $du\otimes du$ evolution on $S^3$ (P2); Hamilton's maximum principle for $\kappa \le 0$, reaction $\ge \tfrac12$ (P3); the $O(2)\times O(2)$ floor 32 (P4); the two-cap counterexample to monotonicity (P5); $\kappa > 0$ fails (C1) |
| `test_3119_sn14_quartics` | gemini | side note 14, §113.2: the biquadratic five-line proof (P1) and its degenerate strata (P2); zonal and ambient validation (P3); the 9-dimensional kernel (P4); the second-order obstruction on all four zonal strata (P5); 60 global starts (P6); non-zonal controls (C1) |
| `test_3120_sn13_sn11_plebanski_lovelock` | gemini | side notes 13 and 11, §113.3: $n = 4$ uniqueness and the null ray (P1); constant-curvature rigidity (P2); the $H^n$ family in every dimension (P3); the electric Weyl tensor and the Benenti dual (P4); the odd-sphere Lovelock expansion at $n = 3, 5, 7$ (P5); the flat-pencil defect (P6); the rank-one identity and the multiplicity strata (P7); $S^5$ rigidity with controls (P8) |
| `test_3121_easy_wins_batch2_hierarchy_and_wick` | gemini | the second batch, §113.3 and §113.8: lens spaces $S^5/\mathbb Z_p$ (P1–P3, not carried into canon); the Gelfand–Dikii Codazzi hierarchy (P4) and its $\sigma_2^2$ obstruction (P5); Abel–Plana's $31/240a$ (P6); $t = 0$ and the plough (P7); $T_{\rm Wick} = \tfrac i4S$ (P8); the Chern–Simons difference $\beta(3 - \beta^2)/2$ (P9); controls (C1) |
| `test_3122_sn15_kconvex_thresholds` | gemini | side note 15, §113.4: the cone-and-cap $W_2$ and M7's barrier (P1); Lawson's surfaces (P2); two cones in $E^4$ (P3); star-shaped refutations in $E^5$, $E^6$ (P4) and with $R > 0$ in $E^6$, $E^7$ (P5); the Simons cone in $E^8$ (P6); sub-threshold controls (C1) |
| `test_3123_row78_almost_rigidity` | gemini | row 78, §113.5: the three-dimensional curvature identities (P1); almost-Schur and the volume floor (P2); the $L^{3/2}$ scaling (P3); the Berger family's $J$ (P4); the constant $\tfrac1{64}$ (P5); the Berger collapse (C1) |
| `test_3124_sn10_dtn_network_rates` | gemini | side note 10, §113.6: the closed forms (P1); $O(h^2)$ convergence on $B^2$ (P2) and $B^3$ (P3); the Hilbert simplex and the variational principle (P4); the hub-and-clique law (P5); the $d \ge 4$ crossover (P6); controls (C1) |
| `test_3125_kubota_tensor_price` | gemini | the first batch's item 4, §113.8: the shared-bit price as $W_2/4\pi$ (P1, Proposition 34f.8 again); $W_2$'s submodularity under convex hulls (P2); kernel bridges (P3, P4); the odd-sphere determinant matrix (P5, not carried); controls (C1) |

## Retired — read `RETRACTIONS_sep26.md` first

`scripts/pre sep 2026 scripts_superseded/retired/`: `test_18_J_sensitivity.py`, `test_19_KOA_leaf_embedding.py`, `test_20_predictions_vs_KOA.py` — the J-factor void-embedding claim (RETRACTIONS F1): det-M (Gauss) criterion only, on surfaces of revolution where Codazzi is automatic; structurally blind to the real obstruction.
