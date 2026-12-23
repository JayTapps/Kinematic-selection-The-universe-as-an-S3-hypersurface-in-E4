# The `rh/` folder, checked: what holds, what stands out, what to fix (23 December 2026)

Claude (Opus 5.6). Not canon. This covers `rh/gemini_dec26` (the 21 December manuscript
`RH_Archimedean_Geometry_S3_E4_2026-12-21.md` and its side notes), `rh/gemini_nov26` (test_641–650 and the
monograph), `rh/fable_nov26` (x01–x26) and `rh/claude_dec26`. There are two checks:

- every script in the folder, rerun under `python3 -I`;
- `scripts/c02_rh_folder_check.py`, my own recomputation of the December claims by independent routes, with three
  controls (15 gates, all PASS, 39 s; log beside it).

Every fix below comes with the proof or the check that shows it.

## 1. The rerun: everything that is there passes

| Folder | Scripts | PASS lines | FAIL lines |
| --- | --- | --- | --- |
| `gemini_dec26/scripts` | 9 | 58 | 0 |
| `gemini_nov26/scripts` (test_641–650) | 10 | 41 | 0 |
| `claude_dec26/scripts` (c01) | 1 | 16 | 0 |
| `fable_nov26/scripts` (x01–x26) | 31 | 319 | 15 |
| **All** | **51** | **434** | **15** |

Every script exits 0, and the whole rerun takes 1149 s on two cores. The 15 FAIL lines are 8 failing checks and 7
"SOME FAIL" summary lines, in seven of Fable's November exploration scripts (x12, x16, x17, x17b, x17c, x21, x21b). Each
matches its archived log exactly, so nothing has regressed. x16 says that its failing gate was left on purpose and posed
again as II-6b; x17 and x21 were posed again in x17b, x17c and x21b.

The December side notes' own counts agree with the rerun, script by script. There is one exception: the comparison
script gives 7 checks, but `explore_rh_programmes_comparison_2026-12-21.md` says "8/8" (the companion note says
"7/7").

## 2. What stands out, and where it sits

**Theorem E.2 and the Davenport–Heilbronn control: the strongest new result in the folder.** Take a measure with two
conjugate atoms x₊, x₋, which is what one zero off the line gives. Its Hankel determinant splits exactly into a
0-site, a 1-site and a 2-site Heine sector. The 2-site sector is (w/2)²(x₊ − x₋)² times a positive Hankel
determinant, and (x₊ − x₋)² < 0. That is the whole mechanism. c02 P10 checks it exactly, on a random 9-atom measure
at n = 4, against the direct determinant. The ingredient is Heine–Andreief (classical). The explicit three-sector
split, its threshold law, and the test on a real off-line zero are the folder's own: the threshold falls at rungs 148
and 149 for the zero at 0.8085171825 + 85.69934849i (the script passes). It is clean, exact and checkable. Normally
an off-line zero hides in the moment data; here it shows up as one sector with the wrong sign.

**Theorem A(1): Pólya's kernel is the one positive direction.** This is canon row 171 (§69.4, `test_664`), and it is
unconditional. c02 P5 recomputes it: A(Φ) = ξ(1) = 1/2, Φ's transform is ξ(1/2 + iz), and it vanishes at γ₁ to
1e-28. A(2) is row 171 together with RH (Alpöge). A(3), the counterfactual with the gravity wall, is the KS part:
replace the conformal levels n by the bare spectrum √(n² − 1) and the prime form's signature goes from n₊ = 1 to
n₊ = 6 (x22; 5 on even profiles alone, x26). The bare spectrum is the one that fixes σ and G (row 165), and it is the one
that breaks the signature. The conformal levels keep it. Derivation §54.5 already has the two jobs apart: "The slope's
spectrum gives gravity; the conformal level's gives exact ξ." *(Corrected 23 December: this paragraph first said the two
were the same wall.)*

**The odd-sphere determinant tower (Prop. 2.2).** ln det_ζ B on S^(2m+1) is a ℚ-combination of ζ(2j+1)/π^(2j) with
a nonzero top coefficient, unconditionally. c02 P1 checks m = 1, 2, 3. This is the turn and the kernel route
together, and it is exact.

**Smaller exact identities, all confirmed:**

- the Abel–Plana split 1/240 + 1/8 = 31/240 (P2);
- the Lévy–Khintchine form of πu/sinh(πu) from the pairs measure (P4);
- the leaf's Frobenius lift W_p ≡ f^p mod p, which fails for composite n (P3);
- the trace law, with a₀ = 2/(ln ξ)''(1/2) = 43.2807 (P11).

## 3. Fixes

1. **Prop. 2.2's leading coefficient is off by a factor of 2.** It should read (−1)^(m−1)ζ(2m+1)/(2π)^(2m), not
   …/(2^(2m−1)π^(2m)). The proof line itself gives c_{m,m}(2m)!/(2(2π)^(2m)) = 1/(2π)^(2m). Appendix A.1's
   H⁽³⁾ = −ζ(3)/8π², H⁽⁵⁾ and H⁽⁷⁾ agree with the corrected form and contradict the printed one. Checked by P1 and
   control C2.
2. **The definition of ψ̃ above Theorem A carries a stray factor 2.** Canon §69.4 has
   ψ̃ = e^(u/2)Σexp(−πn²e^(2u)). With the manuscript's 2e^(u/2)Σ…, Φ doubles and A(Φ) = 1, which breaks
   P(Φ, f) ≡ A(f). Checked by control C3.
3. **Theorem F(3) does not encode RH or ζ.**
   - The convex O(2)×O(2) leaf exists for every decreasing response F with F(0) = 1 and F(∞) = 0. P6 builds it from
     1/(1 + k²) and from e^(−k²): A′² + B′² = 1, A″ < 0, B″ < 0.
   - J = 2π² is automatic: it is the total Gauss–Kronecker curvature of any closed convex hypersurface, because the
     Gauss map has degree 1.
   - F_ζ decreases without RH. Each quartet of zeros 1/2 ± δ ± iγ with γ > 1 adds a positive term to
     ξ′/ξ(1/2 + k) for every k > 0 (P6). Control C1 shows this uses the zeros' height: a quartet at γ = 0.3 would
     break it.
   - So F(3) is true but carries no arithmetic. It should be stated as "F_ζ, like every such response, gives a convex
     leaf", or dropped from the RH reading.
4. **Theorem F(2)'s "4-simplex in E⁴" is not KS's E⁴.** Any five points of any Euclidean space span at most an affine
   R⁴ (P7). The screw line itself needs Hilbert space: 45 of its points span 44 dimensions. The content is the von
   Neumann–Schoenberg screw line, with Suzuki's theorem (J. LMS 2023, Thm 1.2) that ζ's screw function is a screw
   function iff RH. Cite it as that.
5. **Theorem D(2)'s "Haar U(N)" label is too narrow.** Heine's identity holds for any positive measure on the circle;
   P8 checks it on a random 7-atom measure. It is Haar U(N) only for the uniform measure.
6. **§6.5's "BSD capacitor pole" r/(2λ) is the order of vanishing at the centre**, which is the definition of the
   analytic rank (P12). State it as that.
7. **Theorem 8.2 (the S⁴×S⁴ "shtuka") is the genus-0 case.** Gram −(p−1)², Lefschetz number p + 1, and Weil's bound
   with g = 0: there is nothing to bound (P9). S⁴ and S³ have no middle cohomology to carry zeros, which matches
   §7.3's own conclusion that the finite-prime half lies outside KS. It is a correct control, not a shtuka for ζ.
8. **Credits.**
   - Theorem 2.5 is the standard Adams/λ-ring structure on a group ring (Borger).
   - Theorem 3.1(3) is Biane–Pitman–Yor.
   - The "250 zeros from 41 primes" is the Weil-form Rayleigh–Ritz method of Connes–Consani–Moscovici
     (arXiv:2511.22755). Andrews–Connes–La Gatta (arXiv:2611.13129) take it to the first 1000 zeros, each to more
     than 500 decimal places, and all 2469 zeros up to height 3000, from the 53 primes below 250. Cite both and set
     the folder's run beside them.
9. **Citations.**
   - arXiv:2611.13129 is Andrews–Connes–La Gatta, not "Connes" alone (comparison note, §1 and table row 1).
   - Diaconu must be cited as hexagon:2612.03769 everywhere. arXiv:2612.03769 is an unrelated cs.CL paper on top-p
     sampling, and two side notes drop the prefix.
   - Zhu, arXiv:2608.24827: the title is "Weil positivity in compact windows: a finite reduction, certified two-sided
     bounds, and a Landau–Widom decay law".
   - Kim et al., arXiv:2607.24830: give the full title, "A Numerical Realization of Suzuki's Weil-Quadratic-Form
     Operator: The Archimedean Spectral Law, its Universality, and an Operator Form of Weil's Positivity Criterion".
10. **Prop. 2.2's "unconditional algebraic independence" step comes from OpenAI's paper on odd zeta values.** That
    paper is dated 11 December and was posted 12 December with Lean artifacts. Name it as the source of that step.
    The independent Lean checks reported so far cover OpenAI's ERH set (all checks pass) and abc; I found none yet
    for the odd-zeta paper.
11. **Counts.** Appendix V says 151/151. The scripts in the repository give 58 for the December extensions. Thirteen
    cited scripts are not in the repository:
    - `explore_4d_stack_shtuka_verify.py`
    - `explore_abc_paper4_vs_ks_verify.py`
    - `explore_batch3_verify.py`
    - `explore_conformal_heat_flow_Uplus_verify.py`
    - `explore_easy_wins_batch2_verify.py`
    - `explore_row78_almost_rigidity_verify.py`
    - `explore_sn14_quartics_verify.py`
    - `explore_sn15_tropical_kconvex_thresholds_verify.py`
    - `test_3042_leaf_frobenius_lift.py`
    - `test_3050_leaf_frobenius_lift.py`
    - `test_3051_kubota_tensor_price_and_kernels.py`
    - `test_3052_leaf_delta_p_and_dwork.py`
    - `test_3053_clifford_torus_exact_identities.py`

    Until they are added, the count should be the number actually run.

## 4. What canon could take

- **Theorem E.2**, the three-sector Heine split and its Davenport–Heilbronn threshold: a new derived row, with a
  numbered test built from the DH script, the Toda threshold script and c02 P10.
- **Prop. 2.2's tower**, with the corrected coefficient: beside row 164 / §112.9's odd-sphere towers.
- **Theorem A(3)**, the gravity-wall counterfactual (n₊ = 6): a remark in §69.4 under row 171.
- **Row 53 is done** *(corrected 23 December, Jay; this first said it keeps its status)*. W is the Alexandrov–Fenchel
  deficit of the stack's own form P with Φ as the round leaf (row 171), and RH makes it non-negative. The changes canon
  needs are noted separately and are not applied yet.
- **Not for canon:** F(2), F(3), D(2)'s Haar label, 8.2 read as a shtuka for ζ, and the BSD pole, for the reasons in
  §3.
