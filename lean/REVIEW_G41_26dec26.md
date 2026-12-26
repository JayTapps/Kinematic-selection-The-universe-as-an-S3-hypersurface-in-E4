# Review of G-41 (Claude, 26 December 2026): MB's statement layer

**Verdict.** The definitions and the fourteen challenge statements are faithful to MB v5.2. Claude audited every one
against MB's text and checked the definitions by hand against the standard formulas. Thirteen challenges, 28 theorems,
are proved in `KS/MB.lean`, with axioms exactly `{propext, Classical.choice, Quot.sound}`. The fourteenth (Theorem 6.4's
limits) is a draft with a proof plan. CI's kernel replay was blocked by the workflow, not by the proofs. Claude fixed
the workflow on this branch, and main gets the same fix once this run is green.

## The definitions (`KS/Defs/MB.lean`)

- **Milnor's frame.** $[e_i, e_j] = \varepsilon_{ijk}\lambda_ke_k$ in an orthonormal frame. Koszul's connection
  $\Gamma_{ijk} = \tfrac12(c_{ijk} - c_{jki} + c_{kij})$. $R(X, Y) = [\nabla_X, \nabla_Y] - \nabla_{[X,Y]}$, expanded
  correctly for constant coefficients. $\mathrm{Ric}$, and $\mathbb M = \tfrac12R\,I - \mathrm{Ric}$. The covariant
  derivative and Codazzi tensor of a constant symmetric tensor. All correct. The sanity values $\mathbb M = \tfrac14I$ at
  $(1, 1, 1)$ and $I$ at $(2, 2, 2)$ match `test_346` and MB.
- **SU(2).** $\lambda_i = 2\sqrt{A_i/(A_jA_k)}$ for $A\theta_1^2 + B\theta_2^2 + C\theta_3^2$ in the unit coframe (the
  unit sphere at $A = B = C = 1$). $J = 2\pi^2\sqrt{ABC}\sqrt{\det\mathbb M}$, $\sqrt{\det\mathbb M}$ times the volume.
  The normalized quermassintegrals $w_1 = \mathrm{tr}\tilde K$, $w_2 = \mathrm{tr}\,\mathbb M$ and $w_3 = \det\tilde K$, each
  times $\sqrt{ABC}$. Correct.
- **Myers's cubic.** $\mathcal J(K) = \tfrac13(3p_1p_2 - 2p_3 - p_1^3) = -2\det K$. So
  $Q(-\mathbb M, \tilde K) = -2\sqrt{\det\mathbb M} + 6\sqrt{\det\mathbb M} = 4\sqrt{\det\mathbb M}$, MB's Proposition 5.18.
- **The radial graphs.** $k_{\rm mer} = (r^2 + 2r'^2 - rr'')/A^3$, $k_{\rm sph}$'s smooth form,
  $N(\varepsilon, z)$, and $z^*$ from the quadratic formula (checked). The Berger family and $J(r)$ as in MB.

## The statements

| challenge | checked against MB | note |
|---|---|---|
| Prop 5.15 | entrywise for the diagonal; the double eigenvalue carries over under orthogonal conjugation, since adj(QAQᵀ) = Q adj(A) Qᵀ | faithful |
| Prop 5.18 | $\det(-g^{-1}G)\det g = \det(-G)$; $\mathcal J = -2\det K$; $Q = 4\sqrt{\det\mathbb M}$ on $\det\mathbb M > 0$ | faithful |
| Cor 5.20a | $(\mathrm{tr}\,\mathbb M)^2 - 3\sigma_2 = \tfrac32\lVert\mathbb M^{\rm tf}\rVert^2$; zero iff round, on $\mathcal U$ | faithful (ledger row 149) |
| Thm 3.2, Cor 3.3(2) | $K \ge I/R$ gives $\det\mathbb M = (\det K)^2 \ge R^{-6}$; Jung's $\sqrt{2/5}$ in $\mathbb R^4$ gives $125/8d^6$ | faithful: the pointwise core |
| Prop 8.1 | $H(0) = p_1$, $H'(0) = -p_2$, $H''(0) = 2p_3$; Newton's identities | faithful |
| the homogeneous table | by hand from Milnor: $\tfrac14I$ and $\tfrac1{64}$; SL̃2 diag(¼, ¼, −7/4), −7/64; Nil diag(−¾, ¼, ¼), −3/64; Ẽ(2) and E(1,1), with Sol's window $-3l_1 < l_2 < -l_1/3$ | faithful |
| Cor 4.6 | the unimodular step of MB's proof (rank $\mathbb M \le 1$ forces $\mathbb M = 0$) | it states one pair of diagonal entries; the others follow by permuting λ. Say so in the docstring, or state all three |
| Ex 4.9 (Sol) | Ric = diag(0, 0, −2), $\mathbb M$ = diag(−1, −1, 1), det 1, $\lVert\mathrm{Cod}\,\tilde K\rVert^2 = 16$ | faithful (`test_179`) |
| Ex 4.11 (Berger) | $\mathbb M$ = diag(r²/4, r²/4, 1 − 3r²/4), det r⁴(4 − 3r²)/64 | the Codazzi values are for adj 𝕄, a constant multiple of $\tilde K$'s on a left-invariant metric, so the zero set is the same; say so |
| Bianchi IX | the bridge to Milnor's constants; $\mathbb M > 0$ on diag(1+e, 1, 1−e) iff $\lvert e\rvert < (\sqrt2 - 1)/2$ | faithful (`test_351`) |
| Ex 5.4 | $16\pi^2r$ is the volume ($\lambda_1\lambda_2\lambda_3 = 1/r$), giving $2\pi^2r^3\sqrt{4 - 3r^2}$; maximum only at $r = 1$ | faithful |
| Ex 6.2 | $N(\varepsilon, 0) = (1 - \varepsilon)(1 - 5\varepsilon)$, $N(\varepsilon, 1) = (1 + \varepsilon)(1 + 5\varepsilon)$, $N = \tfrac{12}{25}z(6 - z)$ at $\varepsilon = \tfrac15$, indefinite iff $\varepsilon > \tfrac15$ | faithful |
| Thm 5.20 | no indefinite branch; $J \le 2\pi^2$, equality only round | faithful (ledger row 149) |
| Prop 5.21 | $CS_{\rm Pont} = -4 + 2XYZ/ABC \in (-4, -2]$, $-2$ only round | word for word |
| Thm 6.4 (draft) | $a_1$, $a_3 = \tfrac32$; $x_0 \sim (5/\sqrt{18})\delta^{1/2}$; $(125/9\sqrt2)\delta^{3/2}$; $(500/9\sqrt2\pi)\delta^{3/2}$ | faithful; stays a sketch for the prover |

There are no vacuous hypotheses. Every division is guarded, and every challenge carries a vacuity example. The one
error found while drafting (48 against 96 in $(J^2)'$) was in G-41's own draft, not in MB.

## CI

The replay step ran `leanchecker KS Audit` in one process. leanchecker reads a module name as a prefix and replays
every module under it at once, so once `KS` held proofs, that step was killed (exit 139). Claude's fix on this branch
replays each built module under `KS` on its own, then `Audit`. Every submodule replays in about 7 seconds, and the root
`KS` is no longer passed, since it only imports. Run 51940195132 passed the replay of every `KS` module, `Audit` and
every mutant.

The same run stopped at one challenge, on a check example rather than a statement: in `MBProp518`'s vacuity example,
`simp` already closes $0 < \det\mathrm{diag}(2, 3, 5)$, so the `norm_num` after it had no goal. Claude replaced the two
lines with `norm_num [Matrix.det_diagonal, Fin.prod_univ_three]`, which closes it either way. The other thirteen
challenges built.

The run after that fix (51942709122) passed the challenges, the axiom audit and the static check, and its first six
comparator entries, then hit the job's 20-minute limit. MB's thirteen proved challenges are the first active comparator
entries (MA's are still drafts), at about 35 seconds each, so the limit is now 40 minutes. **Run 51945129811 is green:**
the build, the kernel replay of every `KS` module, `Audit` and every mutant, the fourteen challenges, the axiom audit,
the static check, all thirteen comparator entries (exit 0), and the mutants. Claude signed the fourteen rows in
`AUDIT.md` (the definitions and the thirteen proved challenges). The definitions of `KS/Defs/MBFoldBirth.lean` and
Theorem 6.4 stay pending until the proof is written.

For the next Lean change, not worth a CI run on its own: Corollary 4.6's docstring should say the other pairs follow by
permuting λ, and Example 4.11's that the Codazzi values are adj 𝕄's.
