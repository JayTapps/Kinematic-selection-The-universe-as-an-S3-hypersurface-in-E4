# Review of the web-app side notes (12–21 December), 27 December 2026

Claude (Opus 5.5), on Jay's request: "review those then, some are actually quite good I think and useful for us
generally, even the ones that don't extend papers."

Scope: the side notes and batches in this folder that are not N1's core (N1, the RH paper, carries the manuscript's main
line). Every script was run under `python3 -I` from its own clean folder. The headline claims were checked against canon
and, where marked, recomputed independently.

## Into canon (derivation §113, with tests)

| item | verdict | canon | tests | independent check |
|---|---|---|---|---|
| Side note 9: the conformal heat flow on $\mathcal U_+$ | holds. Hamilton's maximum principle for $\kappa \le 0$ (reaction $\ge \tfrac12$, checked by hand to be the two equal forms with minimum $\tfrac12$), so $[\gamma]\cap\mathcal U_+$ is contractible; $\kappa > 0$ fails. $J$ is not monotone along the flow (two caps). | §113.1, rows 186, 187 | `test_3118` | `test_732`: 60 flows from the boundary stay in $\mathcal U_+$, the rate at least 7.9; the backward flow leaves |
| Side note 14: quartics | holds. The biquadratic theorem is proved; the 9-dimensional kernel and second-order isolation hold; searches find only zonal quartics. | §113.2, row 192 | `test_3119` | `test_733`, with its own Codazzi operator: rank 26 at all four zonal types, 16 searches all zonal |
| Side notes 13 and 11: $S_\alpha^{(n)}$, the $H^n$ family, the electric Weyl tensor; the odd-sphere Lovelock $K_2^{(n)}$ | holds. The rank-one identity $K_2^{(n)}(\psi I + \alpha vv^{\mathsf T}) = -\psi L + \tfrac12\psi^2I$ checked by hand in every $n$. | §113.3, rows 151, 191, 192 | `test_3120` | by hand (the rank-one identity) |
| Side note 12 (second batch, item 2): the Gelfand–Dikii Codazzi hierarchy | holds | §113.3 | `test_3121` P4, P5 | — |
| Side note 15: the floors above four dimensions, Lawson's surfaces | holds. The barrier slope comes out 1.0885 against M7's numerical 1.0887. | §113.4, row 197 | `test_3122` | Lawson's bound arithmetic by hand |
| Row 78: almost-rigidity | the identities hold (De Lellis–Topping's constants; $J(S^3/\Gamma) = 2\pi^2/\lvert\Gamma\rvert$; the constant $\tfrac1{64}$, checked against MB's $Q$ and $\lVert DF_\gamma h\rVert^2$ and on the Berger family to second order). The Einstein-gap flow is a route whose scaling is checked; the analysis is not done. Row 78 stays open. | §113.5, row 78 | `test_3123` | the Berger expansion by hand |
| Side note 10: the Dirichlet-to-Neumann network rates | holds. The closed form checked by hand (the multiplicity cancels against $\nu_\ell$). It agrees with canon's 21 December result (row 195: the tensor ladder is $d^2/4$) and gives a second route. | §113.6, rows 130, 184, 195 | `test_3124` | by hand (the closed form) |
| First batch, item 1: the Möbius-bubble entropy ceiling | holds, with one correction. One nat exactly on $S^3$ and on no other sphere. **Correction:** at the critical power $p = n/2$ the entropy grows as $\tfrac n2L - \ln L$ ($L = \ln\frac1{1 - b}$), not $L - \ln L$: the mass spreads evenly in $\ln\chi$ between $1 - b$ and 1. The quadrature matches $\tfrac n2$ to 3%. | §113.7 | `test_734` P1–P3 | `test_734` (no script came with this item) |
| First batch, item 3: higher-spin fields on odd spheres | holds, and goes further: on $S^5$ and on $S^3$, $\zeta_{TT_s}(0)$ is the number of rank-$(s - 1)$ conformal Killing tensors (the $so(7)$ irrep $(s - 1, s - 1, 0)$, the $so(5)$ irrep $(s - 1, s - 1)$) for every $s$. Canon's count of ten is the spin-2 case. | §113.7, row 191 | `test_734` P4–P6 | `test_734` (Weyl's formula, then the count) |
| Second batch, item 4: the quarter turn's generator; Chern–Simons at $\beta$ | holds. $\beta(3 - \beta^2)/2$ checked by hand from $\mathrm{CS}(c) \propto c^3/3 - c^2$, which is critical at the flat points 0 and 2. | §113.8 | `test_3121` P8, P9 | by hand |
| First batch, item 4: the shared-bit price | already canon (Proposition 34f.8, `test_683`). The submodularity of $W_2$ under convex hulls is new and follows from the maximum. | §113.8 | `test_3125` P2 | — |
| Second batch, item 3: Abel–Plana and $t = 0$ | already canon (§34j; N1 Proposition 5.3) | §113.8 (pointer) | `test_3121` P6, P7 | — |

## Not carried into canon, and why

- **Lens-space determinants** (first batch item 2; second batch item 1: $L(p, q)$, $S^5/\mathbb Z_p$, Ikeda's pairs). The
  scripts pass. Lens spaces are not leaves (M1: no lens space embeds in $E^4$), and the transcendence statements rest on an
  outside theorem ("OpenAI paper (7)") that is not checked here. They stay here as spectral number theory.
- **The odd-sphere determinant tower's algebraic independence** (manuscript Proposition 2.2, `test_3125` P5). This also
  rests on that outside theorem; the rational matrix itself is checked.
- **The Clifford-torus CM bridge.** Its identities agree with canon (Proposition 44.1's inversion as the functional
  equation, §40a.8, `test_3071` P7's helicities). It is a dictionary between canon objects rather than new results, and
  stays here.
- **The Frobenius lift and Borger's $\delta_p$.** These are standard $\lambda$-ring facts about the torus's character ring. N1
  §9.1 already has the winding, $W_mW_n = W_{mn}$.
- **The twisted CM ladders and Toda thresholds** (third batch item 1). They belong to the RH side, which N1 §10 covers.
- **Bose–Fermi Lévy–Khintchine** (third batch item 3). §54.10 has the lift's Lévy measure; the unification is a reading of it.
- **The 4D stack shtuka, the Bost–Connes walled sieve and the Klein bottle's $2G/\pi$** (third batch item 4). These are
  analogies; the computed ratio passes.
- **The ADE transcendence blueprint** (third batch item 2). It is a plan that rests on outside work.
- **The abc comparison.** It maps what OpenAI's proof has and KS lacks, and has no result to carry.

## For the papers' next versions (downstream log)

M1 (open problem 1: the conformal class's convex branch is contractible, and the heat flow is not monotone in $J$),
M2 (quartics; the $H^n$ family), M4 (the odd-sphere Lovelock expansion; the higher-spin counts), M5 (the closed form and
the second route), M7 (open problem 1 is four-dimensional; Lawson's surfaces), MB (open problem 3, the conformal class).
