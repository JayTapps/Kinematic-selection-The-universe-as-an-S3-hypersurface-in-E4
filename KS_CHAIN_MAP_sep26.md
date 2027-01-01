# KS chain map

The chains of results, each node with what it uses, what checks it and what it does not claim. Statuses are the
ledger's (`STATUS_LEDGER.md`); bracketed numbers are its rows. The chains are modular: each detaches as a standalone
note and reattaches without rewriting.

**Legend:** ✅ forced or derived · 🔵 hosted · ⛔ forbidden · ⬜ open · 💡 lead

**Labels:** **[E4]** a statement in $E^4$ · **[OS]** read through the reconstruction, on the Minkowski side · **[M]**
mathematics. $E^4$ is space, with no time in it; OS is the only bridge, and the way back is OS run in reverse.

**Glyphs:** $\lambda_\ell = \ell(\ell+2)$ is the $S^3$ spectrum, with $n = \ell + 1$. In this map $\Lambda$ is the
cutoff (the causal ceiling). $\Delta^2$ is the operator; a spectrum is written $\Delta^2_\zeta$.

---

## 0. The spine

```mermaid
graph TD
  A["<b>P</b> the leaf: matter's proper-time level sets,<br/>a hypersurface of flat E⁴; OS the only bridge"]
  B["<b>Theorem 3.1</b> the advance: along the normal,<br/>monotone, small to large (forced)"]
  A --> B
  A --> C["<b>Gauss in codimension one</b><br/>determines K algebraically"]
  A --> D["<b>quermassintegral ladder</b><br/>four rungs"]
  B --> E["<b>advance = outer parallel body</b><br/>h → h + δ"]
  B --> F["<b>OS axis</b><br/>the advance becomes time"]
  C --> G["<b>CHAIN 3</b> the criterion"]
  D --> H["<b>CHAIN 1</b> Steiner → gravity"]
  E --> H
  E --> I["<b>CHAIN 2</b> the gate"]
  F --> J["<b>CHAIN 5</b> the measure"]
  F --> K["<b>CHAIN 6</b> reconstruction"]
  G --> L["<b>CHAIN 4</b> the atlas"]
  J --> M["<b>CHAIN 7</b> corrugations"]
  H --> N["<b>CHAIN 1b</b> thermodynamics"]
  J --> O["<b>CHAIN 8</b> the primordial block"]
  K --> O
  M --> O
  K --> P["<b>CHAIN 9</b> rotation and Kerr"]
  K --> Q["<b>CHAIN 10</b> black holes and collapse"]
  J --> Q
  K --> R["<b>CHAIN 11</b> fields"]
  J --> S["<b>CHAIN 12</b> quantum and information"]
  K --> T["<b>CHAIN 13</b> number theory"]
  S --> T
```

**One root, and the advance it forces** [1, 2]. There is one leaf, and the stack is its history (Remark 2.6c). The
advance has seven routes, on four independent grounds (the reconstruction's forward semigroup, parallel hypersurfaces, nucleation, the soap bubble,
monotone Hadwiger, Alexandrov–Fenchel consistency, the observed expansion). The flat ambient is forced: only in $E^4$
is the advance a similarity, with curvature times radius $= 1$, $W_3$ constant and the first law's temperature geometric
(`test_633`) [143]. Everything below follows from the root, the advance and the field content the base hosts: the
cutoff is the causal ceiling, and the tension is forced, $\sigma = 9/4$ and $G\Lambda^2 = 6\pi$ (Theorem 34j.3;
`test_245`, `test_258`) [113].

---

## CHAIN 1 — Steiner → quermassintegrals → gravity's four terms ✅

**Stands entirely without KS** [110].

```mermaid
graph LR
  A["advance = outer<br/>parallel body<br/>h → h + δ"] --> B["Steiner formula<br/>Vol(K + δB)"]
  B --> C["quermassintegral<br/>ladder, 4 rungs"]
  C --> D["Lovelock series<br/>split by parity"]
  D --> E["k=0 cosmological"]
  D --> F["k=1 = GHY<br/>odd, boundary"]
  D --> G["k=2 = Einstein–Hilbert<br/>even, intrinsic"]
  D --> H["k=3 = Gauss–Bonnet<br/>boundary = 2π²χ"]
  C --> I["chain rule<br/>d/da(rung_k) = (k+1) rung_(k+1)"]
  C --> J["w_k = −1 + k/3<br/>rungs cannot mix"]
  D --> K["parity = integer / half-integer<br/>heat expansion"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **parallel body** | support functions; $h_{K+\delta B} = h_K + \delta$ (Schneider) | convexity is preserved and improves, $\nabla^2h + hg \to +\delta g$ (`test_222` P1–P2) | — |
| **Steiner** | Steiner formula, mixed volumes | $\partial_\delta^k\mathrm{Vol}\vert_0 = (k-1)!\,\text{rung}_{k-1}$, all four (`test_222` P3, `test_226` P4); the collar's four-volume holds every rung (`test_631` P3) [39] | — |
| **ladder** | elementary symmetric functions $\sigma_k(K)$ | $\int\sigma_k\,dV = \binom{3}{k}2\pi^2a^{3-k}$ | — |
| **Lovelock split** | Lovelock 1971; Gauss–Bonnet–Chern | Gauss–Bonnet density $= 24\sigma_4$, tensor $= -12T_4$ (`test_206`); $T_{2m}$ the $m$-th Lovelock tensor, intrinsic (`test_212`, $n = 5$) | — |
| **why four rungs** | Lovelock terminates at Gauss–Bonnet in 4D; no log anomaly in odd boundary dimension (Fefferman–Graham) | two independent reasons | — |
| **flat ambient forced** | space-form Steiner chain; Laugwitz | only in $E^4$ is the advance a similarity, $W_3$ constant and temperature geometric (`test_633`); one matrix moves the four rungs of any leaf, a shear in $E^4$, so the arrow and the flat ambient have one cause (Proposition 94.4, `test_715`) [143] | — |
| **$k = 1$ is GHY** | flat ambient, $R_4 \equiv 0$ | normalisation exact, $(1/8\pi G)6\pi^2a^2 = 3\pi a^2/4G$ (`test_191`) | its role is GHY's: Dirichlet well-posedness (§34b.1) |
| **equation of state** | $\rho = E/V$, $p = -dE/dV$ | $w_k = -1 + k/3$ (`test_180`; §34c); $k = 2$ is also the closed-universe curvature term (`test_254` P1–P2) | rungs cannot mix, so $w = -1$ survives renormalization; a scalar is not on the ladder (§34d) [4, 5] |
| **corrugation response** | Jacobi–Anger | $\int R\,dV$ exactly invariant; $\int H\,dV$ excess $\propto A^2$ (`test_183`) | — |
| **parity is the heat expansion** | $\delta \sim \sqrt t$ | even rungs the bulk series ($a_0, a_1, a_2$), odd rungs the boundary series (`test_254` P4–P5; §34i) | Jacobson–Satz: the same grading (Remark 34i.1) |

**Cite:** Schneider (*Convex Bodies*); Lovelock; Gauss–Bonnet–Chern; Fefferman–Graham; AMOP arXiv:2003.06425 (the two
renormalization schemes coincide iff the boundary Weyl tensor vanishes, automatic at $d = 3$).

**Papers:** Paper 9; G1 cuts it for geometric analysts.

---

## CHAIN 1b — the ladder as thermodynamics ✅

**Paper 10** [111, 112]. Inputs: the area law $S = W_1/4G$ (§34l) and $T = \kappa/2\pi$ (reproduced by the ladder).

```mermaid
graph LR
  A["chain rule"] --> B["E = ∫T dS = W₂/4πG<br/><b>lands on the EH rung</b>"]
  B --> C["F = E − TS = EH action<br/>E = 2F: Legendre"]
  A --> D["T = 3W₃/(2πW₂) = κ/2π"]
  C --> E["F = EH rung ⇔ ball<br/><b>AF equality</b>"]
  A --> F["second law =<br/>monotone Hadwiger"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **first law** | chain rule; area law; $T = \kappa/2\pi$ | $E$ lands on $W_2$, $dE = T\,dS$ (`test_247`; Proposition 34f.1) | the content is the landing, not the scalings |
| **Legendre** | Gibbons–Hawking | $F$ = EH action, $E = 2F$ (`test_248`) | — |
| **temperature** | — | $T = 3W_3/(2\pi W_2)$; $dE/da = 3\pi\chi/2$ (`test_247` P3, `test_248` P5) [15] | the numerator is topological (CHAIN 2) |
| **selection** | Alexandrov–Fenchel; Steiner quartic; Manton Skyrme | $F$ = EH rung iff the body is a ball; deficit $64\pi^2t^2$ (`test_249`); AF as the Steiner quartic's Newton inequalities with the round leaf its fourfold zero (Remark 34g.6, `test_661`) [168]; Gauss map a degree-one Skyrme field saturated only round (Remark 34g.7, `test_668`) [174] | a route to the round leaf (CHAIN 4) |
| **second law** | monotone Hadwiger | every rung non-decreasing (`test_252`) | Huisken is a proof device; the advance is the evolution |
| **area law** | Jacobson | the same cutoff gives $S$ and $G$; $\xi = 0$ forced (`test_253`; §34l) | static leaf (Remark 34l.3) |
| **the price of a shared bit** | OpenAI's Euclidean tensor prices; intrinsic volumes; Steiner's chain | the price of one bit shared across a convex leaf (the first intrinsic volume of its hull) is the ladder energy $E = \int T\,dS$ with coefficient one; shape is free, $E = \tfrac{3\pi}2\bar h$; $TE = \tfrac34$; the price is heard in the leaf's Laplace spectrum, $6\pi\,\mathrm{Res}_{s=1/2}\,\zeta$ (Proposition 34f.8, `test_683`, `test_684`, `test_651`) [184]; one of five quantities that are one only at $d = 3$ (§71.5) [210] | convexity is needed: the equal double bubble's price is not its $GE$ |
| **concavity** | Alexandrov–Fenchel | AF is concavity along the advance, the geometric Costa and Stam (`test_623` P4) [28]; $E^3/V \ge 27\pi/16G^3$, equality on the ball [27] | — |
| **at every amplitude & Noether II** | $L_\zeta$ Codazzi; S5's dent law; depressed Steiner cubic; off-shell Euler–Lagrange | $W_2^2 - 3W_1W_3 = 6\pi^2a^2\int\zeta(B^2 - 4)\zeta$, $E - 2TS = -2\int\zeta\rho\,dV$ (to leading order $\int\zeta\,\delta\rho\,dV$), $W_1^2 - 3W_0W_2$ identity; $\mathcal C_3 = \int\det L_{\tilde f}$ beside $\mathcal C_2$, $W_1 = 0$ at $u_{\rm crit} = (2G/3\pi)\sqrt{\mathcal C_2}$; Noether's sixteen translation laws (`test_3017`, `test_3019`, `test_3020`; §104) [153]; **every rung's gradient conserved** by Noether's second theorem (`test_3020` P3–P5, §104) [177]; TT ladder AF Hessian $\tfrac34(n^2-1)^2$ (`test_3020` P6–P7) [178]; the entropy the first moment of the mass, $S = 2\pi\int h\rho\,dV$ (`test_709` P1) [212] | — |

---

## CHAIN 2 — the gate ✅

```mermaid
graph LR
  A["J = ∫ det K dV"] --> B["degree of the<br/>Gauss map"]
  B --> C["J/2π² = χ(Ω)"]
  C --> D["<b>topological<br/>superselection rule</b><br/>labels, never moves"]
  A --> E["support coordinates:<br/>√det M dV = dσ exactly"]
  E --> F["J = ∫dσ = 2π²"]
  C --> G["= the degree-zero rung<br/>hence constant"]
  D --> H["pinned along a pinch<br/>two lobes need 4π²"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **degree** | Gauss map, Hopf | $J = 2\pi^2\deg$, quantised in units of $2\pi^2$ | the signed $J$; the unsigned is Chern–Lashof (§35.4) |
| **$J/2\pi^2 = \chi$** | Gauss–Bonnet–Chern, bulk term zero in flat ambient | `test_206` | — |
| **superselection** | — | it is the one action term that never enters the field equations | not a force |
| **support-function route** | $L = \nabla^2h + hg$, $K = L^{-1}$, $dV = \det L\,d\sigma$ | the cancellation is exact (`test_226` P2) | needs no topology for the embedded case |
| **degree-zero rung** | $\text{rung}_k = \int\sigma_{3-k}(L)\,d\sigma$, degrees 0–3 in $h$ | constancy is manifest (`test_226` P3) | — |
| **pinned along a pinch** | — | $W_3 = 2\pi^2$ along the pinch family; two lobes need $4\pi^2$ (`test_260` P5) | no smooth family crosses a pinch (§35a) |

**Cite:** Chern–Lashof (1957, 1958); Hopf; Schneider.

---

## CHAIN 3 — the criterion ✅

**The mathematical core: MA** [91, 116, 138].

```mermaid
graph TD
  A["Gauss in codimension one"] --> B["M = adj K"]
  B --> C["K̃ = √det M · M⁻¹"]
  C --> D["F(g) = Cod(K̃)"]
  B --> O["P = adj M:<br/>equivalent equation,<br/>same symbol, no branch"]
  D --> G["principal symbol σ₃(DF)(ξ)"]
  G --> H["rank 2; kernel =<br/>the linearised immersions"]
  H --> I["no interior ⇒ <b>meagre</b>"]
  H --> J["TT-injective iff<br/>ξᵀ(σ₁g − K)ξ ≠ 0"]
  G --> N["Cartan's test 78 = 55 + 19 + 4<br/><b>involutive</b>"]
  D --> Q["chiral flatness:<br/>F = ½(F(A⁺) − F(A⁻))"]
  Q --> R["one parallel spinor<br/>suffices on det M > 0"]
  D --> S["at γ: DF = DC (Cotton)<br/>2⋆DF = Branson's intertwiner"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **Gauss in codimension one** | Bonnet; the fundamental theorem of hypersurfaces; Thomas (1936), read in full (§36b) | Codazzi follows from Gauss at rank $\ge 4$, and $n = 3$ is the only dimension where Gauss is square (Remarks 34.2a–b) | rank $\ge 4$ makes Codazzi redundant, not the criterion unstatable |
| **the reduction** | the adjugate | $K = \mathrm{cof}(\mathbb M)/\sqrt{\det\mathbb M}$ on $\det\mathbb M > 0$; the gate $\det\mathbb M \ge 0$ (Theorem 11.4) [91] | it is Beez–Killing's on the nondegenerate branch and Bryan–Ivaki–Scheuer's in Lorentzian signature (RETRACTIONS N1) |
| **the $P$-equation** | Thomas (9.3), §10 | equivalent to $\mathrm{Cod}(\tilde K) = 0$ on $\det\mathbb M > 0$, indefinite branch included; same symbol (`test_246`); even, polynomial, no sign | the equation still degenerates at $\det\mathbb M = 0$ (CHAIN 4) |
| **symbol** | $D(\mathrm{adj})_K$ invertible iff $\det K \ne 0$ | rank two at every nondegenerate point; kernel the diffeomorphism directions plus $K$, the linearised immersions' symbol, at every covector and on both branches (`test_325`, `test_326`, `test_331`–`test_333`, `test_354`) [138, 16] | elliptic modulo diffeomorphisms nowhere |
| **TT criterion** | the first Newton tensor | the symbol is injective on TT at $\xi$ iff $\xi^{\mathsf T}(\sigma_1g - K)\xi \ne 0$ (`test_332`); $R \ge 0$ forces $T_1$ definite and TT-ellipticity wherever $\det\mathbb M > 0$ (`test_666`, §88.2) [172] | — |
| **involutivity** | Cartan's test | $\dim g_4 = 78 = 55 + 19 + 4$; rank $\tau_3 = 5$, rank $\tau_4 = 12$, the relations $d_\nabla\mathrm{Cod}\,K = R\cdot K = 0$ under Gauss (`test_325` P3–P6) | — |
| **meagreness** | Baire | the realizable set is closed with empty interior (`test_227`) | — |
| **near the realizable set** | Cayley–Hamilton; exterior identity; Noether's second theorem | $J$'s integrand is $\sqrt{\det(-G_{ab})}\,d^3x$ and Myers's density $\mathcal Q(G, \tilde K) = 4\sqrt{\det\mathbb M}$ on $\mathcal U$; $J$ stationary at every metric of $\mathcal U$ with $F = 0$ on every closed orientable 3-manifold; $\nabla_b(\nabla J)^{bi} = 0$ at every metric (`test_3001`, `test_3003`, §102.1) [148] | — |
| **swept spheres** | MA Thm A(3); Lagrange cancellation | intrinsically round shells fail extrinsic roundness in general ($X_\omega$, rigid on the convex branch); in the drifting Möbius chart they are umbilic iff $T_{AB}[\Psi] = 0$, MA Prop 7.4's swept spheres (`test_3012`, `test_3013`, §103) [152] | — |
| **chiral flatness** | Lawn–Roth | Gauss–Codazzi is the flatness of two chiral connections; the operator is their curvature difference; the reflection swaps them (Theorem 38.1, `test_295`) [116]; one chirality suffices on $\det\mathbb M > 0$ (§93.1, `test_334`) [140]; the round leaf's pair is $(g^{-1}dg, 0)$ [38] | the chiral form is Lawn–Roth's connection form (RETRACTIONS N2) |
| **at the round sphere** | MA Theorem E | first-order boundary conformal $+$ Lie, TT excluded by $-(\lambda+2)/2$ (Theorems 13.2–13.3) [93]; $DF_\gamma = DC_\gamma$ pointwise (`test_625`) [33]; $2{\star}DF_\gamma$ is Branson's intertwiner, eigenvalues $\pm n(n^2-1)$ (`test_629`) [35]; $\zeta_{TT}(0) = 10$ (`test_627`) [23]; the $\ell = 1$ kernel is the Lie orbit, the shell dipole local [17] | "conformal $+$ Lie" holds at $\gamma$ |
| **Rivertz** | $\epsilon$-dualisation; Agaoka–Hashinaga | $W^{cd} = \tfrac12\epsilon^{cab}\mathcal R_{ab}{}^d$ is symmetric; the cyclic identity is $\mathrm{tr}(W\mathbb P) = 0$ (`test_626`); Rivertz's six span $W$ (`test_640`) [34] | — |
| **codimension** | — | — | a formal cokernel only, no nonlinear splitting |

**Cite:** Bonnet; Thomas (1936) via Bryant dg-ga/9508004; Ebin, Marsden; Beez–Killing, Allendoerfer,
Berger–Bryant–Griffiths; Bryan–Ivaki–Scheuer arXiv:1906.02381; Lawn–Roth arXiv:0803.2621; Branson.

**Complementary:** Han–Khuri and BGY work at the determined codimension $n(n+1)/2$ and prove existence; KS is at
codimension one and proves generic non-existence (`test_230`).

✅ The manifold chart modulo diffeomorphisms near $\gamma$, and the Banach submanifold near every convex realizable metric [69, 185].
✅ Filling the leaf in along its fourth direction bounds $J$ by $2\pi^2$ for every metric with a tight filling, reached only in flat $E^4$ (§111.9) [187].
✅ The $C^{1,1/2}$ estimate on a leaf with a wall: nothing is lost above ½, one share per octave at ½ (Proposition 38.8) [58].
⬜ The tightest filling exists and is $C^2$, which is $J \le 2\pi^2$ on all of $\mathcal U_+(S^3)$ [187].

---

## CHAIN 4 — the atlas ✅

**MB** [104, 105, 18, 106, 117].

```mermaid
graph LR
  A["F(g) = 0"] --> B["Thurston geometries"]
  B --> C["S³: the unique compact survivor"]
  B --> D["Sol³ ✗ ‖Cod‖² = 16"]
  B --> E["Nil, Ẽ(2), SL̃(2,ℝ) ✗"]
  B --> F["non-unimodular III–VII ✗"]
  A --> G["farthest point:<br/>det M ≥ 1/R⁶"]
  C --> H["cross curvature flow:<br/>round the unique attractor"]
  G --> I["closed leaf: indefinite only<br/>behind a degenerate locus"]
  A --> J["J = 2π² on every closed<br/>realizable metric, det M > 0"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **Sol³** | Milnor frame | $C_{ijk}C^{ijk} = 16$ exactly (`test_179`); excluded by the criterion itself | — |
| **non-unimodular** | Schücking frame, Ellis–MacCallum | four-step proof with 300k samples (`test_215`) | — |
| **$\widetilde E(2)$** | MB §4 | every non-flat metric has $\det\mathbb M < 0$ [18] | — |
| **left-invariant on $S^3$** | Milnor frame; AM–GM; Chern–Simons | none on the indefinite branch; on $\mathcal U$, $J \le 2\pi^2$ with the round metric the unique critical point (`test_3003`) [149]; normalized Chern–Simons invariant in $(-2, -1)$, so no non-round metric in $\mathcal U$ is conformally immersible in $E^4$ (`test_3025`, §102.2) [150] | — |
| **farthest point** | Lemma 26a.1 | $\det\mathbb M \ge 1/R^6$ there, so no compact $\det\mathbb M \equiv 0$ leaf is $C^2$-realizable (`test_184`) [104] | a $C^2$ statement; Nash–Kuiper's $C^{1,\alpha}$ tori are not configurations of the measure (§17) |
| **global realizability** | Thomas §11; MB | a closed connected metric with $\det\mathbb M > 0$ is realizable iff simply connected and $F(g) = 0$; constant scalar curvature or local homogeneity forces the round metric | — |
| **cross curvature flow** | Cao–Ni–Saloff-Coste | the flow's asymptotics reproduce the atlas geometry by geometry; the flow tensor is $2P$ (`test_244`) | the flow needs definite curvature |
| **indefinite branch** | — | meagreness and ellipticity extend there; embedded indefinite leaves exist, $r = 1 + \varepsilon\cos2\chi$ with $\varepsilon > 1/5$, on a closed leaf behind a degenerate locus (`test_255`, `test_267`) [106]; every embedded leaf joins the round one, every KS leaf along its own history, and the sum of the two chiral windings, read from the metric, sorts the realizable metrics (`test_761`, §26c) [67] | staying embedded off a history is the smooth Schoenflies problem |
| **convex branch** | Huisken's volume-preserving flow | converges from any strictly convex hypersurface to the round $S^3$ (`test_244` P3); $\mathcal R_{\rm convex}$ is path-connected and contracts to $\gamma$; support functions give a second route (`test_214`) | meagre and connected are compatible |
| **degenerate locus** | rank duality | an interface: umbilic from above, sub-Riemannian from below (`test_237`); on a spherical leaf the profile's inflection (`test_261`); the Codazzi block system (Theorem 39.2) [117]; polynomial forms (§91) [141]; the criterion crosses an ordinary seam with no matching condition (`test_760`, §26d) [68]; no closed leaf bends (`test_762`, Theorem 39.3a) [79] | — |
| **routes to round** | Segre–Levi-Civita; Alexandrov–Fenchel | the case check; isoparametric (§26b); thermodynamic (`test_249`) | — |
| **curvature inequalities** | Chern–Lashof; AF | $\int\lvert A\rvert^3 \ge 6\sqrt3\,\pi^2$; $(\int R)^3/\mathrm{Vol} \ge 864\pi^4$ on convex leaves (Propositions 39.4–39.5) [118] | — |
| **conformal factors** | Saint-Venant; $DF_\gamma = DC_\gamma$; Ferus; Cartan–Kähler | $DF_\gamma(df\otimes df) = \mathrm{Cod}_\gamma(S_f)$ (`test_639`) [147]; $(df\otimes df)^{TT} = 0$ iff developable in the $O(2)$ sector (`test_628`); Hessian rank $\le 1$ beyond the zonal (`test_624`); locally $L_f$ has a double eigenvalue $\psi$ iff $S_f = \psi L_f - \tfrac12\psi^2\gamma$, quadratic $f$ and four-axis cubic give Family 1 only, and with three distinct eigenvalues the system is involutive ($s_1 = 6$, six functions of one variable), so rank-one families are not all the local solutions (`test_3004`–`test_3008`, §102.3) [151]; globally no solution is triaxial everywhere, and none comes from a cubic, a first-order bifurcation or an $O(2)\times O(2)$ metric (M2) [192] | ⬜ outside the $O(2)$ sector on $S^3$: a solution with a proper triaxial region [36] |
| **what it puts at stake** | §37 | a confirmed open universe ($\Omega_k > 0$ in Planck's sign convention); detected non-trivial topology; order-one homogeneous shear; an expansion that will end (Proposition 5.8) [209] | — |

**Cite:** Thurston; Milnor; Ellis–MacCallum; Cao–Ni–Saloff-Coste arXiv:0708.1922; Cao–Guckenheimer–Saloff-Coste
arXiv:0906.4157; Chow–Hamilton; Huisken (1987); Tsukada; Agaoka–Hashinaga.

**Quantitative almost-rigidity** [78]: $F$ is the curvature of the frame connection, so $\lvert F\rvert \le \varepsilon$ is within $C\varepsilon$ of a leaf, and
nearly even $R$ on a convex leaf within $C\varepsilon$ of round (`test_764`, §113.5). In the setting of Alpern–Kupferman–Maor (Forum Math Sigma 2024),
Baştuğ arXiv:2604.11130, Friesecke–James–Müller and Kupferman–Maor–Shachar arXiv:1701.08892.

---

## CHAIN 5 — the measure ✅

```mermaid
graph TD
  A["leaf tension σ"] --> B["σ∫√det g"]
  B --> C["σVol + (σ/2)∫|∇f|²<br/>Dirichlet"]
  C --> D["Gaussian measure<br/>exp[−(σ/2)∫|∇f|²]"]
  D --> E["heat kernel Tr ln Δ"]
  E --> F["a₀ → cosmological term<br/>= σ at saturation"]
  E --> G["a₁ → G = 6π/Λ²<br/>[OS] energy rung"]
  E --> H["a₂ → anomaly"]
  E --> P["+ 31/(240a) Casimir"]
  D --> I["+ matter: kernel σδ + T<br/>not a source"]
  I --> J["positivity σδ + T > 0<br/>density cap"]
  G --> L["σ = 9/4 forced"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **Dirichlet from tension** | area expansion $\sqrt{1 + \lvert\nabla f\rvert^2}$ | exact; one $\sigma$ for vacuum and stiffness (`test_257` A1) | the linear term $-2fK_{ij}$ is pure trace on a round leaf, so scalars enter at first order (`test_243` P1) |
| **the measure induces gravity** | Sakharov | — | no field equation links general relativity and quantum field theory; the link is the OS map, and the halves are coupled through the geometry (§36a) |
| **tension through OS** | Remark 5.5; Prop 34k.7 | [E4] swept tension → [OS] $\tau = it$ → [M] $T_{ab} = -\sigma g_{ab}$, $w = -1$ (`test_257` A3–A4) [87]; its sweep counts $E^4$ distance (a boundary term in the history) and **does not gravitate** (`test_653`) [59] | — |
| **regulator forced** | reflection positivity; $W(F_4)$ | the corrugation keeps Remark 34j.7's continuous wall; for all interacting hosted fields (Yang–Mills and QED) the wall is the 4D Hurwitz lattice ($\mathbb H$, $D_4$, $W(F_4)$) at $1/\Lambda$: no anisotropic operator through dimension 6, first Lorentz violation $O((E/\Lambda)^4)$, scalars and gauge fields reflection positive by site reflection (`test_656`, `test_3030`, `test_3031`) [163] | the overlap Dirac fermion along a Hurwitz unit reflection positive for $0 < M_0 < 0.58852587$, free at every leaf momentum and in every symmetric SU(2) background tried (`test_700`, `test_3132`), and with the leaf in the sum every quantum up to $\tfrac38\Lambda$ positive in every gauge field constant along the advance, keeping its weight after the gauge average at one loop (`test_808`), the wrong-sign partner virtual and real only in a pair inside its own horizon, for every particle at one bare $M_0$ (`test_735`–`test_738`, `test_781`–`test_783`) [163] |
| **one field** | one normal | both polarizations from one scalar (`test_257` C, `test_662`) [115, 169] | — |
| **$a_1 \to G$ & mode count** | Seeley–DeWitt; $\xi = 0$ forced; Chamseddine–Connes | on the $S^3$ stack, even rungs only, [OS] energy rung, $G = 6\pi/\Lambda^2$, one field (`test_258`); counting modes under the step wall gives the exact same $G$ — half Route 2's zero-point sum, matching uniquely at $d = 3$ and strictly mass-blind (Remark 34j.11, `test_659`) [165]; one zero-point sum gives the volume and the curvature terms, and the sign is $i^2$, one $i$ for each bend, for any leaf (`test_723`); the modes' entropy gives the same (`test_694`) [201]; one $G$ from action and energy only at $d = 3$, in every dimension and on every closed leaf (Remark 34j.12, `test_695`, `test_696`) [202] | — |
| **action varied to Einstein's equations** | Hilbert variation; Prop 34k.7; Gauss–Bonnet; OS | varying $I_E[g,\Phi]$ directly gives $G_{\mu\nu} + \Lambda_{\rm obs}g_{\mu\nu} = 8\pi G\,T_{\mu\nu} + O(R/\Lambda^2)$ with the tension absent, $\Lambda_{\rm obs} = 3/\ell^2$, $O(R/\Lambda^2)$ vanishing on every vacuum solution, and $I_E = -iS_L$ (Theorem 34k.10, `test_669`) [175] | — |
| **$a_2$ is the anomaly** | $\langle T^\mu{}_\mu\rangle = a_2/(4\pi)^2$ | the ladder's $R^2$ puts a Starobinsky scalaron at the wall, $M = \Lambda$, far too heavy for the CMB (`test_297`) | — |
| **coupling is a kernel** | a graph's induced metric $\delta + \nabla f\otimes\nabla f$ | derived (`test_224`) | no free function to match: the graviton is the stretch quantum, a bound corrugation pair, massless only at $d = 3$ (`test_717`) |
| **kernel defines the metric** | Laplace–Beltrami | $g_{ij} = (\det K)^{1/2}(K^{-1})_{ij}$ exactly (`test_256`) [114]; gravity is denting against tension ($G = 3/2\sqrt\sigma$), mass setting $\sqrt g$ via $\mathrm{tr}\,T$ while light does not (Remarks 34k.8–34k.9, `test_653`) [59] | — |
| **$G$ with matter** | leaf-by-leaf measure | $G_T/G = 2\sqrt\gamma/(1+\gamma)$: no first-order change (`test_259`); the gauge bosons leave $G$ unchanged (`test_303` P3) [127] | — |
| **contact term** | Wick | $\langle\nabla f\nabla f\rangle$ is algebraic in $T$ (`test_250`) | a one-loop expectation, not the metric's fluctuation (Remark 34k.4) |
| **induced series** | $\mathrm{Tr}\log(\sigma\delta - T)$ | convergence radius = the measure's domain (`test_238`); local interactions preserve reflection positivity (Osterwalder–Seiler; `test_241`) | — |
| **$\sigma = 9/4$** | the ceiling and the step | forced: ceiling scale = $G$'s cutoff (`test_245`); natively, one field (`test_258` P7); the Fisher $9/4$ is the same number, only in $E^4$ (`test_311`, `test_312`); at $d = 3$ OpenAI's tripod rate $9/4$ is $\sigma$, and the shared-bit price is the ladder energy (Proposition 34f.8, `test_651`, `test_683`); the leaf's two ceilings set equal give it again, and agree only at $d = 3$ (Proposition 34j.13, `test_722`) [113, 130, 184, 210] | not the Friedrich bound (`test_236`) |
| **$a_0$ at saturation** | — | $a_0 = \sigma$ at every wall, the corrugation's zero-point energy (`test_258` P8) | — |
| **the cosmological constant reduced** | Prop 34k.7; the reflection leaf's well | the tension does not gravitate (Proposition 34k.7, `test_653`) [59]; the observed term is the reflection leaf's well, $\Lambda_{\rm obs} = 3/\ell^2$ with $w = -1$ and $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$ (`test_303` P4) [4, 129] | ⬜ what sets $\ell$ [24] |
| **Casimir term** | — | $31/(240a)$: the textbook $1/(240a)$ plus the slope wall's $1/(8a)$ (`test_269`) | the ladder's one scale-free term |
| **free energy in closed form** | Anninos–Denef–Law–Sun; Klebanov–Pufu–Safdi | $F(\nu)$ as a Bose integral at the ladder's temperature, and Dirac version with a Fermi integral (`test_638`, §99) [146]; linked to inter-position mutual information by the harmonic-sum identity (`test_660`) [166] | — |
| **density cap** | the kernel's positivity | $\rho < \sigma$; the instanton floor, set by the wall (Proposition 40.4, `test_776`) [121]; the cap again from the leaf's shape alone, for matter of any shape (Proposition 40.3a, `test_721`) [134] | ⬜ how a flow approaches the cap [66] |

**Cite:** Sakharov; Seeley–DeWitt; Chamseddine–Connes; Osterwalder–Schrader; Osterwalder–Seiler; Celmaster; Nelson.

---

## CHAIN 6 — reconstruction ✅

```mermaid
graph TD
  A["E⁴ measure<br/>no time"] --> B["OS reconstruction"]
  B --> C["Einstein's equations, unmodified<br/>(Thm 34k.10)"]
  B --> D["Lorentzian QFT<br/>(Bunch–Davies unique)"]
  C --> E["metric defined by<br/>the kernel, exactly"]
  A --> F["ceiling |∇f| < 1"]
  F --> G["= the spacelike condition"]
  G --> H["UV cutoff = where<br/>reconstruction fails"]
  B --> I["horizon results"]
  I --> J["every stationary T = 1/circumference<br/>(Hawking, Unruh, GH, Deser–Levin)"]
  I --> K["Z = ρ exactly<br/>= Euclidean cigar radius"]
  B --> L["de Sitter on the stack:<br/>reflection leaf, depth-2 well"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **no equation, a map** | OS axioms | the postulate supplies OS's hypotheses; the isometry group and $c$'s invariance are the reconstruction's (Proposition 4.3) [83] | everyone else seeks a modified field equation |
| **signature and kinematics** | the four-speed budget under the quarter turn; OS | $(-,+,+,+)$ (Proposition 2.1a, Theorem 4.2) [3]; the tilt $\alpha$ continues to rapidity $\alpha = -i\eta$, giving $\gamma$, $u\cdot u = -1$, $v = c\tanh\eta < c$, Einstein's addition, universal $c$ from one complex null cone, the mass shell, light with no clock, and $S^3$/$H^3$ as one complex quadric (`test_658`, §2, Remark 2.6a) [82] | — |
| **ceiling = spacelike** | $\delta + \nabla f\otimes\nabla f$ against $\delta - \nabla f\otimes\nabla f$ | eigenvalues $1, 1, 1 - \lvert\nabla f\rvert^2$ (`test_217`) | in $E^4$ there is no bound at all |
| **ceiling = reality** | — | [OS → M] the tension is real only below it (`test_257` A2) | one cutoff, two roles: selection and measure (§36a) |
| **cap identity and stationary temperatures** | $1 + Z'^2 = 1/f$; §46 | vertex curvature $= f'(r_+)/2 = \kappa_{sg}$ for every static $f$ (`test_218`); for a leaf of any shape it is the curvature along the advance at the horizon (Proposition 30.3, `test_719`) [108]; **every stationary temperature is one over its Euclidean circle's circumference** — Unruh, Gibbons–Hawking, Deser–Levin ($T = \sqrt{T_U^2 + T_{GH}^2}$) and the hovering limit (`test_3021`, §46) [179]; accelerated detector finite excitation under the leaf-frame wall (`test_3021` P7, Remark 4.3a) [180] | no imposed periodicity: the embedding has the circle |
| **nothing closes** | $Z = \rho$ | $\rho \ge 0$ closes, $Z \in \mathbb R$ passes through (`test_219`) | the Euclidean section closes because a circle shrinks; the leaf has none |
| **horizon = turning point** | — | the overlap $R' = \sqrt f$ vanishes there, on the indefinite branch (`test_261`) | the time-symmetric case (Remark 28.4) |
| **no pinch** | — | the criterion holds to the pinch, $W_3$ pinned (`test_260`); the advance cannot reach one (§35a) | — |
| **GR from the measure** | Theorem 34k.10 | the kernel $\sigma\delta - T$ defines the metric (`test_256`, `test_794`) and varying $I_E$ gives Einstein's equations with $O(R/\Lambda^2) = 0$ on vacua (`test_669`) [175] | no correction on top of general relativity |
| **kernel anisotropy** | — | second order in the stress anisotropy only (`test_259`); $\sim10^{-124}$ intergalactic (`test_225`) | — |
| **reflection positivity and Bunch–Davies uniqueness** | Propositions 4a.1–4a.3 | Dirac (`test_166`); Maxwell with $b_1 = 0$ (`test_168`, `test_182`, `test_220`); expanding leaf: dilation for conformal fields (`test_189`, `test_241`), the turn for every mass with Liouville's wall (`test_652`) [84]; with de Sitter's weight for every $m^2 + 12\xi > 0$ (`test_652` P7) [77], where **Bunch–Davies is the measure's only vacuum** and every $\alpha$-vacuum is excluded (`test_670`, Prop 4a.2) [183] | — |
| **de Sitter on the stack** | inversion through the reflection leaf | its boosts are that leaf's $\ell = 1$ tilts; $\Delta^2$ is the Paneitz operator of its weight, minimal × conformal; the depth-2 Pöschl–Teller well on the reflection leaf (`test_272`) [85] | — |
| **PPN, rotation curves, far leaf & BMS** | Flamm leaf; §84; §39.4; §33; §106 | Schwarzschild exactly, $\beta = \gamma = 1$, deflection $4M/b$ (`test_631` P5) [41]; every sector of Einstein's equations (`test_319`–`test_321`) [136]; the corrugation's scalar quantum only in pairs: no scalar radiation, no dark radiation from the bath (`test_704`, §84.5), while an era of holes leaves $\Delta N_{\rm eff} = 0.053$ to $0.113$ (`test_713`) [203]; rotation curve reads static leaf (`test_667`, §39.4) [173]; far leaf reads quadrupole $Q$ and $h_{rr} = 1$ at $O(J^2)$ (`test_3016`, Prop 33.4) [176]; **BMS from placement** ($\ell \le 1$ translations, finite soft factor, `test_3026`, §106) [181] | — |

**Cite:** Osterwalder–Schrader; Gibbons–Hawking–York; Flamm; Unruh; Deser–Levin; Bondi–Metzner–Sachs.

---

## CHAIN 7 — corrugations ✅

```mermaid
graph TD
  A["h = ∇f⊗∇f<br/><b>composite</b>"] --> B["single mode = k⊗k<br/>longitudinal, TT part zero"]
  B --> C["TT = cross terms<br/>between modes"]
  A --> D["⟨hh⟩ = convolution"]
  D --> E["free pairs: branch cut<br/>(the continuum)"]
  A --> K["area = √det, written out:<br/>the leaf's own metric γ"]
  K --> L["pairs bound through γ<br/><b>the stretch quantum</b>, 32πG/k²"]
  L --> F["massless: tension =<br/>zero-point energy"]
  A --> G["SO(4) little group<br/>= compact SO(3)"]
  G --> H["2⊗2 ∋ 2"]
  D --> I["S³ stack: the corrugon conformal,<br/>never amplified"]
  L --> J["r = 16ε"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **composite** | graph structure | the induced metric of a graph is quadratic | this is Sakharov's position |
| **spans TT** | — | exactly two polarizations, no preferred one (`test_192`); $h = s^2/2$ (`test_193`) [115] | — |
| **TT from cross terms** | — | a single mode's TT part is zero; a cross term's is not (`test_243` P3) | the tensor sector is interference |
| **free pairs and the stretch quantum** | Wick; massless bubble $\sim\log k^2$; the area's square root written out (Polyakov); W1 Corollary 5.3 | the free pairs are a branch cut (`test_235`), on $S^3$ from $L + 4$ (`test_262`); bound through the leaf's own metric they give the TT pole $32\pi G/k^2$, massless because the tension is the zero-point energy, at $d = 3$ and no other $d$ (`test_708`, `test_707`, `test_717`) [44] | the continuum is not the whole TT sector |
| **$SO(4)$ counting** | Wigner little group; Clebsch–Gordan | $ISO(2)$ is abelian, so charges must balance; $SO(3)$ is not, so the triangle inequality $\lvert2-2\rvert \le 2 \le 4$ allows it (`test_234`) | — |
| **Nash–Kuiper** | convex integration | the dressing rides as a $C^{1,\alpha}$ corrugation; Gauss cancels the rough parts (Theorem 17.3) [96] | — |
| **spectrum** | — | on the $S^3$ stack the corrugation is conformally coupled; its composite is a reflection-positive continuum, never amplified, negligible at CMB scales (`test_262`) | — |
| **B-modes** | Remark 37.2 | the stretch quantum is minimally coupled, so its vacuum fluctuation freezes out: $r = 16\varepsilon$, $n_t = -2\varepsilon$, with the hosted inflaton's $\varepsilon$ [11] (`test_707` P8) | — |
| **memory and ringdown** | §84's classical sector | Bondi balance and Christodoulou's memory with §84.1's flux; Regge–Wheeler–Zerilli isospectrality, Leaver's spectrum, greybody factors (`test_3026`, `test_3029`, §106) [75] | — |
| **gravitational-wave energy** | Isaacson; Burnett; Green–Wald; $2\sigma_2(D^2f)$ a null Lagrangian | a wave's energy is the weak-limit defect of $K\wedge K$; Burnett's limit sits exactly at the $C^{1,1/2}$ threshold; the leaf and the advance give half of Isaacson's $t_{00}$ each, and the trace-reversed defect is his stress (Proposition 38.7, `test_680`, `test_3062`) [70] | — |

---

## CHAIN 8 — the primordial block ✅ 🔵

The lift of a leaf is $\zeta = \delta\ln a$.

```mermaid
graph TD
  A["the lift ζ = δ ln a"] --> B["no built-in scale ⇒ flat<br/>= Green function of Δ²"]
  B --> C["tilt = scaling dimension"]
  A --> D["the dent: ζ_ℓ = 4πGa²δρ_ℓ/(λ_ℓ − 3)<br/>GR's closed-universe Poisson operator"]
  E["de Sitter run back through OS"] --> F["the inflaton on the stack:<br/>corrugation + well"]
  B --> F
  F --> G["OS keeps the tilt"]
  G --> H["KS's own sector cannot make the CMB:<br/>the inflaton is hosted"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **the lift** | — | a uniform lift is a move along the stack; observable from $\ell = 2$ (`test_263`) | — |
| **flat lift** | Paneitz | the flat lift is the Green function of $\Delta^2$, and a tilt is a scaling dimension (`test_266`); the lift's fourth-order kernel has short-scale spectral dimension 2 (`test_635`, §96) [145] | — |
| **how round** | — | the first leaves are round below $\Lambda a = \sqrt8$ (`test_265`), and not degenerate, $\Lambda a > 1$ (`test_721`); nucleated at rest, a leaf with vacuum density $\rho_v$ has $\Lambda a = \sqrt{\sigma/\rho_v}$, round for $\rho_v > \sigma/8$ (`test_757`) [109]; a closed leaf at rest for every observer is round (Proposition 14.3) [208] | — |
| **crossover** | — | a crossover between rungs runs at twice the tilt, so it cannot make it (`test_268`) | — |
| **Casimir** | — | resists lumps with $\lambda^2$, too weakly at CMB scales (`test_269`, `test_270`) | — |
| **the dent** | [M] $R = 16\pi G\rho$ | $\zeta_\ell = 4\pi Ga^2\delta\rho_\ell/(\lambda_\ell - 3)$, GR's $(\nabla^2 + 3K)$; $\ell = 1$ is a diffeomorphism (`test_271`, `test_298`) | — |
| **caps** | — | area law in the vacuum, volume law in heat (`test_264` P0–P3) | — |
| **the measured spectrum through OS** | — | OS carries the tilt across unchanged; the lift is $\mathcal R$ and $\delta N$; KS's own fields give $n_s = 3$ or a flat spectrum (`test_297`, `test_299`) [137] | 🔵 the scalar spectrum's source is the inflaton [46] |
| **the OS step on a drifting throat** | the stack's reflected kernel; Pöschl–Teller; Mukhanov–Sasaki | the reflected kernel is rank one at every leaf, $u_Lu_R/W$, so positivity fails only at second order in the asymmetry and the step runs to first order in the drift; exact for a drift even about the reflection leaf, $z = \mathrm{sech}^{1+\delta}\sigma$, with $n_s - 1 = -2\delta$ (Proposition 4a.2h, `test_678`, `test_3059`) [47] | — |
| **non-Gaussianity** | in-in; Maldacena's consistency relation; Bunch–Davies [183] | the lift is gauge in exact de Sitter and adds no non-Gaussianity of its own; with the hosted inflaton the bispectrum is Maldacena's, $f_{\rm NL}^{\rm local} = \tfrac5{12}(1 - n_s) = 0.0146$, no folded shape, KS's corrections below $4\times10^{-10}$ (Proposition 63.1, `test_681`, `test_3063`) [73] | — |
| **neutrino masses** | §85's refit (DESI DR2, Planck 2018 priors) | on the background distances, the closed-curvature window tightens $\sum m_\nu$ (95%: 0.195 eV flat, 0.167 eV over the closed side), with a mild preference for normal ordering (`test_3027`, `test_728`, §110) [74] | ⬜ CMB lensing and the full likelihood [74, 76] |

The minimally coupled scalar's full action per unit advance is $3/8\pi G\ell^2$ on every leaf (`test_763`, §50) [48].
⬜ The inflaton's potential from the geometry [46]. 💡 The lift inside the ceiling down to the lumps' funnels [56]; the inflaton as the field
that thaws today [81].

---

## CHAIN 9 — rotation and Kerr ✅

```mermaid
graph LR
  A["condition (A):<br/>hypersurface-orthogonal"] --> B["rigid rotation ✗<br/>only Ω ∝ 1/r²"]
  A --> C["vorticity ω = 0 persists<br/>dust and barotropic"]
  C --> D["a rotating body is<br/>structure within a leaf"]
  D --> E["the exact Kerr leaf:<br/>no drift, three squares"]
  D --> F["a star's drift ∝ Q − Q_Kerr"]
  E --> H["Kerr's two leaves at a fast horizon:<br/>Smarr's spin is the bridge's Gauss gate"]
  A --> G["van Stockum, Gödel ✗"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **condition (A)** | Frobenius | Theorem 7.1, Proposition 7.2, Corollary 7.3 [88] | — |
| **vorticity** | the vorticity propagation equation; Kelvin, Ehlers | Theorem 8.1, Corollary 8.2, Remark 8.3 [89] | — |
| **Hamilton–Jacobi congruence** | $u_a = -\partial_aS$ | unit, irrotational, geodesic, fixed by its data on one leaf (Theorem 9.1) [90] | — |
| **the Kerr leaf** | its own Christoffels; untwisted Boyer–Lindquist; the vacuum Hamiltonian constraint; the Cotton tensor; $\mathbb M$ in closed form | no drift; $R = -4Ma^2rP_2/\Sigma^3$; not conformally flat; $\det\mathbb M < 0$ at every point for $a \ne 0$, so its content is corrugation (Theorems 32.3–32.4a, `test_621`, `test_604`, `test_3014`, `test_3015`) [12] | — |
| **Kerr's two leaves at a fast horizon** | Schwarzschild's two smooth leaves in $E^4$; Doran's leaf; Boyer–Lindquist's; Smarr's horizon | the infalling (Doran) leaf is outside the Gauss gate at every spin, so all of its spin is corrugation; the bridge (the Boyer–Lindquist leaf) has Smarr's horizon as a totally geodesic throat, $\det\mathbb M = K_S^3/4$ at its poles, so Smarr's spin $(\sqrt3/2)M$ is where its throat leaves the Gauss gate; at $O(a^2)$ one function is left for the corrugation, $a^2M(8M - 3r)P_2/r^4$ (Proposition 32.7, `test_679`, `test_3061`); on both leaves the corrugation stays under the ceiling at every $a < M$, slope $\le Va/r \le a/r_+$ with $V$ the free-fall speed (Propositions 32.8, 32.10, `test_3116`, `test_729`) [80] | — |
| **a rotating star** | Hartle–Thorne in one chart | the drift is $\propto Q - Q_{\rm Kerr}$ (Theorem 33.2, `test_619`) [13] | — |
| **gravitoelectromagnetism** | §40a | $\mathbf B_g$ is the vorticity exactly; frame dragging checked against Gravity Probe B and LARES 2 [21, 136] | — |
| **exclusions** | vorticity; causality | ⛔ van Stockum and Gödel, independently of their closed timelike curves (Theorem 26.3, Proposition 27.1) [103] | — |

---

## CHAIN 10 — black holes and collapse ✅

```mermaid
graph TD
  A["static leaf caps<br/>at the horizon"] --> B["surface gravity =<br/>curvature along the advance"]
  C["collapsing dust<br/>threads the horizon"] --> D["stopped by the density cap<br/>no singularity"]
  D --> E["Kretschmann < 192π²σ²"]
  D --> F["censorship under the cap"]
  G["the bridge is one leaf"] --> H["area/4G = entanglement"]
  H --> I["Page curve, 0.796 M₀"]
  I --> J["evaporation ends at M = 1/4Λ<br/>no remnant"]
```

| node | uses | checks | does not claim |
|---|---|---|---|
| **the static cap** | — | Theorem 28.2 [107] | — |
| **collapse** | Oppenheimer–Snyder; LTB | dust threads the horizon and is stopped by the cap (Proposition 29.1, Corollaries 29.2–29.3) [107]; the Kretschmann scalar's sharp supremum $192\pi^2\sigma^2$ (`test_615` P6–P7) [45]; for stars at rest, smaller and smaller, $W_0, W_1, W_2$ and the AF deficit rise at pinned $W_3 = 2\pi^2$, and the heat is twice the change in binding energy (Proposition 29.4, `test_709`) [182] | — |
| **censorship** | — | spherical dust forms no naked singularity; the wall caps the density by the fall's slope, so it stays below $\sigma$ until a horizon forms and passes it only behind a horizon that holds the mass, and the first horizon weighs at least $\pi M_{\rm end}$ (`test_795`, `test_796`, `test_798`) [134]; simple connectivity is topological censorship after OS (§75) [133] | for a leaf at rest the hoop conjecture is a theorem, for any matter (Proposition 76.6, `test_720`); ⬜ the hoop in collapse [25] |
| **temperature** | — | every stationary temperature is one over its Euclidean circle's circumference (Corollary 30.2, §46, `test_3021`) [108, 179]; the leaf and its horizon obey one law, one dimension apart (Proposition 30.5) [111] | — |
| **Wald and Komar charges** | the advance plane (§30); focusing (§83) with TOV; $j = 1/F$ | Wald's charge on the Flamm horizon is $TS = M/2$; inside every static star the Komar charge is $F(m + 4\pi r^3p_r) = (m + 4\pi r^3p_r)/j$, exactly $m(r)$ for the uniform star (`test_3020`, §105.3) [155] | — |
| **the bridge, Page turnover and brick wall** | Susskind–Uglum; Jacobson; CHM; greybody concavity | one smooth leaf, $S = A/4G$ matching CHM ball modular flow (`test_3021` P6); Page turnover at $\sqrt{\beta/(1+\beta)}\,M_0 = 0.796\,M_0$ ($t_{\rm Page} = 0.4955\,\tau$, $\tau = 0.335\,\tau_{\rm GR}$ for a hole colder than every neutrino mass, `test_654`, `test_707`); the corrugon turns over at $0.651\,M_0$ and light alone never does (`test_716`); the entropy's next term is $\tfrac{71}{30}\ln(A/4G)$ [204]; 't Hooft's brick wall at $\Lambda/2\pi = T_{\rm end}$ (`test_3033` P6); endpoint $M = 1/4\Lambda$ with no remnant (Propositions 41.1–41.5, `test_306`) [122] | — |
| **freeze-out and no echoes** | $G\Lambda^2 = 6\pi$; smooth horizon (§64.3 #6) | horizon shear freezes at the wall, $\ell(\ell + 1) \le (2GM\Lambda)^2 = 6S$, quadrupole at $S = 1$ nat, $M = 2\sqrt6\,M_{\rm end}$ (`test_3028`, §105.4) [156]; no gravitational-wave echoes as the horizon reflects nothing (`test_3029`, §105.5) [157] | — |
| **positive mass** | the Gauss gate on an asymptotically Schwarzschild end; Newton flux $\mathrm{div}(-T_1\nabla u) = R(\nu\cdot\hat w)$ | $\det\mathbb M = 2M^3/r^9$; with the graph mass and Penrose for graph leaves, three routes (`test_623` P1) [19]; Penrose on the closed leaf for any number of holes with convex or mean-convex star-shaped edges (`test_3024`, `test_720`, §105.2) [154] | ⬜ the Penrose inequality for edges of other shapes [57] |
| **stars** | Jacobson's equation of state | the uniform star is GR's; inside matter the lapse is the tilt times the focusing of radial light (`test_317`, `test_318`) [135] | — |

**A binary black hole is one leaf** [71]: a closed $S^3$ with two throats and no handle; the binding energy is the angle between the holes' normals,
$\tan^2(\theta/2) = M/2d + m_1m_2/4d^2$, and the corrugation stays under the ceiling through the merger (`test_778`, §41.5).

---

## CHAIN 11 — fields ✅ 💡

| node | uses | checks | does not claim |
|---|---|---|---|
| **Maxwell and gravitoelectromagnetism** | the split $F = d\sigma\wedge E + B$; Hodge scaling; Peter–Weyl | electricity turns under OS, magnetism does not; two real helicities, lowest $2/a$; no net magnetic charge and no NUT charge; a neutral universe (`test_630`, `test_300`) [21] | — |
| **$i$ and mass** | $\mathrm{Cl}(4,0)$ | $i$ is the quarter turn in the advance–leaf plane (`test_631` P1) [37]; mass is reach along the advance (`test_303` P7) [126] | — |
| **neutrino oscillation phase** | §2's budget; §83's focusing | $-m\tau + Et = pL$, $\Delta\phi = -\Delta m^2L/2E$; in any gravitational field $-\tfrac12\Delta m^2\lambda$, $\lambda$ the light ray's affine length (`test_3027`, `test_728`, §109.1) [161] | — |
| **fermions** | $\gamma_4P_L\gamma_4 = P_R$ | chirality conjugation; mass the unique chirality coupling; $\eta(0) = \tfrac12$ (Propositions 4b.1–4b.6, `test_308`, `test_309`) [86]; fermion Jacobian curvature correction $-\tfrac5{48}\int R\rho$ (§42.3, `test_623`) [51] | — |
| **CPT exact with the wall** | the two-line identity with the half turn and the reflection; $-I_4 \in W(F_4)$ | $-I_4$ is a rotation of $E^4$, $U_+(\pi) = \gamma_5$, $U_+(\pi)U_-(\pi) = -I$; wall invariant under $k \to -k$; an exact antiunitary symmetry of the transfer matrix at finite spacing; the quarter turn gives spin and statistics (`test_3022`, `test_710`, §107) [158] | — |
| **CP** | the positive measure | $\bar\theta = 0$ [7]; ⛔ a fundamental axion, KSVZ's and DFSZ's included, a CP-odd Higgs particle that couples to quarks, and a CP-odd coupling of the Higgs boson (`test_725`) [8]; heavy neutrinos with CP violation of their own (`test_728`) [211]; a bound-state pseudoscalar allowed [9]; $\beta = 0$ [10] (Proposition 40.5) | — |
| **gauge fields, QED & Hurwitz lattice** | Hodge spectrum on $S^3$; 4D Hurwitz lattice ($D_4, W(F_4)$); Celmaster triangles; Osterwalder–Seiler site reflection; Ward identity | gap $2/a$, no flat connections (`test_274`) [120]; Yang–Mills on every walled leaf finite, reflection positive, unique vacuum and a gap (§74) [132]; for all interacting fields (Yang–Mills and QED) the wall is the Hurwitz lattice at $1/\Lambda$ (corrugation keeping its continuous wall): no anisotropic operator through dimension 6, first Lorentz violation $O((E/\Lambda)^4)$, scalars and gauge fields reflection positive, precision QED untouched to $O(m^2/\Lambda^2)$ (`test_656`, `test_3030`, `test_3031`, §74, §109.2–109.4) [162, 163] | ⬜ the gap at $\Lambda_{\rm QCD}$ on a large leaf [60] |
| **neutrality and hypercharge** | closed-leaf neutrality; weak step | $N_cy_Q + y_L = 0$, equivalent to $\mathrm{tr}(B - L) = 0$ (`test_634`, §95) [144] | — |
| **the Standard Model's fibre algebra** | quaternions; Pati–Salam | $U(2)$ from the Hopf structure, $U(3)$ two ways, the 16-plet, $\mathbb Z_6$, one Higgs doublet (`test_631` P6); $B - L$ the winding, $3(B - L) = 3 - 2p$ odd because the leaf has three directions (`test_802`) [42]; wall vacuum energy sees Veltman $\mathrm{Str}\,M^2$ and $\mathrm{Str}\,M^4$ (`test_665`, §97) [61]; 🔵 the gauge couplings' size at the wall is measured, $1/g_i^2(\Lambda) = (2.566, 3.974, 4.344)$, as the hosted masses are, the charges and their ratios the leaf's, and the Hurwitz lattice's one-loop matching moves $\lambda(\Lambda)$ by $6.8\times10^{-4}$ (`test_682`, `test_3060`, §97) [50, 61] | 💡 the identification [42]; the Higgs quartic measured at the wall [61] |
| **generations** | five gates (§48); the left–right overlap as a flux | the OS reflection kernel has rank one per mode, so profiles along the advance cannot multiply species (`test_623` P2) [20]; the overlap is zero on a closed leaf and the same for every particle on a patch, so three copies alike give one heavy and two at zero for each charge (`test_804`); winding three round the Hopf circles has exactly the zero modes $1, z, z^2$, the route left (`test_805`); triality relates one generation, its mirror and position plus a Higgs-like internal vector (§98) [43]; the lattice's three at the top fail positivity (`test_803`) | ⬜ the number [20] |
| **baryon asymmetry** | Proposition 4b.6, Proposition 38.3 | its sign [49] | ⬜ its size [49] |

---

## CHAIN 12 — quantum and information ✅

| node | uses | checks | does not claim |
|---|---|---|---|
| **Schrödinger and the conditional wavefunction** | Madelung; de Broglie–Bohm; Dürr–Goldstein–Zanghì | the Born rule is the bundle's crossing density, a square because the leaf has two sides (Theorem 43.4), the particle is the node (a collapsing density would signal, and a mean one does not follow the outcome), and one leaf has one outcome (Theorem 43.1) [124]; **measurement is the conditional wavefunction** given the leaf's configuration, with no fundamental collapse rate, no noise, no smearing length and no spontaneous radiation at any sensitivity (§43.3, `test_655`) [26] | — |
| **several nodes on one leaf** | chain rule; Gisin–Polchinski; §104; node reading | Fisher superadditivity on $(\Sigma^3)^N$; Tsirelson's bound; no signalling with configuration-by-configuration sourcing ($\Delta\langle F^2\rangle = \tfrac14(F_L - F_R)^2$ if a bundle collapsed); closed-leaf Diósi–Penrose energy $\tfrac12(E - 2TS)[\Delta\zeta] = (G/3\pi a)\,\mathcal C_2[\Delta\zeta]$ [159]; positive BMV entanglement [160] (`test_3023`, §108), full only when each mass is held in two places longer than $\hbar/E_G$ (Proposition 43.5, `test_718`); two statistics and no others (§108.6) [207] | — |
| **Markov screening along the advance** | Gaussian marginal; $e^{-n\lvert\Delta u\rvert}$ | per-mode correlations multiply along the leaf's history, $I(A; C\mid B) = 0$ (§80.4, `test_660` P5–P7) [167]; among conformal powers of the reflected covariance the Markov one is at positivity's edge (Wallach; §114.9, `test_753`) | — |
| **node-to-lift Jacobian** | the conformal curvature formula | Fisher term; Madelung's pressure for bosons, Fermi's for fermions (`test_271`, `test_293`, `test_296`) [123]; $W_2(\rho^2\gamma) = 3\int\rho + I_{\rm Fisher}$ (`test_623` P3) [29]; fermion curvature correction $-\tfrac5{48}\int R\rho$ (§42.3) [51] | — |
| **Thomas–Fermi** | exact shell sums | exact to $25/12K^2$, no $1/K$ term (`test_623` P6) [32] | — |
| **the wall is the step** | Shannon | maximum entropy under the hard bound; $1/12 = -\zeta(-1)$ and $1/24$ (`test_306`) [128]; the $\tfrac1{12}$ from $\sum n$ directly, since $\sum n^3 = (\sum n)^2$, and only for the step; the same identity is $\sigma = \tfrac94$ (Proposition 114.1, `test_751`) [55] | — |
| **Shannon and Dyson** | — | the Fisher bound; the Paneitz kernel as the four-dimensional Coulomb gas (`test_305`) [142] | — |

---

## CHAIN 13 — number theory ✅ ⬜

| node | uses | checks | does not claim |
|---|---|---|---|
| **the stack carries $\zeta$** | Connes; Berry–Keating | the OS reflection is $s \leftrightarrow 1 - s$; $\zeta$ in the leaf's spectrum; primes from the ignition steps; the counterterm carries the zeros; every part of Weil's explicit formula has a home (Propositions 44.1–44.4, `test_304`) [125] | — |
| **trivial zeros and Pólya's $\Phi$** | lift's Lévy measure; pairs-and-ignitions form | the trivial zeros are the leaf's curvature shift (§54.10, `test_663`) [170]; Pólya's kernel $\Phi$ is the one positive direction of the pairs-and-ignitions form (§69.4, `test_664`) [171] | — |
| **Riemann's $\Gamma$** | the heat trace | the stage operator's heat trace supplies it; the wall is the step (§54.4, §62) | — |
| **cell 35.8 at the self-dual point & harmonic-sum bridge** | Ramanujan's self-dual identity; $\sum\sigma_3(m)m^{-w} = \zeta(w)\zeta(w - 3)$; functional equation | $E_4(i)$'s lemniscatic values, $\sum\sigma_3(m)(1/m + 1/2\pi m^2)e^{-2\pi m} = \pi/1440$, and $\pi^{-s}\mathcal M[\mathcal E](s) = \tfrac18(s^2 - 1)\Lambda(2 + s)\Lambda(2 - s)$ (`test_3017` P6, `test_3019`, §86.5) [164]; harmonic-sum identity pairing harmonic $k$ with winding $m/k$ (`test_660` P1–P4, §99) [166] | — |
| **Weil's positivity as a signature** | Weil's criterion; Alexandrov–Fenchel as the Hodge index theorem; RH (Alpöge) | Weil's form is the Alexandrov–Fenchel deficit of the pairs-and-ignitions form, $\Phi$ the round leaf; its negative squares number the quartets off the line; with RH exactly one positive direction (§69.4–§69.5, `test_693`) [53]; turned, reflection positive, the reconstruction's spectrum the zeros' heights (§54.8) [199]; the Stieltjes ladder counts the zeros off the line [200] | a proof of RH from $E^4$ alone |
| **the remaining step** | Weil's criterion in OS form | — | ⬜ the zeros' heights as free-fermion nodes [54]; 💡 the theta group's cusp scattering [52]; Euler–Maclaurin's half [55] |

---

## Cross-links and the coherence register (§55)

Every object of derivation §55's coherence register — the rotation in the plane of the advance, one orientation, one
reflection, one wall, $\sigma$, the cutoff leaf, $\ell = 1$, the Flamm leaf, Gauss–Codazzi, the Steiner ladder, the
single corrugation field, lift, slip, node Jacobian, closed leaf, de Sitter's reflection leaf, $\zeta(-3)$, mass as
reach, and the 4D 2-form — reappears across these chains without adjustment, and all seventeen December sections
(§§94–110) fit inside the 37 rows of §61's octality matrix, which reads them in thirteen fields, 481 cells (twistors,
optimal transport, contact geometry, quantum channels and elasticity joining the first eight) [131]. Every one has a
reading; the last nineteen are §114's (`test_745`–`test_754`), 36.5, the last, absolute curvature as a four-charge gas. Paper S6 explains
why it holds together, with the catalogue of every cell and the atlas as its supplement.

| A | B | the identification | where |
|---|---|---|---|
| advance | parallel body | $h \to h + \delta$ exactly | C1 ↔ spine |
| ladder | Steiner polynomial | $\partial_\delta^k\mathrm{Vol} = (k-1)!\,\text{rung}_{k-1}$ | C1 |
| gate | degree-zero rung | why it is constant | C2 ↔ C1 |
| $k = 1$, $k = 2$ | halves of one $a_1$ | boundary plus bulk | C1 ↔ C5 |
| $\mathbb M$ | $\mathrm{diag}(k_1, k_2, k_3)$ | exactly, in the Milnor frame | C3 ↔ C4 |
| $\mathrm{adj}\,\mathbb M$ | Chow–Hamilton cross curvature | exactly | C3 ↔ C4 |
| ladder parity | holographic intrinsic and extrinsic schemes | they differ by a topological invariant, the $k = 3$ rung | C1 ↔ literature |
| corrugation sector | TT sector | spans it exactly, two dimensions | C7 ↔ C5 |
| matter coupling | the stretch quantum | a kernel, because $\delta g$ is quadratic; the pair bound through the leaf's own metric | C5 ↔ C7 |
| anomaly | $a_2$ | the same expansion as $\Lambda$ and $G$ | C5 |
| ceiling | spacelike condition | derived | C6 ↔ C5 |
| $Z$ | Euclidean cigar radius $\rho$ | exactly | C6 |
| symbol kernel | shape operator $K$ | across all $\xi$ only $K$ survives | C3 |
| $T_4$ | Gauss–Bonnet tensor | $H^{(2)} = -12\,T_4$ | C1 ↔ C3 |
| Steiner centring | gauge fixing | the first harmonics are the translations | C1 ↔ C3 |
| ceiling | the measure's cutoff | one cutoff, two roles (§36a) | C6 ↔ C5 |
| ceiling saturation | $G$'s cutoff | equal at $\sigma = 9/4$ (`test_245`, `test_258`) | C5 |
| energy rung | $G$ | $G = 6\pi/\Lambda^2$ through OS (`test_258`) and mode count (`test_659`) | C1b ↔ C5 |
| $a_0$ | $\sigma$ | equal at saturation (`test_258`) | C5 |
| curvature shift | Casimir energy & trivial zeros | $31/(240a)$ (`test_269`); trivial zeros (`test_663`) | C5 ↔ C1 ↔ C13 |
| Casimir on a lump | $\Delta^2$'s $\lambda^2$ | the same $\lambda^2$ (`test_270`) | C5 ↔ C8 |
| chain rule | first law | `test_247` | C1 ↔ C1b |
| AF equality | the round leaf | `test_249`, `test_661`, `test_668` | C1b ↔ C4 |
| ladder parity | heat expansion | integer against half-integer (`test_254`) | C1 ↔ C5 |
| cross curvature flow tensor | $P$ | `test_244` | C4 ↔ C3 |
| $W_3$ | connectedness | no pinch (`test_260`) | C2 ↔ C6 |
| horizon | turning point | `test_261` | C6 ↔ C4 |
| de Sitter's boosts | tilts of a leaf | the centre moving (`test_272`) | C8 ↔ C4 |
| stack's $\Delta^2$ | Paneitz, minimal × conformal | `test_272` | C8 ↔ C7 |
| Fisher $9/4$ | the tension's $9/4$ | one number, only in $E^4$ (`test_311`, `test_651`) | C12 ↔ C5 |
| price of a shared bit | the ladder energy | coefficient one (`test_683`); heard in the spectrum (`test_684`) | C1b ↔ C5 |
| lift and slip | gravitational potentials | $\mathbf B_g$ is the vorticity (`test_630`) | C11 ↔ C9 |
| the wall | the step & Hurwitz lattice | Riemann's $\Gamma$ from the heat trace (`test_306`); Hurwitz $W(F_4)$ for interacting fields (`test_656`) | C13 ↔ C5 ↔ C11 |
| $DF_\gamma$ | the Cotton operator | pointwise (`test_625`) | C3 ↔ C6 |
| node reading | closed-leaf Diósi–Penrose & conditional wavefunction | $E_G = \tfrac12(E - 2TS)[\Delta\zeta] = (G/3\pi a)\,\mathcal C_2[\Delta\zeta]$ (`test_3023`, `test_655`) | C12 ↔ C1b |
| self-dual interleaf | completed zeta | $\pi^{-s}\mathcal M[\mathcal E](s) = \tfrac18(s^2 - 1)\Lambda(2 + s)\Lambda(2 - s)$ (`test_3019`, `test_660`) | C13 ↔ C5 |
| the leaf's Dirichlet-to-Neumann half-sum | the ambient free field's trace | precision $2\mathcal B_\Sigma$; its first heat coefficient carries $n - 3$, so on every closed leaf of $E^4$ it is the conformal Laplacian's and the shape enters nowhere (Theorem 112.7, `test_3052`, `test_687`) | C5 ↔ C3 |

The internal links weigh most: they cannot be explained by having read the same textbooks.

---

## Monomers — what detaches cleanly

| # | chain | needs KS? | where |
|---|---|---|---|
| **M1** | Steiner → quermassintegrals → Lovelock split | no | Paper 9; G1 |
| **M2** | in a flat ambient all gravitational action is boundary | no | Paper 9 |
| **M3** | non-unimodular Bianchi excluded | no | MB (`test_215`) |
| **M4** | the symbol: injective modulo the immersions, TT-injective iff $\xi^{\mathsf T}(\sigma_1g - K)\xi \ne 0$, meagre | no | MA |
| **M5** | $T_{2m}$ is the Lovelock tensor, intrinsic | no | `test_212`; Remark 34.2a |
| **M6** | contractibility of the convex branch by support functions | no | `test_214` |
| **M7** | the cap identity for every static $f$, and $Z = \rho$ | no | `test_218`, `test_219` |
| **M8** | the ceiling is the spacelike condition | yes | Paper 11 |
| **M9** | the stretch quantum, massless because the tension is the zero-point energy; Weinberg–Witten inapplicable, Lorentz being reconstructed below the wall | yes | Paper 11; W1 |
| **M10** | the $E^4$ measure and the no-equation framing | yes | the anchor; W4 |
| **M11** | the ladder as thermodynamics | partly | Paper 10; G1 |
| **M12** | indefinite leaves only behind a degenerate locus | no | MB (`test_255`, `test_267`) |
| **M13** | the branch map of a spherical leaf | partly | `test_261` |
| **M14** | $G$ and $\sigma$ on the $S^3$ stack | yes | `test_257`–`test_259`; W1 |
| **M15** | the leaf's Casimir energy | yes | `test_269`, `test_270` |
| **M16** | de Sitter run back through OS | yes | `test_272` |
| **M17** | clocks inside a star: the tilt times the focusing of radial light | no | R2 |
| **M18** | the Paneitz kernel on a great circle is Dyson's log-gas | no | S4 |
| **M19** | the quantum potential on embedded hypersurfaces | no | Q1 |
| **M20** | the Einstein–Rosen bridge as one leaf and the Page curve | yes | W7 |
| **M21** | the price of a shared bit is the energy of a convex hypersurface | no | G2 |
| **M22** | one sphere in thirteen fields: Branson's operators, three involutions, three in four (with Theorem 112.7: the half-sum's heat coefficient carries $n - 3$) | partly | S6 |

---

## What is unsolved, in one place

The full list, with the leads, is `OPEN_PROBLEMS.md`. By chain:

| chain | unsolved | rows |
|---|---|---|
| C3 | $J \le 2\pi^2$ on all of $\mathcal U_+(S^3)$, through the tightest filling | 187 |
| C4 | conformal factors outside $O(2)$ on $S^3$ (a solution with a proper triaxial region) | 36 |
| C5 | what sets $\ell$; the approach to the cap | 24, 66 |
| C8 | the inflaton's potential; neutrino masses with CMB lensing and the full likelihood; the refit with the full CMB likelihood | 46, 74, 76 |
| C10 | the hoop in collapse; the Penrose inequality for edges of other shapes | 25, 57 |
| C11 | generations; the Yang–Mills gap's scale; the baryon asymmetry's size | 20, 60, 49 |
| C13 | the zeros as free-fermion nodes | 54 |
| the octality matrix | the full shape derivative of a moving wall; a wall-adapted displaced stack | 62, 63 |

**Standing rule:** any quantity in Planck units compared to an observation states which side of the axis it was
computed on.
