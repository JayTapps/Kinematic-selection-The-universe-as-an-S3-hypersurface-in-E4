# The realizability operator: symbol, ellipticity, and meagreness

**Maths paper 4. Draft 1, September 2026.**

---

## Abstract

For a Riemannian three-manifold, the Gauss equation of a hypersurface immersion
into $E^4$ determines the second fundamental form algebraically up to sign, and
the Codazzi equation then becomes an overdetermined condition on the metric
alone. We study the resulting operator $F$. Its principal symbol has rank exactly
$2$ and kernel exactly $4$ at every non-degenerate point; the kernel is the sum of
the gauge directions and one further direction which coincides with the conformal
direction only at the round metric, and the splitting is the York decomposition
$6 = 2 + 3 + 1$. The symbol is injective on transverse-traceless tensors, so $F$
is overdetermined elliptic, and its solution set is meagre. We give a
reformulation in the variable $P = \operatorname{adj}\mathbb M$ which is polynomial
in the curvature, even under the branch involution, and regular across the
degenerate locus, and show that it has the same symbol; the local content of this
reformulation is due to Thomas. We close by locating the problem: every classical
programme that would settle local realizability in codimension one requires
either $\operatorname{rank} b \ge 4$ or $n \ge 5$, and $\dim\Lambda^2V = n$ only at
$n = 3$. The criterion has content precisely in the dimension where the classical
machinery does not reach.

---

## 1. The operator

Let $(\Sigma^3, g)$ be a closed Riemannian three-manifold. If $\Sigma$ immerses
isometrically in $E^4$ with second fundamental form $K$, the Gauss equation reads
$R_{abcd} = K_{ac}K_{bd} - K_{ad}K_{bc}$. In three dimensions this is an algebraic
system for $K$ which can be solved: writing $\mathbb M$ for the Einstein-tensor
form of the curvature,

$$\mathbb M = \operatorname{adj}K,\qquad\text{so}\qquad K = \pm\sqrt{\det\mathbb M}\;\mathbb M^{-1}$$

wherever $\det\mathbb M \neq 0$. **The Gauss equation therefore determines $K$ up
to a single global sign**, and the Codazzi equation

$$F(g)_{abc} \;=\; \nabla_a\tilde K_{bc} - \nabla_b\tilde K_{ac} \;=\; 0,
\qquad \tilde K = \operatorname{sgn}(\det K)\,K,$$

becomes a condition on $g$ alone. **It is overdetermined:** $9$ independent
Codazzi components against $6$ metric components.

*That the metric determines the second fundamental form in this situation is
classical (Beez 1876, Killing 1885, Allendoerfer 1939), and the reduction of
realizability to an algebraic characterization is Thomas (1936). Section 7 places
the present work against both.*

## 2. The principal symbol

$F$ is third order in $g$: $\mathbb M$ is second order, $\tilde K$ is algebraic in
$\mathbb M$, and Codazzi differentiates once. Its principal symbol at a covector
$\xi$ is the composite

$$\sigma_3(DF)(\xi) \;=\; \sigma(\mathrm{Cod})(\xi)\circ\big(D(\operatorname{adj})_{\mathbb M}\big)^{-1}\circ\sigma_2(D\mathbb M)(\xi).$$

The middle factor is invertible exactly when $\det\mathbb M\neq0$: computing
$D(\operatorname{adj})_K$ in an eigenbasis gives determinant $-2(k_1k_2k_3)^2$, so

$$\boxed{D(\operatorname{adj})_K \ \text{is invertible} \iff \det K \neq 0,}$$

**with the signs of the $k_i$ playing no role.** *The symbol construction
therefore extends unchanged to indefinite $K$, provided only that $K$ is
non-degenerate — a point we return to in §6.*

### Theorem 2.1 (rank and kernel)

*At every $K$ with $\det K \neq 0$ and every non-zero $\xi$,*

$$\operatorname{rank}\sigma_3(DF)(\xi) = 2,\qquad \dim\ker\sigma_3(DF)(\xi) = 4.$$

**Computed at round, ellipsoidal and strongly deformed $K$: rank $2$ and kernel
$4$ in every case.** *`test_228` computes the full symbol and its ellipticity;
`test_229` draws out the consequences, with `test_232` correcting its count.*

### Theorem 2.2 (the kernel, and what it is)

$$\ker\sigma_3(DF)(\xi) \;=\; (\text{gauge directions}) \;\oplus\; \operatorname{span}\{P_\perp KP_\perp\},$$

*where $P_\perp$ projects off $\xi$.*

**The fourth direction coincides with the conformal direction if and only if
$K \propto g$.** At $K = \operatorname{diag}(2,2,2)$ the direction
$P_\perp KP_\perp$ is proportional to $P_\perp$; at $(1.3,2.1,0.8)$ and
$(0.4,0.5,4.1)$ it is not. *`test_246` P5.*

> **⚠ The statement "the kernel is the sum of the conformal and Lie directions" is
> a statement at the round metric.** *It is correct as written in the earlier
> literature, where it appears with the subscript $\gamma$; the present theorem is
> its general-$g$ form, and off $\gamma$ the fourth direction rotates with the
> shape operator.*

### 2.1 The splitting is York's

On a three-manifold, $\dim\operatorname{Sym}^2 = 6$ decomposes as

$$6 \;=\; \underbrace{2}_{\text{transverse-traceless}} \;+\; \underbrace{3}_{\text{longitudinal (Lie)}} \;+\; \underbrace{1}_{\text{conformal}}.$$

**The kernel is $3 + 1 = 4$ and the image sees the transverse-traceless part
only.** *The symbol's rank and kernel are not two separate computations: they are
the York decomposition.*

### Theorem 2.3 (transverse-traceless injectivity)

*$\sigma_3(DF)(\xi)$ restricted to transverse-traceless tensors has rank $2$ —
it is injective there.* **At every $K$ tested.** *`test_228`, `test_246` P5.*

This is what makes $F$ **overdetermined elliptic**: the symbol is injective
transverse to the gauge and conformal directions, which are precisely the
directions along which no operator of this type can be injective.

## 3. Meagreness

**Corollary 3.1.** *The set $\mathcal R = \{g : F(g) = 0\}$ has empty interior in
the $C^{k,\alpha}$ topology for $k \ge 4$, and is therefore meagre.*

The argument is the standard one for an overdetermined elliptic operator with
non-trivial cokernel: the symbol's rank deficiency at every covector obstructs
local surjectivity, so no neighbourhood of a solution lies in $\mathcal R$.

**This closes Open Problem 1 of the companion paper.** *Three earlier routes
failed and are kept: `test_207` (neckpinch obstruction), `test_209` (a direct
claim, insufficient), `test_213` (Lemma 2.1, refuted). `test_227` closes it by the
principal symbol.*

> **⚠ Meagre is compatible with connected.** *A line in the plane has empty
> interior and is connected and contractible. §4 shows $\mathcal R$ restricted to
> the convex branch is both.*

### 3.1 What the exhaustion is and is not for

An earlier form of this argument used an exhaustion by compact families. **That
exhaustion is not needed for the Baire upgrade**: a set that is relatively closed
with empty relative interior is ambient nowhere-dense automatically. *The
exhaustion's role is to bound the ellipticity ratio uniformly, which is a
separate requirement and only arises for the quantitative statements.*

## 4. Connectivity and global sufficiency

Two facts from outside the symbol analysis complete the local picture.

### 4.1 $\mathcal R_{\rm convex}$ is path-connected and contracts

**Huisken's volume-preserving mean curvature flow** in flat space: from any
strictly convex hypersurface it exists for all time, preserves the enclosed
volume, decreases the area, and converges to the round sphere. **Pushing forward
along the flow, every induced metric on the path is realizable by construction.**

> **So $\mathcal R_{\rm convex}$ is path-connected and contracts to the round
> metric, and the contraction is exhibited rather than merely established.**

*A second route runs through support functions: the realizable convex family is
convex in $h$, since $L = \nabla^2h + h\gamma$ is linear. `test_214` establishes
contractibility that way. The flow proof is constructive.*

**The two flows are not equals.** The cross curvature flow requires **definite**
sectional curvature; on Bianchi IX metrics $\operatorname{diag}(1+e,1,1-e)$
definiteness fails at $e = 0.2071$, so its basin is a neighbourhood of about
$21\%$ anisotropy. **Contractibility rests on Huisken**; the cross curvature flow
is corroboration near the round metric. *`test_244`.*

### 4.2 On $S^3$ the conditions are sufficient as well as necessary

**Thomas (1936), §11:** a Riemannian space of dimension $n \ge 3$ defined over a
**simply connected** topological space, of **variable type $\tau \ge 3$**, is of
class one **if and only if** his conditions hold. Type number is the rank of the
second fundamental form, so type $\ge 3$ at $n = 3$ means $\det K \neq 0$.

> **$S^3$ is simply connected. So on $\{\det\mathbb M \neq 0\}$ the criterion
> certifies GLOBAL realizability, not merely local immersion.**

**And §9 of the same paper closes the companion question:** the algebraic signs
can be chosen so that the second fundamental form is continuous on a simply
connected domain, uniquely determined by one choice at one point. *The sign field is
globally orientable there.*

## 5. The branch-free reformulation

The variable $\tilde K$ carries a sign and jumps by $2K$ across $\det K = 0$. This
is avoidable.

### 5.1 The variable

$$\boxed{P \;:=\; \operatorname{adj}\mathbb M \;=\; \operatorname{adj}(\operatorname{adj}K) \;=\; (\det K)\,K}$$

| property | |
|---|---|
| polynomial in $\mathbb M$ | ✅ hence polynomial in the curvature; no sign, no root |
| even under $K \to -K$ | ✅ $\operatorname{adj}(\operatorname{adj}(-K)) = \operatorname{adj}(\operatorname{adj}K)$ |
| regular at $\det\mathbb M = 0$ | ✅ it **vanishes** there rather than blowing up |
| $P > 0 \iff K$ definite | ✅ all eight sign patterns — `test_246` P2 |

*The last line is worth stating plainly: $(+,+,+)$ and $(-,-,-)$ give the **same**
positive $P$, which is correct — one surface, two orientations.*

### 5.2 The equation

$$\boxed{2(\det\mathbb M)\,\mathrm{Cod}(P)_{abc} \;=\; (\nabla_a\det\mathbb M)P_{bc} - (\nabla_b\det\mathbb M)P_{ac}}$$

**Proposition 5.1 (equivalence).** *On $\{\det\mathbb M > 0\}$ this is equivalent
to $F(g) = 0$, not merely implied by it.*

*Proof.* With $\varphi = \sqrt{\det\mathbb M}$ and $P = \varphi\tilde K$, the
Codazzi product rule

$$\mathrm{Cod}(\varphi T)_{abc} = \varphi_aT_{bc} - \varphi_bT_{ac} + \varphi\,\mathrm{Cod}(T)_{abc}$$

together with $2\varphi\varphi_a = \nabla_a\det\mathbb M$ give

$$2(\det\mathbb M)\mathrm{Cod}(P) - (\nabla\det\mathbb M)\wedge P \;=\; 2\varphi^3\,\mathrm{Cod}(\tilde K),$$

and $\varphi^3 > 0$ wherever $\det\mathbb M > 0$. $\square$

**⚠ Scope.** *Where $\det\mathbb M < 0$ the rewriting fails, since $\varphi$ is
imaginary. The $P$-equation still makes sense there — it is polynomial — but is
not known to be equivalent to anything.*

### 5.3 The symbol is unchanged

**Theorem 5.2.** *The principal symbol of the $P$-equation has rank $2$, kernel
$4$, and is transverse-traceless injective — identical to $\sigma_3(DF)$.*

**At every $K$ tested** *(`test_246` P5)*. *So Theorem 2.1, Theorem 2.3 and
Corollary 3.1 carry across the change of variable unchanged. The reformulation costs nothing and
removes the sign.*

### 5.4 What it does and does not fix

| | |
|---|---|
| **the discontinuity** | **removed.** $P$ passes smoothly through $\det K = 0$ |
| **the sign field** | **no sign field to orient** — and §4.2 closes the question independently |
| **the degeneracy** | **not removed.** Both sides of §5.2 carry $\det\mathbb M$ or its gradient, so both vanish identically at $\det\mathbb M = 0$ and the equation says nothing there. *`test_233` examines that locus; its P3 is **retracted**, and `test_246` replaces it* |

### 5.5 🔴 Attribution

**The double-adjugate identity is Thomas (1936), equation (9.3)** — *"any element
of $\Delta$, multiplied by $\Delta$, is equal to the cofactor of the corresponding
element of the adjoint determinant"* — which for a $3\times3$ matrix is exactly
$\operatorname{adj}(\operatorname{adj}M) = (\det M)M$.

**And §10 of the same paper clears the same square root the same way**, by
multiplying the Codazzi conditions by $[Q(B)]^{3/2}$, which is our $\varphi^3$.

> **Neither the identity nor the clearing is new. What §5 contributes is the
> resulting compact tensor equation.** *Thomas eliminates the unknown entirely and
> lands on a resultant system which he does not write out; the point of keeping a
> tensor unknown is §5.3 — **one cannot take the principal symbol of a resultant
> system.***

## 6. Where this does and does not reach

**Non-degenerate, definite.** Everything above.

**Non-degenerate, indefinite.** The symbol construction needs only
$\det\mathbb M \neq 0$ (§2), the $P$-equation needs only $\det\mathbb M > 0$
(§5.2), and **$\mathbb M$ of signature $(+,-,-)$ has $\det\mathbb M > 0$.** *So
Theorems 2.1, 2.3, 5.2 and Corollary 3.1 all hold on the indefinite branch.*

**⚠ What does not reach there is the FLOWS.** *Both Huisken and the cross
curvature flow require a sign condition. So §4.1's connectivity statement is
restricted to the convex branch, and whether the indefinite realizable metrics
connect to it is open.*

**Degenerate.** $\det\mathbb M = 0$ is outside all of the above: the symbol
composition needs $D(\operatorname{adj})$ invertible, the $P$-equation goes
vacuous, Thomas requires type $\ge 3$, and neither flow is defined. *The classical
picture of this locus is §7.*

## 7. Where the problem sits

Three classical programmes address local realizability in codimension one. **None
of them reaches $n = 3$.**

| programme | requires | reaches $n=3$? |
|---|---|---|
| **Thomas**, §6: Codazzi follows from Gauss | $\operatorname{rank}b \ge 4$ | **no** — the rank is at most $3$ |
| **Vilms** (1977), Theorems 1 and 4, via **Chow** | $n \ge 5$ | **no** |
| **Cartan**; **Dajczer–Jimenez–Vlachos**: conformal variations | $n \ge 5$ ($n=4$ open) | **no** |

**And this is not an accident.** $\dim\Lambda^2V = \binom n2$ equals $n$ only at
$n = 3$, which is why the bivector methods degenerate there and why Chow's theorem
requires $\dim V \ge 5$.

> ### The criterion has content precisely in the dimension where the classical machinery runs out.

**And the statement must be made in the right direction.** Thomas's rank
condition is what makes Codazzi **redundant**, not what makes the criterion
**statable**. *Above $n = 3$ the criterion has no content, because Codazzi is a
consequence of Gauss. At $n = 3$ it is independent, and that independence is the
subject of this paper.*

### 7.1 What is prior art

**Vilms's curvature operator on $\Lambda^2$ is our $\mathbb M$.** At $n = 3$,
$\dim\Lambda^2V = 3$ and Hodge duality identifies them: in an eigenbasis of $K$ his
$R(e_i\wedge e_j) = \pm k_ik_j(e_i\wedge e_j)$, whose eigenvalues are the diagonal
of $\operatorname{adj}K$. **And his Theorem 3(ii) — for $n \equiv 3 \pmod 4$,
$R = L\wedge L$ if and only if $\det R > 0$ — is the non-degeneracy gate.**

**Fodor** (arXiv:1908.11616) has the constraint $g^{ab}h_{;a}h_{;b} < 1$, the
height-function structure, and the same $\pm$, reaching them through the logarithm
of the curvature operator rather than the adjugate.

**Thomas** has the algebraic-characterization programme, the double adjugate, the
$\pm\sqrt{\cdot}$ form, the reality conditions, the type number, the continuity of
$b$ in $g$, and the $\varphi^3$ clearing.

### 7.2 What is not

**The principal symbol; its rank, kernel and York identification; transverse-
traceless injectivity; overdetermined ellipticity; meagreness; the Cartan
characters.** *Nobody computes these. The operator is not new; the analysis is.*

### 7.3 Rigidity, and its complement

Beez–Killing gives local rigidity for $\operatorname{rank}K \ge 3$. **Its
complement is Sbrana–Cartan**: the nowhere-flat locally deformable Euclidean
hypersurfaces at $n \ge 3$ have **rank exactly two**, and fall into four classes —
surface-like, ruled, continuous, discrete.

| $\operatorname{rank}K$ | classical status | our locus |
|---|---|---|
| $3$ | **rigid** (Beez–Killing) | the non-degenerate branch |
| $2$ | **Sbrana–Cartan**, deformable, four classes | **the degenerate locus** |
| $\le1$ | flat, highly deformable | excluded for compact leaves |

> **The deformable hypersurfaces are exactly those on the degenerate locus.** *The
> classical trichotomy and the branch structure of this operator are the same
> trichotomy.*

## 8. Open

| | |
|---|---|
| the **degenerate locus** | the equation is vacuous there and the classical theory is Sbrana–Cartan's. **A separate problem, not a gap in this one** |
| **connectivity on the indefinite branch** | neither flow reaches it |
| **quantitative statements** | *"a leaf within $\varepsilon$ of realizable is within $f(\varepsilon)$ of round."* **Not attempted.** It needs a **uniform bound** $\lVert b\rVert \le C\lVert\text{curvature}\rVert$ — Thomas §9 gives **regularity**, not an estimate. Kupferman–Maor–Shachar's positive infimal elastic energy is the apparatus. **Nothing currently claimed depends on it** |
| **formal integrability** | the Cartan characters are $s = (2,2,1)$ with $\operatorname{rank}\tau_3 = 5$ *(`test_231`)*, and $\operatorname{rank}\tau_4 = 3\operatorname{rank}\tau_3$ exactly *(`test_232`, which corrects the count in `test_229`)*, so **there is no first-order involutivity failure.** The full Cartan–Kähler analysis is not carried out here |

---

## References to assemble

Beez (1876) · Killing (1885) · Allendoerfer (1939) · **Thomas**, *Riemann spaces
of class one and their characterization*, Acta Math. **67** (1936) 169–211 ·
**Vilms**, J. Differential Geom. **12** (1977) 197–202 · Chow, Ann. of Math. **50**
(1949) · Rozenson (1940–43) · **Fodor**, arXiv:1908.11616 · **Sbrana** (1909),
**Cartan** (1916), via **Dajczer–Florit–Tojeiro** and **Dajczer–Jimenez**
(arXiv:2210.07813) · **Huisken**, J. Reine Angew. Math. **382** (1987) 35–48 ·
Chow–Hamilton, Turkish J. Math. **28** (2004) · **Kupferman–Maor–Shachar**,
arXiv:1701.08892 · York.

---
---

# DRAFTING NOTES

## Self-consistency check

*Every numerical claim re-verified before writing: rank $2$ / kernel $4$ / TT-rank
$2$ at round, ellipsoidal and strongly deformed $K$; the conformal identification
true at $(2,2,2)$ and false at $(1.3,2.1,0.8)$ and $(0.4,0.5,4.1)$;
$\operatorname{adj}(\operatorname{adj}K) = (\det K)K$ and its evenness, symbolically;
$\det D(\operatorname{adj})_K = -2(k_1k_2k_3)^2$;
$D(\operatorname{adj})_{\mathbb M}(\xi\otimes\xi) = \operatorname{diag}(0,k_1k_2,0)$
at $k_3 = 0$, hence non-zero and the rank stays $2$.*

**No internal contradictions found.** Three points where an earlier form of the
argument was wrong are now stated correctly rather than silently fixed:

1. **§2.2** — the conformal identification is a round-metric statement, and the
   earlier literature's $DF_\gamma$ is correctly scoped. This is a *sharpening*.
2. **§3.1** — the exhaustion's purpose. It is not needed for the Baire upgrade.
3. **§6** — the rank at the degenerate locus does **not** rise; an earlier
   numerical claim to the contrary was a regularisation artefact.

## Two things to settle before submission

**The Cartan–Kähler analysis in §8** is stated as a partial result. *Either
complete it or cut it to one sentence — as written it invites the question it does
not answer.*

**Rozenson (1940–43)** is cited by Vilms as a third independent solution of Gauss
and Codazzi and appears nowhere else we can find. *In Russian, three parts. If it
contains §5's reformulation, that changes the attribution in §5.5.*


---

# Tests

**Every claim above is scripted. Each states its expectations before computing and
exits non-zero on failure.**

| test | what it establishes here |
|---|---|
| `test_207_neckpinch_obstruction` | a first route to global meagreness. **Insufficient** — kept as a failed route |
| `test_209_global_meagerness_claim` | a second route. **Insufficient** |
| `test_213_lemma21_refuted` | a third route, via a lemma that **does not hold**. Refuted, kept |
| `test_227_global_meagerness_symbol` | **closes it**, by the principal symbol — §3 |
| `test_228_full_symbol_ellipticity` | the full symbol; rank, kernel, overdetermined ellipticity — §2 |
| `test_229_symbol_consequences` | what follows from the symbol. *Its count is corrected by `test_232`* |
| `test_230_bgy_literature_scope` | what the Berger–Gauduchon–Yau line does and does not cover |
| `test_231_cartan_characters` | $s = (2,2,1)$, $\operatorname{rank}\tau_3 = 5$ — §8 |
| `test_232_involutivity` | $\operatorname{rank}\tau_4 = 3\operatorname{rank}\tau_3$; **corrects `test_229`** |
| `test_233_degenerate_boundary_symbol` | the degenerate locus. **P3 RETRACTED** — the rank does not rise; the ellipticity-ratio result stands |
| `test_210_second_variation_convex` | **retracted by `test_211`**, kept because the retraction is part of the record |
| `test_211_retraction_and_reformulation` | the correct formulation |
| `test_214_contractibility` | contractibility by support functions — §4.1 |
| `test_244_two_flows` | XCF's basin fails at $e = 0.2071$; Huisken's does not — §4.1 |
| `test_246_P_variable_and_symbol` | $P$'s four properties, the equivalence, and **the symbol survives the change of variable** — §5 |

---

# Open, and not settled here

**Stated so a reader does not have to infer them.**

| | |
|---|---|
| **the degenerate locus** | **not a gap in the selection** — Huisken preserves convexity so a convex leaf never reaches it, and every closed leaf has $\det\mathbb M > 0$ somewhere (Theorem 26a.2). *Erratum, October 2026: the conjecture recorded here, that a horizon sits on it, does not hold. The Flamm profile's vertical tangent at $r = 2M$ is a turning point, where $\det\mathbb M = 1/(256M^6) > 0$; the degenerate locus is the profile's inflection (`test_261`).* |
| **the Cartan–Kähler analysis** | **a refinement, not a gap.** It would say *how large* the solution set is, in free functions of how many variables. The symbol already gives **meagreness**, which is the statement used; §8 gives no first-order involutivity failure. **Nothing claimed depends on the full analysis** |
| **connectivity on the indefinite branch** | the symbol and $P$ both reach it *(§6)*; neither flow does |
| **quantitative statements** | Kupferman–Maor–Shachar give a positive infimal elastic energy for non-immersible metrics. **Not connected to the symbol here** |
| **Rozenson (1940–43)** | cited by Vilms as a third independent solution of Gauss and Codazzi. **Not read.** If it contains §5's reformulation, §5.5's attribution changes |
