# The thermodynamics of the quermassintegral ladder

**Paper 10. Draft 1, September 2026.** *(Companion to Paper 9.)*

---

## Abstract

The four quermassintegrals of a convex body in flat four-space are related by a
chain rule under normal displacement. We show that this chain rule is the first
law of thermodynamics. Taking the area law and the surface-gravity temperature as
inputs, the internal energy obtained by integrating $T\,dS$ lands exactly on the
Einstein–Hilbert rung; the free energy $E - TS$ equals the intrinsic
Einstein–Hilbert action of the boundary metric, so the factor of two between them
is a Legendre transform; and the temperature is reproduced independently by the
ladder as a ratio of consecutive rungs, with the topological rung in the
numerator. The second law is a classification theorem of convex geometry — every
rung is non-decreasing under outward displacement, by monotone Hadwiger. The
ladder carries an equation of state $w = -1/3$, which is the curvature
contribution of a closed universe. Finally, the identification of the free energy
with the Einstein–Hilbert rung holds **if and only if** the body is a ball, and
the failure is precisely the Alexandrov–Fenchel deficit: thermodynamic
consistency selects the round sphere.

---

## 1. The ladder and its chain rule

For a closed convex hypersurface $\Sigma\subset E^4$ bounding a body $\Omega$,
write $W_k = \int_\Sigma\sigma_k(K)\,dV$. On the round sphere of radius $a$:

| $k$ | $W_k$ | term of the action |
|---|---|---|
| 0 | $2\pi^2a^3$ | volume / cosmological |
| 1 | $6\pi^2a^2$ | Gibbons–Hawking–York |
| 2 | $6\pi^2a$ | Einstein–Hilbert |
| 3 | $2\pi^2$ | Gauss–Bonnet $= 2\pi^2\chi$ |

*Paper 9 establishes the identification, the parity grading, and that these are
the coefficients of the Steiner polynomial of the normal displacement.*

The chain rule is

$$\boxed{\frac{d}{da}W_k \;=\; (k+1)\,W_{k+1}.}$$

**It holds for any convex body, not only the round one:** outward displacement
sends every principal radius $\lambda_i \to \lambda_i + \delta$, so the relation is
pointwise in the eigenvalues.

## 2. Two inputs

**The area law.** $S = W_1/4G$. The $k=1$ rung is the area of $\Sigma$, and the
Bekenstein–Hawking form assigns an entropy $A/4G$.

**The surface-gravity temperature.** $T = \kappa/2\pi$ with $\kappa = 1/a$ on the
round leaf.

*Both are standard. Neither is derived here. §5 shows that the temperature is not
in fact independent of the ladder.*

## 3. The first law is the chain rule

Integrating,

$$E \;=\; \int T\,dS \;=\; \int \frac{1}{2\pi a}\,\frac{d}{da}\Big(\frac{3\pi^2a^2}{2}\Big)\,da \;=\; \frac{3\pi a}{2}.$$

$$\boxed{E \;=\; \frac{W_2}{4\pi}.}$$

> **The energy lands exactly on the Einstein–Hilbert rung.** *Nothing required the
> integral to produce a ladder element — it could have been any function of $a$.*

And $dE = T\,dS$ then holds exactly.

### 3.1 What is and is not content here

**Not content.** In Planck units the scalings are forced by dimensions:
$S \sim a^2$, $T \sim a^{-1}$, $E \sim a$, so $dE = T\,dS$ is dimensionally
automatic up to a constant.

**Content, and there are three pieces:**

1. **$E$ lands on a RUNG.** The integration could have produced any multiple of
   $a$; it produced $W_2/4\pi$.
2. **$T$ is reproduced independently** — §5.
3. **The role assignment is forced, not chosen.** Entropy is the area rung because
   the area law says so; energy is the Einstein–Hilbert rung because that is what
   $\int T\,dS$ gives.

## 4. The free energy is the Einstein–Hilbert action, and $E = 2F$

$$F \;=\; E - TS \;=\; \frac{3\pi a}{2} - \frac{1}{2\pi a}\cdot\frac{3\pi^2a^2}{2} \;=\; \frac{3\pi a}{4} \;=\; \frac{W_2}{8\pi G}.$$

> **The intrinsic Einstein–Hilbert action of the boundary metric is the FREE
> ENERGY, not the energy.**

**And $TS = F$ here**, so $E = F + TS = 2F$.

> ### The factor of two is the Legendre transform.

**This is the standard Euclidean relation.** Gibbons–Hawking: the Euclidean
gravitational action is $\beta F$. For Schwarzschild $I_E = \beta M/2$, giving
$F = M/2$ and $E = 2F = M$. *Our ladder produces the same structure with no black
hole present — a round leaf, its quermassintegrals, and the chain rule.*

### 4.1 🔴 A naming hazard

**Two different objects are both called "the Einstein–Hilbert action":**

| | value |
|---|---|
| **the GHY boundary term of the 4D action** (Paper 9, §2) | $W_1/8\pi G = 3\pi a^2/4G$ |
| **the intrinsic EH action of the 3-metric** | $W_2/8\pi G = 3\pi a/4G$ |

**They differ by a factor of $a$. $F$ equals the second.** *Both are correct
objects; the phrase is not, and neither paper uses it unqualified.*

### 4.2 🔴 And a second one: Brown–York

The total mean curvature integral $W_1$ appears in the definition of the
**Brown–York** and **Liu–Yau** quasilocal masses. Here it is the **entropy**.

**The resolution:** $E_{BY} = \tfrac{1}{8\pi}\oint(k - k_0)$, where $k_0$ is the
reference — the same surface embedded in flat space. **Our leaf is already in flat
space, so $k_0 = k$ and $E_{BY} = 0$.** *No contradiction. The leaf bounds a flat
region and carries no quasilocal mass; its thermodynamic energy $E = W_2/4\pi$ is
a different quantity.*

## 5. The temperature is a ratio of consecutive rungs

$T$ was put in as an input. **The ladder produces it.**

$$\frac{dS}{da} = \tfrac14\frac{dW_1}{da} = \frac{W_2}{2},
\qquad
\frac{dE}{da} = \tfrac1{4\pi}\frac{dW_2}{da} = \frac{3W_3}{4\pi}\ \ \text{— CONSTANT,}$$

so

$$\boxed{T \;=\; \frac{dE/da}{dS/da} \;=\; \frac{3W_3}{2\pi W_2} \;=\; \frac{1}{2\pi a} \;=\; \frac{\kappa}{2\pi}.}$$

> **The topological rung divided by the Einstein–Hilbert rung — and it equals the
> temperature the surface gravity gives, by a completely different route.**

**And $W_3 = 2\pi^2\chi$ always, so $T = 3\pi\chi/W_2$ for any convex body.** *The
numerator of the temperature is a topological invariant and cannot vary.*

### 5.1 The four rungs are the four thermodynamic quantities

| rung | parity | role |
|---|---|---|
| $W_0$ volume | even | the enclosed volume |
| $W_1$ area / GHY | **odd, boundary** | **entropy** $S = W_1/4G$ |
| $W_2$ Einstein–Hilbert | even, bulk | **free energy** $F = W_2/8\pi G$; $E = 2F$ |
| $W_3$ Gauss–Bonnet | **odd, integer** | sets $T = 3W_3/2\pi W_2$ |

**The Legendre transform $E - TS - F = 0$ is exact.** *And the parity grading of
Paper 9 maps onto the thermodynamic roles — a grading derived from the behaviour
of $\sigma_k$ under $K\to-K$, long before any thermodynamics.*

### 5.2 The remaining chain-rule step

$$\frac{d}{da}W_2 = 3W_3 \quad\Longrightarrow\quad \frac{dE}{da} = \frac{3\chi}{2} \ \ \text{— CONSTANT.}$$

> **The energy grows linearly in the displacement at a rate fixed by the Euler
> characteristic.**

All three steps now read: $d/da(W_0) = W_1$ is geometric; $d/da(W_1) = 2W_2$ is
the first law; $d/da(W_2) = 3W_3$ is the topological rate.

## 6. The second law is monotone Hadwiger

**Monotone Hadwiger** classifies the monotone rigid-motion-invariant valuations on
convex bodies as the **nonnegative** combinations of intrinsic volumes. Outward
displacement grows the body, so every rung is non-decreasing:

$$\frac{d}{da}(W_0,W_1,W_2,W_3) \;=\; (6\pi^2a^2,\ 12\pi^2a,\ 6\pi^2,\ 0) \;\ge\; 0.$$

> ### The second law is a classification theorem of convex geometry.

*Not dynamics, not a computation. And the chain rule makes it immediate, since
every $W$ is nonnegative.*

### 6.1 Huisken's flow decreases the area. It is not a violation.

Huisken's volume-preserving mean curvature flow **preserves the enclosed volume
and decreases the area**, so it decreases $S$.

> **Huisken is not time evolution. The displacement is.**

| | volume | area | is it time? |
|---|---|---|---|
| **the displacement** | **increases** | increases | **yes** |
| Huisken's flow | **preserved** | decreases | **no** |

**They are orthogonal by construction:** the displacement changes the volume
($dW_0/da = W_1 > 0$); Huisken preserves it. *The flow is a deformation at fixed
volume, used to prove the round sphere is an attractor — a homotopy, not a
history.*

## 7. The equation of state

$$p = -\frac{dE/da}{dV/da} = -\frac{1}{4\pi a^2},
\qquad
\rho = \frac{E}{V} = \frac{3}{4\pi a^2},$$

$$\boxed{w \;=\; \frac{p}{\rho} \;=\; -\frac{3W_3W_0}{W_1W_2} \;=\; -\frac13 \quad\text{exactly.}}$$

**A ratio of rungs, and the exact boundary of acceleration.**

### 7.1 What $w = -1/3$ is

A fluid with equation of state $w$ scales as $\rho \sim a^{-3(1+w)}$:

| $w$ | $\rho\sim$ | |
|---|---|---|
| $0$ | $a^{-3}$ | matter |
| $1/3$ | $a^{-4}$ | radiation |
| **$-1/3$** | **$a^{-2}$** | **curvature** |
| $-1$ | $a^{0}$ | cosmological constant |

**And $\rho = 3/4\pi a^2 \sim a^{-2}$.**

> **$w = -1/3$ is the curvature contribution of a closed universe.**

*It should be: $E$ and $V$ here are pure geometry of a round $S^3$, so their
equation of state is the curvature term. **This is a consistency check, not a
prediction** — a closed universe has a curvature term with $w=-1/3$, and the
ladder reproducing it is what it should do.*

**It is not a dark-energy claim.** *Dark energy is $w \approx -1$ and belongs to
the $a_0$ heat-kernel coefficient, a different quantity in a different expansion.
There is nothing here to compare with it.*

## 8. Thermodynamic consistency selects the round sphere

Everything above was computed on the round leaf. **The roles do not all survive
deformation, and the way they fail is the result.**

**What is general.** The chain rule holds for any convex body (§1). So does
$T = 3\pi\chi/W_2$, since $W_3 = 2\pi^2\chi$ always. And $S = W_1/4G$ is a
definition.

**What is not.** Writing $F = E - TS$ with these and asking when it equals
$W_2/8\pi G$:

$$\boxed{F = \frac{W_2}{8\pi G} \iff W_2^2 = 3\,W_1W_3.}$$

### Theorem 8.1

*$W_2^2 = 3W_1W_3$ holds if and only if the body is a ball.*

This is the equality case of the **Alexandrov–Fenchel** inequality in the
labelling $W_k = \int\sigma_k$. We verify the direction and the equality case on
an explicit non-round body: the Minkowski sum of a ball of radius $r$ with a
segment of half-length $t$, whose rungs are elementary Steiner derivatives of

$$\mathrm{Vol}(\delta) = \tfrac{\pi^2}{2}(r+\delta)^4 + \tfrac{8\pi t}{3}(r+\delta)^3.$$

$$\boxed{W_2^2 - 3W_1W_3 \;=\; 64\pi^2t^2 \;\ge\; 0,}$$

**strictly positive for $t>0$ and zero exactly at $t=0$ — the ball.**

Hence

$$F - \frac{W_2}{8\pi G} \;=\; \frac{W_2^2 - 3W_1W_3}{8\pi W_2} \;\ge\; 0.$$

> ### The free energy exceeds the Einstein–Hilbert rung on every non-round convex body, and they coincide only on the sphere.

### 8.1 A third route to the round sphere

The companion mathematics paper gives two: the exclusion atlas, and the
isoparametric classification. **This is a third, and it is thermodynamic.**

> **The round leaf is the unique convex body whose free energy equals its
> Einstein–Hilbert rung.**

**Alexandrov–Fenchel is cited, not proved here.** *The explicit body verifies
the direction and the equality case, not the general statement. And the factor $3$
is our labelling — the published inequality absorbs binomial factors, and any
quoted form must be converted first.*

### 8.2 The inequalities are the classical ones

Brendle, Hung and Wang's Minkowski-type inequality reads, in our labels,

$$W_1 \;\ge\; 3\,W_3^{1/3}W_0^{2/3},$$

**with equality on the sphere — verified.** *A different inequality from
Theorem 8.1, in the same family, with the same equality case.*

## 9. Relation to existing work

**Ge, Wang and Wu** define a Gauss–Bonnet–Chern mass from the Lovelock densities
and prove positive-mass and Penrose inequalities, using Alexandrov–Fenchel as a
tool inside the proof.

> **Their object is a limit at infinity on an asymptotically flat manifold, built
> from intrinsic Lovelock densities. Ours is a compact body in flat space, built
> from the second fundamental form. And they use Alexandrov–Fenchel to BOUND a
> mass from below; we use its EQUALITY CASE to SELECT a geometry.**

*The overlap is real — same inequality, same family of objects, and they are
explicitly motivated by Lovelock gravity. The claims are different.*

**Jacobson and Satz** show that the bulk Einstein–Hilbert and boundary
Gibbons–Hawking terms renormalize differently: *non-minimal couplings affect the
bulk but not the boundary couplings.* **That is the parity grading of Paper 9 seen
from the renormalization side**, and it is why the entropy — a boundary
quantity — behaves differently from $G$, a bulk coupling.

## 10. Summary

1. the chain rule $d/da(W_k) = (k+1)W_{k+1}$ **is the first law**, applied between
   $k=1$ and $k=2$;
2. the energy lands on the Einstein–Hilbert rung, and the **free energy** equals
   the intrinsic Einstein–Hilbert action, so $E = 2F$ is a **Legendre transform**;
3. the **temperature is $3W_3/2\pi W_2$** — the topological rung over the
   Einstein–Hilbert rung — reproduced independently of the surface gravity;
4. the **second law is monotone Hadwiger**, and Huisken's flow does not violate it
   because it is not time evolution;
5. the equation of state is $w = -1/3$, **the curvature contribution of a closed
   universe**, and not a dark-energy claim;
6. and **thermodynamic consistency holds if and only if the body is a ball** — the
   Alexandrov–Fenchel equality case.

---

## References to assemble

Bekenstein; Hawking · Gibbons–Hawking · Hadwiger; **monotone Hadwiger** ·
**Schneider**, *Convex Bodies*, CUP 2014 · Alexandrov; Fenchel ·
**Brendle–Hung–Wang**, arXiv:1209.0669 · **Ge–Wang–Wu**, arXiv:1211.3645, Adv.
Math. **266** (2014) · **Jacobson–Satz**, arXiv:1308.2746 · **Huisken**, J. Reine
Angew. Math. **382** (1987) 35–48 · Brown–York; Liu–Yau · Gauss–Bonnet–Chern.

---
---

# DRAFTING NOTES

## Self-consistency check

*Re-verified before writing:* the chain rule for all three steps; $S = 3\pi^2a^2/2$;
$T = 1/2\pi a$; the energy $\int T\,dS = 3\pi a/2$, equal to $W_2/4\pi$; the free
energy $E - TS = 3\pi a/4$, equal to $W_2/8\pi G$; $TS = F$ hence $E = 2F$; $T = 3W_3/2\pi W_2 = 1/2\pi a$ matching the
surface gravity; $dE/da = 3\pi/2$ constant; $p = -1/4\pi a^2$, $\rho = 3/4\pi a^2$,
$w = -1/3$, and $w = -3W_3W_0/W_1W_2$ identically; all four rung derivatives
nonnegative; the capsule deficit $64\pi^2t^2$ and its vanishing on the sphere;
and the two competing "Einstein–Hilbert action" values, $3\pi a^2/4G$ and
$3\pi a/4G$.

**No internal contradictions found.** Three points where an earlier internal
account was imprecise are stated correctly here:

1. **§4** — the factor of two is the Legendre transform, not an unexplained
   constant. An earlier note flagged it as a discrepancy.
2. **§6.1** — Huisken decreasing the area is not a second-law violation.
3. **§7.1** — $w = -1/3$ is the curvature term. *An earlier note said "do not
   compare to dark energy"; the correct statement is that there is nothing to
   compare.*

## Three things to settle before submission

**§8's normalisation.** *Either convert $W_2^2 = 3W_1W_3$ to the published
Alexandrov–Fenchel normalisation and cite precisely, or state explicitly that it
is our labelling of a known result. As written it is the latter but could be read
as the former.*

**§2's inputs.** *The area law is assumed. Whether it can be derived here — as the
entanglement entropy of the field that induces $G$ — belongs to Paper 11, and this
paper should say so rather than leave it looking like an unexamined assumption.*

**§9's contrast with Ge–Wang–Wu** is the paragraph most likely to be challenged.
*It should be checked against their paper directly by a reader, not taken from
this summary.*


---

# Tests

| test | what it establishes here |
|---|---|
| `test_191_ghy_k1_rung` | the $k=1$ rung is the Gibbons–Hawking–York term — §1 |
| `test_206_gate_is_euler_characteristic` | $\int\sigma_3 = 2\pi^2\chi$, which is why the temperature's numerator cannot vary — §5 |
| `test_212_T2m_is_lovelock` | the rungs are the Lovelock terms — §1 |
| `test_216_xcf_route_to_W3` | an independent route to the top rung |
| `test_218_horizon_cap_general` | **the cap identity** — the surface-gravity temperature of §2 |
| `test_219_nothing_closes_and_horizon` | what closes at a horizon |
| `test_236_nine_quarters_control` | a control on the $9/4$ coincidence. **A null result, kept** |
| `test_244_two_flows` | Huisken against the cross curvature flow — §6.1 |
| `test_247_first_law` | **$\int T\,dS$ lands on the Einstein–Hilbert rung** — §3 |
| `test_248_legendre` | **$E = 2F$ is the Legendre transform**; four rungs, four potentials — §4 |
| `test_249_thermodynamic_selection` | **Alexandrov–Fenchel selection**, deficit $64\pi^2t^2$ — §8 |
| `test_252_second_law` | **monotone Hadwiger**, and why Huisken is not a violation — §6 |
| `test_253_entanglement_and_eos` | the area law as a consequence; $w = -1/3$ — §2, §7 |
| `test_254_both_gates` | **$w = -1/3$ is the curvature term**; the two ladders — §7 |

---

# Open, and not settled here

| | |
|---|---|
| **Alexandrov–Fenchel** | §8 verifies the equality case on one body. The general inequality is **cited, not proved** |
| **the normalisation** | $W_k = \int\sigma_k$ is this paper's. Any inequality quoted from the published literature must be converted first |
| **the area law** | assumed in §2. It is **derived** as entanglement entropy in the companion paper on the measure, and that derivation is **scoped to the static leaf** |
| **the contrast with Ge–Wang–Wu** | §9 states it. A reader should check it against their paper directly |
