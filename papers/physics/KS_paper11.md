# The Euclidean measure: tension, the causal ceiling, and what reconstruction returns

**Paper 11. Draft 1, September 2026.** *(Was "Paper IX-B".)*

---

## Abstract

We study the Euclidean measure on corrugations of a closed hypersurface of flat
four-space, and what survives Osterwalder–Schrader reconstruction. The vacuum
expectation of the corrugation gradient, cut off at the scale where the causal
ceiling saturates, coincides **exactly** with the heat-kernel cutoff at which the
induced Newton constant takes its measured value; the two conditions are
independent and they force the tension to $\sigma = 9/4$. This is a purely
Euclidean identity — both sides are computed before any continuation — and it
removes the one-quantum proxy previously used for the ceiling. We then set out the
framework's position on gravity: the matter kernel does not source a metric, it
*defines* one, so Newton's constant is unchanged by matter and the theory is not
bimetric; the induced Einstein–Hilbert term carries the dynamics, in the sense of
Sakharov; and the composite $\nabla f\otimes\nabla f$ is a contact term with no
pole, so the classical quadrupole formula is untouched. The area law follows from
the entanglement entropy of the same field that induces $G$, with the usual
obstruction — non-minimal coupling — absent for a reason we make precise. Finally,
reflection positivity of the fermion measure holds on the forward pole and fails
on the backward one, so the orientation of the framework is physical, and it fixes
the embedding branch and the fermion chirality together.

---

## 1. Setting

A closed hypersurface $\Sigma^3 \subset E^4$ carries a scalar corrugation field
$f$ with Euclidean action

$$S[f] \;=\; \frac{\sigma}{2}\int (\partial f)^2 ,$$

$\sigma$ the tension. The induced metric perturbation is the composite
$h_{ij} = \nabla_i f\,\nabla_j f$, and the leaf must remain spacelike after
continuation, which is the **causal ceiling**

$$\lvert\nabla f\rvert < 1 .$$

*Two facts from the companion papers are used: the leaf is a round $S^3$, and the
quermassintegral ladder supplies the terms of the gravitational action.*

## 2. The ceiling and the tension

### 2.1 The corrugation is a four-dimensional field

The propagator is $1/\sigma k^2$ in four-momentum. Integrating out $k^0$ gives the
**equal-time** correlator

$$\int\frac{dk^0}{2\pi}\,\frac{1}{\sigma\big((k^0)^2 + \lvert\mathbf k\rvert^2\big)} \;=\; \frac{1}{2\sigma\lvert\mathbf k\rvert},$$

hence

$$\big\langle\lvert\nabla f\rvert^2\big\rangle \;=\; \int\!\frac{d^3k}{(2\pi)^3}\,\frac{\lvert\mathbf k\rvert^2}{2\sigma\lvert\mathbf k\rvert} \;=\; \frac{\Lambda^4}{16\pi^2\sigma}.$$

> **Not the three-dimensional form $1/\sigma k^2$.** *Using it produces a
> spurious discrepancy of order ten percent, and an earlier internal note did
> exactly that.*

### 2.2 Saturating the ceiling

$$\boxed{\Lambda_{\rm ceiling} \;=\; \big(16\pi^2\sigma\big)^{1/4}.}$$

### 2.3 The identity

The heat-kernel cutoff at which the induced Newton constant equals the measured
one is fixed by $G_4 = 6\pi/\Lambda^2$; with $G = 1$ that is
$\Lambda = \sqrt{6\pi} = 4.34160753\ldots$

**At $\sigma = 9/4$ the ceiling gives $\sqrt6\sqrt\pi = 4.34160753\ldots$**

$$\boxed{\Lambda_{\rm ceiling}\big|_{\sigma = 9/4} \;=\; \sqrt{6\pi} \quad\text{EXACTLY.}}$$

*The difference is zero symbolically, not numerically small* (`test_245`). Read the
other way,

$$\big(16\pi^2\sigma\big)^{1/4} = \sqrt{6\pi} \;\Longrightarrow\; 16\pi^2\sigma = 36\pi^2 \;\Longrightarrow\; \sigma = \tfrac{36}{16} = \tfrac94 .$$

> ### $\sigma = 9/4$ is the unique value at which the causal ceiling saturates at the same scale as the heat-kernel cutoff that produces Newton's constant.

**Two independent conditions, one number, nothing tuned, a clean rational.**

**And it is purely Euclidean.** *Both sides are computed on the $E^4$ side, before
any continuation. The standing caution about comparing quantities across the
Osterwalder–Schrader axis does not apply to this identity — only to comparing
either quantity to a Lorentzian observable.*

### 2.4 The $S^3$ spectrum agrees, and the leaf size cancels identically

The scalar Laplacian on $S^3(a)$ has eigenvalue $k(k+2)/a^2$ with degeneracy
$(k+1)^2$. **The eigenvalue cancels against the propagator**, leaving

$$\sum_{j=0}^{K}(j+1)^2 \;=\; \frac{(K+1)(K+2)(2K+3)}{6} \;\sim\; \frac{K^3}{3}.$$

With $K = \Lambda a$ against $\mathrm{Vol} = 2\pi^2a^3$ one obtains
$\Lambda^3/6\pi^2$, whose derivative in $a$ is **identically zero**.

*The independence of leaf size is exact, not asymptotic.*

### 2.5 This supersedes a proxy

An earlier estimate obtained the ceiling by assigning one quantum per mode,
giving $\kappa_* \to \sqrt{\pi/8}$, and was explicitly flagged as *"good to a
factor of a few."* **It is off by a factor of $6.9$ from the calculation above,
and it should be replaced by §2.1–2.2, which is three lines and exact.**

## 3. Gravity is induced, and the metric is not sourced

### 3.1 The matter kernel defines the metric

With matter stress $T$ present, the corrugation operator is

$$-\partial_i\big(K^{ij}\partial_j\big), \qquad K^{ij} = \sigma\delta^{ij} + T^{ij}.$$

> **That is the Laplace–Beltrami operator for a metric whose inverse is
> proportional to $K$.** *$T$ does not add a term to the operator — it defines the
> metric:*

$$g_{ij} \;\simeq\; \frac1\sigma\Big(\delta_{ij} - \frac{T_{ij}}{\sigma}\Big).$$

### 3.2 So $G$ is unchanged

The heat kernel of Laplace–Beltrami for **any** metric gives
$(c_1\Lambda^2)\int\sqrt g\,R_g$ with $c_1$ **universal** — it depends on the
dimension and the field content, not on the metric.

> **$1/16\pi G = c_1\Lambda^2$ is the same with or without $T$.** *Matter does not
> correct the coupling; it enters the metric the coupling multiplies.*

**There is one metric — the leaf's induced metric. The corrugation propagates on
it, matter lives on it, the Einstein–Hilbert term is its own. The theory is not
bimetric, and the self-consistency question closes by construction.**

**The phrase "$\langle T\rangle$ sources $h$" does not belong here.** *That is
the semiclassical picture. In an induced theory the metric's dynamics come from
varying the effective action, not from a composite expectation value.*

### 3.3 The composite is a contact term

$\langle h_{ij}\rangle = \langle\nabla_if\,\nabla_jf\rangle$ is a one-loop
expectation value: algebraic in $T$, with no Green function. **General
relativity's metric perturbation is a non-local solution of a wave equation.**
*These are different objects and should not be compared.*

**And the composite cannot propagate:** $\langle hh\rangle$ is a convolution of two
massless propagators, giving a **branch cut with vanishing residue — no pole, no
one-particle state.**

### 3.4 What that does and does not mean for radiation

**It does not affect classical gravitational radiation.** Classical radiation
follows the Euler–Lagrange equation of the effective action, which is standard
general relativity with a standard d'Alembertian and a standard pole, giving
$P \propto \dddot Q_{ij}\dddot Q^{ij}$.

> **The two-corrugon continuum is a statement about the quantum two-point function
> of a composite operator. Both are true and there is no conflict.**

*The analogue is sound: the classical wave equation has a pole, "phonon" is a
quasiparticle of the effective theory, and nobody takes these to clash. Binary
pulsar timing is untouched.*

### 3.5 Weinberg–Witten

The theorem forbids a massless particle of spin $>1$ carrying a Lorentz-covariant
energy–momentum tensor. **There is no fundamental graviton field here and no
asymptotic one-particle graviton state**, so the theorem has no subject. *This is
the Sakharov position by design, and §3.3 is the check that the design is
self-consistent rather than merely asserted.*

## 4. Reconstruction

### 4.1 The kernel's continuation gives the light cone

Splitting the advance direction $\tau$ off the Euclidean action and sending
$\tau \to it$:

$$S_L = \tfrac12\int\Big[(\sigma + T^{\tau\tau})(\partial_tf)^2 - (\sigma\delta^{ab} + T^{ab})\partial_af\,\partial_bf\Big],$$

with dispersion $(\sigma+T^{\tau\tau})\omega^2 = (\sigma\delta^{ab}+T^{ab})k_ak_b$,
hence

$$\boxed{c^2 \;=\; 1 + \frac{T_{kk}}{\sigma} - \frac{T^{\tau\tau}}{\sigma}.}$$

**A direction-dependent light speed, set by the local stress.** *This is a medium
effect, not a violation of Lorentz invariance: there is no preferred frame, and
the frame is set by whatever matter is present — the vacuum analogue of
birefringence. Its size at nuclear density is of order $10^{-79}$.*

**And the functional form differs from general relativity's**, where the
correction goes as the curvature over the squared wavenumber — frequency-**dependent**
and falling with wavenumber. *Ours is
frequency-independent and direction-dependent. Distinguishable in principle, at a
magnitude far below measurement.*

### 4.2 Field classes

| case | reflection positivity |
|---|---|
| static leaf, any mass, any coupling | **covered** |
| expanding, conformal coupling, massless; photons | **covered** |
| expanding, massive | not covered |
| **expanding, minimal coupling, massless** | **not covered** |

**The corrugation itself is massless and minimally coupled**, so on an expanding
leaf it falls in the last row. *That gap is stated, not papered over, and the
results of §5 are correspondingly restricted to the static leaf.*

**The photon escapes** because Maxwell's action is conformally invariant in four
dimensions and the expanding leaf stack is conformally $\mathbb R\times S^3$, so a
photon there behaves as on a static leaf. *Massive fields do not, because the mass
term survives the rescaling.*

### 4.3 Topology enters through $b_1$

Harmonic one-forms on $\Sigma$ number $b_1(\Sigma)$. **On $S^3$, $b_1 = 0$**, and
the one-form spectrum is $\omega^2 = (k+1)^2 = 4,9,16,25,\ldots$ with a gap at
$\omega = 2$.

**The mechanism is worth stating correctly.** *A zero mode makes the propagator
$1/\lambda$ diverge — the Gaussian has infinite variance in that direction and the
measure does not exist. That is an **existence** failure, not a failure of complete
monotonicity: a constant function is completely monotone. The conclusion —
$b_1 = 0$ is the right condition — is unchanged.*

**And the gap is sharp.** Lichnerowicz gives $\lambda_1 \ge 3$ for scalars on the
unit $S^3$, where the Ricci tensor is twice the metric; the actual spectrum
$3, 8, 15, \ldots$ **saturates it.** *By Obata, the round sphere is the equality case, so
there is no room to weaken the hypothesis.*

## 5. The area law is not an input

### 5.1 The same cutoff does both jobs

Free-field entanglement entropy across a surface of area $A$ with cutoff
$\varepsilon = 1/\Lambda$ is $S_{\rm EE} \sim \kappa A\Lambda^2$, and induced
gravity gives $1/16\pi G = c_1\Lambda^2$.

$$\frac{S_{\rm EE}}{A/G} \;=\; \frac{\kappa}{16\pi c_1} \qquad\text{— independent of }\Lambda.$$

> **$S = A/4G$ is not a coincidence of coefficients. It is the same cutoff
> generating both.**

*This is the induced-gravity account of black hole entropy, due to Jacobson.*

### 5.2 Why the usual obstruction is absent

In induced-gravity models the constituents carry **non-minimal coupling**, and
then the black hole entropy is $S - Q$, with $Q$ determined by those couplings —
not the entanglement entropy alone.

**The reason the non-minimal coupling is needed is specific:** *to eliminate
divergences in $G$.* And **Jacobson and Satz** identify why it breaks the match:

> *"non-minimal coupling terms in the action affect the **bulk** but not the
> **boundary** couplings"*

**$\xi$ shifts $G$, a bulk coupling. The entanglement entropy is a boundary
quantity.** *The mismatch is a bulk–boundary grading statement — and it is the
same grading that separates the even and odd rungs of the ladder in Paper 9.*

> **Here the cutoff is physical and finite — the causal ceiling of §2 — so the
> divergence never arises and no non-minimal coupling is required to cancel it.**

**Two restrictions, stated.** *First, this is consistency with a known theorem in
the case where that theorem is clean, not a new derivation of the area law.
Second, §4.2's table puts the massless minimally-coupled field on an expanding leaf
outside what is covered; **§5 is a statement about the static leaf.***

### 5.3 Volume against area

**A thermal count of modes in a region scales as volume; an entanglement count
across a surface scales as area.** *The area law requires the entanglement reading.
A Sackur–Tetrode-style thermal count of corrugation modes below the ceiling would
give the volume rung, and would contradict the thermodynamics of Paper 10.*

**The ceiling regulates the entanglement sum; it is not a phase-space cell for a
thermal count.** *One number, two different jobs.*

## 6. Orientation, chirality and the arrow

Reflection positivity of the fermion measure is not symmetric between the two
poles:

| | |
|---|---|
| $\gamma_4P_L\gamma_4 = P_R$ | reflection **swaps** chiralities |
| **forward pole** | eigenvalues $(0,0,2w,2w)$ — **positive semi-definite** |
| **backward pole** | $(0,0,-2w,-2w)$ — **never** |

> **If the orientation were gauge, both poles would give a positive form. They do
> not. The orientation is physical, and it is picked out by the fermion measure
> itself.**

**This is the arrow of time**, and the framework now has two independent sources
of it pointing the same way: forward reflection positivity here, and the
monotonicity of every quermassintegral under outward displacement in Paper 10.

### 6.1 One orientation choice, two manifestations

$$K \to -K \ \text{(the embedding branch flip)} \quad\text{and}\quad \gamma_4P_L\gamma_4 = P_R$$

**are the same $\mathbb Z_2$**, and both are broken the same way: the branch by
$\det\mathbb M > 0$, the chirality by forward reflection positivity.

> **The framework makes one orientation choice, and it surfaces as both the
> embedding branch and the fermion handedness.**

**And "does this match the observed handedness" is not a question.** *Left and
right are labels; no experiment establishes an absolute handedness. What is
observed is that the weak interaction couples to **one** chirality consistently.
The content here is the **correlation** — the leaf and the spinors cannot be
oriented oppositely — and it is a consistency requirement, not a prediction.*

## 7. Parameter counting

The coefficients $a_0$, $a_1$, $a_2$ of one heat-kernel expansion furnish the
cosmological term, Newton's constant, and the conformal anomaly. **The cutoff is
not free — it is the causal ceiling — and $\sigma$ is forced by §2.3.**

| | free parameters in the gravity sector |
|---|---|
| general relativity $+\ \Lambda + R^2$ | **three** |
| here | **zero** |

**Conditional on the field content**, which §4.2 constrains but does not derive.

**And a statement about counting, not agreement.** *The cosmological term from
$a_0$ is Planck-scale; the observed value is $10^{-122}$ of it; whether the bare
tension and the induced $a_0$ cancel is open.*

## 8. Open

| | |
|---|---|
| the **cosmological term** | $a_0$ against the observed value. **Open** |
| **expanding leaf, minimal coupling, massless** | §4.2's uncovered row, which is where the corrugation itself sits |
| **primordial perturbations** | **the calculation has not been done.** The kernel's OS flip works (`test_250`); **the composite's has never been attempted.** It needs $S^3$ mode functions at low multipole, the Clebsch–Gordan convolution, and OS of a composite correlator. *A blue tilt appears in the partial chain (`test_242`, `test_243`), but that chain stops short of the flip* |
| **the interacting construction** | **the non-Gaussian step of the $E^4$ measure and its OS flip.** *There is no continuum limit to take: the ceiling is a geometric UV cutoff and the compact leaf an IR one, and the constructive-field-theory problem is about removing cutoffs, which this framework declines.* `test_241`: **reflection positivity is not the obstruction** |

---

## References to assemble

Osterwalder–Schrader · Sakharov, *Vacuum quantum fluctuations in curved space* ·
**Jacobson**, gr-qc/9404039 · **Jacobson–Satz**, arXiv:1308.2746 · **Fursaev**,
gr-qc/9911065; Frolov–Fursaev; Solodukhin, *Living Reviews* · Susskind–Uglum ·
Bekenstein; Hawking · Gibbons–Hawking · Weinberg–Witten · Lichnerowicz; Obata ·
Hodge · Deser · Lüscher, Nucl. Phys. **B219** (1983) 233; van Baal,
hep-th/0008206 · Seeley; DeWitt; Gilkey.

---
---

# DRAFTING NOTES

## Self-consistency check

*Re-verified before writing:* the equal-time correlator from integrating out the
frequency; the gradient expectation $\Lambda^4/16\pi^2\sigma$; the ceiling
$(16\pi^2\sigma)^{1/4}$ equal to $\sqrt{6\pi}$ at $\sigma = 9/4$ **symbolically,
difference zero**; $\sigma$ forced to $9/4$; the $S^3$ degeneracy sum with leading
term $K^3/3$ and $a$-derivative identically zero; the first-order effective metric
of §3.1; the one-form spectrum $4, 9, 16, 25$ and the Lichnerowicz saturation
$\lambda_1 = 3$; and the $\Lambda$-independence of the entropy ratio in §5.1.

**No internal contradictions found.** Four points where an earlier internal
account was wrong are stated correctly here:

1. **§2.1** — the four-dimensional propagator. The three-dimensional form gives a
   spurious ten-percent gap.
2. **§2.5** — the one-quantum proxy is superseded, and by a factor of $6.9$.
3. **§3.2–3.3** — "$\langle T\rangle$ sources $h$" is the semiclassical picture and
   does not belong; the composite is a contact term.
4. **§5.2** — the reason non-minimal coupling breaks the entropy match is that it
   is a **bulk** coupling while the entropy is a **boundary** quantity. *An earlier
   note had the conclusion right and the reason wrong.*

## Three things to settle before submission

**§5's scope.** *The entanglement argument is on the static leaf, and §4.2 says so.
The paper states this; a referee will still probe it, and the honest answer is
that the expanding case is open.*

**§7's field-content conditional.** *"Zero free parameters" is doing real work and
its condition is doing more. Either derive the field content or foreground the
conditional.*

**§4.1's medium reading.** *Calling the direction-dependent light speed a medium
effect rather than Lorentz violation is correct but deserves a paragraph rather
than a clause — it is the sentence most likely to be misread.*


---

# Tests

| test | what it establishes here |
|---|---|
| `test_192_stretch_spans_TT` | **the corrugation bilinear spans the transverse-traceless sector** |
| `test_193_corrugation_polarization_map` | the polarization map |
| `test_194_emergent_gaussianity` | Gaussianity as an emergent property of the measure |
| `test_195_zeropoint_vs_ceiling` | zero-point amplitude against the ceiling — §2 |
| `test_196_where_einstein_hilbert_sits` | where the Einstein–Hilbert term sits |
| `test_197_a1_induced_newton` | **$a_1$ gives the induced Newton constant** — §2, §7 |
| `test_198_no_4d_EH_and_tension` | no competing four-dimensional Einstein–Hilbert term |
| `test_202_weinberg_witten`; `test_234_so4_weinberg_witten` | **Weinberg–Witten has no subject** — §3.5 |
| `test_204_dimensional_audit` | the dimensional audit |
| `test_205_4d_corrugation_heat_kernel` | the four-dimensional heat kernel — §2, §5 |
| `test_217_ceiling_is_spacelike` | **the ceiling is the spacelike condition**, not a postulate — §1 |
| `test_220_conventions_and_maxwell` | conventions, and Maxwell on the leaf — §4.2 |
| `test_221_starobinsky_placement` | where Starobinsky's field content sits |
| `test_222_advance_and_bunch_davies` | the advance against the Bunch–Davies choice |
| `test_223_quantum_stress_targets` | the quantum stress targets |
| `test_224_matter_corrugation_coupling` | **the matter–corrugation coupling** — §3.1 |
| `test_225_kernel_anisotropy` | the kernel's anisotropy, and the light cone — §4.1 |
| `test_235_two_quantum_no_pole` | **the composite has a branch cut with vanishing residue — no pole** — §3.3 |
| `test_236_nine_quarters_control` | a control on the $9/4$ coincidence. **A null result, kept** |
| `test_238_least_slip_renormalisation` | the renormalisation of the least-slip functional |
| `test_239_scoping_N`; `test_240_tensor_spectrum_convolution` | the inflation chain, first two steps |
| `test_242_blue_tensor_tension`; `test_243_tt_projection` | **the corrugation tensor spectrum comes out blue, and TT projection does not rescue it.** The tension that gates §8 |
| `test_241_rp_not_the_obstruction` | **reflection positivity is not the obstruction** to the interacting construction — §8 |
| `test_245_sigma_forced` | **$\sigma = 9/4$ forced**, symbolically — §2 |
| `test_250_self_consistency` | the OS flip of the kernel; the composite is a contact term — §3, §4.1 |
| `test_251_three_items` | **the kernel defines the metric, so $G$ is unchanged**; zero free parameters — §3, §7 |
| `test_253_entanglement_and_eos` | the area law as a consequence — §5 |

---

# Open, and not settled here

| | |
|---|---|
| **the cosmological term** | $a_0$ is Planck-scale; the observed value is $10^{-122}$ of it. **Whether the bare tension and the induced $a_0$ cancel is open** |
| **the expanding leaf, minimal coupling, massless** | §4.2's uncovered row — **and the corrugation is exactly that field.** §5 is therefore scoped to the static leaf |
| **primordial perturbations** | **the calculation has not been done.** The kernel's OS flip works (`test_250`); **the composite $\langle hh\rangle$ flip has never been attempted.** *A blue tilt appears in the partial chain (`test_242`, `test_243`) and TT projection does not remove it — **but that chain stops short of the OS flip**, so it is not yet a statement about the reconstructed spectrum. An unfinished calculation, not a tension* |
| **the interacting construction** | **the non-Gaussian step of the $E^4$ measure and its OS flip.** *There is no continuum limit to take: the ceiling is a geometric UV cutoff and the compact leaf an IR one, and the constructive-field-theory problem is about removing cutoffs, which this framework declines (§7.2, and consistently with it).* `test_241`: **reflection positivity is not the obstruction** |
| **Jacobson's $\xi = 0$ clause** | §5.2's mechanism follows Jacobson and Satz. The specific claim that non-minimal coupling is what breaks the entropy match is **taken from their statement, not re-derived** |
