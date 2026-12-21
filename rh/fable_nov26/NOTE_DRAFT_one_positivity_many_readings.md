# One positivity, many readings: the Riemann criteria on the $S^3$ stack

*Skeleton, 15 November 2026. Not canon, not submitted, nothing here is in the archive. Written so Jay can see
how much is solid before deciding whether to write it up.*

**Status tags.** **[G `script`]** gated in the running folder's scripts. **[C §]** canon, derivation v4.
**[Mem]** a theorem quoted from memory: a source must be read before the note relies on it. **[Model]** a model
of this session, not canon. **[Reading]** an interpretation, not a derived statement.

---

## 0. The claim, and what is not claimed
- **Claim.** On the $S^3$ leaf advancing in flat $E^4$, with canon's wall and reflection, the known criteria
  for the Riemann hypothesis are readings of one statement about one object, the lift's response. The
  translations between them are identities on the stack. They hold whether or not the hypothesis is true.
- **Not claimed.** A proof. The one open step (§5) is stated once.
- **Why it is not trivial.** Each criterion's author had to assume a system: an operator, a wall, a
  temperature, an amplitude. Here they are the same system, and none of those is tuned.
- **To do.** Decide the note's scope: a dictionary with gates, or a dictionary plus the new findings of §4.

## 1. The system (all canon)
| piece | canon | to do |
|---|---|---|
| leaf, advance, flat ambient | §1–§4; "the advance is a similarity" (NOTES §12) | cite Laugwitz from the source **[Mem]** |
| reflection $a \mapsto \ell^2/a$ gives $s \leftrightarrow 1 - s$ | **[C Prop. 44.1]** | none |
| wall, ignitions at $\Lambda a = n$, steps $\ln n$ | **[C Prop. 44.3, §62]** | none |
| $\zeta$ in the leaf's spectrum | **[C Prop. 44.2]** | none |
| $\Gamma$ factor as the stage operator's heat trace | **[C §54.4]** | none |
| tilt family: $\ln\xi$ free energy, $s$ conjugate to the lift | **[C §54.6–54.7]** | none |
| the group of the turn: quarter turn = Fourier transform = inversion; comb and Gaussian as its fixed vectors; advance = stretch | **[C §67.8]** already has "$S$ is the OS inversion" on §46's plane; gates **[G `x25`]**; the classical picture **[Mem]** (Weil, Tate) | read a source; say "one element in the group acting on mode profiles", not as maps of $E^4$ |
| the zero's height is its boost energy in the plane of the advance | NOTES §22.1 **[G `x20` H1]**, **[Reading]** | side labels |
| two clocks: advance ($B$, levels) and tilt ($\ln B$, steps) | NOTES §19.3 **[Reading]**, pieces canon's | Jay to confirm the reading; give each line a side label |

## 2. The one object
- **The lift's response,** $\xi'/\xi$, with kernel along the advance
  $$\mu(dv) = \frac{dv}{e^{2v} - 1} + \sum_n\Lambda(n)\,\delta(v - \ln n) \;-\; e^{v}\,dv:\quad\text{pairs + ignitions − continuum.}$$
  **[G `x24` V1–V2; `x23` H1; `x22` E0]**
- $\mu/v$ (without the continuum) is the Lévy measure of the lift. **[G `x24` V2]**
- Pairs: the lift's own oscillator between two leaves: the $n = 1$ term of the two-leaf formula.
  **[G `x24` V3]**, **[C §80.1, §86.3]** (canon carries every level and writes this term out).
- Pairs, integrated: $\tfrac12\ln[(B^2 - 1)/B^2]$, Prop. 44.3's offset, the trivial zeros' term.
  **[G `x24` V4]**; the explicit formula's term is classical **[Mem]**.
- **Pólya's kernel $\Phi$ [C §69.4] is the form's one positive direction:** $P(\Phi, f) = 2A(\Phi)A(f)$,
  $P(\Phi,\Phi) = \tfrac12$, unconditionally. **[G `x26` K1–K2]**. The observation is Gemini's (16 November); checked.
- **To do.** (i) ~~level one~~ settled by canon. (ii) State the explicit formula once, with the
  derivation of NOTES §19.4, and cite a textbook for the classical form.

## 3. The criteria, each as a reading
### 3.1 Thermodynamics (field 6)
| criterion | on the stack | status | to do |
|---|---|---|---|
| Lee–Yang: zeros at imaginary field | zeros of the tilt family's partition function | **[C §54.6]** | none |
| Lagarias: $\mathrm{Re}\,\xi'/\xi > 0$ | mean advance outward at complex tilt | **[C §54.6]**; statement **[Mem]** | read Lagarias 1999 |
| Fisher: $(\ln\xi)'' > 0$ at real tilt | variance of the advance; free | **[G `x23` F1, `x24` V1]** | none |
| Laguerre on the turned axis | Bohm's osmotic velocity falls between nodes | **[G `x23` F2]**, necessary only | say so plainly |
| de Bruijn–Newman | Gaussian weight along the advance | **[C §54.8]**; Rodgers–Tao **[Mem]** | read the source |
| Li | Weil's form on a fixed sequence | **[Mem]** (Bombieri–Lagarias) | read; or drop |
| leaf as an exact Lee–Yang system | uniform on the full turn; zeros are the levels | **[G `x17` A]** | none |
| Lagarias as a contraction: Pick matrices of $\xi'/\xi$ | positive on 18 points; a quartet off the line gives $-38$ | **[G `x26` L1–L2]**; Pick's theorem **[Mem]** | cite |

### 3.2 Geometry (field 1)
| criterion | on the stack | status | to do |
|---|---|---|---|
| Weil: $W(g * \Theta g) \ge 0$ | pole − pairs − ignitions on lift profiles | **[C §54.8]**, **[G `x22` E0]** | none |
| Hodge index | (two null rays) ⊕ (lift profiles) has one positive direction | **[G `x22` L1]**: nine profiles, 80 digits | more profiles; another family than Gaussians; widths other than 0.15 |
| the same inequality as Weil's | Schur complement: $n_+(I) = 1 + n_+(-W)$ (Haynsworth) | algebra, NOTES §23.2 | cite Haynsworth **[Mem]** |
| **$P$ alone has signature $(1, \infty)$ on even profiles, positive direction $\Phi$** | no null rays needed | **[G `x26` K3–K4]**; algebra NOTES §23.3 (Gemini's) | a source for "even profiles suffice" **[Mem]**; more families |
| $\Phi$ is the stack's round leaf | the equality case, as the round sphere is for Alexandrov–Fenchel | **[Reading]** | Jay to judge |
| Weil's proof for curves has this shape | Castelnuovo–Severi | **[Mem]** | read a source |
| leaf's own Alexandrov–Fenchel form $4 - n^2$ | one positive direction: the uniform lift | **[G `x20` G1]**; **[C §34g]** | none |
| "one time direction, the advance" | DeWitt-metric sign of the conformal mode | **[Reading]**, **[Mem]** | read a source; Jay to judge the reading |
| counterfactual: wall's spectrum in place of $n$ | six positive directions | **[G `x22` L2]** | try other shifted spectra |

### 3.3 Information (field 7)
| criterion | on the stack | status | to do |
|---|---|---|---|
| Nyman–Beurling–Báez-Duarte | wound sawtooths (ignitions − continuum) rebuild the first leaf interval | **[G `x20` N1, N3, N4]**; theorem **[Mem]** | read Báez-Duarte 2003 |
| its constant $2 + \gamma - \ln4\pi$ | twice the mean advance at tilt 1 | **[G `x20` N2]** | none |
| the autocorrelation formula | — | **[Mem]**, checked numerically **[G `x20` N3]** | cite the source |
| unwinding: $\sum\mu(n)\lfloor x/n\rfloor = 1$ | the count, unwound, is the first ignition | **[G `x21` R3]** | none |
| optimal weights are Möbius's, on squarefree $n$ | exclusion on the prime oscillators | **[G `x21b` U2]**, $N = 120$ only; **[Reading]** | larger $N$ |
| Schoenberg: $\Lambda$ is a Pólya frequency function | convolution with $\Lambda$ creates no node | **[G `x17`–`x17c`]** to order 11; theorem **[Mem]** | read Schoenberg 1951, Gröchenig 2020 |
| how $d_N^2\ln N$ approaches its limit | — | **open**: 0.0466, 0.0462, 0.0453 at 120, 400, 1200; Landreau–Richard's fit to 20,000 is 0.0457 | read Báez-Duarte et al. 2000 and Bettin–Conrey–Farmer; state no second-order term unless a source has one |

### 3.4 Dynamics (fields 2, 3, 5)
| criterion | on the stack | status | to do |
|---|---|---|---|
| Hilbert–Pólya shape | reflection positivity gives a self-adjoint generator | **[C §44.5]** | none |
| no resonances = sawtooths complete | Beurling–Lax | **[Mem]**, not gated | read; build a toy gate with one off-line zero |
| Pólya 1926 | Liouville wall + hard wall, self-adjoint | **[G `x20` L1]**; theorem **[Mem]** | read |
| Lagarias's Morse potential | continuum of the equal-share mirrors | **[G `x21` S5]**, **[Model]** | decide whether the mirror model goes in at all |
| equal shares give the half-density | intensity = 1/count | **[G `x21` S1]**, **[Model]** | same |
| Sierra | weak-mirror limit; one tuned parameter per zero | abstract and pp. 2–3 read | read the paper's model section |
| full-strength chain is **not** the zeros | nine levels below $E = 8$ | **[G `x21` S6]** | keep: it marks where the picture stops |
| Berry–Keating's $7/8$ | $1 - \tfrac18$, from the $\Gamma$ factor at the half-density | **[G `x21` P1]** | none |
| Connes; Meyer | wall count as the summation map; zeros as its cokernel | NOTES §17 **[Mem]**, titles only | read Meyer; otherwise drop |

### 3.5 The functional equation (field 8 with field 3)
| statement | status | to do |
|---|---|---|
| theta inversion is the OS reflection | **[C §54.4]** | none |
| levels against a Planck integral at the full turn's temperature | **[G `x16` II]** | none |
| Abel–Plana: ignitions − continuum = Planck integral on the turned axes | **[G `x22` A1]** | cite a textbook |
| on the strip: Planck minus Rayleigh–Jeans | **[G `x21` P2]**; classical | cite Titchmarsh |
| trivial zeros: exponents the half turn fixes; the slope's shift | **[G `x20b` W5, `x24` V4]** | none |

## 4. What is new here (to be checked against the literature before saying so)
1. The Hodge-index signature computed from ignitions and heat trace alone, with canon's own counterfactual
   breaking it. **[G `x22` L1–L2]**
2. The pair term as the lift's oscillator, and its integral as the offset between canon's two operators.
   **[G `x24` V3–V4]**
3. Equal shares give the half-density; the first leaf is a perfect mirror. **[G `x21` S1]**, **[Model]**
4. The Nyman–Beurling constant as the mean advance. **[G `x20` N2]** (the number is known; the reading is ours)
5. Only the scalar ladder's count is multiplicative; spin ladders have no Euler product. **[G `x23` C3]**
- **To do.** A literature pass on each of the five. Pairwise translations between criteria (Weil–Li,
  Lee–Yang–de Bruijn–Newman, Nyman–Beurling–scattering) are known and must be credited.

## 5. The open step, once
**In one line (NOTES §23.7):** show that pairs plus ignitions, as a form on even lift profiles, has signature
$(1, \infty)$ with $\Phi$ as the positive direction. The leaf's version is three lines by Bochner's identity; the
stack's needs the corresponding identity for the comb (§69.4 names the same place).

The Fisher metric of the tilt family is positive at real tilt. The hypothesis is that the same form is a
positive metric on the turned axis: in §3.2's words, one time direction. The object is a difference of two
infinitely divisible lifts, (pairs + ignitions) minus continuum, and the positivity has to be a property of
the difference. Canon's candidates: Alexandrov–Fenchel (§34g), the support-area Fisher metric (row 33.7).
**Open [C ledger row 53].**

- **In the group's words** (NOTES §22.3, **[Mem]**, not gated): what the wall counts is a sub-system of the
  continuum under the advance. **To do:** the contraction test of NOTES §22.4.

## 6. Work list before a write-up
1. **Sources.** Every **[Mem]** above: read and cite, or remove the line. (About fifteen.)
2. **Side labels.** Each statement gets [E4], [M] or [OS]. The two-clock table needs Jay's check first.
3. **Jay's calls.** ~~Level one~~ (canon, §80.1); the mirror model in or out; the "one time direction" and
   "$\Phi$ is the round leaf" readings; cell 22.8's name (Bochner positivity; Gemini and I agree).
7. **Withdrawn.** NOTES §19.4's "no slack, measured": the $1.6\times10^{-11}$ is set by the family (`x26` M2).
8. **Read §79–§87 of the derivation** before the note is written: they were not opened until 16 November.
4. **Gates to strengthen.** `x22` L1 on more profiles and families; `x22` L2 on other spectra; a toy gate for
   Beurling–Lax; `x21b` U2 at larger $N$.
5. **Failed claims to carry.** `x21` T1, T2 and `x21b` U1 stay failing and should be reported in the note's
   record, with §18.6's corrections.
6. **Scripts.** The `x`-numbered scripts are outside the main suite. Which become tests is Jay's decision.
