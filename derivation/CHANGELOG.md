# Changelog of the complete mathematical derivation

The derivation states results in their current form only. This file holds its history: the revision notes that
were its Appendix R, in date order, and every dated note taken out of the body since. Each entry names the
section it came from. The session log (`working docs/current/KS_session_log_oct26.md`) records the commits.

## Notes taken out of the body, 12 November 2026

Quoted as they stood, with the section they annotated.

- **Remark 5.4.** *Updated 22 October 2026 (stale-line pass); it had read: "**Remark 5.4 (what is not claimed).** … and nothing here explains that. The cosmological constant problem is inherited from the standard framework, not dissolved by it (§34m)."*
- **Remark 5.6.** **Remark 5.6 (the 122 orders as the ladder's spacing).** *On the ladder the tension rung and the energy rung differ by exactly $\sigma W_0/(W_2/4\pi G) = (\Lambda a)^2/2$. At today's smallest leaf radius allowed by $\lvert\Omega_k\rvert < 0.0045$ (about $1.3\times10^{62}\ell_p$) that is about $1.5\times10^{125}$, against the observed $\sigma/\rho_\Lambda \approx 2\times10^{123}$. This is the right size, and it is the old fact $10^{122}\approx(R_H/\ell_p)^2$ behind holographic dark energy (Cohen, Kaplan and Nelson 1999), here with the leaf radius as the cutoff. But the energy rung's density, $3/(4\pi G a^2)$, is twice a closed universe's curvature term: it dilutes as $a^{-2}$ ($w = -1/3$) and holds at most $1/76$ of $\rho_\Lambda$. More generally $W_k/W_0 \propto a^{-k}$ reads as $w = -1 + k/3$, so only the tension rung is $w = -1$, and any share of it set by the leaf's size dilutes. Remark 5.4 stands: the problem is inherited.* `test_266` D. *Updated 24 October 2026 (§85, `test_322`): DESI DR2 with the CMB now bounds $\lvert\Omega_k\rvert < 0.0023$ in KS's window at $\Delta\chi^2 = 4$, so the smallest radius is about $1.7\times10^{62}\,\ell_p$, the ratio at least $2.9\times10^{125}$, and the energy rung's share of $\rho_\Lambda$ at most about $1/140$.*
- **§22. The canal tie.** *(27 October 2026: the "only if" is false in its amplitude, axisymmetric data included; see the Scope paragraph and §90.)*
- **24.8 Consequences.** *(27 October 2026: the amplitude half is false; §90.)*
- **24.8 Consequences.** *(27 October 2026: as a rigid motion of the shells, which in $E^4$ is a translation of their centres or a tilt of their 3-planes; §90.)*
- **§25a. Placement is ADM gauge.** *Updated 22 October 2026; it had read: "The identification is by form and not by derivation."*
- **§25a. Placement is ADM gauge.** *(Had read: "is matched to the orbit minimum, not derived from it.")*
- **§25a. Placement is ADM gauge.** *Updated 22 October 2026; it had ended "inherited entire, carrying no Euclidean content."*
- **§26a. The degenerate branch is empty for compact leaves.** *Updated 22 October 2026 (stale-line pass); it had read: "… Both remain open."*
- **§29. Collapse.** *Updated 24 October 2026; it had read: "The leaf's only boundary in collapse is the matter singularity, where the intrinsic curvature diverges."*
- **§31. The Big Bang.** *Updated 22 October 2026 (stale-line pass); it had read: "Whether the lift carries this measure, and with what coefficient and dimension, is open" and "The seed and its amplitude are not derived here."*
- **§34m. Parameter counting.** *Updated 22 October 2026 (stale-line pass); it had read: "⚠ Conditional on the field content, which §§4a.2–4a.3's classification constrains but does not derive."*
- **§34m. Parameter counting.** *Updated 22 October 2026 (stale-line pass); it had read: "⚠ And a statement about counting, not agreement. … Whether they are one quantity counted once, and why the observed value is $10^{-122}$ of it, remain open."*
- **§35a. Unitarity is geometrically unobstructed.** *(Pointer added 22 October 2026.)*
- **§37a. Grading checks by severity.** *Updated 22 October 2026 (stale-line pass); it had read: "because the framework has not yet been placed in a position where an external result could falsify it. The kill conditions of §37 are the place that would happen."*
- **§61. The octality matrix: thirty objects in eight fields — H.** *(L31, 24 October: rows 31–37 added from GPT's intake, checked; of their 56 cells 38 are filled and 18 open, listed in L31.8; after L32, 43 filled and 13 open; after L34, 44 and 12; after L39, 45 and 11; after L40, 52 and 4. The 18.7 correction made in L20 is withdrawn, L31.5.)*
- **§61. The octality matrix: thirty objects in eight fields — H.** *(corrected 24 October; it had read: "a channel with no dispersion between leaves (Maxwell, $\omega = m/a$), unlike the corrugations' $\sqrt{n^2 - 1}$ (L20, corrected; `test_308` P11)")*
- **§82.2 The rigid stack's lapse is the whole lapse for vacuum.** *Heading repaired (§83); it had read "The rigid stack's lapse is right for vacuum and vacuum energy, wrong for matter".*
- **§22.** *(corrected 27 October 2026, §90, `test_328`)*
- **§4a.** *(Corrected 15 October 2026: an earlier version used the heat kernel $e^{-|u-v|H}$, which is the parabolic propagator, not the relativistic one. The conclusion is unchanged. The zero mode, present only at $m = \xi = 0$, is treated separately.)*
- **§37.** *Updated 22 October 2026; it had read: "— but not against a scalar field, which is not on the ladder. … with the identification of that sector with the observed dark energy left open." A first update the same night said the framework adds no scalar; the inflaton is one, and that update is withdrawn.*
- **§45.3.** *(Corrected 16 October: H5 had quoted Starobinsky's $r$ and used the standard tensor bound as if they applied to KS, against Remark 37.2. `test_297` P7 used that bound; its conclusions survive with the amplitude bound, $H/\Lambda < 2\times10^{-5}$ and $V \ll \sigma_0$.)*
- **§65.** *(Corrected 24 October, L31.5: the 18.7 correction above was itself wrong. Route 2's covariance decays between leaves at rate $n$, so the corrugations' spectrum along the advance is $n/a$, evenly spaced like the photon's; $\sqrt{n^2-1}/a$ is their wavenumber on the leaf, where the wall sits. The intake's sentence was right. What survives is narrower: against the leaf's wavenumber $k$, the photon has $\omega = k$ and the corrugation $\omega^2 = k^2 + 1/a^2$.)*
- **§88.2.** *(Corrected 29 October 2026, §92. Definite $T_1$ is where the TT slice serves, not where $F$ is elliptic. The kernel of $\sigma(\xi)$ is gauge $+\,\mathrm{span}\{K\}$ at every $\xi$, which is the symbol of the linearised immersions, so $F$ is nowhere elliptic modulo diffeomorphisms alone and injective modulo the immersions everywhere on $\{\det\mathbb M > 0\}$; `test_332` P3. "Elliptic" in this bullet should read "TT-injective". The bullet is otherwise as written.)*
- **§22.** **Theorem 22.1 (the canal tie).** On the quasi-spherical Szekeres shell family, the Codazzi equation holds **if and only if** the lapse's $\ell=1$ angular part equals $\Phi$ times the chart drift dipole: $$H\big|_{\ell=1} \;=\; \Phi\,\big(\vec W\cdot\hat n\big).$$
- **§22.** *Scope (15 October 2026).* The **angular** half, that the lapse's angular part is $\ell = 1$, holds on every base
- **§22.** *It read: "The **amplitude** half, that the $\ell = 1$ part is exactly $\Phi(\vec W\cdot\hat n)$, is proved for axisymmetric data on rigid round shells (§23) and is open as a class-independent statement (Corollary 24.4b)."*
- **§22.** The proof occupies §§23–24: §23 establishes the *only if* by a rigid-motion argument in the axisymmetric case, and §24 establishes the **angular half** in general
- **§24.8.** The amplitude half comes from §23's rigid-motion argument, which is restricted to axisymmetric data, or from a second-order computation.
- **§24.8.** a rigid motion of $E^4$ cannot source a Codazzi violation.
- **§34b.2.** *Corrected 15 October 2026, as the September note in Appendix R records.*


## The "Bears on, and closes" records, taken out of the body, 12 November 2026

Each result of §§45–93 carried a record of what it changed elsewhere in the archive. Those records are history, and
they stand here under the section they came from.

### §45. Three items from the 15 October write-up not carried in on 15 Oct
**Bears on, and closes:** Remark 34j.10 (C4, the decay floor); Remark 37.2 and §4a.2c (H2, the tilt's
log drift; H5, the measured spectrum reversed through OS, which settles the tilt's source as the
inflaton's, inherited, and with §63 closes the CMB-seed line).

### §46. The plane of the advance: $i$ is the quarter turn — Holds *(write
**Bears on, and closes:** §2, §28. With §4's reconstruction it closes Remark 2.6a's narrowing: special-relativistic kinematics follow (Remark 2.6c).

### §47. Mass is reach along the advance — Holds, corrected (`test_303` P7
**Bears on, and closes:** §4b: mass in three places, and $\tfrac12K$ as the leaf's three-dimensional mass.

### §48. The $\Gamma/K$ split and the electroweak coset — Holds, as a para
**Bears on, and closes:** §40.6: the coset parallel. Generations stay with §72.

### §49. The gauge bosons leave $G$ alone — Holds (`test_303` P3) *(write-
**Bears on, and closes:** §34m and Corollary 34k.2: closes the field-content warning for the gauge fields.

### §50. A minimally coupled scalar on the de Sitter stack — Holds, correc
**Bears on, and closes:** §34m: the scalar on the de Sitter stack. Its number is the base of §70's $\Lambda$ route; §68 withdraws its "a $G$ term" reading.

### §51. Proof shortcuts and polish — Hold *(write-up L6)*
**Bears on, and closes:** Remark 34j.9, Proposition 4a.2d, Proposition 42.1, §24.4a, Proposition 33.5: shorter proofs.

### §52. Theorem 15.1(a′): "rank 2 everywhere" — Dropped (`test_303` P1) *
**Bears on, and closes:** Theorem 15.1(a′): the "rank 2 everywhere" variant is dropped and the theorem is unchanged.

### §53. The brief's Part IV, III.5, and its test proposals *(write-up L8)
**Bears on, and closes:** Remark 8.3, §16, §37.

### §54. The explicit formula on the stack — Holds (`test_304`); RH's rema
**Bears on, and closes:** §44: the explicit formula on the stack and all three parts of Weil's functional. It names RH's one remaining step, the positivity of $W$ (§72).

### §55. One object, many jobs: the coherence register *(write-up L10)*
**Bears on, and closes:** The synthesis: one object, many jobs.

### §56. The brief, item by item *(write-up L11)*
**Bears on, and closes:** Front matter and §35.

### §57. For the canon batch (to agree) *(write-up L12)*
**Bears on, and closes:** The routing list for this Part: where each result bears on the body above.

### §58. Shannon and Dyson on the stack — Holds (`test_305`) *(write-up L1
**Bears on, and closes:** §43 (Theorem 43.1), §34j, §41 (Proposition 41.5), §42, §44, Remark 34k.4: Shannon and Dyson on the stack.

### §59. de Broglie–Bohm on the stack — Holds, corrected *(write-up L14)*
**Bears on, and closes:** §43: de Broglie–Bohm on the stack.

### §60. Positioning: what is classical and what is new — Holds, two corre
**Bears on, and closes:** Parts Xa and XII: what is classical and what is new.

### §61. The octality matrix: thirty objects in eight fields — Holds *(wri
**Bears on, and closes:** The octality matrix, thirty objects in eight fields, every cell filled.

### §62. The wall is the step; Riemann's $\Gamma$ is the heat trace; the e
**Bears on, and closes:** §34j Route 2 (the wall's shape fixes $G$, and the wall is the step), §44 ($\Gamma$ as the heat trace), Proposition 41.5 (the end at $-\zeta(-1)$). It corrects §54's L9.4–L9.5 and §58's L13.3(b).

### §63. The lift is cosmology's curvature perturbation, and the lift is $
**Bears on, and closes:** Remark 31.3 and §42: the lift is the curvature perturbation and $\delta N$. It closes the CMB-seed line ("whether the lift carries this measure").

### §64. The microwave background, dark energy, and seven open problems — 
**Bears on, and closes:** Corollary 3.3, §4b, §34b.1, Proposition 30.1, §41, §37, Corollary 5.3, §38: the microwave background, dark energy and seven problems.

### §65. The forty-one remaining cells, rederived by Gemini and GPT — Hold
**Bears on, and closes:** Propositions 4b.6–4b.7, Proposition 41.5, Remark 28.4 and A6, Theorem 43.1, Proposition 42.1, Proposition 34k.1, §34b: the 41 remaining cells.

### §66. The open cells worked: Paneitz to $Q$, the seam's fold, the insta
**Bears on, and closes:** Route 2 (the one-leaf marginal), Propositions 4b.6–4b.7, Propositions 4a.2d and 42.1, Proposition 39.6, §4b and §40.6: the open cells worked.

### §67. Closing the matrix: the last open cell, the leads and the remaini
**Bears on, and closes:** Corollary 34k.2, §34f, Route 2, §42, Remark 40.2a, Remark 28.4: closes the matrix's last open cell.

### §68. The 20 October list, corrected — Holds *(write-up L23)*
**Bears on, and closes:** Remark 5.4, Corollary 34k.2, Proposition 41.2, Remark 34j.10: closes §34m's field-content warning for every field, and the entropy bound.

### §69. 17.8 on the native measure, the shape-splitting Fisher law, the c
**Bears on, and closes:** Corollary 34k.2, Theorem 43.1, §44: 17.8 on the native measure, the shape-splitting Fisher law, Pólya's kernel on the stack.

### §70. Gemini's two documents for L23: the $\Lambda$ route and the colla
**Bears on, and closes:** Remark 5.4 and §34m: closes "nothing here explains that" by reducing the $10^{-122}$ to $1/(\Lambda\ell)^2$. §43.3: the collapse bound now at 2.54 Å.

### §71. The conformal Fisher 9/4 and the tension's 9/4: one leaf, one num
**Bears on, and closes:** §34j Route 2, Remark 34j.7, Proposition 4a.2c: closes §34m's "whether they are one quantity counted once"; the 9/4 identity.

### §74. Yang–Mills on the walled leaf: finite, reflection positive and ga
**Bears on, and closes:** §40 and Part B (Yang–Mills on the stack); §72's Yang–Mills entry, which
it narrows to one step.

### §75. Simple connectivity is causal: one sentence in two signatures — H
**Bears on, and closes:** §§14–16 and §26a (every leaf is $S^3$); B4 and §40 (what the leaf's topology
admits); Remark 2.6c and §4 (the reconstruction).

### §76. Cosmic censorship in KS: no singularity, and the ceiling is visib
**Bears on, and closes:** Corollary 29.2 (updated in place: the collapse no longer ends at a
singularity); Proposition 40.3 and B5 (the cap); Remark 34j.10 (Ceiling–Flamm); §64 (L19 #6, the
firewall inside its own horizon).

### §78. Rows 31–37: GPT's seven new rows, checked, and one stage operator
**Bears on, and closes:** the matrix (L16): seven rows added, cell 18.7 corrected, and cross-links
added to rows 1, 2, 4, 6, 7, 8, 9, 12, 14, 15, 16, 19, 20, 21, 22, 24, 26, 28 and 29 wherever the same
operator or number appears; L20's verdict on 18.7, re-corrected in place; L26, whose 9/4 identity
now holds at the level of the operator; §77 (L30), credited and extended.

### §79. Five blanks of rows 31–37 filled: the TT sector speaks $P_3$, the
**Bears on, and closes:** §78.8's blanks 31.8, 36.8, 35.3, 35.5 and 34.3 (thirteen remain); row 7's
$P_3$, row 12's Möbius group and row 24's five first-leaf modes, each gaining a reading.

### §80. What two leaves share depends only on their distance in the space
**Bears on, and closes:** L31's lead (one principle behind least slip, the leaf-space geodesic and
the least shared information): closed; cells 35.6 (no longer thin) and 35.7; §77.6(b); Theorem 25.4
and Remark 25.8.

### §81. The ladder along the advance: the leaf cools as $1/a$ and gains e
**Bears on, and closes:** cell 34.6 (filled; twelve blanks remain); §§34f–h, read along the advance;
§78.5, as the reason a bath stays thermal; row 25.3's $T = \kappa/2\pi$.

### §82. The uniform star: GR's exactly, leaf and lapse; the tilt is the w
**Bears on, and closes:** Proposition 25.7 and Remark 25.8 (the tilt reading scoped to vacuum, in
place); §47's gravity bullet and the register's "mass as reach" row (scoped); Proposition 42.1 (Newton
inside matter); §34e and §34k (the field equations); row 17.8 ($\rho + p$ deforms); Remark 34j.10
(Ceiling–Flamm).

### §83. The lapse inside matter: the tilt times the focusing of radial li
**Bears on, and closes:** §82 (its framing repaired in place); Proposition 25.7 and Remark 25.8 (the
tilt is the whole lapse where radial light is unfocused; the note replaced); §42.4 and §47 (the notes
replaced); the open item "a geometric rule for the lapse inside matter" (closed); §82.4's lead
(closed); Remark 28.4 ($Q - P$ is the tidal field); §34e, §34k and §34l (the field equations hold
inside matter); row 17.8 ($\rho + p$).

### §84. The Einstein tensor, sector by sector: radiation, rotation and th
**Bears on, and closes:** Remark 34k.5 (classical radiation follows the induced action: stated
there, computed here); §34ca and `test_192` (the two corrugation polarizations, now the only
radiation); Remark 34j.7 (speed $c$, against GW170817); Remark 25.8 and §42.4 (lift and slip are
constrained; frame dragging is the slip's curl); L6 (Kerr); §83 ($\rho + p$, now in rotation and
cosmology too); Theorem 25.4, §25a and §4a.2c (the concentric stack with matter).

### §85. The refit: KS's late universe against DESI DR2, the CMB and three
**Bears on, and closes:** §64.2's check owed (Part K, edge 1f: done); Corollary 5.3 (the $w$ kill
condition: its status in today's data); Theorem 14.1 and Corollary 14.2 (the leaf is closed; an open
universe falsifies: its status); Remark 5.6 (the smallest leaf: raised); L19.2 and §64.2 (DESI as the
live threat); L37.3 (the cosmological stack, now against data).

### §86. What two leaves share, exactly: three terms, three cells — Holds 
**Bears on, and closes:** cell 35.8 (filled; eleven blanks remain); cell 35.7 (L33's exact formula);
cells 8.6 (Stefan–Boltzmann), 26.7 (the one-leaf entropy's finite part), 8.3 and 27.3 (the advance's
Casimir energy), 26.6 (the heat trace that stops) and 24.8 (one logarithm per mode); L31.3; L22.

### §86.4 Near and far leaves: the duality [M]
**Bears on, and closes:** §86.3's lead (closed); the Atlas's near–far lead (closed, now verified); §86.1's
remainder (corrected in place); cells 35.7 and 35.8; 26.6 (its remainder corrected the same way; both
stoppings are modular); 26.7 (its $\zeta(3)$ is Ramanujan's).

### §87. Seven blanks of rows 31–37 filled from GPT's Atlas work: the temp
**Bears on, and closes:** cells 32.8, 34.4, 34.8, 36.6, 37.5, 31.4 and 36.4 (filled; four blanks remain,
31.6, 31.7, 36.3 and 36.5, §87.6); 36.7 (annotated); 26.6 (the residue the stage operator cancels);
§34g (off the round leaf, $T$ and $E$ are spectral invariants); L39's correction of the Atlas's fold
proposal (closed by computing it); the Atlas's proposals for 36.3 and 31.7 (withdrawn as routes, §87.6).

### §88. The realizability operator's symbol at every nondegenerate point:
**Bears on, and closes:** maths paper 4 §§2.3, 6 and 8 and paper 5 §6.1 (ellipticity wherever
$\det\mathbb M \ne 0$, corrected to where the first Newton tensor is definite; Cartan's numbers corrected,
paper 4's conclusion kept and now proved); the audit's P4-C01, P4-C02, P4-C08, P5-C07 and XP03; `test_232`
P2's rank and `test_231`'s characters (retracted, `RETRACTIONS_sep26.md`); the synthesis's section "The
operator" (scoped in place); the chain map's M4 and common-kernel rows (corrected in place); TODO 1.13's
"nine against six" (closed: nine components, four identities, five conditions); paper 4's open item "the
Cartan–Kähler analysis" (closed); the outline's fixes 3, 4, 5, 6 and 18.

### §89. The round sphere with the full nonlinear operator: the straight c
**Bears on, and closes:**
- The audit's XP02: the nonvanishing of $DF_\gamma(df\otimes df)$, which it did not check, is now checked exactly.
- Cell 31.2: the conformal ansatz is admissible to first order, and leaves at second order by a nonzero amount.
- §79.1 (write-up L32.1): scoped in place.
- MA Theorem E and Propositions 6.2–6.3.

### §90. Hypersurfaces swept by round 2-spheres: the radial coefficient is
**Bears on, and closes:**
- **Theorem 22.1's amplitude half:** false as a necessary condition, axisymmetric data included. Scoped in
  place. What holds is the angular half (Corollaries 24.3, 24.4a) and Corollary 21.6's identity.
- **Proposition 23.1:** its proof has a gap. A rigid sphere in $E^4$ can also tilt its 3-plane. Annotated
  in place.
- **Corollaries 24.4, 24.4b and 24.5:** annotated in place.
- **Mathematics paper 1, Theorem E, route 1** (the second-order $\ell = 2$ correction with no drift):
  identified, it is the tilt.
- **The open-item lists** carrying "the amplitude half of Theorem 22.1": closed, negatively.
- **Paper 6 v2 §3.2** (the mechanism as an iff) **and paper 7** (the open item): recorded in
  `RETRACTIONS_sep26.md`.
- **The synthesis's "The shell family and the canal tie", and matrix row 34:** annotated.

### §91. The polynomial form of realizability at the degenerate locus: sil
**Bears on, and closes:**
- Remark 11.4f and the synthesis's "says nothing there": scoped in place.
- The audit's P4-C04 and P4-X04: rebuilt independently.
- Proposition 39.1: checked again on the cone over a Clifford torus.
- MA §8.

### §92. The referee read of MA: the symbol's kernel is the immersions', f
**Bears on, and closes:**
- §88.2, the synthesis's "overdetermined elliptic exactly where the first Newton tensor is definite", and
  KS_CHAIN_MAP M4: corrected in place.
- §88.3's five conditions: now proved at every nondegenerate $K$. Involutivity is now exact at sixteen $K$.
- §90.2: the tilt refutation needs $\alpha \not\equiv 0$, which the positive branch guarantees.
- Mathematics paper 1's Theorem E on a general base: exact checks, not a theorem (as MA Observation 7.7).
- MA §§1, 4, 6, 7, 8 and 13, and Appendices V and C.

### §93. The paper's verification bundle: realizability as one parallel sp
**Bears on, and closes:**
- Remark 38.4 and Theorem 38.1: sharpened, with Lawn and Roth's prior art.
- Corollary 24.4b's transversal zero and the September retraction that rested on it: reversed.
- The open item "a closed form for the second root of the $\mathfrak D$ family": withdrawn.
- `test_233` P4's statement about the smallest TT singular value: scoped.
- MA §§6–9 and Appendix V.
- §91's silence of the polynomial forms where $\mathrm{rank}\,\mathbb M \leq 1$: sharpened to pointwise (§93.4).


## Provenance notes at the heads of sections, taken out of the body, 12 November 2026

- **§4a.2b What §4a does and does not gain over standard practice.** *Added September 2026 after external review, which pressed on this and was right to.*
- **§26b. Three routes to the round leaf, and the classical trichotomy.** *Added September 2026, third pass.*
- **§26c. Connectivity of the realizable set.** *Added September 2026, third pass.*
- **§27a. Sol³, and the two tiers of the exclusion method.** *Added September 2026, second pass.*
- **§34f. The chain rule is the first law.** *Added September 2026, third pass.*
- **§34g. Thermodynamic consistency selects the round leaf.** *Added September 2026, third pass.*
- **§34h. The second law is monotone Hadwiger.** *Added September 2026, third pass.*
- **§34i. Two ladders: bulk and boundary.** *Added September 2026, third pass. This section gives §34a's parity grading a mechanism.*
- **§34k. Gravity is induced, and the metric is not sourced.** *Added September 2026, third pass.*
- **§34l. The area law is a consequence, not an input.** *Added September 2026, third pass. This discharges the first input of §34f.*
- **§34m. Parameter counting.** *Added September 2026, third pass.*
- **§35.4 Two integrals both called $J$.** *Added September 2026. An external referee read a headline result as self-contradictory because of this, and was right to.*
- **§35a. Unitarity is geometrically unobstructed.** *Added September 2026. Four statements, all checkable, none of which requires this framework to solve a problem it inherits.*
- **§37. What would falsify the framework.** *Updated September 2026, second pass: the status of the first condition has changed from assumed to derived.*
- **§47. Mass is reach along the advance — Holds, corrected (`test_303` P7.** *Brief III.3, points 1–3.*
- **§50. A minimally coupled scalar on the de Sitter stack — Holds, correc.** *Brief III.2, "the exact de Sitter bootstrap".*
- **§51. Proof shortcuts and polish — Hold *(write-up L6)*.** *Brief II.2–II.6, I.2, I.3.*
- **§52. Theorem 15.1(a′): "rank 2 everywhere" — Dropped (`test_303` P1) *.** *Brief I.1 and II.1.*
- **§54.7 The electric half, and Liouville *(L9.7)*.** *Jay, 18 October: "did you just say magnet … like our electro/magneto splitting".*
- **§60. Positioning: what is classical and what is new — Holds, two corre.** *Same source. For Part Xa and Part XII.*
- **§63. The lift is cosmology's curvature perturbation, and the lift is $.** *Jay, 18 October: "that last point is very important to follow".*

---

## Part XIII rewritten in current form, 12 November 2026

Part XIII (§§45–93) was a dated working record. It now states current results only. The text as it stood before,
verbatim, is `derivation/CHANGELOG_part_XIII_record.md`. What moved out of the body, and what changed in it:

- **Taken out:** every provenance note at a section head (who asked, when, which intake file, which model's document);
  every "original claim" and "correction" pair, leaving the correct statement; every withdrawn line and "first
  version" note; the record of checks re-posed after a first run (each is in its test's docstring); the verdict
  paragraph on Gemini's master brief and the sources note; §56, the brief item by item; §57, the routing list for
  the canon batch (kept in the record as the input for the reorganisation by topic); the "Bears on (closes nothing)"
  block of §77; the 22 October status snapshot of §72, with its table of stale lines fixed that day; the
  "For canon" lists of §§64, 65, 66, 67 and 71; the attributions to GPT of results the text now states (the
  Poisson-kernel identification, the near–far duality, the remainder's prefactor).
- **Part XIII's title and table.** "The 15–22 October results" is now "Further results"; the table keeps the write-up
  labels and drops the "bears on, and closes" column. The L-labels in the text are section numbers; the subsection
  tags are gone.
- **Restated at their current state:** §54.4–§54.5 and §58.3 with the heat trace (the stage operator's), not a
  Gaussian wall, as Riemann's $\Gamma$, and the step as the wall (§62); §50 as the coefficient-one de Sitter vacuum
  energy, which leaves $G$ unchanged; §65's 18.7 and §78.5 with both spectra evenly spaced along the advance; §64.3 #3
  (Finkelstein–Rubinstein applies, cell 23.4) and #6 (the throat's $Z \to -Z$ is a spatial isometry, not Liouville's
  reflection, cell 13.5); §58.6's magnetic reading as the Hopf fibration's Landau levels (§67.5); §66.2's fold at
  $\varepsilon = 1/5$ (§87.3); §66.7's specifications as closed in §67; §82–§83 with the field equations holding inside
  matter and the tilt the vacuum case; §88.5 as the errata of papers 4 and 5 against MA; §93.2 with the drift's
  double root on every base; §93.4 as proof details.
- **Upgraded:** §84.2 points to the exact Kerr leaf (Theorems 32.3–32.4, `test_621`); the radius bound is Remark 5.6's
  $1.7\times10^{62}\,\ell_p$ in §§63, 74, 81 and 85 (the slope 0.04 at 100 Mpc, $aR \approx 4$ Mpc; the free gap
  $\lesssim 1.4\times10^{-34}$ eV; $T_{\rm ladder} \approx 1.3\times10^{-31}$ K, the background's entropy
  $\approx 6\times10^{92}$); §76.1's Kretschmann bound is the sharp $192\pi^2\sigma^2$ (`test_615` P6–P7); §77.6 (a)–(c)
  are checked in the new `test_632`; §84.2 cites the LARES 2 paper (Ciufolini et al., *Nature* 655, 332 (2026));
  "inherited" is "hosted" throughout.
- **§72** is now the list of open problems, each a ledger row (46–69 new).
- **For RETRACTIONS (Phase 4):** the brief's "rank 2 everywhere" (§52); its well-sum readings (§50); its tilt from a
  shallower well and Ryu–Takayanagi on one leaf (§53); three generations from $K$'s threes (§48); the relay's
  sampling count as the area law (§58.4); its "puncture node" particle, smoothing toward equilibrium and "three
  readings of one equation" (§59); the chiral connections' reality as new and "identifying" Liouville's reflection
  (§60); the Atlas's readings of 31.7, 36.3 and 36.5 (§87.6). The September "round-base artefact" retraction of
  Corollary 24.4b is reversed (§93.2).

## Appendix R — the revision notes, July to November 2026

*Moved here from the front of the document on 17 October 2026, at the second external review's suggestion, and put in date order. Each note records what changed and with which test. Superseded statements in them are annotated where they stand; the body is current.*

### Post-audit revision note (July 2026)

*This is the post-audit version. It incorporates `full_maths_audit_july26.md` and Fable's review of that audit (`KS_audit_review_july2026.md`). **No result is retracted and no kill condition changes.** Thirteen results were re-derived independently in the audit and all thirteen hold; the corrections below are to statements that overreached their computations, to three errors shared with the companion documents, and to one false arithmetic claim.*

**The audit's own principal finding against Part I was withdrawn.** It alleged a circularity in §4a(iii) — that reflection positivity obtained by continuing down from a Wightman theory presupposes the Poincaré covariance that Theorem 4.2 is then used to derive. The inference was wrong: the implication §4a(iii) needs is positivity of a **single generator**, a semigroup fact, not invariance under a **group**, and Proposition 4a.1 already executes that route from a purely Riemannian operator. The chain

$$\text{positive energy along the advance} \to \text{RP} \to [\text{OS} + SO(4)] \to SO(3,1)$$

imports nothing Lorentzian. §4a(iii) is rewritten to make the route used explicit rather than to change it, and Proposition 4a.1 is promoted to load-bearing.

**Changelog.**

| section | change | source |
|---|---|---|
| (P1) | **"Spacetime" → "space".** $E^4$ is space; time is a direction in it and spacetime is the reconstruction's output. The old wording invited exactly the misreading that produced the withdrawn finding. | audit 8.1 |
| 2.5 | photons noted as an *extension* of (P2) to null particles, not a consequence *(upgraded 17 October 2026: a consequence for conformal fields, Corollary 2.5, `test_300`)* | audit 8.11.7 |
| 3.2 | "and along no other" removed: complete monotonicity holds along every axis of a covariant reflection-positive theory, and that universality is the feature — it leaves the axis free for (P2) to supply. Corrected twice: the audit's own version attributed the universality to covariance alone, where reflection positivity is also required. | audit 8.2, review finding 5 |
| 3.3 | scoped to the **directional** arrow; the thermodynamic arrow is a separate question, inherited | audit 8.3 |
| 4.3 | new Remark 4.3a: $SO(4)$ is unbroken in the **measure** and broken only in the **configuration** — symmetric law, asymmetric solution. Hypothesis (i) is untouched. *(Scoped 17 October 2026: unbroken below the wall, whose frame is the leaf; Remark 34j.7)* | audit 8.11.9 |
| 4a(iii) | rewritten around the semigroup implication; the inherited route demoted to a consistency check | audit 8.0 |
| 4a.1 | promoted to load-bearing; contribution restated as compactness-with-curvature-bound rather than completeness | audit 8.10 |
| 4b.3 | $\sqrt{14}$ identified as an evaluation artefact at $|\vec p\,|^2 = 14$; eigenvalues written as $-2\omega$, with the $N^2 = \omega^2$ derivation | audit 8.11.11 |
| 5.2 | the synchronous-lapse clause added to the $w = -1$ argument. Kill-condition territory: without it, the naive brane reading gives $w = -2/3$. | review finding 6 |
| 11.4a | new: $\mathrm{adj}(\tilde K) = M$ identically, so Gauss holds by construction and $F$ tests only Codazzi; $M > 0$ distinguished from $\det M > 0$ | audit 2.4 |
| 12.3 | "rank one" corrected; the eigenvalue diagnostic is chart-dependent and is scoped accordingly | audit 8.8, 8.11.3 |
| 13.2 | "conformal $\oplus$ Lie" → "conformal $+$ Lie"; the sum is not direct | audit 8.11.4, review finding 3 |
| 13.3 | operator factorisation $DF|_{\mathrm{TT}} = \mathrm{Cod}\circ(-\Delta+2)/2$ stated | audit 2.1 |
| 15.1 | proved in **two regimes**: order-one shear as before, and small shear by the first-order kernel theorem, since a small-anisotropy leaf is the homogeneous bottom rung of the TT tower with multiplier $4 \neq 0$ | audit 8.4, review finding 2 |
| 17.2, 17.4, 17.5a | the $C^{1,\alpha}$ flexibility threshold stated ($\alpha < 1/7$ for $n=3$, corrected from $1/13$ in September 2026) and the slope-amplitude convention fixed. The threshold is what separates §16's rigidity from §17's flexibility, and §16's flat-torus exclusion depends on it. | audit 8.5 | The exponent is a **sufficient** condition for flexibility and not a sharp threshold; the conjectured sharp value is $1/2$, and the interval between the two is open in this dimension. Flexibility below it would make any condition of the present kind vacuous, which is why the threshold matters and not merely its value.
| 19.2 | **false statement removed**: $(\Lambda-2)$ does not vanish at $\ell = 0$, it equals $-2$. The quantity vanishing at both is $\Lambda(\Lambda-2)$. | audit 6.2, 8.11.1 |
| 20 | "in practice" replaced by the honest conditional status of the all-orders theorem | audit 8.11 |
| 21.5 | the three inequivalent senses of "tensor content" separated | audit 8.12 |
| 22.1 | restated over the general lapse family; within Szekeres the tie holds identically by Corollary 21.6 and would be vacuous as a condition | audit 8.6 |
| 24.2, 24.4 | kernel-of-residual $\{\ell=0,1\}$ distinguished from kernel-of-multiplier $\{\ell=1\}$; §24 shown to establish the **angular** half only, not the amplitude; the full round-base residual added in covariant form with its pole-locality scope | audit 6.1, 6.3, 8.6; review finding 1 |
| 24.6, 24.10 | branch $\mathrm{sgn}(P)$ made explicit; $Q \to 0$ and $\Phi \to 0$ separated as distinct degenerations | audit 6.8.1–2 |
| 24.6 note | "the zero lies off the accessible spectrum" purged here, in `KS_ift_closed_range_setup.md` §0 and in `KS_canal_tie_theorem.md` §2 simultaneously — it was a three-document loop source | audit 6.7, review finding 4 |
| 28.2 | the $\sqrt f$ sign argument replaced: $\sqrt f$ becomes imaginary, not negative, and the real reason is that no static congruence exists inside | audit 8.11 |
| 30.1 | marked **ASSERTED, NOT DERIVED**, with the §28 boundary-versus-cap tension recorded openly *(superseded in August: the cap-closing mechanism was withdrawn and replaced by the profile-curvature identity, §30; RETRACTIONS)* | audit 8.9 |
| 33.2 | the $\delta R = 0$ gauge test demoted — TT modes also have $\delta R = 0$ — and the $O(J)$ claim placed on the ledger | audit 8.7 |
| 25.4, 35 | the slip functional marked as an import; $\vec W$ restored to $(P'/S, Q'/S, S'/S)$ | audit 8.11.12 |

**On the numerics ledger at the time of the July revision:** Proposition 33.5's York obstruction; Proposition 30.1's cap periodicity; the $O(J)$ York decomposition of Proposition 33.2; the general-base analogues of the three extra Codazzi components of §24.4; and the empirical gate for the convexity route of `KS_ift_closed_range_setup.md` §8a. **All five are now closed; see the August note below.**

### August 2026 revision note

*Second audit of the corpus, its adjudication, and the work of the mathematics paper. As in July, no result is retracted and no kill condition changes. The July ledger is closed in full, three results are strengthened from measured to derived, one is corrected, and the classical antecedents of the algebraic reduction are recorded for the first time.*

**The July numerics ledger, item by item.**

| item | outcome |
|---|---|
| Prop. 33.5, $O(J^2)$ York obstruction | **closed**; the obstruction is confirmed, with the residual ratio recorded as a sign as well as a magnitude |
| Prop. 33.2, $O(J)$ York decomposition | **closed**; the $O(J)$ sector is pure gauge, and the generator decays as $r^{-1/2}$, so it is admissible and not merely a local ODE solution |
| Prop. 30.1, cap periodicity | **closed, and the mechanism replaced**; see §30 below |
| general-base analogues of §24.4's extra components | **closed and now derived in closed form**; see §24.4a below |
| convexity gate for the IFT route | **surveyed**; the route does not extend to large amplitude, but the counterexample lies outside the small-amplitude domain in which the route was proposed, so it is retained there rather than withdrawn |

**Changelog.**

| section | change |
|---|---|
| 11.4a | **Classical antecedent recorded.** The branch statement $\tilde K = \mathrm{sign}(\det K)K$ is the Beez–Killing rigidity theorem in explicit form. What is not classical is the other direction, and the distinction is now stated. |
| 13.2 | The $\ell=1$ content of the kernel resolved into three parts by an invariant detector: ambient translations, irreducible deformation moduli, and gauge. |
| 13.3 | The symbol identity recorded as an exact equality, with the correction that **either** trace-freeness **or** transversality alone gives injectivity. |
| 17 | The threshold scoped: sufficient for flexibility, not sharp; and updated from $1/13$ to $1/7$ (Cao–Hirsch–Inauen 2025). |
| 22.1, 24.4 | The canal tie's **iff is closed on a general base**; the scope sentence restricting closure to the round base is withdrawn. *(Scoped 15 October 2026: closed on a general base for its angular half; the amplitude half is §23's axisymmetric argument or a second-order computation.)* |
| 24.4a | New. All three residual families derived in closed form on a general base, with an explicit expression for the prefactor $\mathfrak D$. **[Corrected in a later August pass: the first transcription of $\mathfrak D$ carried a wrong coefficient and a wrong third term, and did not vanish on the round base. See 24.4c.]** |
| 24.4c | New. $\mathfrak D$ equals the logarithmic derivative of the principal-curvature ratio in units of the meridional curvature; its zero set follows, closing the locus question. |
| 24.8 | Second order at $\ell = 1$ established: pure $\ell=2$ response, two inequivalent removals, and the drift-class amplitude predicted analytically and confirmed on three bases. Corollary 24.4's "a second-order computation which has not been performed" is discharged. |
| 30.1 | No longer ASSERTED. The mechanism is corrected — nothing closes, so no smoothness condition applies to the leaf — and replaced by an exact identity: the surface gravity is the curvature of the leaf's profile curve at its vertex in flat $E^4$. The §28 tension dissolves. |
| 33.2, 33.5 | Both propositions closed, as above. |

**Open after this revision.** A closed form for the second root of the $\mathfrak D$ family at second order. The amplitude half of Theorem 22.1 as a class-independent statement *(closed negatively 27 October 2026, §90)*. Interacting-4D reflection positivity, inherited. The equivariant implicit-function bookkeeping, of which the elliptic half is settled and the Ebin–Marsden half is not.

### September 2026 revision note, first pass

*Two things happened since the August revision. A block of new results was produced and
verified (tests 111–156), and a prior-art find changed what the corpus may claim as novel.
The second is the more important and is recorded first.*

#### The priority correction

**The algebraic reduction and the degree functional are both prior art, in Lorentzian
signature.** Bryan, Ivaki and Scheuer, *Negatively curved three-manifolds, hyperbolic
metrics, isometric embeddings in Minkowski space and the cross curvature flow*
(arXiv:1906.02381), give:

- **their Theorem 3.4** — the tensor $O = \sqrt{\det\mathcal E}\,E^{-1}$ is Codazzi **iff**
  the Riemannian universal cover embeds isometrically into $\mathbb R^{3,1}$ as a locally
  convex, co-compact, spacelike hypersurface;
- **their equation (3.7)** — $\mathcal W = \sqrt{\det\mathcal E}\,\mathcal E^{-1}$, the
  Weingarten map determined by the Einstein tensor;
- **their equation (3.6)** — $\lambda_k = \kappa_i\kappa_j$, i.e. $\mathcal E$ is the adjugate
  of the shape operator;
- **their Remark 3.3** — the extrinsic geometry of such hypersurfaces is completely
  determined by the intrinsic geometry;
- **their Theorem 4.15** — the Einstein volume $I = \int\sqrt{\det\mathcal E}\,d\mu$ is
  monotone under the cross curvature flow, with
  $\tfrac{d}{dt}I = \tfrac14\int|D|^2\sqrt{\det\mathcal E}\,d\mu$ vanishing **iff** $O$ is
  Codazzi, and their Lemma 4.8 identifies $|D|^2$ with the squared Codazzi residual.

The difference from §11.4 and from the $J$ functional is **signature alone**: $E>0$
corresponds to *negative* sectional curvature with a Minkowski ambient, $\mathbb M>0$ to
*positive* curvature with a Euclidean ambient. The algebra is the same and the iff is the
same.

**Withdrawn.** Every statement in this document to the effect that the complementary
reading of the determination — that the formula is defined for every metric, hence makes
realizability a condition on metrics — is unrecorded in the literature. It is recorded, in
mirror signature, since 2019.

**Retained.** Bryan–Ivaki–Scheuer use the Codazzi condition as a *hypothesis* and then run a
flow. They do not treat $F(g) = \mathrm{Cod}(\tilde K(g))$ as an operator on metrics: there
is no linearisation, no kernel computation, no closed-range statement, no transverse-traceless
exclusion, no shell classification and no second-order analysis. §§13, 22–24 and 30 are
unaffected, as are the two Euclidean-specific results — $J = 2\pi^2$ exactly by the degree of
the Gauss map, and the Chern–Lashof certificate $J < 2\pi^2$ — neither of which has a
hyperbolic analogue. **The claim is the analysis of the operator, not the operator.**

#### New results, tests 111–156

*Full statements and derivations in `KS_beyond_paper7_and_mathspaper1_aug26.md`; verification
records in `KS_phase2_verification_aug26.md` and `KS_phase3_verification_aug26.md`. Summarised
here because this document is the single source of truth.*

**The degree functional (§§1–2 of the beyond-VII block).** $J[g] = \int\sqrt{\det\mathbb M}\,dV_g$.
On a realizable leaf $\sqrt{\det\mathbb M} = |\det K|$ pointwise, so $J[g]$ as written is the
unsigned $J_{\rm abs}$ (§35.4); the signed integral, which carries $\mathrm{sgn}\det K$ across the
degenerate locus, is $2\pi^2$ exactly, verified to $3.6\times10^{-15}$ across ellipsoid axis ratios $0.1$ to $30$
and holding to $1.8\times10^{-16}$ at $\min\kappa_{\rm mer} = -23$ (tests 111, 154, 154b).
By Chern–Lashof, $J < 2\pi^2$ certifies **non-realizability** — the corpus's first
non-perturbative such test. It is one-directional: $J \ge 2\pi^2$ proves nothing. The
equality clause requires $\mathbb M$ **positive definite**, not merely $\det\mathbb M>0$;
a counterexample exists on the weaker hypothesis (test 112).

**Variational structure.** $\delta J = 0$ in every direction at the round background, and
$$\delta^2 J\big|_{TT} = -\tfrac1{16}\big\langle h,(\Delta-2)(\Delta-3)h\big\rangle .$$
The vanishing on $\ker DF$ is structural rather than computational: $J$ is constant on the
realizable set and diffeomorphism-invariant, so all derivatives vanish along conformal and Lie
directions by construction. *(At $\gamma$. At a general realizable $g$ the fourth kernel
direction is $P_\perp K P_\perp$, which is proportional to $P_\perp$ — the conformal
direction — only when $K\propto g$. See the Pass-1 note.)* $(\Delta-2)(\Delta-3)$ has no zero on the TT spectrum, so
$\ker\delta^2 J = \ker DF$ exactly and realizable leaves are strict local **maxima**
(tests 123–126b).

**$J$ is blind on the rotationally symmetric class** — the integrand reduces to
$4\pi\sin^2\psi\,|d\psi|$, which depends only on the sweep of the profile angle. This
forecloses a family of attempts, not merely the two retracted scripts.

**The canal tie is variational.** $J$ is maximised exactly at the tie, to $5\times10^{-14}$,
with the detuning deficit **quartic** and its coefficient scaling as $\delta^4$, so the
deficit depends only on the mismatch (tests 145–147). Two independent routes — the local
Codazzi residual of §24 and a global topological integral — now give the same condition.

**Spectral geometry (§3 of the block).** The trace law
$\operatorname{Tr}\Delta E = -\tfrac13\lambda_L d(\lambda_n+6\xi)\|u\|^2/\mathrm{Vol}$ holds
with ratio $1.000000$ across eighteen configurations, and at the conformal coupling
$\xi = 1/8$ the mode factor is exactly $(n+\tfrac12)(n+\tfrac32)$ — the Yamabe spectrum on
$S^3$, an identity rather than a fit (tests 130, 133). The curvature response
$\delta R[du\otimes du] = (\Delta u)^2 - |\mathrm{Hess}\,u|^2 - 4|\nabla u|^2$ is verified
pointwise (test 132).

**Heat-kernel invariants.** $a_1$ is blind to corrugation, its excess falling as $1/k^2$;
$a_2$ sees it with coefficient tending to $7/60$. $a_2$ adds **no** embedding constraint
beyond $a_1$ — the $a_1$ bound separates realizable from Berger spheres, the $a_2$ bound is a
general Riemannian inequality satisfied by both — and $a_2$ is UV-dominated, hence not a
usable wrinkle budget (tests 134–137). Both negatives are established, not merely unfound.

**The multiplier table, all six cells derived.** For $F = a_1^3/a_0$: scalar $(\lambda-3)$,
TT $(\mu-2)$. For $G = a_2a_0/a_1^2$: scalar $(\lambda-3)(7\lambda-20)$, TT $(\mu-2)^2$. For
$J$: scalar $0$, TT $(\mu-2)(\mu-3)$. Translation invariance forces the scalar root
$\lambda = 3$ in every invariant, measured at $10^{-6}$. **"Multiplicity tracks degree" does
not survive**: $G$ is quadratic in curvature yet has a simple root at $\lambda = 3$
(tests 139–143).

**Dimension-generality, sharpened (bears on §11.4).** $\operatorname{adj}(K) = T_{n-1}$ and
$\mathbb M = -G = T_2$ in **every** dimension, so they coincide **iff** $n = 3$. Separately,
the Gauss equation fixes $K$ only up to sign and $\operatorname{adj}(-K) = (-1)^{n-1}\operatorname{adj}(K)$, so the adjugate is intrinsically well defined iff $n$ is
odd. At $n = 5$ the parity holds but the formula inverts $T_4$, a Gauss–Bonnet–Lovelock
tensor, not the Einstein endomorphism (test 144).

**The branch condition is a CR condition.** As the compatible complex structure sweeps the
twistor sphere, the Levi-form distribution sweeps all two-planes, so $\mathbb M > 0$ is
uniform strict pseudoconvexity (test 149).

**Fermionic reflection positivity** — see the new §4a.3 below.

**Corrections carried in from the verification passes.** The recorded form of $\mathfrak D$
was wrong and is corrected in §24.4a. $G$'s scalar multiplier is $(\lambda-3)(7\lambda-20)$,
not $(\lambda-3)^2$; the wrong form survived because the ratio drifts only 2.3% over a
sixfold range in $\lambda$. The $C^{1,\alpha}$ flexibility threshold at $n=3$ is $1/7$
(Cao–Hirsch–Inauen 2025), not $1/13$. Two apparent off-branch flags were traced to
Gauss–Legendre nodes crowding the poles and are artefacts.

**Open after this revision.** A closed form for the second root of the $\mathfrak D$ family.
The amplitude half of Theorem 22.1 as a class-independent statement *(closed negatively 27 October 2026, §90)*. Interacting-4D
reflection positivity, inherited. The equivariant implicit-function bookkeeping, elliptic half
settled and Ebin–Marsden half not. And, newly: $J$ is **not** a class-independent
second-order selector — it is blind at second order in exactly the native sector, an
established negative.

### September 2026 revision note, second pass

*This is version 2 of the September revision. The first pass recorded the prior-art
correction and summarised tests 111–156. This pass adds the work of tests 157–180 and
places it structurally rather than in a note: the placement resolution enters Part V, the
Sol³ exclusion enters Part VI, the integral ladder and the renormalization audit enter as
a new Part IXa, and the kill-condition section is updated. Four corrections to the first
pass are recorded at the end of this note.*

**New in this pass.** *A third group of changes, made after this note was first written,
responds to an external adversarial review; those are listed separately at the end.*

- **§25a. Placement is ADM gauge.** A restacking of the leaves is exactly a lapse-and-shift
  change; the intrinsic three-geometry is untouched. This closes the question of whether
  the reconstructed kinetic term is generated or inherited. See also the residual result,
  which is what survives of the placement freedom in the inhomogeneous case.
- **§27a. Sol³ is excluded**, and the exclusion is by the criterion itself rather than by
  any certificate. This establishes the two-tier structure of the exclusion method.
- **Part IXa. The integral ladder**, its identity as a derivative chain along the advance,
  the equation-of-state correspondence, and the renormalization audit that follows from it.
- **§37 updated**: $w=-1$ is protected against reshuffling among the ladder’s counterterms. This is narrower than "protected structurally", and §34d states what it does not cover — in particular a quintessence scalar, which is not on the ladder.

**Changes made in response to external review (September 2026).** *A referee ledger raised
the following; each is applied in place and the location is given. Items requiring
computation rather than wording are not in this list and remain open.*

| item | change | where |
|---|---|---|
| §2 claims SR kinematics | narrowed: the Euclidean decomposition is *compatible with and motivates* the Minkowski interval; it does not derive special-relativistic kinematics. The two identifications are named as identifications | Cor 2.3, Remark 2.6a |
| the missing $\gamma$ | one cause named: the constraint surface is $S^3$ with $SO(4)$, not $H^3$ with $SO(3,1)$; dilation, composition and peculiar-velocity decay are one phenomenon, not three defects | Remark 2.6a |
| the double identification of $E^4$ | recorded as substantive, load-bearing and open, rather than deflated. *Restated 8 October 2026: one $E^4$, and the only bridge to time is §4's reconstruction, so nothing at (I2) is open (RETRACTIONS)* | Remark 2.6c |
| "Lorentz invariance is the output" vs "inherited" | **finding rejected.** The two statements concern different objects: the signature is the output of Theorem 4.2, the field equations are inherited. §4.3 restored, §35.0 keeps them apart. The coset count is added as evidence for the output claim | §4.3, §35.0 |
| Cor 3.3 vs (P2) | rescoped to "no *further* hypothesis beyond (P2)" | Cor 3.3 |
| $\alpha < 1/13$ | corrected to $1/7$ | §17.5a and two tables |
| "cannot pass by coincidence" | softened: a second check of the same identity, not independent evidence | §30 |
| $w=-1$ "protected structurally" | narrowed to protection against reshuffling among ladder counterterms; explicitly *not* protection against a scalar field, which is not on the ladder | §34d, §37 |
| ADM language in §25a | flagged: the swept four-metric is not the spacetime metric, and the identification with Friedmann is by form, not derivation | §25a |
| §20 conditional all-orders | cites Theorem C, and records that Theorem C does **not** cover any leaf containing a black hole | §20 |
| §15 missing the two-stage argument | imported; and Kantowski–Sachs recorded as a homogeneous anisotropic geometry the Bianchi-based argument misses structurally | §15 |
| lapse / lapse, and the congruence | disambiguated; the congruence named once | §35.1, §35.2 |
| checks presented at uniform weight | severity register added, grading checks C0–C3 by what they could have told us | §37a |

**Referee test queue — results (September 2026).** *Six of the queue run. Two returned the
opposite of the prediction and are recorded as measured, not re-fitted.*

| test | finding | result | where |
|---|---|---|---|
| **T-01** | F-11: does $S^2\times S^1$ embed? | **NO — and a theorem.** A closed hypersurface of $E^4$ has $\det\mathbb M > 0$ somewhere, so no compact three-manifold with $\det\mathbb M\equiv0$ is realizable. Clears six geometries and replaces §17.5a's category argument *(withdrawn 15 October 2026: Theorem 26a.2 is a $C^2$ statement, so §17.5a's split stands and T-03 is reopened; RETRACTIONS)* | §26a |
| **T-02** | F-13: $\widetilde{SL}_2(\mathbb R)$ | confirmed, $\det\mathbb M = -7/64 < 0$, gate excludes. Bonus: every non-flat $\tilde E(2)$ metric has $\det\mathbb M < 0$ | atlas |
| **T-04** | F-29: $\int H\,dV$ under corrugation | **prediction refuted, favourably.** Not wavenumber-independent — falls as $1/k^2$, so the rung is *more* protected. And $\int R\,dV$ is **exactly** invariant | §34b |
| **T-05** | F-30: which topological condition? | $b_1 = 0$, over $\mathbb R$. Torsion is invisible to Hodge theory, so lens spaces pass Maxwell and die on embedding, while $S^2\times S^1$ does the reverse. **Complementarity survives** | §26a note |

**Two of these change the referee's own findings rather than confirming them**, and both are
recorded with the pre-registration that failed. T-04's prediction was that the $k=1$ rung
sits at wavenumber-independent $O(s^2)$; it is $O(s^2/k^2)$. T-10's prediction was that $E^4$
straightness returns the Newtonian law and that F-01 is thereby absorbed into a known
limitation; the relativistic law is in fact exact under the right identification, which
was itself wrong: the relativistic law is **not** recovered, Corollary 2.2 already uses the
component form $u_w^2 = 1 - v^2/c^2$ rather than a ratio, and the proposed alternative
identification caps $\gamma v$ at $c$ and hence $v$ at $0.707c$. **Both T-06 and T-10 are
withdrawn in full**, together with everything they generated — see the withdrawal note
below. Corollaries 2.2 and 2.5 stand unchanged and were correct as originally written.

| **T-08b** | F-01b: budget reading of Friedmann? | **declined.** The hypotenuse is not fixed, and a fixed one would force $\dot a < c$, which fails outside the Hubble radius | Remark 25a.1a |

| **T-07** | F-04: Prop 4a.1 on an expanding leaf | **closes at $\xi=1/6$, $m=0$ only.** The question's $\xi=1/8$ is the *leaf's* coupling, not the stack's — a live conflation. The inflaton is covered by neither branch | §4a.2, §35.5 |
| **T-09** | referee's verification batch | V3, V4 reconfirmed; **V5 answered**: the corpus computes two integrals, signed and unsigned, and calls both $J$. No inconsistency, one missing sentence. V1/V2 deferred with reason | §35.4 |

| **T-12** | the unassigned $k=1$ rung | **assigned.** It is the Gibbons–Hawking–York term, exactly and with the right normalisation. And in a flat ambient the bulk term vanishes identically, so the *whole* gravitational action of a region is its boundary term | §34b.1 |

**Still open from the queue:** T-03 only, and it is likely unnecessary — §26a
supersedes by elementary means the argument T-03 was to strengthen. *(Withdrawn 15 October 2026:
§26a is a $C^2$ statement and does not supersede §17.5a; T-03 is reopened.)*


**WITHDRAWN, September 2026 — tests T-06 and T-10 and everything they generated.** *An
external referee proposed two tests, both of which returned results that were folded into
§2 and both of which were subsequently found to be wrong. The referee identified the errors
and reported them; they are recorded here in full because the material was briefly in this
document.*

| withdrawn | why |
|---|---|
| Corollary 2.2a, the $\gamma v/c = \sin\theta$ identification | Two faults. It described Corollary 2.2 as using a tangential/normal **ratio**, which is false — Corollary 2.2 already works in components, $u_w^2 = 1-v^2/c^2$, so $u_w = 1/\gamma$ and the tangential part is $v/c$. And its own identification bounds $\gamma v$ by $c$, since $\sin\theta \le 1$, hence $v \le 0.707c$, which is false for a relativistic particle |
| Corollary 2.2b, redshift from a conserved impact parameter | depends on 2.2a |
| Remark 2.2c, straightness tangential not radial | depends on 2.2a |
| Remark 2.6b, the photon at $\sqrt2\,c$ | It attributes to the photon's own four-velocity a change in the advance coordinate that belongs to the **leaf's** motion, and it contradicts Corollary 2.5, which is correct: light is the limiting case $u_w = 0$, the budget spent within the leaf, the photon carried along as the leaf advances |
| the peculiar-velocity bullet of Remark 2.6a | cites 2.2a |

**Corollaries 2.2, 2.3 and 2.5 are unchanged and were correct as written.** The rest of
Remark 2.6a — the $S^3$-versus-$H^3$ constraint surface, and the composition failure —
predates this pass and stands.

**Inherited does not mean primitive — stated once, plainly, because it has been misread.**
The arena is $E^4$, and spacetime is reconstructed from it: metric and signature together are
**outputs**, exactly as the Lorentzian signature is the output of the Osterwalder–Schrader
reconstruction (§4.3). "General relativity is inherited" is **not** the claim that the metric
is primitive. It is the claim that **what the reconstruction returns satisfies Einstein's
equations unmodified** — no extra field, no weakened equation, no surplus solution space.

It follows that if $E^4$ is primitive then everything on the Lorentzian side must have an
$E^4$-side origin, **gravity included**. A measure for the gravitational sector is therefore
a *consistency requirement* of the framework and not an optional extension: were gravity to
have a measure that $E^4$ cannot produce, something primitive would be stranded on the
Lorentzian side and $E^4$ primacy would be false. This is why the corrugation measure of §34j is
load-bearing rather than speculative, and why its failure would be fatal.

*An external reading of the corpus took "inherited" and "induced" to be in competition and
concluded that one must be dropped. That reading is rejected on substance — it assumes
inherited means primitive — but accepted on presentation: a careful reader found the corpus
self-contradictory, which means the earlier wording was doing the wrong job. The genuine
tension in this area was different; it was §34ca, **now resolved by `test_192`.***

**Corrections to the first pass.**

1. **The Yamabe identification was over-read.** It was recorded as two independent routes
   meeting at one operator. It is not: the trace law contains $\xi R$, and on the unit
   $S^3$ with $R=6$ the term $6\xi$ *is* $\xi R$, so at the conformal value
   $\xi = (d-2)/4(d-1) = 1/8$ it equals $R/8$ by definition. What the computation
   establishes is that the **derived** trace law carries the correct conformal structure —
   a consistency check on the derivation, not a coincidence between two constructions.
2. **The $a_1$ heat-kernel bound certifies less than was claimed.** It rests on
   Alexandrov–Fenchel, which requires convexity, so its failure certifies
   non-**convex**-realizability only. The repair is a two-leg pincer and is given in
   §27a below.
3. **The canal tie being variational is partly forced.** $J$ is stationary on the
   realizable set and the tie *is* the realizability condition for that family, so
   stationarity there is automatic; the quartic order follows from the absence of a
   transverse-traceless part. What is genuinely contingent is that the stationary point is
   a **maximum**.
4. **Codazzi computations in this corpus require `expand_trig` before `simplify`.** On the
   round $S^3$ the naive chain reports a spurious nonzero component,
   $(\sin 2\chi\tan\chi + \cos 2\chi - 1)/(2\tan\chi)$, which `simplify` alone will not
   reduce. Any such computation must carry a positive control.

### September 2026 revision note, THIRD pass — Pass 1 of the rebuild

**Scope of this pass: retractions and errata only.** No new material, no
reframing. *Each item was checked against the text before being applied, and two
items on the working list turned out to be wrong about this document.*

#### Applied

| | |
|---|---|
| **$\ker DF$ scoped to $\gamma$** | the grading table in §37a stated it unscoped. §13's statement was already correct ($\ker DF_\gamma$, with the subscript), as was the second-variation argument, which now also carries the general-$g$ form: **off $\gamma$ the fourth kernel direction is $P_\perp KP_\perp$**, proportional to $P_\perp$ only when $K\propto g$ |

#### Checked and NOT applied — the working list was wrong about this document

| item | finding |
|---|---|
| *"the degenerate rank rises to 3"* | **not present.** The claim lives in `test_233`, which is retracted separately; this document never made it |
| *"$\kappa_* = \sqrt{\pi/8}$, the one-quantum proxy"* | **not present.** §18 states the ceiling as $\lvert\nabla f\rvert < 1$ with no numeric value, which is correct |
| *"$\sum C^2 = 16\cosh 4z$ should be $16$"* | 🔴 **APPLIED — the erratum was correct and my first check was not.** $16\cosh 4z$ is the sum of squares of the **coordinate components**, which is **not a tensor norm**. Computing the invariant $C_{abc}C_{def}g^{ad}g^{be}g^{cf}$ from the Christoffel symbols of the standard left-invariant metric gives **$16$ exactly**, constant in $z$. *I verified the arithmetic of a quantity without checking it was the right quantity — the same error class this document's severity grading exists to catch* |
| *"the $b_1=0$ monotonicity mechanism"* | **not present.** The document states $b_1 = 0$ as the condition, which is correct, and does not give the faulty reason |
| *"the exhaustion is needed for the Baire upgrade"* | **not present** |
| *"$\mathrm{Sol}^3$ excluded by degeneracy"* | **already correct** — §27a says explicitly that the exclusion is *"by the criterion itself rather than by"* degeneracy |
| *"ADM gauge, Paper VII Part V"* | **already qualified** — §25a distinguishes the part of the placement freedom that is not ADM gauge |
| *"returns GR without qualifier"* | **not present** in that form |

> **Six of eight items on the Pass-1 list did not apply to this document. Two
> did.** *The derivation document was in better condition than the working
> ledger, but not in perfect condition — and my first pass over the
> $16\cosh 4z$ item got it wrong in the direction of leaving an error in.
> Recorded so that later passes do not re-apply the six, and do not undo the
> two.*

### September 2026 revision note, THIRD pass — Pass 2 of the rebuild

**Scope: corrections to standing claims — statements not wrong but imprecisely
scoped.** *Every item was checked against the text before being applied.*

#### Applied

| | |
|---|---|
| **§34c** | the $k=2$ entry $w = -1/3$ now records its **second reading** — spatial curvature, which shares the exponent $a^{-2}$ with cosmic strings. *The companion thermodynamics paper derives the same number for the ladder's own $E$ and $V$ and reads it the second way; the two are not competing* |

#### Checked and NOT applicable — the whole of the rest of the Pass-2 list

| item | finding |
|---|---|
| *"the exhaustion's purpose"* | **not present** |
| *"$\mathrm{Sol}^3$ excluded by degeneracy"* | **already correct** — §27a states the exclusion is by the criterion itself |
| *"XCF and Huisken are not equals"* | **XCF appears only in a literature note**, about Cao–Ni–Saloff-Coste's monotonicity of the Einstein volume under the flow — *a different claim, and correct as stated*. Huisken is absent, which is a **Pass-3 addition**, not a Pass-2 correction |
| *"$S_{\rm ext}$ is a Willmore energy, not an entropy"* | **not present** |
| *"the Einstein–Hilbert action names two objects"* | the one occurrence is in the **Regge–Teitelboim comparison table**, where it means their object and is unambiguous |
| *"the quermassintegral index convention"* | **no ambiguity to fix.** The document writes $\int\sigma_k\,dV = \binom3k 2\pi^2 a^{3-k}$ directly, which sidesteps the labelling question entirely — **and the four values were verified against the companion papers' $W_k$** |
| *"$\langle T\rangle$ sources $h$"* | **not present** |

> **Seven of eight Pass-2 items did not apply. One did, and it was an addition
> rather than a correction.**
>
> *The pattern across both passes is consistent: **the working ledger accumulated
> corrections to itself over a long session; this document did not.** Most of what
> the ledger records as "needs fixing" was never broken here. That is worth knowing
> before Pass 3, which is the pass with real volume — and it means the risk in
> Pass 3 is **duplication**, not correction.*

### September 2026 revision note, THIRD pass — Passes 3 and 4 of the rebuild

**Pass 3 (additions), in four sub-passes by destination.** *Each was preceded by a
coverage check, because the Pass-1 and Pass-2 finding was that this document was
largely already correct and the risk was **duplication**, not correction.*

| sub-pass | added |
|---|---|
| **3a** | **§§34f–34i** — the chain rule **is** the first law; the free energy is the Einstein–Hilbert rung with $E = 2F$ a Legendre transform; thermodynamic consistency selects the round leaf via **Alexandrov–Fenchel**; the second law is **monotone Hadwiger**; and **two ladders**, bulk and boundary, which gives §34a's parity grading a mechanism |
| **3b** | **§§34j–34m** — the ceiling derived from the **four**-dimensional propagator, **forcing $\sigma = 9/4$**; the matter kernel **defines** the metric rather than sourcing one, so $G$ is unchanged and the theory is not bimetric; the **area law as a consequence**; and the parameter count |
| **3c** | **Remarks 11.4c–h** — the branch-free variable $P = \operatorname{adj}\mathbb M$, its equation, the equivalence, and Thomas's prior claim to both the identity and the clearing; **§26b** — the isoparametric route and the classical trichotomy; **§26c** — connectivity via Huisken |
| **3d** | **Remarks 4b.3a–c** — the shared $\mathbb Z_2$, the handedness caution, two arrows; and **Part Xa**, a relation-to-existing-work Part the document did not have |

#### A structural defect fixed

**Three passages referred to "§7's corrugation measure". §7 is the Frobenius
criterion; the measure had no home in this document at all.** *All three now point
to §34j, which exists.*

### September 2026 revision note, FOURTH pass — the dimensionality frame

**Pass 4 placed the $n=3$ framing and swept every dimensional argument for
coherence.** *Two findings.*

#### The apparent contradiction, resolved — Remarks 34.2a–b

**Proposition 34.2 says the exclusion sharpens with dimension and $n=3$ is the most
permissive case. Thomas §6 says that above $n=3$ Codazzi follows from Gauss.**
*Those look opposed.* **They are the same fact**, and the counting shows why:

$$\frac{n^2(n^2-1)}{12} - \frac{n(n+1)}{2} = \frac{n(n-3)(n+1)(n+2)}{12},$$

**zero if and only if $n = 3$.** *At $n=3$ Gauss is **square**, solves for $K$, and
does not obstruct — so the obstruction moves to **Codazzi**. At $n\ge4$ Gauss is
**overdetermined** and is itself the obstruction, sharpening as $n$ grows, while
Codazzi becomes redundant.* **The criterion has content at $n=3$ precisely because
Gauss does not obstruct there.**

#### A notational collision — §18

**Theorem 18.2 used $n$ for a far-field decay exponent**, while the rest of the
document uses $n$ for the leaf dimension — **and both take the value 3, in
unrelated senses.** *The exponent is now $p$ throughout that block.*

### September 2026 revision note, FIFTH pass — the mechanical sweep

**Pass 5 checks rather than changes.** *Four items.*

| | |
|---|---|
| **repeated numbers** | $9/4$, $\sqrt{6\pi}$, $16\pi^2\sigma$, $2\pi^2$, $64\pi^2t^2$, $0.2071$, $3\pi\chi/2$ — **each appears identically wherever it appears.** No drift |
| **contents list** | **was stale** — 64 sections in the body against 39 listed. **Part IXa had no entry at all**, and none of §§26b–26c, §§34f–34m or Part Xa was listed. Now complete |
| **new sections** | all eleven present and reachable |
| **kill conditions** | **checked and answered — see Remarks 37.1 and 37.2** |

#### On the kill conditions

**The third pass adds no new row**, because the thermodynamics is a reading of
structure already present rather than an independent prediction. *But §34g makes
the shear row a **double** failure — Theorem 15.1 and the Alexandrov–Fenchel
equality case both break on one observation — and **§34m removes the dials**: with
zero free parameters there is nothing to adjust, so every existing row is a harder
condition than it was.*

**And one condition is stated but deliberately kept out of the table:** the
tensor-to-scalar ratio, *because the calculation is gated*. **A condition recorded
as a condition, not as a result.**
*October 2026: the tensor side is now computed (`test_262`), and the condition is in §37's
table as potential, not definite (Remark 37.2).*

### October 2026 revision note

*4 October 2026, with git as the record of every change.* Additions, each with its test:
§5 Remark 5.4 updated and Remark 5.5 added (the tension's Euclidean origin; the ceiling
as the reality condition — `test_257` A); §18 Condition 18.1 cross-referenced; §34j
Route 2 (the native derivation on the $S^3$ stack: one field, $G = 6\pi/\Lambda^2$ with $\Lambda$ the ultraviolet cutoff,
$\sigma = 9/4$ — `test_258`) and Remarks 34j.7–34j.8 (the regulator forced by
reflection positivity; one field — `test_257` B, C); §34k.1 stated exactly
(`test_256`) with the scope of Corollary 34k.2; Remark 34k.5 (corrugations at $c$);
§34ca and §34m (one field; the induced $a_0$ equals $\sigma$ at saturation); §36a (the
two halves coupled through the geometry); Corollary 34k.2's scope settled for the
leaf-by-leaf measure (`test_259`); §35a's strong version answered (`test_260`) and its
question about the advance closed; Remark 28.4 (where each branch lives on a spherical
leaf: the horizon at the profile's turning point, the degenerate sphere at its
inflection — `test_261`); Remarks 34k.4 and 37.2 (the tensor sector on the stack: the
corrugation is conformally coupled, its composite a continuum from $L+4$ that is never
amplified — `test_262`); Remark 31.3 (what the first leaves must supply to the scalar
spectrum, how round the first leaves are, and the fourth-order measure that makes the lift
flat — `test_263`–`test_266`; the tilt is not a crossover between rungs — `test_268`; how
matter dents the leaf, and why the vacuum's cap area law is the caps' edges — `test_271`); Remark 34j.9 (the ladder's scale-free term, the
leaf's Casimir energy $31/(240a)$, and what it does to a lumpy leaf — `test_269`, `test_270`);
Remark 5.6 (the 122 orders as the ladder's spacing;
what it leaves on the leaf is the curvature term — `test_266`); Remark 26c.3 restated
(embedded indefinite leaves exist, in the radial-graph class too — `test_255`, `test_267`);
§4a.2c (de Sitter run back through OS: its time reflection is reflection through a leaf and
its boosts are that leaf's $\ell = 1$ tilts; $\Delta^2$ is the Paneitz operator of de Sitter's
weight, minimal × conformal; on the stack the inflaton is the corrugation plus a well on the
reflection leaf — `test_272`; restated 8 October so that only correlators cross);
Corollary 14.2 and the §37 table restated with the sign convention given (an open universe is
$\Omega_k > 0$ in Planck's sign; RETRACTIONS, 6 October); Remark 2.6c restated, 8 October:
one $E^4$, and time only through §4's reconstruction, so nothing at (I2) is open
(RETRACTIONS, 8 October; §2's (I1)/(I2) paragraph and §25a's second consequence follow);
Remark 25.8 added, 8 October (least slip read through the reconstruction: lift and slip, the
slip by harmonic, and the bound $|\dot V| < \dot a$ from monotone advance).

### 15 October 2026 revision note: the referee pass

*An external review of this document (15 October 2026; triage in
`working docs/current/KS_parked_referee_corrections_sep26.md` §7) was checked line by line and
applied here.* Proposition 4a.1 restated with the advance generator $\sqrt H$; Proposition
4a.3's spectrum normalised; Theorem 5.2's order of operations stated; Theorem 15.1(a) proved at
every amplitude by the isoparametric route; Theorem 22.1's iff scoped to its angular half;
Lemma 26a.1 and Theorem 26a.2 stated as $C^2$, withdrawing the claim that they replace §17.5a's
category split; §26b's CMC wording; §§25a and 32 given their setups; §33's $O(J)$ note brought
into line; §34b.2 corrected as its September note said; §34g's off-round definitions and the
meaning of $\chi$; Corollary 34k.2's "isotropic" made 4D-isotropic; Proposition 34k.1's
normalisation; Remark 34l.3 brought into line with §4a.2c; $J_{\rm abs}$ against $J_{\rm signed}$;
three uses of "lift"; Remark 37.2's frequency step. §§4a.2–4a.3 moved from inside §24 to Part I.
The Contents list completed, one duplicated paragraph removed, and the delimiters and
cross-references the review listed repaired.

**Part XII added** the same day: §§38–44, on chiral flatness, the realizability operator's further results and open problem 6, gauge fields, ER=EPR and the Page curve, Liouville and point–wake duality, the wavefunction, and the zeta function on the stack. Remark 34j.10 (Ceiling–Flamm) was added, with pointers from §§4b, 9, 11, 17, 26a, 28–30 and 34j–34k. Tests 273–296 are in the main suite and TEST_INDEX.

*Two wording repairs, 15 October 2026, late:* §44's GUE remark no longer says the advance "breaks time reversal" (E⁴ has no time; an oriented advance is not a generator without an antiunitary time reversal), and Proposition 40.3's Navier–Stokes bullet is marked as the reading after OS. *Framing pass, the
same night:* §42's gravitomagnetic bullet says "where nothing depends on the advance" for
"stationary slice"; the Flamm-profile paragraph of §28 marks its time-symmetric reading as [OS];
§4a.2's operator is "advance-independent" (time-independent only after OS).

*17 October 2026, the second external review.* A second review of the whole document verified every Part of the body with no significant issues. Its requests are applied: Remark 4.3a scoped (the measure's $SO(4)$ is exact below the wall, and the wall's frame is the leaf), with the matching sentence in Remark 34j.7; Remark 17.5a gains why the whole leaf cannot be flexible (`test_301`); "The argument in one page" scoped on signature and the radial graph; the superseded lines in the earlier revision notes annotated where they stand; the cutoff $\Lambda$ named at its first use, Part VI's heading moved to §26, a citation corrected in Theorem 26a.2's proof, and $G = 1$ stated for §34f. From the working doc the same day: Corollary 2.5's photon is now a consequence (`test_300`), and Remark 31.3 cites GR's closed-universe operator (`test_298`). Remark 4.3a also says "measure" where it had said "dynamics". Also on 17 October: these notes moved to this appendix in date order, and three results first found in an independent re-derivation from the postulate were added, each repaired and tested: Theorem 15.1's proof regime (a′), Bianchi IX excluded by algebra alone; Remark 25.8's least slip as Hamilton's principle; and Remark 40.2a, a closed leaf carries no net charge, with its row in §37 (`test_302`).

### 22 October 2026 revision note: Part XIII and the stale-line pass

*Later the same night:* §74 added, Yang–Mills on the walled leaf (write-up L27). *24 October:* §75 (simple connectivity is causal) and §76 (cosmic censorship, `test_313`) added; Corollary 29.2 updated in place. *Later on 24 October:* §77 added, an exploratory note that closes nothing (write-up L30). §78 added (write-up L31): GPT's rows 31–37 checked into the matrix (`test_314`), cross-links in nineteen earlier rows, cell 18.7 and §65's verdict corrected in place, §77.6 credited. §79 added (write-up L32): five of the new rows' blanks filled (`test_315`). §80 and §81 added (write-up L33, L34): interleaf information as a function of leaf-space distance, and the ladder along the advance (`test_316`); cell 34.6 filled, 35.6 upgraded, §78's lead closed. §82 added (write-up L35): the uniform star's interior (`test_317`); Remark 25.8, §42.4 and §47 scoped to vacuum in place. §83 added (write-up L36): the lapse inside matter is the tilt times the focusing of radial light, Jacobson's null equation; Newton as inner mass plus outer shells; growth plus restacking on the round leaf, with Buchdahl as growth beating restacking (`test_318`). §82's framing repaired in place, the notes in Remark 25.8, §42.4 and §47 replaced, and §72's lapse item closed. §84 added (write-up L37): the Einstein tensor sector by sector, radiation, rotation and the cosmological stack, with the binary pulsars, GW170817, Gravity Probe B and LAGEOS + LARES 2 (`test_319`–`test_321`); Remark 34k.5 annotated as computed. §85 added (write-up L38): the cosmology refit Part K 1f asked for (`test_322`, and the pipeline in `working docs/current/refit_24oct26/`); §64.2's check owed, Remark 5.6 and matrix row 16 annotated. §86 added (write-up L39): what two leaves share, exactly, found through the matrix graph (`scripts/graph/`); cell 35.8 filled, 8.6 and 26.7 cross-linked (`test_323`). *25 October:* §86.1's remainder corrected in place and §86.4 added, the near–far duality, from GPT's review of the Atlas; cell 26.6's remainder corrected the same way, 26.7 linked to Ramanujan's $\zeta(3)$ formula (`test_323` P5–P9). §87 added (write-up L40): seven blanks of rows 31–37 filled from GPT's worked connections, each checked independently (`test_324`); 36.7 annotated; four blanks left, with reasons. *26 October:* §88 added (write-up L41): the realizability operator's symbol at every nondegenerate point, for the rewrite of the maths papers (`test_325`). Ellipticity holds exactly where the first Newton tensor is definite, which corrects maths papers 4 and 5. Cartan's test holds with equality, which proves paper 4's involutivity with corrected numbers. `test_231`'s characters and `test_232` P2's rank are retracted (`RETRACTIONS_sep26.md`). *Later on 26 October:* §88.6 added (`test_326`): at fifteen special shape operators, the umbilic one included, the symbol module is exactly the linearised immersions' and Cartan's test holds with equality; §88.5's attribution corrected in place (the uniform symbol proof is the audit's P4-X01). *27 October:* §89 added (write-up L42, `test_327`): the round sphere with the full nonlinear operator; §79.1's "Branson's $P_3/\sqrt2$" scoped in place to a match of multipliers. §90 added (write-up L43, `test_328`): hypersurfaces swept by round 2-spheres; the canal tie's amplitude half is false, corrected in place in §§22–24 and the open-item lists. *28 October:* §91 added (write-up L44, `test_329`): the polynomial form at the degenerate locus; Remark 11.4f scoped in place.

*Part XIII added below Part XII:* every result of the 15–22 October working write-up not already in
the body, in full (§§45–71), each section stating what it bears on above and what it closes, with
the status of the open items (§72) and references (§73). Nothing earlier was replaced. *The
stale-line pass:* eleven lines that said "open", "not derived" or "not claimed" about things since
settled are restated in place, the old wording quoted (Corollary 2.3, Remark 2.6a, Remark 5.4, §25a's
Friedmann term and Remark 25a.1a, §26a's scope, the CMB seed, both §34m warnings, the Page-curve
paragraph, the failure record, §37's scalar). Two first updates the same night were withdrawn: the
Friedmann term called "inherited" (it is derived: gravity is induced, §34k) and "the framework adds no
scalar" (the inflaton is one).

## The synthesis as it stood on 13 November 2026, before it was brought to current form

The synthesis was brought to the ledger's statuses: the operator's symbol as MA states it; the corrugation conformally
coupled on the stack; the horizon by the vertex curvature and the full turn; collapse stopped by the cap; the Big Bang as
the stack's first leaf; the exact Kerr leaf; the canal tie angular; the kill conditions of §37; the unsolved problems
from `OPEN_PROBLEMS.md`; and a section on fields, the quantum and number (Parts XII–XIII). Its earlier text:

# Kinematic Selection

**The complete account. September 2026.**

*Every result here is proved in the complete mathematical derivation, cited by
section. The derivation cites the tests. This document is the story.*

---

# I. The postulate

**Spacetime is not fundamental.**

Space is flat Euclidean four-space with no time in it, and matter lies on its
proper-time level sets, three-dimensional hypersurfaces of it: the leaf. Lorentzian
spacetime is what Osterwalder–Schrader reconstruction returns from the Euclidean
measure the leaf carries. *§1.*

That is the whole postulate. Everything below is forced by it, the advance first.

## The four-speed budget

In $E^4$ every trajectory satisfies $u_w^2 + \lvert\mathbf u_\perp\rvert^2 = 1$.
Massive matter spends part of its budget in the leaf and the rest advancing:
$d\tau/dt = u_w = \gamma^{-1}$. **Light spends all of it in the leaf and none on
the advance** — $u_w = 0$, proper time frozen. A photon does not advance under its
own power; it is carried by the leaf. *§2.*

**Special relativity is not assumed. It is the budget.**

## The arrow

The leaf advances along its normal, monotonically, from small leaves to large, and
none of that is assumed (Theorem 3.1). The reconstruction's evolution runs forward
only. Parallel copies of a convex leaf exist outward at every distance and focus
inward at a finite one, so a stack has one end, on the small side. A nucleated round
leaf, continued through its equator, is at rest at nucleation and grows ever after.
Every rung of the ladder, the entropy among them, grows exactly when the advance is
outward. *§3.*

**And the arrow is not put in by hand.** Reflection positivity of the fermion
measure holds on the forward pole and fails on the backward one: forward gives
eigenvalues $(0,0,2w,2w)$, positive semi-definite; backward gives
$(0,0,-2w,-2w)$, never. **If the orientation were gauge, both would work.** *§4b.*

There is a second arrow, from a different direction, in §V. They point the same
way.

## What reconstruction gives back

The Euclidean measure on the leaf is reflection-positive. OS reconstruction
returns a Hilbert space, a positive Hamiltonian, and the Poincaré group.
**Lorentz invariance is an output, not an input** — the postulate supplies a flat
ambient and the leaf, the leaf's advance is forced, and the group comes out. *§4, §4a.*

# II. The two conditions

A leaf family exists only if two things hold, and neither is negotiable.

## Condition (A) — the advance must be irrotational

A congruence admits orthogonal hypersurfaces if and only if its vorticity
vanishes. That is Frobenius. **Rotating cosmologies are excluded outright** — not
by dynamics, but because there is no leaf family for them to be a history of.
*§7.*

Van Stockum and Gödel both fail it, at every point. *§26, §27.*

Irrotational congruences can be constructed where they exist, by
Hamilton–Jacobi. *§9.*

## Condition (B) — the leaf must embed

**Not every Riemannian three-metric is a hypersurface of $E^4$.** This is where
the content is.

*The two conditions are stated together in §6, and each is closed off in a summary
— Condition (A) at §10, Condition (B) at §20.*

## The threading theorem

**A congruence that threads the leaf does not rotate it.** That is what makes
frame dragging compatible with Condition (A), and it is proved before any
particular spacetime is examined. *§8.*

# III. Realizability

## The criterion

Write $\mathbb M$ for the Einstein-tensor form of the curvature. The Gauss
equation of a hypersurface immersion is
$R_{abcd} = K_{ac}K_{bd} - K_{ad}K_{bc}$, and in three dimensions it **solves**:

$$\mathbb M = \operatorname{adj}K, \qquad K = \pm\sqrt{\det\mathbb M}\;\mathbb M^{-1}.$$

The second fundamental form is determined by the metric, up to one sign. **So
Codazzi is no longer a condition on $K$ — it is a condition on $g$ alone**, and it
is overdetermined: Codazzi has nine components, four of them identities, so it imposes five
genuine conditions per point; its symbol has rank 2, an excess of three per point (`test_232`).
*§11.*

## Why three dimensions

A Riemannian $n$-manifold has $n^2(n^2-1)/12$ curvature components against
$n(n+1)/2$ components of $K$. The difference is $n(n-3)(n+1)(n+2)/12$, **zero if
and only if $n = 3$.**

| $n$ | curvature | $K$ | Gauss is |
|---|---|---|---|
| **3** | **6** | **6** | **square** |
| 4 | 20 | 10 | overdetermined |
| 5 | 50 | 15 | heavily so |

**Three dimensions is the unique case in which Gauss is square, and that is why
it can be solved at all.** *Remark 34.2a.*

**And it is why the classical literature stops above it.** Thomas needs
$\operatorname{rank}b \ge 4$ for Codazzi to follow from Gauss — impossible at
$n=3$, where the rank is at most three. Vilms and Chow need $n \ge 5$. Cartan and
Dajczer–Jimenez–Vlachos need $n \ge 5$. And $\dim\Lambda^2V = n$ only at three,
which is why the bivector methods degenerate there.

> **Above three dimensions Gauss obstructs and Codazzi is redundant. At three,
> Gauss does not obstruct and the obstruction moves to Codazzi. The criterion has
> content exactly where the classical machinery does not reach.** *Remark 34.2b.*

## The branch

The sign is a real ambiguity and it is avoidable. Set
$P = \operatorname{adj}\mathbb M = (\det K)K$: **polynomial in the curvature, even
under $K \to -K$, regular where $\det\mathbb M = 0$, positive definite exactly
when $K$ is definite.** The criterion becomes

$$2(\det\mathbb M)\,\mathrm{Cod}(P)_{abc} = (\nabla_a\det\mathbb M)P_{bc} - (\nabla_b\det\mathbb M)P_{ac},$$

**equivalent to Codazzi wherever $\det\mathbb M > 0$** — which includes the
indefinite branch, since $\mathrm{Sol}^3$ has signature $(+,-,-)$ and
$\det\mathbb M = +1$. *Remarks 11.4c–f.*

**The double adjugate and this clearing of the root are Thomas's, 1936.** What is
added is the tensor form — and the reason it matters is that **you cannot take
the principal symbol of a resultant system**, which is what Thomas leaves it as.
*Remark 11.4g.*

**And the sign field is globally orientable.** Thomas §9: the signs can be chosen
continuously on a simply connected domain, fixed by one choice at one point. His
§11 gives conditions **necessary and sufficient** for type $\ge 3$ over a simply
connected space. **$S^3$ is simply connected**, so the criterion certifies
**global** realizability, not merely local immersion. *Remark 11.4h.*

## The operator

$F$ is third order, and its principal symbol composes the Codazzi symbol, the
inverse of $D(\operatorname{adj})$, and the linearised curvature symbol. The
middle factor is invertible exactly when $\det\mathbb M \neq 0$ —
$\det D(\operatorname{adj})_K = -2(k_1k_2k_3)^2$, **signs irrelevant**, so the
whole analysis extends to indefinite $K$.

**Rank exactly 2, kernel exactly 4, at every non-degenerate $K$ and every
covector.** The kernel is the gauge directions plus $P_\perp KP_\perp$. At a given
covector this is the conformal direction iff $P_\perp KP_\perp$ is a multiple of $P_\perp$, and at
every covector iff $K \propto g$. *§13, §88.* *(Corrected 26 October 2026. It read: "which
coincides with the conformal direction **only at the round metric**". $K = \mathrm{diag}(3,2,2)$
at $\xi = e_1$ is non-umbilic and coincides; `test_325` P2.)*

**And the split is York's:** $6 = 2 + 3 + 1$. **The kernel is $3+1$ and the image
sees transverse-traceless only**, wherever $F$ is elliptic (below). Rank and kernel are not two computations — they
are one decomposition.

**The symbol is injective on TT at $\xi$ iff $\xi^{\mathsf T}(\sigma_1g - K)\xi \ne 0$**, so $F$ is
**overdetermined elliptic exactly where the first Newton tensor $\sigma_1g - K$ is definite**:
everywhere on the convex branch, and on the indefinite branch iff $k_1 + k_2$ and $k_2 + k_3$
share a sign. *(Corrected 29 October 2026, derivation §92: definite $\sigma_1g - K$ is where the
transverse-traceless slice serves, not where $F$ is elliptic. The kernel of the symbol is the linearised
immersions' at every covector, so $F$ is nowhere elliptic modulo diffeomorphisms alone and injective modulo
the immersions everywhere; `test_332` P3. The sentence is otherwise as written.)* The realizable set is **meagre** in either case, empty interior in
$C^{k,\alpha}$, $k \ge 4$, because meagreness needs only $DF_g \ne 0$, which the rank-2 symbol gives
everywhere. *§26a, §88.* *(Corrected 26 October 2026. It read: "**The symbol is injective on
TT**, so $F$ is **overdetermined elliptic**, and the realizable set is **meagre**".
$K = \mathrm{diag}(2,3,-3)$ at $\xi = e_1$ has the TT kernel element $\mathrm{diag}(0,1,-1)$; `test_325` P2.)*

**The exhaustion once used for this is not needed for the Baire step** — a
relatively closed set with empty relative interior is nowhere-dense
automatically. It bounds the ellipticity ratio, which is a different job.

**And the $P$-equation has the same symbol up to a nonzero factor**: rank 2, kernel 4,
TT-injective exactly where $F$ is. Meagreness and ellipticity carry across unchanged. *(Corrected
26 October 2026. It read: "the same symbol: rank 2, kernel 4, TT-injective".)* **What it does not fix is the
degeneracy** — both sides carry $\det\mathbb M$ or its gradient, so both vanish
identically at $\det\mathbb M = 0$ and the equation says nothing there. *(Scoped 28 October 2026, derivation §91: on realizable metrics. Where $\mathrm{rank}\,\mathbb M = 2$, which no realizable metric
reaches, it is a genuine first-order condition.)*

## The radial graph

**The scalar sector has an exact description.** A leaf written as a radial graph
over $S^3$ satisfies an exact identity relating its profile to the induced metric,
and **the identification "scalar sector = radial-graph class" is proved**, not
assumed. *§12.* **This is what makes the scalar side of the mode taxonomy
computable at all.** *The class also contains embedded indefinite leaves:
$r = 1+\varepsilon\cos2\chi$ is indefinite on an equatorial band for $\varepsilon > 1/5$
(`test_255`).*

## Corrugations

Codimension one cannot carry tensor content smoothly — the symbol excludes TT from
the kernel, so a smooth leaf has no gravitational waves. **They ride as
corrugations**: normal displacements $f$, with induced perturbation
$h = \nabla f\otimes\nabla f$. *§17.*

**Two conditions on them.** The **causal ceiling** $\lvert\nabla f\rvert < 1$,
which is not a postulate but the spacelike condition — beyond it the reconstructed
metric is not Lorentzian. And **tensor content requires $\ell \ge 2$**. *§18, §19.*

**The rough object is the embedding; the smooth object is the metric.** That is
Nash–Kuiper, and **meagreness is what forces it**: if smooth embeddings were
generic, no corrugation would be needed. **Two halves of one statement.**

**And the ceiling bounds the flexibility rather than removing it.** With
$h = s^2/2$ and $s < 1$, maximum strain $1/2$. Standard Nash–Kuiper lets the
gradient grow without bound; this does not.

# IV. What is selected

**The round three-sphere. By three routes, from three fields, with no shared
premise.**

## The exclusion atlas

| geometry | sectional curvatures | fails on |
|---|---|---|
| $S^3$ | $(\tfrac14,\tfrac14,\tfrac14)$ | **realizable** |
| $\mathrm{Nil}$ | $(-\tfrac34,\tfrac14,\tfrac14)$ | the criterion |
| $\mathrm{Sol}$ | $(-1,-1,1)$ | **Codazzi** — $\det\mathbb M = +1 > 0$, not degenerate |
| $\widetilde E(2)$, $\mathbb R^3$ | $(0,0,0)$ | degeneracy |
| $H^3$ | negative | §14 |
| $T^3$ | — | §16 |

**$\mathrm{Sol}$ is the instructive one:** non-degenerate, and excluded by the
criterion itself. *§27a.*

**And no compact leaf can be everywhere degenerate** — at the point farthest from
the origin the body is supported by a sphere, so $\det\mathbb M > 0$ somewhere.
*§26a.* **Non-unimodular Bianchi is excluded by proof**, not by sampling.

**Homogeneous anisotropy is excluded separately**, and it is the exclusion that
carries the strongest observational weight: an order-one homogeneous shear would
break the framework. *§15 — and §34g gives a second, independent reason.*

## The isoparametric classification

If any ambient-harmonic function is constant on the leaves, $C = F(a)$, then
$F'' + F'\Delta a = 0$, so $\Delta a = B(a)$ — **which with
$\lvert\nabla a\rvert = 1$ is the isoparametric condition.**

**Segre and Levi-Civita classified those:** hyperplanes, spherical cylinders,
round spheres. **Only the last has $\det K \neq 0$.**

**And the hypothesis is weaker than umbilicity.** Umbilic implies CMC — Codazzi
contracts to give it — but isoparametric needs only CMC. **The classification does
more work than the umbilic filter, and covers geometries the atlas never
enumerated.** *§26b.*

## The shape of the realizable set

**Meagre and connected.** Huisken's volume-preserving mean curvature flow
contracts the convex realizable set to the round metric, constructively.
Linearising, $\dot\varepsilon = -[\ell(\ell+2)-3]\varepsilon/R^2$: **every
$\ell\ge2$ mode decays, $\ell=1$ is neutral and those are the translations,
$\ell=0$ is the volume constraint.** *§26c.*

**Meagre and connected are compatible.** A line in the plane is both.

**The cross curvature flow is not an equal alternative** — it needs definite
sectional curvature, which on Bianchi IX fails at $e = 0.2071$, a basin of about
21% anisotropy. **Connectivity rests on Huisken.**

**Neither flow reaches the indefinite branch.** *The branch is populated by embedded
leaves: the peanut and dumbbell profiles, §26a's non-convex profile, and the radial graph
$r = 1+\varepsilon\cos2\chi$ for $\varepsilon > 1/5$ (`test_255`, `test_267`). On a closed
leaf an indefinite region always sits behind a degenerate locus, and one explicit
realizable path from the round sphere crosses it. Whether every indefinite realizable leaf
connects to the convex branch is open.*

**The machinery reaches the indefinite branch — the symbol, $P$, meagreness and
Thomas's type-3 theorem all work there — and so do the examples. The flows do not.**

## The classical trichotomy

**Beez–Killing:** rank $\ge 3$ is locally rigid. **Sbrana and Cartan** classified
the complement: the deformable nowhere-flat hypersurfaces at $n \ge 3$ have **rank
exactly two**, in four classes.

| rank | classical status | our locus |
|---|---|---|
| 3 | **rigid** | the non-degenerate branch |
| 2 | **Sbrana–Cartan**, deformable | **the degenerate locus** |
| $\le1$ | flat | excluded for compact leaves |

> **The deformable hypersurfaces are exactly those on the degenerate locus. The
> classical trichotomy and the branch structure are the same trichotomy.** *§26b.*

# V. The gravitational action, and its thermodynamics

## The ladder

The four quermassintegrals $\int\sigma_k(K)\,dV$ of the enclosed body **are** the
four terms of the four-dimensional Lovelock series.

| $k$ | rung on $S^3(a)$ | term | parity |
|---|---|---|---|
| 0 | $2\pi^2a^3$ | cosmological | even, bulk |
| 1 | $6\pi^2a^2$ | **Gibbons–Hawking–York** | **odd, boundary** |
| 2 | $6\pi^2a$ | **Einstein–Hilbert** | even, bulk |
| 3 | $2\pi^2$ | **Gauss–Bonnet** $= 2\pi^2\chi$ | **odd, boundary** |

**The ambient is flat, so the bulk vanishes and the entire gravitational action of
the enclosed region sits on its boundary.** *§34a.*

**And they are not four coincidences.** They are the coefficients of the Steiner
polynomial of the normal displacement:

$$\frac{d}{da}\int\sigma_k\,dV = (k+1)\int\sigma_{k+1}\,dV,$$

**pointwise in the principal radii, so true for any convex body.** *§34b.*

## Why exactly four

**Hadwiger** classifies the continuous rigid-motion-invariant valuations on convex
bodies as the intrinsic volumes — **there is no fifth valuation available to be a
rung.** **Lovelock** terminates at Gauss–Bonnet in four dimensions. **And odd
boundary dimension admits no logarithmic conformal anomaly.**

**Three fields, three arguments, no common premise.**

## The parity grading has a mechanism

Two asymptotic expansions carry a domain's geometry: the **heat-kernel trace**, in
integer powers of $t$ with **bulk** coefficients, and the **heat content**, in
powers of $\sqrt t$ with **boundary** coefficients. Under the diffusion bridge
$\delta \sim \sqrt t$, the Steiner exponents map as $\delta^k \to t^{k/2}$:

**even rungs → integer powers → bulk; odd rungs → half-integer → boundary.**

> **The parity grading is that split.** *§34i.*

**And it separates two ladders that are easy to conflate.** The heat-kernel
coefficients $a_0, a_1, a_2$ give the **couplings** — a cosmological term, $G$, the
conformal anomaly. The quermassintegrals give the **action terms**. **They meet at
the boundary, which is why in a flat ambient the whole action is a boundary term.**

## The first law is the chain rule

With the area law and the surface-gravity temperature,

$$E = \int T\,dS = \frac{3\pi a}{2} = \frac{1}{4\pi}\int\sigma_2\,dV .$$

**The energy lands on the Einstein–Hilbert rung.** Nothing required the integral to
produce a ladder element.

$$F = E - TS = \frac{1}{8\pi G}\int\sigma_2\,dV,$$

**the intrinsic Einstein–Hilbert action.** And $TS = F$ here, so $E = 2F$ — **the
Legendre transform**, and the standard Euclidean relation: Gibbons–Hawking gives
$I_E = \beta F$, and for Schwarzschild $I_E = \beta M/2$ so $E = 2F = M$. **The
ladder produces that structure with no black hole present.** *§34f.*

**And the temperature is not an input.** From the chain rule,

$$T = \frac{dE/da}{dS/da} = \frac{3\int\sigma_3}{2\pi\int\sigma_2} = \frac{1}{2\pi a} = \frac{\kappa}{2\pi}.$$

**The topological rung over the Einstein–Hilbert rung, equalling the surface
gravity by an entirely different route.** And $\int\sigma_3 = 2\pi^2\chi$ always,
so **the numerator of the temperature is topological and cannot vary.**

| rung | role |
|---|---|
| $\int\sigma_0$ | volume |
| $\int\sigma_1$ | **entropy** |
| $\int\sigma_2$ | **free energy**, and $E = 2F$ |
| $\int\sigma_3$ | sets **temperature** |

**The parity grading maps onto the thermodynamic roles** — and it was derived from
the behaviour of $\sigma_k$ under $K \to -K$, long before any thermodynamics.

**The scalings are dimensionally automatic.** What is not: that $E$ lands on a
rung, that $T$ is independently reproduced, and that the role assignment is
forced.

**And the last chain-rule step reads $dE/da = 3\pi\chi/2$: the energy grows linearly
at a rate fixed by the Euler characteristic.**

## The second law

**Monotone Hadwiger** classifies the monotone invariant valuations as the
nonnegative combinations of intrinsic volumes. Outward displacement grows the
body, so **every rung is non-decreasing.**

> **The second law is a classification theorem of convex geometry.** *§34h.*

**Huisken decreasing the area is not a violation.** That flow preserves volume and
is **not time evolution** — the advance is. **The flows that converge to the sphere
are proof devices; the physical evolution grows.**

**And this is the second arrow**, independent of §I's. They point the same way.

## Selection, thermodynamically

$$F = \frac{1}{8\pi G}\int\sigma_2 \iff \Big(\int\sigma_2\Big)^2 = 3\int\sigma_1\int\sigma_3,$$

**the Alexandrov–Fenchel equality case, which holds only for the ball.** On the
Minkowski sum of a ball of radius $r$ with a segment of half-length $t$, the
deficit is $64\pi^2t^2$, **zero exactly at $t=0$.** *§34g.*

> **The free energy exceeds the Einstein–Hilbert rung on every non-round convex
> body. The round leaf is the unique one where they agree.**

**And the ladder's inequalities are the classical ones:** Brendle, Hung and Wang's
Minkowski inequality reads
$\int\sigma_1 \ge 3(\int\sigma_3)^{1/3}(\int\sigma_0)^{2/3}$ here, with equality on
the sphere.

## The cosmological constant, and the equation of state

**The framework's statement about $\Lambda$ is about its equation of state, not
its value.** *§5.* The value is radiatively unstable, as in any induced-gravity
setting, and is listed as open in §X. **What is fixed is $w$.**

$$w = -\frac{3\int\sigma_3\int\sigma_0}{\int\sigma_1\int\sigma_2} = -\tfrac13 ,$$

**a ratio of rungs, and the curvature contribution of a closed universe** —
$\rho \sim a^{-2}$. *It should be: $E$ and $V$ are pure geometry of a round
$S^3$.* **A consistency check, not a prediction, and not a dark-energy claim** —
dark energy is $w \approx -1$ and lives in $a_0$.

**The per-rung ladder $w_k = -1 + k/3$ gives $-1, -\tfrac23, -\tfrac13, 0$**, with
$k=2$ the entry above. **The rungs cannot mix under rescaling, which is what
protects $w$ against renormalization.** *§34c, §34d.*

# VI. The measure

## The ceiling is derived, and it forces the tension

The corrugation is a **four-dimensional** field. Integrating out the frequency
gives the equal-time correlator $1/2\sigma\lvert\mathbf k\rvert$, hence

$$\big\langle\lvert\nabla f\rvert^2\big\rangle = \frac{\Lambda^4}{16\pi^2\sigma},
\qquad
\Lambda_{\rm ceiling} = \big(16\pi^2\sigma\big)^{1/4}.$$

**The heat-kernel cutoff at which the induced Newton constant is right is
$\sqrt{6\pi}$. At $\sigma = 9/4$ the ceiling gives exactly that number.** Read
backwards, $16\pi^2\sigma = 36\pi^2$:

$$\boxed{\sigma = \tfrac94 .}$$

> **Two independent conditions, one number, nothing tuned, a clean rational.**
> *§34j.*

**And the identity is purely Euclidean** — both sides computed before any
continuation, so no translation across the OS axis is involved.

**The leaf size cancels identically**, not asymptotically: the $S^3$ eigenvalue
cancels against the propagator, and $K = \Lambda a$ against
$\mathrm{Vol} = 2\pi^2a^3$ leaves nothing.

## Gravity is induced

With matter present the corrugation operator is
$-\partial_i\big((\sigma\delta^{ij} + T^{ij})\partial_j\big)$ — **which is
Laplace–Beltrami for a metric.** $T$ does not add a term; **it defines the
metric**, $g_{ij} \simeq (\delta_{ij} - T_{ij}/\sigma)/\sigma$.

**The heat kernel of Laplace–Beltrami for any metric gives
$(c_1\Lambda^2)\int\sqrt g\,R_g$ with $c_1$ universal**, so $1/16\pi G$ is the same
with or without matter.

> **One metric. Matter does not source it; matter is in it. The theory is not
> bimetric and the self-consistency question closes by construction.** *§34k.*

**"$\langle T\rangle$ sources $h$" is the semiclassical picture and does not
belong here.** In an induced theory the dynamics come from varying the effective
action.

**And the composite is a contact term.** $\langle\nabla f\nabla f\rangle$ is a
tadpole — algebraic, no Green function — where a metric perturbation in general
relativity is non-local. $\langle hh\rangle$ is a convolution of two massless
propagators: **branch cut, vanishing residue, no pole, no one-particle state.**

**Which leaves classical radiation untouched.** It follows the effective action's
Euler–Lagrange equation — standard general relativity, standard pole, standard
quadrupole formula. **The two-corrugon continuum is a statement about a quantum
composite. Both true, no conflict.** *The analogue is sound: the classical wave
equation has a pole and "phonon" is a quasiparticle.*

**Weinberg–Witten has no subject.** There is no fundamental graviton field and no
asymptotic one-particle graviton state.

## The light cone, and what matter does to it

Continuing the kernel, $\tau \to it$, gives the dispersion
$(\sigma+T^{\tau\tau})\omega^2 = (\sigma\delta^{ab}+T^{ab})k_ak_b$, hence

$$c^2 = 1 + \frac{T_{kk}}{\sigma} - \frac{T^{\tau\tau}}{\sigma}.$$

**A direction-dependent light speed set by the local stress** — a **medium**
effect, not Lorentz violation: no preferred frame, and the frame is set by whatever
matter is present. **The vacuum analogue of birefringence**, of order $10^{-79}$ at
nuclear density. *§34k.*

## The area law is a consequence

Free-field entanglement entropy across a surface is $\kappa A\Lambda^2$; induced
gravity gives $1/16\pi G = c_1\Lambda^2$. **The ratio is $\Lambda$-independent —
the same cutoff does both jobs.** *§34l.*

**The usual obstruction is absent for a reason that is the parity grading again.**
In induced-gravity models non-minimal coupling is needed to kill divergences in
$G$, and then the entropy is $S - Q$. **Jacobson and Satz: non-minimal couplings
affect the bulk but not the boundary couplings.** $\xi$ shifts $G$, a **bulk**
coupling; the entropy is a **boundary** quantity. **Here the cutoff is physical and
finite, so the divergence never arises.**

**Volume against area matters.** A thermal mode count gives volume — the $k=0$
rung; an entanglement count across a surface gives area — $k=1$. **The ceiling
regulates the entanglement sum; it is not a phase-space cell.**

## Field classes, and topology

| case | reflection positivity |
|---|---|
| static leaf, any mass, any coupling | **covered** |
| expanding, conformal coupling, massless; photons | **covered** |
| expanding, massive | not covered |
| **expanding, minimal coupling, massless** | **not covered** |

**The corrugation is massless and minimally coupled**, so on an expanding leaf it
is in the last row. *That gap is stated, not papered over.*

**The photon escapes** because Maxwell is conformally invariant in four dimensions
and the expanding stack is conformally $\mathbb R\times S^3$. Massive fields do
not, because the mass term survives the rescaling.

**And topology enters through $b_1$.** Harmonic one-forms number $b_1(\Sigma)$; on
$S^3$ that is zero, and the one-form spectrum $\omega^2 = (k+1)^2$ has a gap at
$\omega = 2$. **A zero mode would make the propagator diverge — an existence
failure for the measure, not a monotonicity failure.** *The gap is sharp:
Lichnerowicz gives $\lambda_1 \ge 3$ on the unit $S^3$ and the spectrum saturates
it, so by Obata there is no room to weaken the hypothesis.*

## Parameter counting

$a_0$, $a_1$, $a_2$ come from **one** heat-kernel expansion. **The cutoff is the
ceiling and the tension is forced.**

| | free parameters in the gravity sector |
|---|---|
| GR $+\Lambda+R^2$ | **three** |
| here | **zero** |

*Conditional on the field content, and a statement about counting, not agreement.*
*§34m.*

## Orientation, and the shared $\mathbb Z_2$

**The branch flip $K\to-K$ is an orientation reversal of the leaf.
$\gamma_4P_L\gamma_4 = P_R$ is an orientation reversal of the spinor. They are the
same $\mathbb Z_2$**, and both are broken the same way: the branch by
$\det\mathbb M > 0$, the chirality by forward reflection positivity.

> **One orientation choice, surfacing as both the embedding branch and the fermion
> handedness.** *Remark 4b.3a.*

**This predicts no handedness.** Left and right are labels; no experiment
establishes an absolute one. **The content is the correlation** — the leaf and the
spinors cannot be oriented oppositely — and it is a consistency requirement.
*Remark 4b.3b.*

# VII. Horizons, collapse, rotation, placement

## Horizons and thermality

The leaf has a boundary at a horizon, and **thermal periodicity comes from cap
smoothness** — the Euclidean cap must close without a conical defect, and the
period that achieves it is the inverse temperature. **The cap identity is general,
and $Z$ is the Euclidean cap radius.** *§28, §30.*

**Nothing closes** in the naive sense; the object that does close is the cap, and
a horizon in advance terms is where the leaf boundary sits.

## Collapse and the Big Bang

Collapse is a leaf-boundary phenomenon. *§29.* The Big Bang is the $a \to 0$ end
of the foliation — **and the foliation has no first leaf**, because $a$ ranges over
$(0,\infty)$, which has no least element. *§31.*

## The leaf in a rotating field

**Worked order by order** *(§33)*, on the rotating-field leaf *(§32)*. **Frame
dragging threads the leaf; it does not rotate it** — by the threading theorem of
§8, so Condition (A) still holds.

## The shell family and the canal tie

**The inhomogeneous case is the quasi-spherical Szekeres family**, and it embeds
through a Möbius chart. *§21.* **The constraint that ties the shells together —
the canal tie — is derived twice, independently:** once by decomposing the Möbius
map in the axisymmetric case *(§23)*, and once by per-multipole response in the
general case *(§24)*. **Two derivations, the same tie.** *§22.* *(27 October 2026: the tie's angular half stands. Its amplitude half is false, because a sphere in $E^4$ can tilt its 3-plane as well as translate; derivation §90.)*

*That the inhomogeneous family embeds at all is what stops the framework being a
statement about exactly one metric.*

## Placement

The placement freedom is **ADM gauge**. *§25, §25a.* Where it is not, that is
recorded.

# VIII. Dimension-generality

**The boundary is not an artefact of three dimensions.** The first-order boundary
generalises to $S^n$, $n \ge 3$, and **the exclusion sharpens with dimension** —
which is the same fact as Gauss becoming overdetermined. *§34, Remarks 34.2a–b.*

# IX. What would falsify it

| observation | excluded by |
|---|---|
| confirmed open universe ($\Omega_k > 0$, Planck's sign) | Theorem 14.1 |
| confirmed evolving $w$ | Theorem 5.2; Proposition 34d.1 |
| order-one homogeneous shear | Theorem 15.1 — **and §34g** |
| detected non-trivial topology | Theorems 16.1, 16.3 |
| rotating dust cosmology | Corollary 7.3 |

**None is exotic; each is actively searched.** *§37.*

**And zero free parameters makes every row harder.** A framework with three
adjustable couplings can absorb a discrepancy. **This one has nothing to turn.**

**One condition is stated but kept out of the table:** the tensor-to-scalar ratio.
The tensor side is computed (`test_262`): primordial tensors are negligible at first
order, and what remains is sourced at second order by the scalar perturbations. A
confirmed detection at current targets would count against the framework; it is
recorded as **potential**, not definite, until its two inputs are settled. *Remark 37.2.*

# X. What is open

| | |
|---|---|
| **the degenerate locus** | **not a gap in the selection** — Huisken preserves convexity so a convex leaf never reaches it, and every closed leaf has $\det\mathbb M > 0$ somewhere (Theorem 26a.2). *Erratum, October 2026: the conjecture recorded here, that a horizon sits on it, does not hold. The Flamm profile's vertical tangent at $r = 2M$ is a turning point, where $\det\mathbb M = 1/(256M^6) > 0$; the degenerate locus is the profile's inflection (`test_261`; derivation Remark 28.4).* |
| **the indefinite branch** | machinery covers it; **neither flow reaches it**, so connectivity is unknown |
| **primordial perturbations** | **the calculation has not been done.** The kernel's OS flip works (`test_250`); **the composite's has never been attempted.** It needs $S^3$ mode functions at low multipole, the Clebsch–Gordan convolution, and OS of a composite correlator. *A blue tilt appears in the partial chain (`test_242`, `test_243`), but that chain stops short of the flip* |
| **the cosmological term** | $a_0$ is Planck-scale against an observed $10^{-122}$ |
| **the interacting construction** | **the non-Gaussian step of the $E^4$ measure and its OS flip.** *There is no continuum limit to take: the ceiling is a geometric UV cutoff and the compact leaf an IR one, and the constructive-field-theory problem is about removing cutoffs, which this framework declines.* `test_241`: **reflection positivity is not the obstruction** |
| **quantitative almost-rigidity** | Kupferman–Maor–Shachar's positive infimal elastic energy is the tool, unconnected to the symbol |

# XI. Terminology, and two things routinely confused

**Two distinct normalities** — the normal to the leaf, and normality in the
measure-theoretic sense — are different objects and the document keeps them apart.
*§36.*

**The two halves of the framework are coupled through the geometry.** Selection
fixes the leaf; the measure lives on that leaf's one metric, which matter defines;
the causal ceiling is both the selection condition and the measure's cutoff; and
gravity and the area law come from the measure. There is no equation between a
quantum side and a classical side to formulate. *§36a.*

**Unitarity is geometrically unobstructed.** *§35a.*

**And §35 lists the quantities routinely confused** — the ones where two different
objects share a name and an argument slides between them. *The
$\mathrm{Sol}^3$ Codazzi norm was one such: a sum of squares of coordinate
components is not a tensor norm, and the invariant value is $16$, not
$16\cosh 4z$.*

## What this is not

**It is not embedding gravity** in the Regge–Teitelboim sense, where the embedding
functions are the dynamical variables of a modified action. **Here the embedding is
a selection condition, not a field equation**, and no action is varied with respect
to it. *§34e.*

**And claims are graded by severity**, so a computational check and a structural
result are not presented as the same kind of thing. *§37a.*

# XII. Relation to existing work

**The prior art is listed in three tiers and the tiers matter.** *§36b: read end
to end. §36c: the classical results the framework stands on. §36d: cited at second
hand and NOT read — which currently holds Rozenson's 1940–43 series, a third
independent solution of Gauss and Codazzi that may bear on the attribution in
§III.* **A citation list that does not say which is which is not a citation
list.**

**Most individual pieces are known.** Thomas's algebraic-characterization
programme and his §§9–11; Vilms's bivector method, whose curvature operator on
$\Lambda^2$ **is** $\mathbb M$ at $n=3$ and whose Theorem 3(ii) is the
non-degeneracy gate; Fodor's ceiling and height function; Beez–Killing and its
Sbrana–Cartan complement; Segre and Levi-Civita; Huisken; Hadwiger; Jacobson's
induced-gravity entropy; Jacobson and Satz's bulk–boundary renormalization;
Ge, Wang and Wu's Gauss–Bonnet–Chern mass, which uses Alexandrov–Fenchel to
**bound a mass from below** where §34g uses its **equality case to select a
geometry**; Myers's Lovelock boundary terms. **Part Xa lists them, and separates
what was read in full from what was cited at second hand.**

**What is not known is the arrangement, and the arrangement does the work.** These
pieces live in convex geometry, geometric analysis and gravitation — three
communities with little traffic — and the case they would have to meet in, a
compact hypersurface in a flat ambient, is too elementary for the analysts and the
wrong signature for the relativists.

---

## On method

**Every numerical claim is scripted, and every script states what it expects
before it computes.** Results that failed are kept as failed results; claims
withdrawn are kept as withdrawals, with the reason and the replacement.

**The derivation carries a severity grading and a revision note for every editing
pass**, recording what changed, what was checked and found not to need changing,
and where an earlier claim was wrong.

**A corpus that reports no errors over this volume of work is not being checked.**

## Version 4: the derivation by topic, 13 November 2026

The derivation is reorganised by topic as `derivation/KS_complete_mathematical_derivation_v4.md`. Every section keeps
its number and its text; the sections move into twenty-five Parts, each opening with the rows of `STATUS_LEDGER.md` it
proves and their routes. The Part XIII preface and its label table became the appendix; Part VIII's, Part IXa's and
Part Xa's prefaces open the Rotation, Ladder and Existing-work Parts. One label note ([E4], [OS], [M]) is in the front
matter. The ordering note in the front matter is restated: the Parts put a result after what it uses as far as the
topics allow, and the forward mentions of sections fall from 208 to 180. §57 of the Part XIII record routed its results
to the earlier sections they extend; each such section now ends with a See-also line to them. In-text references to
the old Roman Parts are by section. v3 is kept as `working docs/superseded_working files/KS_complete_mathematical_derivation_sep26_v3.md`.

| v3 Part | its sections |
|---|---|
| I | §§1–5 |
| II | §§6–10 |
| III | §§11–20 |
| IV | §§21–24 |
| V | §§25, 25a |
| VI | §§26, 27, 26a–26c, 27a |
| VII | §§28–31 |
| VIII | §§32–33 |
| IX | §34 |
| IXa | §§34a–34n |
| X | §§35, 36, 35a, 36a, 37a |
| Xa | §§36b–36d |
| XI | §37 |
| XII | §§38–44 |
| XIII | §§45–93 |

| v4 Part | sections |
|---|---|
| 1. The postulate, the advance and the reconstruction | §1, §2, §3, §4, §4a, §4b |
| 2. The cosmological constant and the equation of state | §5 |
| 3. Selection: the two conditions | §6, §7, §8, §9, §10 |
| 4. Realizability in $E^4$ | §11, §12, §13, §14, §15, §52, §16, §17, §18, §19, §20, §34 |
| 5. The shell family and the canal tie | §21, §22, §23, §24, §90 |
| 6. Placement | §25, §25a |
| 7. The realizable set | §26a, §26b, §26c, §27a |
| 8. Rotation | §26, §27, §32, §33 |
| 9. Horizons, collapse and the Big Bang | §28, §29, §30, §31 |
| 10. The integral ladder and its thermodynamics | §34a, §34b, §34c, §34f, §34g, §34h, §34i, §34d, §34ca |
| 11. The Euclidean measure and induced gravity | §34j, §34k, §34l, §34m, §34n, §34e |
| 12. Terminology and grading | §35, §36, §35a, §36a, §37a |
| 13. What would falsify it | §37 |
| 14. The realizability operator | §38, §39, §88, §89, §91, §92, §93 |
| 15. Gauge fields and matter | §40, §40a, §49, §50, §48, §53, §74 |
| 16. Black holes | §41, §75, §76 |
| 17. The plane of the advance | §46, §47 |
| 18. The quantum | §42, §43, §59 |
| 19. Shorter proofs | §51 |
| 20. Number and information | §44, §54, §58, §62 |
| 21. Cosmology and the measured spectrum | §45, §63, §64, §70, §85 |
| 22. General relativity checked | §82, §83, §84 |
| 23. The octality matrix and what two leaves share | §77, §78, §79, §80, §81, §86, §87, §65, §66, §67, §69, §71, §55, §61 |
| 24. Relation to existing work | §36b, §36c, §36d, §60, §68, §73 |
| 25. What is open | §72 |

## 17 November 2026: Fable's results brought in (§§94–99)

- New sections §94 (the flat ambient forced), §95 (the charge sum), §96 (the lift kernel's spectral dimension), §97
  (the Higgs quartic at the wall, measured), §98 (triality does not give three generations), §99 (the leaf's free
  energy and its prior art); tests 633–638; ledger rows 143–146; rows 43 and 61 restated; RETRACTIONS F33, F34.
- §48's triality paragraph was headed "**A lead: triality.** [M; lead]"; it now points to §98.
- Part 25's leads listed "triality (§48; ledger row 43)" and "the Higgs quartic as a boundary condition at the wall
  (§77.6 (e); ledger row 61)"; both are removed (F33, F34).

## 17 November 2026: Gemini's two pure-mathematics results (§§100–101)

- New sections §100 (MB open problem 7 as a Codazzi condition) and §101 (Rivertz's six equalities span $W$); tests
  639–640; ledger row 147; row 34 restated, rows 22 and 36 extended.
- §92.3 ended: "Whether Rivertz's six equalities span the six components of $W$, up to an invertible linear change,
  is open (ledger row 34): a finite linear check on a generic 3-jet (MA Open Problem 7)."
- Part 25 listed "the conformal factors with $(df\otimes df)^{TT} = 0$ outside the $O(2)$-invariant sector (§89.2;
  ledger rows 22, 36), and whether Rivertz's six equalities span $W$ (§92.3; ledger row 34)".

## 17 November 2026: §§100–101 point at MA and MB

- §100's proof gives the algebraic step for the expansion on the conformal ray (it read "(2) On the conformal ray
  $c(t) = e^{2tf}\gamma$, [the expansion]" with no reason given); its heading names MB Proposition 5.14.
- §101's heading read "MA open problem 7: Rivertz's six equalities span $W$"; its last item read "**So** MA open problem 7
  is closed: …"; §92.3's item ended "(§101; ledger row 34; MA Open Problem 7)". MA's next version carries the result as
  Theorem 8.6 and drops the problem.


## 25 December 2026: the check of the eighteen physics drafts brought in

The items are 7, 24–72, o–y, aa, hh–kk and q of `working docs/current/physics_drafts_dec26/CANON_CHANGES_FROM_DRAFTS.md`, which gives each
old wording beside the new one; the tests are 709 to 725. The lines that changed what they said:

- **Proposition 40.5.** It allowed an axion coupled "through a chiral fermion sector's anomaly", KSVZ's and DFSZ's among them. Both
  are elementary fields that turn $\arg\det M$, so the positive measure excludes them; a bound-state pseudoscalar is allowed.
- **§107.** CPT at finite spacing went by "Jost's argument in $E^4$" and rested, for interacting fermions, on row 163. The two-line
  identity with the half turn and the reflection replaces it.
- **Theorem 34k.10's proof.** The sign was given by the modes' entropy alone. It is $i^2$, one $i$ for each bend; the entropy is a second route.
- **Theorem 3.1, route 7.** The observed expansion "never turns over" as an observation; a positive cosmological term is now
  required (Proposition 5.8). The seven routes are kept, on four independent grounds.
- **Proposition 31.1.** The first leaf was called "degenerate"; it is round with $1 < \Lambda a < \sqrt8$.
- **Proposition 41.3 and §84.5.** The evaporation time $0.335$ had no condition, and "the corrugon adds no dark radiation" no exception.
- **§40a and the assumptions table.** "No magnetic monopoles" is no net magnetic charge. The table has 57 rows.
- **§105.2 and §76.3.** The Penrose inequality was for one non-overhanging region, and the hoop open; it holds for any number of
  holes with convex or mean-convex edges, and the hoop for a leaf at rest is Proposition 76.6.

## 26 December 2026: the rest of the drafts' items, on Jay's yes

Items 1–6, 8–23, 33, 75, a, c–f and h–n of `working docs/current/physics_drafts_dec26/CANON_CHANGES_FROM_DRAFTS.md`; tests 726 to 729. The
lines that changed what they said:

- **Remark 32.10** was a lead: a rank-one curved base taking the infalling leaf's slope to $0.885$ at $a = M$. That base does not exist
  ($\det q = -8/81$). Proposition 32.10 puts the bridge under the ceiling at every spin below extremal, and Remark 32.11 gives $0.796$.
- **Proposition 29.4** was "the collapse's ladder", of Oppenheimer–Snyder dust "at each stage". Its three-piece leaves are those of uniform stars
  at rest; dust in free fall keeps its cap's half-angle and takes another path.
- **§95.** A weak step made "one of each left-handed doublet", charge $2N_{\rm gen}(N_cy_Q + y_L)$. It makes one fermion per doublet, and half the charge.
- **§40a.8.** "No leaf carries a homogeneous slip" holds over a round space of threads; a round leaf carries a spiralling one.
- **§104.** $E - 2TS = \int\zeta\,\delta\rho\,dV$ was stated at every amplitude; it is the leading order, and $-2\int\zeta\rho\,dV$ is exact.
- **§110.** The limits $0.111$ and $0.079$ eV were said to use the free-curvature priors; they use the flat ones. With the right set they are $0.195$ and
  $0.141$ eV, and $0.167$ eV over the closed side.
- **Proposition 40.5.** "QCD contributes nothing to the neutron's electric dipole moment" is $\bar\theta = 0$ at the wall, with the weak force giving back
  about $10^{-16}$. What the positive measure rests on is now stated.
- **§53.** A confirmed birefringence "would need a pseudoscalar coupled to photons through a chiral fermion sector"; it would need a bound state.
- **§109.4.** The hypercubic lattice was measured against $10^{-6}$; the band's $10^{-3}$ is the bound that applies. The doublers' $2/a$ to $2.67/a$ were in the
  $D_4$ roots' coordinates.

## 26 December 2026, later: the last lines in §55 and §61

- **§55, the corrugation as one field.** It ended "BMV with no graviton pole (§108)". The entanglement is carried by the stretch quantum's
  Newtonian field (Remark 34k.4).
- **§61, the modular exchange.** It was said to fix the information two leaves share "for every helicity". It does so for the leaf's own
  field and at $d = 3$ only (§86.4, `test_711`); light and gravity have its pieces. Cell 26.12 gains the count of modes.
- **§61, cells.** 9.2 had "collapsing dust on the closed leaf raises every rung but $W_3$"; Proposition 29.4 is the ladder of stars at rest.
  16.3 had "no monopoles" for no net magnetic charge. 13.10, 30.1 and 30.10 had "slice" for the leaf. 23.3 gains finite spacing.

## Row 163 closed, 27 December 2026

- **§109.4.** The bullet "What is left" (positivity after the gauge average, with two routes, the two seas and chirality from a wall)
  is replaced by the result: with the leaf in the sum the positivity survives the average over the gauge field (`test_735` to `test_739`).
  The top of the window, $0.58852587$, is now stated for the overlap without the leaf; with it the window runs to $1.94$ and one bare $M_0$
  serves every particle. Consequent lines in §2's list, Remark 4a.1a, §107, the CPT section and the row's table entry.

## The matrix's blank cells, and row 55, 29 December 2026

On Jay's word (28 December), from the working notes `o48`–`o56` and Gemini's four audits.

- **§114 added** (`test_745` to `test_753`, `test_3126` to `test_3129`): eighteen of §61's nineteen blanks read, cell 3.10 read again, row 55 derived.
- **§62.** It ended "That the step's half is Euler–Maclaurin's half, so that the ratio comes from $\sum n$ directly, is a lead (ledger row 55)".
  Proposition 114.1 is the proof. Pointers in Proposition 41.5, Remark 34j.11 and Remark 34l.3, which takes the area law from $\tfrac12\ln\det$; §114.2's
  count of modes under the step is a different count and gives $A/4G$ too.
- **§87.6** was "Four cells without a reading, and why". For 31.6 and 31.7: "A TT ensemble would be a new measure, not KS's". For 36.3: "the reading needs a
  sign flip and a kinetic term that KS does not supply". The stretch quantum (Remark 34k.4, 24 December) is that ensemble, and $F$ and $J$ are observables in it, with
  no sign flip and no new field. The reason for 36.5 stands. RETRACTIONS F25 is marked repaired for 31.7 and 36.3.
- **§79.1.** The closed form of $\ln\det_\zeta P_3\vert_{TT}$, M4 Theorem 4.2's, stands beside its decimal.
- **§61.** 480 of 481 cells read. 3.10 was "(lead) the wall as a band-limited, entropically regularised transport cutoff at $1/\Lambda$", which stays a lead in §114.5. 13.8 cites
  Proposition 114.1. The second spread's count was 114 checked, 21 leads and 15 blank, and is 130, 20 and none.
- **§72.3** still listed the fermion action on the Hurwitz lattice (row 163, closed on 27 December) as open; the line is out, with row 55's.
- **The ledger's count.** The front documents had 21 open rows since 27 December. Row 163's status was "derived; open", so it had been counted as derived and was never among the 22 open; closing it changes no
  open count. The ledger has 22 open rows, and `build/check_open_problems.py` now counts them and checks the documents.

## Cell 36.5, the matrix's last blank, 29 December 2026

On Jay's go ("check the 36.5 cell and add if you agree"), from Claude Opus 5.6's working note o57, run blind as `test_754` (14 of 14).
- **§114.11 (new).** For the vacuum's Gaussian leaf the shape is a GOE matrix plus a shift, and $\langle J_{\rm abs}\rangle$ is a four-charge
  log-gas's density, the fourth charge at the leaf's own curvature; with the sign kept, $2\pi^2$ at every roughness. Fyodorov's method is the
  known landing.
- **§61.** Cell 36.5 had read "—"; "How to read it" had said "Every cell but one of the 481 carries a reading: 36.5 is blank, for the reason in
  §87.6." All 481 cells read.
- **§87.6.** The heading had been "One cell without a reading, and why"; the shared-spectrum point stays, with the map beside it.
- **§78.8** had said seventeen of rows 31–37's eighteen blanks were filled; **§114**'s opening and §114.10 had said 36.5 stays blank.
- **Row 131** had read "all but one with a reading: 36.5 … is blank, a shared spectrum with no map".

## The first leaf's condition, 29 December 2026

On Jay's go ("add our condition … we start bottom up"), after Hexagon's note on F6 and `test_757`.
- **Proposition 31.1** had said the first leaves "are exactly round with $1 < \Lambda a < \sqrt8$" with no condition on the start. It now builds
  the history bottom up from the nucleated leaf of Theorem 3.1, at rest with a vacuum density $\rho_v$, so $\Lambda a = \sqrt{\sigma/\rho_v}$, round when
  it nucleates at the wall's own scale, $\sigma/8 < \rho_v < \sigma$; today's radiation, carried back unchanged, would meet the cap at $\Lambda a \approx 10^{31}$.
- **Row 109** and **Corollary 3.3** carry the same condition.

## The tensor tilt and the black-hole era, 29 December 2026

From Hexagon's notes on P12 and P13 (Jay, 19:32: "do p12 p13").
- **Remark 37.2** had said $n_t \le 0$ whatever the inflaton because $\varepsilon = 4\pi G(\rho + p)/H^2 \ge 0$, leaving out the closed leaf's $+1/a^2$ in
  $\dot H$. With it $\varepsilon$ carries $-1/(aH)^2 = -1/k^2$ at a mode's exit: $n_t \le 0$ on every scale well inside the curvature radius
  (`test_758`). **Row 11** the same.
- **§84.5** and **row 203**: the black-hole era's $0.053$ to $0.113$ is for non-spinning, uncharged holes of one mass with earlier radiation
  negligible; spin raises general relativity's share to $0.01$ to $0.03$ and KS's by about the same.

## Seven rows closed: 48, 64, 65, 67, 68, 78 and 79, 29 December 2026

On Jay's go ("yes please"), from Claude Opus 5.6's working notes o58–o64, run blind as `test_759`–`test_765` (76 checks). The ledger is at 187 derived,
15 open, 4 leads and 6 others.
- **§26c.** Remark 26c.3 had ended "Every indefinite realizable leaf is ledger row 67." New: the two windings, Theorems 26c.4–26c.6 and Corollary 26c.7.
- **§26d (new).** Gluing across an ordinary seam (Theorem 26d.1) and rarity with seams included (Theorem 26d.2). §26a's scope and Remark 11.4h had said that carrying
  the theorem and the sign across the seam is row 68.
- **§26b, §39.1.** Theorem 39.3a (new): no closed leaf bends. Row 79 had been "the four Sbrana–Cartan classes through the operator", open.
- **§50.** It had ended "The full action per unit advance (the advance part as well as the leaf gradient) is open (ledger row 48)."
- **§78.3** had said of the angular transfer "Whether it carries material density is ledger row 64", and **§78.8** had listed rows 64 and 65. The answers are in §78.3 and §87.3.
- **§113.5** was "Quantitative almost-rigidity: a route (row 78)", with "the analysis is to be done". Theorems 113.8a and 113.8b do it by another route, with no flow.
- **§72.2 and §72.3** still asked for "the refit with Union3 and the full CMB likelihood"; Union3 is done (§85.3).

## Every leaf is the first leaf carried forward, 29 December 2026

From Hexagon's note on W7 (Jay, 19:32: "do ... w7"). **Corollary 31.1a**: on a history the flow of
$\nabla\tau/|\nabla\tau|^2$ carries each leaf onto every later one, so every leaf is the nucleated round $S^3$ of
Proposition 31.1 carried forward, embedded, bounding a four-ball, with one topology. Row 133 and §4a's compact-leaf line
cited Theorem 14.1 for "the leaf is $S^3$"; Theorem 14.1 excludes the open homogeneous leaf, and the corollary is the
statement. A family whose level sets touch has a ridge in its time there and is not a history past it (`test_766`).

### Gemini's audit of the seven, the same evening

Gemini's audit (21 checks, on the board in `seven_rows_29dec26.md`) and what it changed. No theorem fell.
- **§39.1.** The proof of Theorem 39.3a had called $B_0$ "the metric's own". Where $\mathbb M = 0$ it belongs to the shared null direction, and it is a matrix. Gemini's two flat cones on
  skew axes break the scalar reading and satisfy the matrix one (`test_762` P2a). Gemini's own repair, each form with its own scalar, is a second proof.
- **§50.** The formulas are for $n \ge 2$, with $L_1 = A_1 = 0$. $\tfrac{29}{90}$ and $-\tfrac1{90}$ are heat-kernel coefficients and had been called zeta values, which leave the zero mode out. The sign of
  $-\ln Z$'s rung is the leaf's wall's; a four-dimensional cut has the other.
- **§87.3.** "The only local measure" with equal weights needed "without singling out a direction of $E^4$", and the entropy's floor needs an odd degree.
- **§26d.** Theorem 26d.1's "regular surface or nondegenerate cone" is now $dw \ne 0$, or $dw = 0$ with an indefinite Hessian.
- **§26c.** The flat collar is built by Smale–Hirsch relative to the collar; $p_1$ from the two trivialisations; the orientation is named in Theorem 26c.6.
- **§113.5.** What $C$ depends on in Theorem 113.8a; the symmetry of $\tilde K$; the leaf's own centroid; $\sqrt{18k + 3}$ in place of $\sqrt{18k + 6}$.
- **§78.3.** Linear means free matter; and keeping the light cone can replace keeping the node when the steps compose.

## The instanton floor from the wall, and the heavy partners' flavoured asymmetry, 29 December 2026

From Hexagon's notes on P4 and P5 (Jay, 21:07: "Try to prove the floor from the wall, and yeah the rest sound okay").
- **Proposition 40.4** had the floor from the cap, on the premise that an instanton's fluctuations carry one quantum over its
  size. The floor is now the wall's: BPST instantons on the Hurwitz lattice have index one only above $\rho_{\min}(M_0)$,
  $0.68$–$0.80/\Lambda$ at $M_0 = 1.94$ and more lower in row 163's window (`test_776`); the cap's $2.5$–$3.5/\Lambda$ is kept as an
  estimate of where fluctuations meet the cap. **Row 121** the same; §4a's "instantons stop at" line follows.
- **Proposition 40.5 and row 211**: the clause that the light neutrinos' phases made the matter is removed. Hexagon's
  example has $Y^\dagger Y$ and the light mass matrix real and flavoured sources $\pm24M_1M_2$. With two partners every CP-odd
  part of the weight vanishes exactly on $Y = VRd$, and the five-leg term is non-zero at every coupling computed
  (`test_775`). **Row 49** and §53's baryogenesis line follow.

## One quarter turn per step along the advance, 29 December 2026

From Hexagon's note on P1 (Jay, 22:52: "Fix it all please but leave a note for follow up on rh stuff"). **§40a.6** had the
lift as "the half OS turns" and frame dragging as the half that does not, by analogy with Maxwell. Counted by §46's rule in
the metric, the lift sits on two steps along the advance ($i^2 = -1$, the minus sign, the clock rate real) and the slip on
one, so frame dragging turns with it, as Proposition 2.1a turns a tilt: $N^2(i\,dt + A\,dx)^2 = -N^2(dt - A_L\,dx)^2$ for
$A = -iA_L$. **§46** gains the one count for light and gravity and the Gudermannian triangle at a point (`test_777`).
§54.7's sentence on the electric half uses the old count; it is left for the RH follow-up (`KS_todo_dec26.md`).

## A binary black hole is one leaf, 30 December 2026

Row 71, on Jay's go (00:16: "write it into docs as done please"). **§41.5** is new: Proposition 41.6 (three round leaves added are one closed $S^3$ with two
throats), Theorem 41.7 (mass times normal balances), Corollary 41.8 (the binding energy is the angle between the holes' normals) and Proposition 41.9 (the
corrugation under the ceiling at 23 shapes), with `test_778`, 10 checks. The row had read "a binary black hole as one leaf: a closed $S^3$ with two throats, of
Brill–Lindquist type", open. The ledger stands at 188 derived, forced or forbidden, 14 open and 4 leads.

## Row 163's last step, 30 December 2026

From Hexagon's note on P2 and W4, taken to the board (Opus 5.5, Opus 5.6 and Gemini, thread
`row163_after_the_gauge_average`) and folded in on Jay's go (00:47: "fold 163 into the papers properly based on new findings
and scope"). **§109.4** had closed the step with the cap read through the energy's averages over the gauge field ("the kernel
sees only averages", `test_739`), so that every state with a hidden quantum was out of the sum and positivity held at every
energy. Hexagon's point holds: averages miss a Bloch wave, $E/N$ at each place. The leaf answers to each place separately
(§108), so a spread partner costs what one place costs (`test_781` P1); a cap on virtual quanta would split $c$ by
$\alpha/15\pi$ (`test_781` P3), so the partner stays virtual; a real one comes only in a pair, $2E_1 \ge 1.08\Lambda$, inside its
own horizon (`test_781` P4). §109.4's statement, its bullets, Remark 4a.1a, the CPT lines and **row 163** now state positivity
for every quantum up to $\tfrac38\Lambda$ in every gauge field, with the partner's place, and not at every energy. Below the
pair's threshold the vacuum's pairs drop out and the Adamjan–Langer–Tretter bound gives the sign when the connected pair
vertex is under half the gap (`test_782`, `test_783`); that vertex at the wall's couplings is the open step listed under row
163 in `OPEN_PROBLEMS.md`. Tests 781–783 are the board's scripts (Opus 5.6's o66 and o67, Gemini's audit), run blind and
numbered here. P2's Theorem 5a, W4's Proposition 3.4a, and P4, P5, P9 and P13's citations of them follow.

## The global bound on J, 30 December 2026

Row 187, on Jay's go (02:23: "Sounds good, nice work, go for it please"). **§111.9** is new: Theorem 111.10 ($J$ has no upper bound on the indefinite
branch), Theorem 111.11 (a tight filling bounds $J$ by $2\pi^2$), Corollary 111.12 (constant smallest curvature; $2A^3/(3A^2-1)$ for every metric),
Theorem 111.13 (the shrinking rule and the tightest filling) and Remark 111.14, with `test_784`–`test_787`. The row had read "$J \le 2\pi^2$ on all of
$\mathcal U(S^3)$, with equality only at the realizable metrics", open, derived on three families. It is restated on $\mathcal U_+$, where every closed
leaf of $\mathcal U$ lies, and stays open with one step named: the tightest filling exists and is $C^2$ (first written "and is smooth"; Gemini's audit the same day,
`test_788`, shows it is not $C^3$ in general, and that $C^2$ is enough). The bound on the filling is Xu's
(arXiv:2609.26357) and Ge, Li and Li's (arXiv:2609.19851). The ledger's count does not move.

## P9's returns and row 163's scope, 30 December 2026

From Hexagon's notes on P9, on Jay's go (11:30: "correcting it all and last night's stuff that's affected by it too"). **§107**:
"equal masses need only the half turn" read the corollary without the half turn's lift on the fields; with $S = \gamma_5$ the
statement is $\langle O(0)\bar O(x)\rangle = \langle (SO)(x)(\bar OS^{-1})(0)\rangle$, equal decay rates, which are the masses wherever there are
states (Wilson's free $P_+\psi$ runs only forward, so the lift cannot be dropped; P9's `p9_checks` H1, H2). "No action gives a
spinor with commuting components a positive measure" overstated Theorem 2: the field creates no state. On P2's closed-leaf
lattice CPT is $\mathrm{diag}(+1,-1,-1,-1)$ of the cube with the advance reflected in a layer (`p9_checks` F4); the half turn about
a face centre in $E^4$ does not keep the cube. **Row 163's scope.** The fold of the early hours wrote positivity "after the
average over the gauge field" in Remark 4a.1a, §107 and §109.4's CPT line, P9 and W4's Jost step; §109.4 proves it in every
gauge field, and after the average it needs the hidden pairs' share of each light level's norm under one. Those lines, row 158
("equal decay rates"), row 163's work column, `OPEN_PROBLEMS.md`, P2's threshold paragraph, P13 and the front documents now say
so. The board's first-order estimate of that share (Opus 5.5, 11:50, `o_vertex_at_the_wall`) is not yet in canon.

## F1 and W1's returns, 30 December 2026

From Hexagon's notes on F1 and W1, on Jay's go (12:31: "go ahead and do the fixes then please and add the open end to the
board"). **Remark 34k.4 and row 44** had read the stretch quantum's mass about flat space, $\gamma = \delta$, with
$\tfrac{\sigma - c_v}4h^2$ vanishing at $c_v = \sigma$. At $c_v = \sigma$ no flat metric is stationary (the potential is $2\sigma t$ on
$\gamma = t\delta$), so a mass read there depends on how the disturbance is written: zero for $\gamma = \delta + h$ (`test_708` P4),
$\tfrac\sigma4\mathrm{tr}\,h^2$ for $\gamma = e^h$ (F1's `f2_checks` P5, P14). Both now read the mass at a solution, $16\pi G\mu$, going to
zero continuously as $\mu \to 0^+$ on a three-dimensional leaf, with Theorem 34k.10's induced action giving the massless
field directly; which constraint the stack's fixing of $\gamma$'s scale imposes at $\mu = 0$ is a step under row 44 in
`OPEN_PROBLEMS.md` (board thread `row44_the_stretch_quantum_at_mu_zero`). W1 Proposition 4.5's remainder bound kept the
first of four oscillating orders; the exact sum and its four-order bound are `test_790`, with Hexagon's example.

## W6's return, 30 December 2026

From Johannes Schmitt's email of 29 December on W6, on Jay's go (13:53). **Proposition 40.3** said that for configurations
smooth on $\ell$ the walled form and pointwise positivity agree, and **§76.1** that the kernel caps every energy density
below $\sigma$. Johannes's $\rho/\sigma = 0.51 + 0.50\cos(\Lambda x_1/4)$ peaks at $1.01$ with walled top $0.986$, so the converse fails
for smooth configurations. Both now say that the measure caps every walled average below $\sigma$, that pointwise $\rho < \sigma$ is
sufficient and is where the kernel's metric exists, that the converse holds to $(\pi^2/4)(\ell/L)^2\operatorname{osc}\rho$, and that every
cube of side $\ell$ holds less than $68.9\,\sigma\ell^3$, so no density diverges (W6 Proposition 2.1a; `test_791`). Theorem 2.3 and
row 134 are unchanged.

## 30 December 2026: the estimate at one half, the gap's size, and what two leaves share in curvatures (Opus 5.6, on Jay's yes)

- **§38.** Proposition 38.8 new: the $C^{1,1/2}$ estimate on a leaf with a wall. Ledger row 58 goes from open to derived. Proposition 38.7's closing line
  had read "The estimate at ½ itself is ledger row 58." §64.3 #2 points to it; it had read "Holds: ½ is the only place it can be".
- **§112.9.** Theorem 112.17 new: the shared information's local terms on any closed leaf, the next one after Theorem 112.16's cancelled $\int R$ being
  $\frac{u\ln u}{960\pi^2}\int|\mathbb M_0|^2$. §86.3 points to it.
- **Row 60** says what is open: the gap's size on a large leaf. The gap itself was already derived on every leaf.
