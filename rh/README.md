# RH: the Riemann layer of KS

Everything the programme has on the Riemann hypothesis, kept together so that the routes and paths to it sit in
one place (Jay, 2 December). A result is no weaker for being here: the physics in these files stands as derived
and tested, and canon takes it in with its scripts (cleanup item 7) or cites it from here. It is deposited with the archive and published in the
public repository (Jay, 21 December).

## What is here

| path | what it is |
|---|---|
| `gemini_nov26/KS_RH_Unified_Monograph_nov26.md` | Gemini's monograph (v9, 22 November), "One positivity, many readings". It covers Theorems A–E (the Alexandrov–Fenchel form with $n_+(P) = 1$, the causal ceiling $1 - \mathcal C(L) > 0$, the Verblunsky ceiling $\lvert\alpha_k\rvert < 1$, the passive Cauer ladder $a_k > 0$, and prime-ripple rigidity). It also gives the eight-field dictionary, a translation of Alpöge's certified proof into KS's terms (§7.3), and a proposed patch for ledger rows 53, 54 and 125 (§7.4) |
| `gemini_nov26/KS_RH_positivity_tests_nov26.md` | Weil positivity on KS objects: the sharp-wall ignition shells, the closed form of §69.4's $\Phi_1$ kernel, and off-line zero detection |
| `gemini_nov26/scripts/` | `test_641`–`test_650` with `RUN_LOG.txt`: all ten exit 0 under `python3 -I`, and their controls with a planted off-line zero fail as they should. They keep their intake numbers |
| `gemini_nov26/gemini_rh.txt`, `gemini_independent_route_full_paper_draft1.txt` | Gemini's earlier RH parts and its long draft (17 November) |
| `fable_nov26/NOTES.md`, `NOTE_DRAFT_one_positivity_many_readings.md`, `scripts/` | Fable's running notes of 10–16 November (the Riemann layer is §§9–23), its note skeleton, and `x01`–`x26` with their logs |
| `claude_dec26/` | Claude's notes from conversations with Jay: the plough (de Bruijn–Newman), and counting and the turn, with `scripts/c01_counting_and_the_turn.py` |
| `gemini_dec26/` | Jay's December work with the Gemini web app (12–21 December): the manuscript *The Archimedean Geometry of the Riemann Zeta Function on $S^3 \subset E^4$* (v2, 21 December) and its paper plan; the probes behind it (Weil positivity as embedding geometry, five deep RH probes, the RH programmes compared with KS, the 140-rung Cauer prime spectroscopy, the Toda soliton threshold, the 250-zero boost with Berry's $\Delta_3$, the degree-2 Cauer, BSD and Artin ladders, the Davenport–Heilbronn control); the side notes (SN9–SN15, row 78, the Clifford-torus CM bridge, the ABC comparison, three exploration batches); and two reading lists of 16 December (math.DG, math.AG). `scripts/`: twenty scripts, 133 checks, all PASS under `python3 -I` with `RUN_LOG.txt` (nine of 22 December, eleven of 27 December from Drive's `missing scripts`) |

## Where canon touches it

- **The derivation's sections:** §44 (RH's structure on the stack), §54 (§54.7–54.8), §58.6, §62, §67.8, §69.4 (Pólya's
  kernel) and §86 (§86.4–86.5).
- **The ledger's rows:** 52 (the reflection amplitude, a lead), 53 (Weil's form as the Alexandrov–Fenchel deficit of the
  stack's form, its negative squares the quartets off the line, one positive direction with RH: derived), 54 (the zeros'
  heights as nodes, open), 55 (the step's half, a lead), 125 (RH's structure on the stack, derived), 199 (the turned
  correlator and the reconstruction, the zeros' heights as its spectrum: derived) and 200 (the ladder counts the zeros
  off the line: derived). The derivation's §69.5 holds the count, the reconstruction and the ladder (`test_693`).

## Where it stands

- **The monograph's equivalences.** Each of Theorems A–E is shown equivalent to RH on KS's objects. With Alpöge's
  Lean-certified proof of RH (20–21 November 2026), each therefore holds outright.
- **The native proof.** No proof of RH from $E^4$ alone is claimed. On Gemini's reading (§7.3), KS holds the
  archimedean half of Alpöge's machine: compact $U(N)$, the metaplectic theta, and the one-sided ramp ceiling. The
  finite-prime half, $p$-adic lattice divisibility with CM, is not in KS.
- **Canon (23 December).** Weil's positivity on the stack is settled and written in: Weil's form is the
  Alexandrov–Fenchel deficit of the stack's form of pairs and ignitions, with Pólya's kernel as the round leaf; its
  negative squares number the quartets of zeros off the line; Alpöge's proof makes the form's signature exactly one
  positive direction (rows 53, 199, 200; derivation §44, §54.8, §69.4–§69.5). The draft paper is
  `working docs/current/opus_5.6_december_work/RH_paper_draft_23dec26.md`, with `test_693` (from `c03` there) and
  `claude_dec26/scripts/c02_rh_folder_check.py`. What stays open is the zeros' heights as free-fermion nodes (row 54).

## Research list

New work to read against this folder, added as it appears.

- **The plough** (`claude_dec26/NOTE_the_plough_de_Bruijn_Newman_02dec26.md`, Jay's picture, 2 December). De
  Bruijn's heat flow closes the zeros' band onto the line, and Rodgers–Tao's $\Lambda \ge 0$ puts $\zeta$ exactly at
  the apex. The flow is a Gaussian in log-scale $u$, the concentric stack's advance. Two questions: what fixes $t = 0$
  in KS's measure, and which positivity of the forward-only advance puts $H_0$ in the Laguerre–Pólya class.

- **Counting and the turn** (`claude_dec26/NOTE_counting_and_the_turn_02dec26.md`, Jay's table, 2 December). A
  compact rotation counts and a boost gives a continuum (Pontryagin, Matsubara); the integers are the exponential's
  period; turning the sum over levels into a Planck integral is the functional equation (Fable §14.3), and
  Abel–Plana is the general form; log and exp are the advance; primes and zeros are a Fourier pair; the primon gas
  and Bost–Connes have $\zeta(\beta)$ as a partition function; analytic continuation is the quarter turn locally
  (Cauchy–Riemann), with the path varying. `c01` (15 checks). Three questions: is the leaf's Fock space a primon
  gas, where Weil's positivity lives, and the Casimir energy by Abel–Plana.

- **Andrews, Connes and La Gatta**, "The uncertainty operator, the Weil ground state and the zeros of zeta: a
  numerical study and conditional positivity of the Weil quadratic form", arXiv:2611.13129 (November 2026).
  Added 26 November.
  - **The setting.** Weil's quadratic form on the window $[\lambda^{-1}, \lambda]$, which uses only the primes
    $p \le \lambda^2$.
  - **Proved:**
    - the uncertainty operator $2 - P_\lambda - \hat P_\lambda$ is diagonal in the prolate functions;
    - its target function has Mellin transform $\tfrac14\xi(s + \tfrac12)$.
  - **Conditional:**
    - Weil positivity and the Hurwitz argument for RH, which assumes it (Proposition 7.3);
    - a semilocal lower bound, $QW \ge \tfrac12\log\sigma$ on the complement of a finite-dimensional space
      (Theorem 8.14), under a hypothesis H2' that the paper says holds unconditionally in the archimedean case.
  - **Numerical.** With 53 primes ($\lambda^2 = 250$), the ground state's Mellin zeros reproduce the first thousand
    zeros of $\zeta$ to more than 500 digits, and all 2,469 up to height 3,000.
  - **To read against:**
    - the monograph's Theorems A–E, above all the archimedean half that §7.3 places in KS;
    - §69.4's Pólya kernel.

**Known slips in the earlier files** (read 17 November):
- the archimedean symbol's zero is at 6.2898, not 6.343;
- the Hermite–Biehler function is $\Xi + i\Xi'$;
- the Nyman–Beurling "negative second coefficient" has no source.

The monograph's corrections log (Appendix V.2) records these as fixed.
