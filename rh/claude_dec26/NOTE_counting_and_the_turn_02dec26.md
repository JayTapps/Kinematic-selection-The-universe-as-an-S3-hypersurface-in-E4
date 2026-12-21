# Counting and the turn: where the integers come from

*Note, 2 December 2026, from a conversation with Jay. It sits in `rh/` with the other routes to RH, which Jay keeps
together so that the routes and paths stay in one place; a result is no weaker for being here. The mathematics below
is established, and `scripts/c01_counting_and_the_turn.py` checks it (15 checks, all pass, `scripts/RUN_LOG.txt`).*

## Jay's picture

- The numbers we use, with their continuum, addition and multiplication, are what a reconstructed system shows us.
  Addition is Euclidean and pointwise; the boost gives the continuum. If the Riemann zeros are physical, the physics
  gives the number system.
- His table:

| | | |
|---|---|---|
| $+$, $-$, $\times$, $\div$ | Lorentzian, continuum | cardinals and the continuum between |
| log, exp | Euclidean, discrete | ordinals |
| primes, zeta zeros | the base spacing | the pattern that sets the rows above |

- And: in KS analytic continuation is the quarter turn. Is that what it is wherever it is used?

## What is established

**1. A compact rotation counts; a non-compact boost gives a continuum.**
- Pontryagin duality: the frequencies of a compact group form a discrete set, and those of a non-compact one a
  continuum. The circle's are the integers; the line's are the line.
- A rotation closes after one full turn, so a wave on it fits a whole number of cycles per turn. A boost never
  closes, so its frequencies run over a continuum.
- Matsubara: Euclidean time of period $\beta$ allows only $\omega_n = 2\pi n/\beta$. After the quarter turn the
  energies are continuous. The sum and the continuum differ by exactly a Planck term (P2):
  $$\frac1\beta\sum_n\frac1{\omega_n^2 + \omega^2} = \frac1{2\omega}\Big(1 + \frac2{e^{\beta\omega} - 1}\Big).$$
- The exponential carries both sides. Along the real axis it is one-to-one. Along the turned axis it repeats, and
  $e^z = 1$ exactly at $z = 2\pi ik$ (P1). The integers are the exponential's period on the rotation side.

**2. Turning the sum over levels into an integral is Riemann's functional equation.**
- Fable's §14.3 (`rh/fable_nov26/NOTES.md`): the leaf's levels are the Matsubara frequencies of the full turn,
  $\beta = 2\pi$. Turning the spectral variable a quarter turn gives a Planck integral at $T = 1/2\pi$, and the
  equality is the functional equation, the route of Riemann's first proof (P3):
  $$\zeta(s) = 2\sin\tfrac{\pi s}2\int_0^\infty\frac{\omega^{-s}}{e^{2\pi\omega} - 1}\,d\omega \qquad (\mathrm{Re}\,s < 0).$$
- The general form is the Abel–Plana formula: a sum over the integers is the continuum integral, plus half a level at
  the end, plus a Planck-weighted integral along the turned axis,
  $$\sum_{n\ge0}f(n) = \int_0^\infty f(x)\,dx + \tfrac12f(0) + i\int_0^\infty\frac{f(it) - f(-it)}{e^{2\pi t} - 1}\,dt.$$
  Hermite's formula for $\zeta$ is its case $f(x) = (1 + x)^{-s}$, and at a zero the three terms cancel (P4).

**3. Addition and multiplication, and the bridge between them.**
- Over the continuum, log is an isomorphism from $(\mathbb R_{>0}, \times)$ to $(\mathbb R, +)$: multiplication and
  addition are one structure.
- Over the positive integers they are not. Under $+$ there is one building block, 1. Under $\times$ there are
  infinitely many, the primes (unique factorisation). The primes measure the mismatch, which is why the hard problems
  of number theory (Goldbach, twin primes, abc) all mix the two operations.
- $\zeta$ carries both: $\sum_n n^{-s}$ counts additively and $\prod_p(1 - p^{-s})^{-1}$ multiplicatively. The Mellin
  transform is Fourier analysis on the multiplicative group.

**4. Primes and zeros are a Fourier pair.**
- The explicit formula puts the primes at $u = \ln p^k$ (weights $\ln p$) and the zeros at the frequencies. Each side
  determines the other.
- It has the shape of a trace formula (Selberg): the lengths of closed orbits on one side, the spectrum on the other.
  Neither comes first.

**5. The primon gas: Jay's table as a physical system.**
- One kind of boson per prime, with energy $\ln p$ (Julia 1990; Spector 1990).
- A many-particle state is a whole number: putting particles together is multiplication. Its energy is $\ln n$,
  because log turns the product into a sum. The states with energy at most $\ln N$ are exactly $1, \ldots, N$ (P5).
- The partition function is $\zeta(\beta)$ (P5).
- With fermions, Pauli's exclusion leaves the squarefree numbers, $Z = \zeta(\beta)/\zeta(2\beta)$. Weighting by
  $(-1)^F$ gives the Möbius function, $\mathrm{Tr}\,(-1)^Fe^{-\beta H} = 1/\zeta(\beta)$ (P6).
- Bost and Connes (1995) made it a rigorous quantum statistical system. Its partition function is $\zeta(\beta)$. There
  is a phase transition at $\beta = 1$, the pole, and the Galois group of the maximal abelian extension of
  $\mathbb Q$ acts as its symmetry on the low-temperature states.

**6. Analytic continuation.**
- *The quarter turn is in every continuation, as the local rule.* A function is analytic exactly when its derivative
  commutes with multiplication by $i$ (Cauchy–Riemann): a step sideways changes $f$ by $i$ times what the same step
  forward does (P7). Locally every analytic map is a rotation and a scaling, and that rigidity makes continuation
  unique.
- *The path varies.*
  - Wick rotation is the case where the path is itself the quarter turn, $t \to -i\tau$. In KS that is a real
    rotation of $E^4$ (§46, row 37).
  - $\zeta$ is continued from $\mathrm{Re}\,s > 1$ by its functional equation, a reflection $s \to 1 - s$: a half turn
    about $s = \tfrac12$. Canon reads it as the OS reflection (row 125, Proposition 44.1).
  - log continued round $0$ gains $2\pi i$ for each turn (P8): the integers again, as winding numbers.
  - Continuation in a parameter (the Gamma function through $\Gamma(s + 1) = s\Gamma(s)$; dimension; angular momentum,
    after Regge) turns no variable at all.

## The KS reading

- **The integers count full turns.** The leaf's levels $n$ are the Matsubara frequencies of the full turn in the plane
  of the advance (§30, Fable §14.3).
- **log and exp are the advance.** $u = \ln a$ turns $E^4$'s dilations into steps along the advance, and the
  reconstruction's semigroup $e^{-uH}$ is the exponential.
- **The primes sit on the advance** at $u = \ln n$, the ignition steps (§44, `test_304`), and the zeros are the
  frequencies along it.
- **Which side is Euclidean for the zeros** (Fable §14.3): the advance, where the primes sit, behaves as the
  real-time, oscillating axis; the smooth, positive Euclidean axis is the distance from the critical line; moving up
  the line is the boost, $B^{-it}$.
- **The functional equation is the OS reflection** (row 125).

## Jay's table, sharpened

| | rotation (Euclidean, compact) | boost (Lorentzian, non-compact) |
|---|---|---|
| frequencies | the integers: counts of full turns | a continuum |
| the exponential | periodic, $e^{2\pi ik} = 1$ | one-to-one |
| sums | the Matsubara sum over levels | the continuum integral; they differ by a Planck term (Abel–Plana) |

- The two arithmetic structures are $+$ and $\times$. log and exp are the bridge, and in KS the bridge is the
  advance.
- The primes are the building blocks of $\times$ and measure its mismatch with $+$. The zeros are their Fourier dual.
  $\zeta$ carries both, and the primon gas is the system whose states are the integers and whose partition function
  is $\zeta$.
- For the zeros, the log scale and the primes are on the oscillating side, and the zeros' heights run along the boost.
- Cardinals and ordinals agree on finite numbers and differ only at infinity, so that column separates nothing about
  primes or zeros. It is dropped.

## Questions

1. **Is the leaf's Fock space a primon gas?** Does KS's measure on the stack give a Hamiltonian with spectrum $\ln n$,
   the ignition times, so that the leaf's partition function along the advance is Bost–Connes's $\zeta(\beta)$? If so,
   what is the phase transition at $\beta = 1$ on the stack?
2. **Where does Weil's positivity live?** On Fable's reading, the Euclidean axis for the zeros is the distance from
   the critical line. This is the plough note's question 2 (`NOTE_the_plough_de_Bruijn_Newman_02dec26.md`) from the
   other side.
3. **Is the leaf's Casimir energy an Abel–Plana split?** Canon has $31/240a$ by Euler–Maclaurin (Remark 34j.9, §51, `test_269`, `test_303`).
   Abel–Plana gives the same kind of split with the Planck term at the ladder's temperature $1/2\pi a$. Do the two
   agree term by term?

## Scripts

- `c01_counting_and_the_turn.py`: P1–P8 and control C1, 15 checks, all pass. P3's tolerance and C1's points were
  re-posed after the first run, as its docstring records.
- To write: question 3, the leaf's Casimir energy by Abel–Plana against the Euler–Maclaurin of `test_269` and
  `test_303`.

## References

- Pontryagin, Ann. of Math. 35 (1934) 361.
- Matsubara, Prog. Theor. Phys. 14 (1955) 351.
- Riemann, Monatsber. Berlin Akad. (1859) 671.
- Whittaker and Watson, *A Course of Modern Analysis*, ch. 13 (Hermite's formula).
- Selberg, J. Indian Math. Soc. 20 (1956) 47.
- Julia, in *Number Theory and Physics*, Springer Proc. Phys. 47 (1990).
- Spector, Commun. Math. Phys. 127 (1990) 239.
- Bost and Connes, Selecta Math. (N.S.) 1 (1995) 411.
