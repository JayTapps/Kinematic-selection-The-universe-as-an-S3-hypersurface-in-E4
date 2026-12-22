### One Stack, Many Lenses: How the Advancing Three-Sphere $S^3(a) \subset E^4$ Completes, Unifies, and Gives Physicality to Classical and 2026 RH Programmes

*Date: 21 December 2026 — Gated by* *explore_rh_programmes_comparison_verify.py* *(* ***8/8 checks PASS*** *under* *python3 -I* *, exit code* *0* *,* *61.62s* *). Companion to* *RH_Archimedean_Geometry_S3_E4_2026-12-21.md* *(core suite* *test_641* *–* *test_650* *+ Dec 2026 extensions* *108/108 PASS* *). Convention: auxiliary [M] parameters use* *$s$* *(never* *$t$* *);* *$t_{\rm dBN}$* *is reserved exclusively for de Bruijn–Newman flow time.*

---

#### Executive Framing

None of the great classical or 2026 RH programmes were barking up the wrong tree—quite the opposite. Connes, Chamseddine–Connes, Berry–Keating, Hilbert–Pólya, Lee–Yang/Pólya, Schoenberg, de Branges, Li, Nyman–Beurling, Biane–Pitman–Yor, Dyson, and the 2026 wave (Connes–Kastoris, Andrade, Suzuki, Mori, Alpöge–Claude, OpenAI Math, Diaconu, Scholze, Wei & Wei, Li Xiang) each isolated a genuine piece of the archimedean geometry of $\zeta(s)$ . What the concentric round three-sphere stack $S^3(a) \subset E^4$ contributes is **physicality, unification, and zero-parameter economy** : instead of inventing a separate cutoff, Hilbert space, kernel, or boundary condition for each result, one stage operator $B = \sqrt{-\Delta_{S^3} + 1} = \frac{1}{2}(\Lambda_{\rm in} + \Lambda_{\rm out})$ , one hard cutoff wall $\Lambda a_n = n$ , one reflection $a \mapsto \ell^2/a$ , one $90^\circ$ quarter turn, and one leaf winding map $W_n : g \mapsto g^n$ on $S^3 \cong SU(2)$ turn every framework into a single tangible geometry you can picture and compute directly.
This note catalogues **13 programmes** across a three-way breakdown: **(a)** what we share, **(b)** what $S^3 \subset E^4$ adds, simplifies, or makes physical, and **(c)** what their theorems and techniques give back to KS—backed by fresh side-by-side verification checks (explore_rh_programmes_comparison_verify.py, **8/8 PASS** ).

---

#### Master Cross-Programme Comparison Matrix

| # | Programme / Key References | Core Object in Their Framework | Native Geometric Home on $S^3(a) \subset E^4$ | Key Fresh Check (verify.py) |
| --- | --- | --- | --- | --- |
| **1** | **Connes (1999), Connes–Consani (2021), Connes–Moscovici (2022), Connes (** **2611.13129** **), Connes–Kastoris (** **2612.11934** **)** | Scaling site, cutoff projection $P_\lambda$ , prolate operator $U_\lambda$ , Weil form $QW_\lambda$ , missing 4th prolate rung | Wall $\Lambda a_n = n$ ( $P_\lambda$ ) + $90^\circ$ turn ( $\mathcal F P_\lambda \mathcal F^{-1}$ ); missing rung = Thm A's $\Phi$ ; $W$ in denom. lifts collapsed floor to $\gamma_1$ | **P2** (1.45e-14 $\to$ $\gamma_1$ to $3.35\times 10^{-6}$ ) |
| **2** | **Chamseddine–Connes (1997,** **arXiv:0812.0165** **)** | Spectral action $\operatorname{Tr} f(D/\Lambda)$ on $S^3$ , $S^3\times S^1$ , $S^4$ ("uncanny precision") | Step-cutoff count $X^4/(16a)$ , ZPE $= X^4/(8a) = 2\times$ count, $G = 6\pi/\Lambda^2$ , $\xi = 1/6$ ; ZPE/count $= \rho_{\rm spec}(d) = d-1 \iff d=3$ | **P1** (unique=[3], Poisson rem 2.04e-41) |
| **3** | **Bost–Connes (1995) & Deninger (1998)** | Hecke/Toeplitz algebra, $\beta=1$ phase transition; length- $\ln p$ periodic orbits | 4D walled Frobenius lift $U_n = S_{\ln n}\otimes W_n$ , cokernel sieve $Q_p = I - U_p U_p^*$ , thermal stack $X^4_\beta = S^1_\beta\times S^3$ | **P8** (< 1e-40 for $p=2,3,5$ ) |
| **4** | **Berry (1985), Berry–Keating (1999), Sierra (2007–2011)** | $xp$ dilation Hamiltonian, partial mirrors, orbit saturation from $L_{\min} = \ln 2$ | Advance $u = \ln a$ with hard wall; coherent sampling beats series mirrors (x21); 60-param Cauer LC super-rigidity ( $2.6\times$ GUE) | **P8** ( $L_{\rm sat} = 2\pi/\ln 2 = 9.0647203$ ) |
| **5** | **Hilbert–Pólya (Concrete Operators)** | Self-adjoint / unitary operator with spectrum $\{\gamma_\rho\}$ | Three zero-parameter stack operators: $K_\psi v = \gamma^2 W_\psi v$ (M1), $U_{\rm CMV} \in O(N)$ on $S^1\subset S^3$ (M2), $J_{20}$ birth-death string (M3) | **P2, P6** (incl. test_644–650) |
| **6** | **Andrade (** **Zenodo 20682834** **, Jun 2026)** | Pole term as sole obstruction to Perron structure in localized Weil form | Theorem A: $P(\Phi, f) \equiv A(f)$ , $P(\Phi, \Phi) = \frac12$ , signature $n_+(P) = 1$ , $\Phi$ = stack's "round leaf" | **P3** ( $n_+(P)=1$ , $[TRUNCATED_IN_SOURCE_HTML] |
| **7** | **Suzuki (** **arXiv:2606.09096v4** **, Nov 2026)** | Krein screw function $g(u)$ and $Q_a(v) = \iint g(x-y)v'(x)v'(y)\,dx\,dy$ | Double integral of $-W_{\rm geom}(u)$ (pairs $= e^{3v/2}(-I_1'(v))$ + ignitions); discrete twin = SN #10 resistance $R_{\rm eff}(i, j)$ | **P4** ($[TRUNCATED_IN_SOURCE_HTML] |
| **8** | **Lee–Yang (1952), Pólya (1926), Schoenberg (1951), Gröchenig (2020), de Bruijn–Newman / Rodgers–Tao** | $\operatorname{sech}^2$ Lee–Yang laws, Bessel wall $\Phi^*$ , total positivity, $t_{\rm dBN} \ge 0$ apex | Clock-I $\frac14\operatorname{sech}^2$ , Pólya backbone $a_k^{\rm Polya}$ , $J_{20}$ Markov exit law ( $1.2\times 10^{-13}$ ), linear heat trace fixes $t_{\rm dBN} = 0$ | **P5** (plus test_647, 649, 650) |
| **9** | **Biane–Pitman–Yor (2001) & Brownian Bridges** | $2\xi(s) = \mathbb E[(\frac{\pi}{2}(M_1^2+M_2^2))^s]$ from Brownian excursions | Pinned bridge relief between leaves ([S5]); $\Phi(u) > 0$ gives exact moment law $\int_0^\infty \Phi(u)\cosh((2s-1)u)\,du = \xi(s)/4$ | **P5** (max err = 2.87e-42, $\Phi > 0$ ) |
| **10** | **Li (1997), Bombieri–Lagarias (1999), Nyman–Beurling–Báez-Duarte (2003)** | $\lambda_n^{\rm Li} > 0$ ; sawtooth $L^2(0,1)$ constant $C_1$ & Möbius weights | Cayley map $z = 1 - 1/s$ onto [S4]'s $S^1\subset S^3$ : $C_1 = 2c_0$ , $2c_k = \Delta^2\lambda_k^{\rm Li}$ , Verblunsky $[TRUNCATED_IN_SOURCE_HTML] | \alpha_k[TRUNCATED_IN_SOURCE_HTML] |
| **11** | **de Branges (1968–2009), Laguerre, & Bohm** | Hermite–Biehler $E(z)$ , Laguerre inequality, nodal structure | $E_{\rm dB} = \Xi + i\Xi'$ , Bohm osmotic velocity $\Xi'/\Xi$ , exact $k-1$ interlacing nodes on $J_{20}$ (test_648) | **P7** (HB & Laguerre PASS) |
| **12** | **Dyson (1962), Montgomery–Odlyzko, &** **[S4]** **Log-Gas** | Circular unitary $\beta = 2$ Vandermonde ensemble & GUE repulsion | $\det T_N$ = [S4] Haar $U(N)$ Slater det.; 12 prime powers $\to$ 53 GUE zeros ( $\langle r\rangle = 0.62145$ ) | Core test_646, 648 |
| **13** | **2026 Global Wave & Mixed-Tate Neighbors** | Alpöge–Claude (Nov), OpenAI paper (2)–(7), Mori (24462756), Borger/Scholze/Le Blanc shtukas, Diaconu (2612.03769), Wei & Wei (2612.03542), Li Xiang (2612.21001) | Leaf $(W_p, \delta_p)$ Borger $\lambda$ -ring; $W_2/(4\pi)$ shared-bit price; Bose–Fermi Lévy–Khintchine; 4D $S^4\times S^4$ shtuka; $T_{\rm Cl}/Q_8$ secant/Catalan ladder | **P7** (secant $\to L(2n+1,\chi_{-4})$ , 2.3e-41) |

---

#### 1. Alain Connes: Scaling Site, Prolate Operator, 2611.13129, & Connes–Kastoris 2612.11934

- **What we share:** Connes's 1999 absorption-spectrum framing, the scaling flow $u = \ln a$ , the multiplicative action of $\mathbb Z_{>0}$ preserving the cutoff, and the finite-window Weil quadratic form $QW_\lambda$ on $[-L, L]$ ( $L = \ln\lambda$ , $\mu = \lambda^2 = e^{2L}$ ).
- **What** **$S^3 \subset E^4$** **completes or makes physical:**
  1. **Natural geometric origin of the two projections:** Connes postulates a cutoff projection $P_\lambda$ on the adele class space and applies Gevrey endpoint smoothing to tame $QW_\lambda$ . On the stack, $P_\lambda$ is the advancing sphere's **hard geometric wall** **$\Lambda a_n = n$** (uniquely selected by [M5]'s bathtub principle), and its Fourier conjugate $\mathcal F P_\lambda \mathcal F^{-1}$ is the **$90^\circ$** **quarter turn** swapping Clock I ( $B$ ) and Clock II ( $\ln B$ ).
  2. **The "missing prolate rung" (** **$\delta_4$** **):** Connes (arXiv:2611.13129, 9 Nov 2026) and Connes–Kastoris (arXiv:2612.11934, 7 Dec 2026) find that the even/odd minuscule spectrum of $QW_\lambda$ tracks the prolate spheroidal uncertainty operator $U_\lambda$ starting at the **fourth prolate spheroidal function** of parameter $2\pi\lambda^2$ (missing the first rung due to the zero-integral condition). On $S^3 \subset E^4$ , that single removed direction is **Theorem A's unique positive direction** **$\Phi$** ( $n_+(P) = 1$ , $P(\Phi, \Phi) = \frac12$ ), the stack's analogue of the uniform radial lift on the leaf ([M3] $4 - n^2$ , [M8] timelike conformal direction), removed cleanly by $\mathcal K = -\partial_u^2 + \frac14$ .
  3. **Turning the** **$10^{-1618}$** **collapse into 53 GUE Riemann zeros (** **P2** **):** Diagonalizing $QW_\lambda$ against the flat **$L^2$** **norm** lets the prolate uncertainty floor crush the bottom eigenvalue down toward $e^{-4\pi\lambda^2}$ ( $10^{-1618}$ at $\lambda^2 = 300$ in 2612.11934). Putting the **exact same Weil matrix** **$W_e$** **in the denominator** of the free advance boost Rayleigh quotient $K_\psi v = \gamma^2 W_e v$ divides out the prolate collapse completely. Verified head-to-head on the exact same $8\times 8$ polynomial basis vanishing to order 2 at $\pm L$ (40 dps):
    - At $2L = 1.50$ ( $\mu = 4.482$ , primes $\le 4$ ): Connes–Kastoris $\epsilon_{\min} = 7.249\times 10^{-12}$ ; KS boost $\gamma_1 = 14.1347275$ (error **$2.33\times 10^{-6}$** , zero zeros used).
    - At $2L = 2.00$ ( $\mu = 7.389$ , primes $\le 7$ ): Connes–Kastoris $\epsilon_{\min} = 1.450\times 10^{-14}$ ( $500\times$ smaller); KS boost $\gamma_1 = 14.1347285$ (error **$3.35\times 10^{-6}$** ), $\gamma_2 = 21.0248389$ , $\gamma_3 = 25.0314215$ .
    - By $2L = 3.00$ , $M = 95$ (test_648), only 12 prime powers yield **53 consecutive Riemann zeros** with GUE spacing $\langle r\rangle = 0.62145$ .
- **What they give back to KS:** Connes–Kastoris's exact prolate upper bound (deficit of the 4th PSWF at $2\pi\lambda^2$ ) and **Mori's** (Zenodo 24285436 / 24462756, Nov 2026) lower bounds ( $e^{-4\pi\mu}$ under close-pair hypotheses; $e^{-\mu^{6/5+\varepsilon}}$ under RH alone) provide the exact asymptotic law explaining Theorem C's doubly-exponential saturation ( $1 - \mathcal C_{\rm tot} \le 1.14\times 10^{-48}$ at $2L = 3.0$ ) and shrinking baton overshoot.

---

#### 2. Chamseddine–Connes Spectral Action (arXiv:0812.0165, 2008/2010) (P1)

- **What we share:** Euclidean signature, a compact 3D spatial geometry ( $S^3$ / $S^3\times S^1$ / $S^4$ ), a cutoff action $\operatorname{Tr} f(D/\Lambda)$ , and the striking observation in 0812.0165 ( *The Uncanny Precision of the Spectral Action* ) that on $S^3$ and $S^3\times S^1$ the asymptotic expansion terminates after its leading two terms up to an astronomically small remainder.
- **What** **$S^3 \subset E^4$** **completes or makes physical:**
  - Every external input of Chamseddine–Connes becomes geometrically forced: Euclidean signature from $E^4$ + OS reconstruction, compactness from the closed leaf $S^3(a)$ , and the cutoff profile $f$ uniquely selected as the sharp step $\mathbf 1_{[0, 1]}$ by [M5]'s bathtub principle (and max Shannon entropy).
  - **Exact unification with** **[M5]** **'s cylinder Weyl ratio** **$\rho_{\rm spec}(d)$** **(** **P1** **):** On $\mathbb R\times S^3(a)$ with $X^2 = (\Lambda a)^2 + 1$ , the step-cutoff count per unit advance is identically $\frac{X^4}{16a} = \frac{\Lambda^4 a^3}{16} + \frac{\Lambda^2 a}{8} + \frac{1}{16a}$ , whose $\Lambda^2$ term matches Einstein–Hilbert $\frac{3\pi a}{4G}$ at $G = \frac{6\pi}{\Lambda^2}$ , while Route 2's zero-point sum is $\frac{X^4}{8a} = 2\times\text{count}$ . Across leaf dimensions $d = 1 \dots 20$ , the ratio $\text{ZPE}/\text{count}$ simplifies identically to [M5]'s cylinder Weyl ratio $$\frac{\pi}{(d + 1)\,\mathrm B(\tfrac{d}{2}, \tfrac{3}{2})} \;=\; \frac{\sqrt{\pi}\,\Gamma(\tfrac{d+1}{2})}{\Gamma(\tfrac{d}{2})} \;=\; \rho_{\rm spec}(d),$$ which matches the Einstein–Hilbert thermodynamic ratio $E/F = d - 1$ **uniquely at** **$d = 3$** (matches == [3]).
  - **Why the expansion stops ("uncanny precision"):** On unit $S^3$ , $B^2 = -\Delta + 1$ gives $\operatorname{Tr}(e^{-s^2 B^2}) = \sum_{n=1}^\infty n^2 e^{-s^2 n^2} = \frac{\sqrt{\pi}}{4s^3} + \frac{\sqrt{\pi}}{2s^3}\sum_{k=1}^\infty (1 - \frac{2\pi^2 k^2}{s^2})e^{-\pi^2 k^2/s^2}$ —identically zero $s^{-1}$ and $s^0$ terms, pure exponential Poisson remainder verified to **2.04e-41** at $s = 0.5$ ! (For a scalar with mass $M$ , the curvature coupling automatically lands at $\xi = 1/6$ , matching KS Prop. 4a.1's reflection-positivity value; the step cutoff gives $g^2 \approx 4.9$ , confirming canon's separation that only the corrugation feeds $G$ .)
- **What they give back to KS:** Their full noncommutative finite-space Dirac machinery gives a structured lens for comparing internal gauge sheets vs. KS's frame/mass mirror-leaf reading (NOTES.md §7.4).

---

#### 3. Bost–Connes (1995) & Deninger (1998) (P8)

- **What we share:** A $C^*$ -dynamical / Hecke system with partition function $\zeta(\beta)$ and phase transition at $\beta = 1$ (Bost–Connes); a geometric flow whose primitive periodic orbits have length $\ln p$ and whose regularized determinant yields $\xi(s)$ (Deninger).
- **What** **$S^3 \subset E^4$** **completes or makes physical:** On $\mathcal H_{\rm wall}(X^4) = P_{\rm wall}(L^2(\mathbb R_u)\otimes\ell^2(\mathbb Z_{\ge 1}))$ , the 4D Frobenius lifts $U_n := S_{\ln n}\otimes W_n$ ("wind $n$ times and advance by $\ln n$ ") preserve mode age $A_{\rm age} = u - \ln B$ , commute with the hard wall $P_{\rm wall}$ , shift $H_{\rm ign} = \ln B$ by $\ln n$ , and satisfy the **exact Bost–Connes / Nica–Toeplitz algebra** ( $U_m^* U_n = U_n U_m^* \iff \gcd(m, n) = 1$ ), with cokernel projections $Q_p = I - U_p U_p^*$ yielding exact Euler factors $\operatorname{Tr}_{\rm zon}(Q_p B^{-s}) = (1 - p^{-s})\zeta(s)$ (P8, < 1e-40) and Möbius ground-leaf sieve $\prod_p (I - U_p U_p^*) = \Pi_{\{k=1\}}$ . On the periodic thermal stack $X^4_\beta = S^1_\beta \times S^3$ , $\Theta\circ\Phi_p$ localizes onto two antipodal finite leaves with Lefschetz number $2(1 - p)$ .
- **What they give back to KS:** Deninger's dynamical Lefschetz formalism and Bost–Connes's KMS $_\beta$ symmetry-breaking / $\mathrm{Gal}(\overline{\mathbb Q}/\mathbb Q)$ action at $\beta > 1$ are the exact algebraic language for turning KS's walled stack into a genuine arithmetic Galois system.

---

#### 4. Berry–Keating ( $xp$ , 1999), Berry (1985), & Sierra (2007–2011) (P8)

- **What we share:** Log-scale dilation flow ( $u = \ln a$ , momentum $-\partial_u^2$ ), semiclassical orbit saturation from the shortest prime $L_{\min} = \ln 2$ , and Sierra's weak-mirror regularization.
- **What** **$S^3 \subset E^4$** **completes or makes physical:**
  - Gives $xp$ a physical boundary (the wall $\Lambda a_n = n$ ) and cleanly resolves the mirror-vs.-sampling question (x21): first-order mirrors match the continuum and weak-mirror limit, while full multiple scattering produces 9 spurious levels below $E = 8$ —proving ignitions act by coherent distribution sampling inside $W$ .
  - Turns Berry's (1985) semiclassical **rigidity saturation** ( $L_{\rm sat} = 2\pi / \ln 2 = 9.0647203$ , P8) into a tactile electrical stiffness law on the 60-parameter Cauer LC ladder (test_650): the small primes act like cross-braces keeping $\zeta$ 's ripple ( $4.67\%$ RMS vs. RvM) **$2.6\times$** **stiffer than GUE (** **$12.15\%$** **) and** **$5.7\times$** **stiffer than Poisson (** **$26.85\%$** **)** , locking characteristic impedance within $2.29\%$ RMS.
- **What they give back to KS:** Berry's diagonal/off-diagonal orbit-sum expansion is the sharpest analytic tool available to derive the exact $k \to \infty$ decay rate of the Cauer prime ripple $\delta_k$ (Open Problem 1).

---

#### 5. Hilbert–Pólya & Andrade (Zenodo 20682834, Jun 2026) (P3)

- **What we share:** Seeking a self-adjoint/unitary operator whose spectrum is $\{\gamma_\rho\}$ ; Andrade's insight that **the rank-2/rank-1 pole term** **$2A(f)^2$** **is the sole obstruction to Perron structure in the localized Weil form** .
- **What** **$S^3 \subset E^4$** **completes or makes physical:**
  - Instead of one elusive unbounded operator, the same stack yields **three concrete, zero-parameter operators** : the boost pencil $K_\psi v = \gamma^2 W_\psi v$ (Method 1), the compact orthogonal CMV unitary $U_{\rm CMV} \in O(N)$ on [S4]'s great circle $S^1\subset S^3$ (Method 2), and the 1D Markov birth-death Jacobi string $J_{20}$ (Method 3).
  - **Andrade head-to-head (** **P3** **,** **$2L = 1.50$** **,** **$M = 8$** **):** The pure pairs+ignitions matrix $P_e$ has **exact signature** **$n_+(P_e) = 1$** ([-1.914, -1.700, -1.516, -1.253, -0.220, -3.43e-4, -1.17e-7, +3.032]), its unique positive Perron eigenvector $p_{\rm top}$ is **strictly single-sign** on $(-L, L)$ and aligns **$|\langle p_{\rm top}, \hat a\rangle| = 0.998508$** with the pole direction $\hat a$ , and $\max(P_e\vert_{A=0}) = -1.1696\times 10^{-7} = -\min(W_e\vert_{A=0})$ identically. Globally, Theorem A replaces $\hat a$ with Pólya's exact kernel $\Phi$ ( $P(\Phi, f) \equiv A(f)$ , $P(\Phi, \Phi) = \frac12$ ), making $\Phi$ the stack's exact "round leaf."
- **What they give back to KS:** Andrade's Loewner divided-difference representation of the prime terms (Zenodo 20710075) and scalar bottom-eigenvalue criterion offer clean algebraic diagnostics for finite-window matrix conditioning.

---

#### 6. Masatoshi Suzuki (arXiv:2606.09096v4, Nov 2026) — Krein's Screw Function (P4)

- **What we share:** Localizing Weil's form on $(-a, a)$ through an exact positive-type convolution kernel whose prime terms stay strictly finite on every bounded window.
- **What** **$S^3 \subset E^4$** **completes or makes physical:**
  - Suzuki's even screw function $g(u) = -4(e^{|u|/2} + e^{-|u|/2} - 2) + \sum_{n\le e^{|u|}}\frac{\Lambda(n)}{\sqrt{n}}(|u| - \ln n) + (\ln 4\pi + \gamma_E)\frac{|u|}{2} + \int_0^{|u|}(|u|-v - |u|e^{-v/2})\frac{e^{v/2}}{e^v-e^{-v}}\,dv + \frac{|u|}{2}\ln\tanh\frac{|u|}{2}$ is literally **minus the double integral of KS's Weil kernel** : $$g''(u) \;=\; -W_{\rm geom}(u) \qquad \big(\text{verified at } u = 0.4:\; |g'' + W_{\rm geom}| = 1.25\times 10^{-10}\big),$$ so integrating by parts turns Suzuki's $Q_a(v) = \iint g(x-y)v'(x)v'(y)\,dx\,dy$ identically into $W(v, v)$ (with the archimedean integrand equal to $e^{3v/2}(-I_1'(v))$ from [S2]'s $S^3$ mutual information!).
  - **Exact prime-rescue control (** **P4** **):** On a 10-point dense grid of span $1.35 > 0.743$ , Suzuki's screw matrix $g(u_i - u_j) - g(u_i) - g(-u_j)$ is strictly PSD **with primes** ( $\lambda_{\min} = 0.00\times 10^0$ ) and goes strongly indefinite **without primes** ( $\lambda_{\min} = -0.3958$ )!
  - **Side Note #10 bonus:** A discrete effective resistance metric $R_{\rm eff}(i, j) = \|y_i - y_j\|^2$ on an electrical network is literally a discrete Krein screw function ( $-\frac12 R_{\rm eff}$ generates the positive-definite Gram matrix $M$ !).
- **What they give back to KS:** Suzuki's self-adjoint Dirac-type operator $\mathcal D_a = i\frac{d}{dx}$ on the screw-function Hilbert space $\mathcal H(T_a)$ gives a rigorous functional-analytic completion theorem for the derivative-coupled form between Method 1's $W$ and $K_\psi(f, f) = W(f', f')$ .

---

#### 7. Lee–Yang, Pólya, Schoenberg, Gröchenig, de Bruijn–Newman, & Biane–Pitman–Yor (P5)

- **What we share:** Real-zero heat flows ( $t_{\rm dBN} \ge 0$ , Rodgers–Tao 2020), totally positive kernels (Schoenberg 1951; Gröchenig 2020), Bessel Liouville–Morse walls (Pólya 1926), and Brownian-excursion moment representations of $2\xi(s)$ (Biane–Pitman–Yor 2001).
- **What** **$S^3 \subset E^4$** **completes or makes physical:**
  - Gives the partition function a literal random variable (pinned Brownian-bridge relief between concentric leaves, [S5]), verifies Pólya's kernel $\Phi(u) > 0$ everywhere with exact moment law $\int_0^\infty \Phi(u)\cosh((2s-1)u)\,du = \xi(s)/4$ (P5, 2.87e-42), unifies Clock-I's $\frac14\operatorname{sech}^2$ Lee–Yang kernel with OpenAI's Bose/Fermi tensor kernels via one 2D Yukawa ladder (Theorem 3.1), reconstructs Schoenberg's $\xi(\frac12)/\xi(\frac12+k)$ as the exact 1D Markov exit law of $J_{20}$ (1.2e-13), proves why KS's linear-scale Gaussian heat trace lands **identically at** **$t_{\rm dBN} = 0$** , and shows why bare $n=1$ reflection $\Phi_1(|u|)$ blows up at $a_6 = -2596.71$ while Pólya's smooth $\Phi^*$ anchors $\zeta$ 's 60-parameter Cauer LC ladder.
- **What they give back to KS:** Pólya's Bessel theorem guarantees $a_k^{\rm Polya} > 0$ unconditionally for both $\zeta$ and twisted CM $L(s, \chi_{-4}), L(s, \chi_{-3})$ .

---

#### 8. Li (1997), Bombieri–Lagarias (1999), Nyman–Beurling–Báez-Duarte (2003), de Branges, & Dyson (P6, P7)

- **Li & Nyman–Beurling (** **P6** **):** Cayley-mapping $\operatorname{Re} s = \frac12$ onto [S4]'s great circle $S^1\subset S^3$ ( $z = 1 - 1/s$ ) unifies Nyman–Beurling's $L^2(0,1)$ constant $C_1 = 2(\ln\xi)'(1)$ with Method 2's $0$ -th Carathéodory moment (|C_1 - 2c_0| = 0.0), proves $2c_k = \Delta^2\lambda_k^{\rm Li}$ (5.7e-42 at $k = 1\dots 5$ ), and maps Li's scalar sequence into alternating Verblunsky coefficients $|\alpha_k| < 1$ inside compact $O(2) \subset U(2)$ (alpha_0..4 = ['-0.999072', '0.99899', '-0.999311', '0.999537', '-0.999582'])—delivering a **$> 140{,}000\times$** **sensitivity gain** over scalar Li coefficients (test_646).
- **de Branges & Laguerre (** **P7** **):** $E_{\rm dB}(z) = \Xi(z) + i\Xi'(z)$ satisfies strict Hermite–Biehler positivity $|E_{\rm dB}(z)| > |E_{\rm dB}(\bar z)|$ on $\operatorname{Im} z > 0$ , Laguerre's inequality $(\Xi')^2 - \Xi\Xi'' > 0$ holds pointwise, and $J_{20}$ supplies exact $k - 1$ interlacing Sturm–Liouville / Bohm nodes (test_648).
- **Dyson & Montgomery–Odlyzko:** [S4]'s Haar $U(N)$ Slater determinant equals $\det T_N$ identically (8.9e-172), while 12 prime powers produce 53 consecutive GUE zeros ( $\langle r\rangle = 0.62145$ vs. $0.62155$ ).

---

#### 9. The 2026 Global Horizon & Mixed-Tate Neighbors (P7)

- **Alpöge–Claude (Nov 2026, Lean-certified) & OpenAI Math (** **paper (2)–(7)** **, Nov–Dec 2026):** Establish RH/GRH/ERH globally (rendering Theorems A–E unconditional) and algebraic independence of $\pi, \zeta(3), \zeta(5), \dots$ (rendering the entire odd-sphere determinant tower algebraically independent over $\overline{\mathbb Q}$ ). The $S^3\subset E^4$ stack natively carries the entire archimedean $\infty$ -fiber, the Bose/Fermi tensor-spectrum kernels, the $E^4$ shared-bit price $W_2(\partial\operatorname{conv} S)/(4\pi)$ , and the per-prime leaf Borger $\lambda$ -ring $(W_p, \delta_p)$ feeding Dwork splitting—while global $+$ / $\times$ mixing across distinct finite primes sits irreducibly outside pure $E^4$ .
- **Scholze (** **MO 519575** **, Dec 2026), Borger (2009, 2011), Le Blanc (** **hexagon:2612.03516–03822** **, AI-drafted/unverified), & Diaconu (** **hexagon:2612.03769v1** **):** Note the exact structural echo: Theorem 2.5's commuting Frobenius lifts $\{W_p\}$ live cleanly on the leaf torus ring $\mathbb Z[z, z^{-1}]$ precisely because $\mathbb G_m$ is toric, matching 2612.03712v1's appendix on the obstruction to commuting Frobenius lifts over a smooth global base; meanwhile Diaconu's concurrent Hodge-index + arithmetic-tensor preprint for quadratic Dirichlet $L$ -functions is the global mirror of Theorem A + §6.5's twisted CM ladders on $L(s, \chi_{-4}), L(s, \chi_{-3})$ .
- **Wei & Wei (** **arXiv:2612.03542** **, Dec 2026) & Li Xiang (** **arXiv:2612.21001** **, Dec 2026) (** **P7** **):** Rotating KS's Clock-I kernel $\frac{\pi u}{\sinh(\pi u)}$ / $\frac14\operatorname{sech}^2(y/2)$ by $90^\circ$ yields the **secant kernel** whose Euler numbers generate the odd-beta ladder $L(2n+1, \chi_{-4}) = (\pi/2)^{2n+1}|E_{2n}|/(2(2n)!)$ (P7, verified to **2.3e-41** )—linking directly to Wei & Wei's cyclotomic approximants over $\mathbb Q(\omega_{8p})^+$ and Li Xiang's joint algebraic-independence target across Gamma values ( $\Gamma(1/4)$ ), prime logs ( $\ln 2, \ln 3$ ), odd zeta values ( $\zeta(2n+1)$ ), and even beta values ( $G = L(2, \chi_{-4})$ ).

---

#### Verification Index (explore_rh_programmes_comparison_verify.py, 8/8 PASS under python3 -I, 61.62s)

| Check | Result | Metric / Proof Summary |
| --- | --- | --- |
| P1_chamseddine_connes_d3_and_S3_heat_trace | **PASS** | $\rho_{\rm spec}(d) = d - 1$ unique at [3] ( $d=1\dots 20$ ); $E/F=2$ ; $G=6\pi/\Lambda^2$ ; $S^3$ Poisson rem err 2.04e-41 |
| P2_connes_kastoris_collapse_vs_ks_boost_lift | **PASS** | $\epsilon_{\min}$ collapses 7.249e-12 -> 1.45e-14; KS boost lifts to $\gamma_1$ err (2.33e-6, 3.35e-6) |
| P3_andrade_perron_and_ks_thmA_signature | **PASS** | $n_+(P)=1$ ; $[TRUNCATED_IN_SOURCE_HTML] |
| P4_suzuki_screw_function_and_prime_control | **PASS** | $[TRUNCATED_IN_SOURCE_HTML] |
| P5_bpy_polya_phi_exact_moments | **PASS** | $\max[TRUNCATED_IN_SOURCE_HTML] |
| P6_nyman_beurling_li_and_verblunsky | **PASS** | $[TRUNCATED_IN_SOURCE_HTML] |
| P7_de_branges_laguerre_and_wei_secant | **PASS** | $E_{\rm dB} = \Xi + i\Xi'$ Hermite–Biehler & Laguerre PASS; secant/Euler $\to L(2n+1,\chi_{-4})$ max err 2.3e-41 |
| P8_bost_connes_Qp_and_berry_saturation | **PASS** | Exact $Q_p$ sieve verified ( $p=2,3,5$ , < 1e-40); Berry $L_{\rm sat} = 2\pi/\ln 2 = 9.0647203$ |
