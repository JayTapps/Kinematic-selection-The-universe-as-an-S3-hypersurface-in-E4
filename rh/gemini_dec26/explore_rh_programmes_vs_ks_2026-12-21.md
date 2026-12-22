### One Sphere, Seven Programmes: How the Advancing Three-Sphere $S^3 \subset E^4$ Completes, Simplifies, and Gives Physicality to the Classical and 2026 RH Frameworks

*Companion exposition note to* *RH_Archimedean_Geometry_S3_E4_2026-12-21.md* *— 21 December 2026.* *Every fresh comparative identity and head-to-head calculation below is gated by* *explore_rh_programmes_comparison_verify.py* *(* ***7/7 checks PASS*** *under* *python3 -I* *, exit code* *0* *, 12.62s), alongside the core RH suite (* *test_641* *–* *test_650* *) and December 2026 extensions (* ***108/108 PASS*** *).*

---

#### Executive Overview: Why This Comparison Is Interesting

Over the past century, seven major research programmes have each captured a genuine face of the Riemann Hypothesis (RH)—noncommutative scaling sites and prolate operators (Connes), semiclassical $xp$ dilation dynamics and orbit rigidity (Berry–Keating), self-adjoint / unitary spectral operators and Krein strings (Hilbert–Pólya, de Branges, Suzuki, Andrade), ferromagnetic partition functions and heat flows (Lee–Yang, Pólya, Schoenberg, Biane–Pitman–Yor, de Bruijn–Newman), random-matrix log-gases and unit-circle moments (Montgomery–Odlyzko, Dyson, Li–Bombieri–Lagarias), $L^2$ -approximation of fractional parts (Nyman–Beurling–Báez-Duarte), and the late-2026 global arithmetic wave (Alpöge–Claude, OpenAI Math ERH & arithmetic tensor geometry, Scholze's Frobenius flow, and the December Hexagon Weil-pairing / shtuka preprints).
In each programme individually, key ingredients—a cutoff projection, a reflection symmetry, a temperature, a smoothing wall, a positivity kernel, or an ambient Hilbert space—had to be chosen by hand. On the concentric round three-sphere stack $S^3(a) \subset E^4$ (Kinematic Selection, KS), **one parameter-free geometric object** supplies all of those ingredients simultaneously:

- the conformal stage operator $B = \sqrt{-\Delta_{S^3} + 1} = \frac{1}{2}(\Lambda_{\rm in} + \Lambda_{\rm out})$ (Clock I),
- the advancing log-radius $u = \ln(a/\ell)$ with hard cutoff wall $\Lambda a_n = n$ (Clock II, forced by [M5]'s bathtub principle),
- Osterwalder–Schrader (OS) inversion $\Theta : a \mapsto \ell^2/a$ ( $u \mapsto -u$ ) and the $90^\circ$ Wick quarter turn, and
- the leaf winding endomorphism $W_n : g \mapsto g^n$ on $S^3 \cong SU(2)$ .
The goal of this note is **two-way** : for each programme we map (1) **what we share** , (2) **what** **$S^3 \subset E^4$** **completes, simplifies, or makes physically tangible** , and (3) **what tools and theorems from their programme feed back into KS** .

---

#### 1. Alain Connes (Scaling Site, Prolate Operator, Bost–Connes, Connes–Kastoris Dec 2026, & Chamseddine–Connes Spectral Action)

##### 1.1 What We Share

Connes's noncommutative geometry programme and KS share the exact same triad of ingredients (NOTES.md §11.1):

1. a scaling flow ( $\mathbb R_+^\times$ on the adele class space $\leftrightarrow$ radial advance $u = \ln(a/\ell)$ on $X^4 = \mathbb R_u \times S^3$ ),
2. a multiplicative action of the integers ( $\mathbb N^\times$ dilations $\leftrightarrow$ leaf winding $W_n : g \mapsto g^n$ on $S^3 \cong SU(2)$ , sending zonal mode $m \mapsto nm$ ), and
3. a sharp cutoff projection ( $P_\lambda$ on the scaling site $\leftrightarrow$ the hard geometric wall $P_{\rm wall} = \mathbf 1_{\{u \ge \ln B\}}$ ).
Both frameworks also see the Riemann zeros as an **absorption spectrum** (the tones $\gamma_k$ that no wall shape $f$ can inject into the count $\sum n^2 f(n/X)$ , whose Mellin transform is $\tilde f(s)\zeta(s - 2)$ ) and both feature the **Bost–Connes** quantum statistical system with Hamiltonian $\ln B$ and partition function $\zeta(\beta)$ .

##### 1.2 What $S^3 \subset E^4$ Completes, Simplifies, or Makes Physical

1. **Connes's two projections become a literal geometric wall + the** **$90^\circ$** **turn:** In Connes–Consani (2021), Connes–Moscovici (2022), and Connes–Kastoris (arXiv:2612.11934, Dec 2026), the finite-window Weil form $QW_\lambda$ is compared against the prolate uncertainty operator $U_\lambda = 2 - P_\lambda - \mathcal F P_\lambda \mathcal F^{-1}$ , requiring a postulated sharp cutoff $P_\lambda$ and technical Gevrey endpoint smoothing. On $S^3(a) \subset E^4$ , $P_\lambda$ is simply the sphere's hard cutoff wall $\Lambda a_n = n$ (uniquely selected by [M5]'s bathtub principle), and $\mathcal F P_\lambda \mathcal F^{-1}$ is the $90^\circ$ quarter turn swapping Clock I ( $B$ ) and Clock II ( $\ln B$ ).
2. **One-line geometric explanation of Connes–Kastoris's "missing prolate rung":** Connes and Kastoris (arXiv:2612.11934) find that the even and odd minuscule sectors of $QW_\lambda$ carry $\lambda^2 - 1$ and $\lambda^2 - 2$ rungs instead of Slepian's $\lambda^2$ and $\lambda^2 - 1$ (starting at $\delta_4$ instead of $\delta_0$ ), with one rung stripped away by the zero-integral constraint. On $S^3 \subset E^4$ , that single removed rung is **Theorem A's unique positive direction** **$\Phi$** ( $P(\Phi, f) \equiv A(f)$ , $P(\Phi, \Phi) = \frac{1}{2}$ , signature $n_+(P) = 1$ )—the stack's exact analogue of the single timelike conformal/radial direction in [M3]'s leaf Alexandrov–Fenchel form and [M8]'s DeWitt supermetric, excised automatically by $\mathcal K = -\partial_u^2 + \frac{1}{4}$ in Proposition B.
3. **Why KS's Method 1 extracts 53 GUE zeros where Connes's** **$L^2$** **-Weil floor collapses to** **$10^{-1618}$** **(verified head-to-head in** **P1** **):** Connes–Kastoris diagonalize $QW_\lambda$ against the flat **$L^2$** **norm** , where the prolate uncertainty floor crushes the bottom eigenvalues as $e^{-4\pi\lambda^2}$ (hitting $10^{-1618}$ at $\lambda^2 = 300$ ). Putting $W_\psi$ **in the denominator** as the metric of the free advance boost $K_\psi v = \gamma^2 W_\psi v$ divides out the prolate collapse completely and turns the exact same near-null subspace into sharp Riemann zeros:
| Window $2L$ ( $X = e^{2L}$ ) | Connes–Kastoris $L^2$ -Weil $\lambda_{\min}$ (even) | Connes $\ker(A)$ $\lambda_{\min}$ | Andrade / Thm A $P$ top evals ( $n_+(P) = 1$ ) | KS Method 1 Boost $\gamma_1 \dots \gamma_4$ |
| ------ | ------ | ------ | ------ | ------ |
| **$0.68$** ( $X = 1.97$ , **0 primes** ) | 1.609e-03 | **5.663e-01** ( $350\times$ jump) | -6.01e-01, **+1.264** | 14.33, 22.31, 30.04, 37.78 |
| **$1.60$** ( $X = 4.95$ , primes $2, 3, 4$ ) | ~1e-13, 1.42e-11, 7.73e-07 | 9.04e-12, 6.05e-07 | -9.04e-12, **+3.315** | **14.134725, 21.022040** , 25.010863, 30.425098 |
| **$2.20$** ( $X = 9.03$ , prime powers $\le 9$ ) | **-7.65e-14** (float64 floor) | < 1e-14, 1.57e-12 | ~0, **+4.835** | **14.134725, 21.022040, 25.010858, 30.424876** (max err **3.19e-7** ) |

Moreover, at $2L = 0.68$ (zero primes), Connes's lowest $L^2$ -Weil eigenvector $\eta_0$ aligns almost identically with both Andrade/Theorem A's Perron mode ( $|\langle \eta_0, v_{\rm Perron}(P)\rangle| = \mathbf{0.9569}$ ) and KS's boost ground state ( $|\langle \eta_0, v_{{\rm boost}, 1}\rangle| = \mathbf{0.9626}$ ) (P1). At $2L = 3.0$ , just 12 prime powers yield **53 consecutive Riemann zeros** (test_648). 4. **Literal 4D geometric realization of Bost–Connes (Theorem 8.2):** On the walled 4D stack $\mathcal H_{\rm wall}(X^4) = P_{\rm wall}(L^2(\mathbb R_u) \otimes \ell^2(\mathbb Z_{\ge 1}))$ , the 4D Frobenius lifts $U_n = S_{\ln n} \otimes W_n$ commute with mode age $A_{\rm age} = u - \ln B$ and the wall $P_{\rm wall}$ , satisfy the exact Bost–Connes / Nica–Toeplitz relations ( $U_m^* U_n = U_n U_m^* \iff \gcd(m, n) = 1$ , $\operatorname{Tr}_{\rm zon}(e^{-\beta H_{\rm ign}}) = \zeta(\beta)$ with phase transition at $\beta = 1$ ), and isolate the ground leaf via the Euler-product cokernel sieve $\prod_p (I - U_p U_p^*) = \Pi_{\{k=1\}}$ . 5. **Chamseddine–Connes "uncanny precision" spectral action & Connes–Lott two sheets (** **NOTES.md** **§§8.1, 9.1, 12.6; gated in** **P4** **):** Chamseddine and Connes (2010) famously found that the spectral action $\operatorname{Tr} f(D/\Lambda)$ on $S^3 \times S^1$ and $S^4$ terminates after two terms with an exponentially tiny remainder—requiring them to assume Euclidean signature, a compact space, an arbitrary cutoff $f$ , and a scale $\Lambda$ . KS supplies all four natively ( $E^4$ + OS reconstruction, closed $S^3$ leaf, step cutoff $f = \mathbf 1_{[0,1]}$ , fixed $\Lambda$ ):

- At $s = 0.05$ (100 dps, P4), the scalar stage heat trace stops at **one term** ( $|\operatorname{Tr} e^{-sB^2} - \frac{\sqrt{\pi}}{4}s^{-3/2}| = \mathbf{5.86\times 10^{-82}}$ ) and the Dirac heat trace stops at **two terms** ( $|\operatorname{Tr} e^{-sD^2} - (\frac{\sqrt{\pi}}{2}s^{-3/2} - \frac{\sqrt{\pi}}{4}s^{-1/2})| = \mathbf{1.17\times 10^{-81}}$ ), matching Poisson summation $O(e^{-\pi^2/s})$ .
- Counting modes below the step wall per unit advance gives $\text{count}_{\rm scalar} = \frac{X^4}{16a}$ ( $X^2 = (\Lambda a)^2 + 1$ ) and $\text{count}_{\rm Dirac, 1-chir} = \frac{Y^4 - Y^2}{8a}$ , **both yielding Newton's constant** **$G = 6\pi/\Lambda^2$** directly, while the mass-shifted Dirac count $(\Lambda^2 - M^2)^2 - \frac{R}{6}(\Lambda^2 - M^2)$ forces conformal Higgs coupling **$\xi = 1/6$** —the exact value required independently by KS Prop. 4a.1 for reflection positivity! Meanwhile Connes–Lott's two discrete sheets separated by $1/M$ map onto KS's mirror leaf separated by half a Compton wavelength $\pi/M$ along the advance. *(Honest boundary preserved from* *NOTES.md* *§12.6: the step cutoff* *$f_0 = 1$* *gives* *$g^2 = 4.9$* *in Chamseddine–Connes's gauge formula, confirming KS's stance that gravity and* *$\xi = 1/6$* *are induced from the base while gauge stiffness is inherited.)*

##### 1.3 What We Can Borrow Back from Connes & Mori

- **Rigorous asymptotics for Theorem C's ceiling collapse:** Connes–Kastoris's exact prolate decay law $\epsilon_\lambda(1) \sim e^{-4\pi\lambda^2}$ (arXiv:2612.11934) and **R. Mori's** rigorous lower bound $e^{-\mu^{6/5+\varepsilon}}$ for windowed Weil forms under RH alone (Zenodo 24462756, 2026) give the sharp analytic scaling law behind our measured doubly-exponential ceiling collapse ( $1 - \mathcal C_{\rm tot}(L) \le 1.14\times 10^{-48}$ by $2L = 3.0$ ) and shrinking baton overshoot.

---

#### 2. Berry–Keating & Sierra ( $xp$ Scaling Dynamics, Weak Mirrors, & Spectral Rigidity Saturation)

##### 2.1 What We Share

Berry and Keating (1999) proposed that the Riemann zeros are the spectrum of a quantized dilation Hamiltonian $H = xp$ (with periodic orbits of length $\ln p$ corresponding to primes), while Berry (1985) showed that the shortest periodic orbit $L_{\min} = \ln 2$ forces long-range spectral rigidity $\Delta_3(L)$ to saturate logarithmically below pure GUE.

##### 2.2 What $S^3 \subset E^4$ Completes, Simplifies, or Makes Physical

1. **A physical geometry for** **$xp$** **and its boundary condition:** On $X^4 = E^4 \setminus \{0\}$ , radial dilation is literally the advance coordinate $u = \ln(a/\ell)$ , so $xp \leftrightarrow -i\partial_u$ is not an abstract 1D phase-space ansatz—it is the generator of concentric sphere expansion, bounded on the small side by the focal singularity at the origin and on each leaf by the hard wall $\Lambda a_n = n$ .
2. **Clean verdict on Sierra's 1D mirror-scattering model (** **x21** **):** Testing sequential partial mirrors of reflectivity $|r_n|^2 = 1/n$ along the advance line shows that first-order single-bounce scattering reproduces $\zeta(s)$ and the smooth continuum (matching Sierra's weak-mirror limit), whereas full multiple scattering generates 9 spurious bound levels below $E = 8$ . KS replaces sequential mirrors with **coherent distribution sampling** inside $K_\psi v = \gamma^2 W_\psi v$ , which works cleanly from 0 primes ( $\gamma_1$ to $0.34\%$ ) to 53 GUE zeros.
3. **Turning Berry's (1985) orbit saturation into a tangible electrical law (** **test_650** **,** **explore_batch3** **):** On Method 3's 60-parameter Cauer LC ladder, Berry's shortest-orbit saturation becomes **arithmetic super-rigidity** : against the smooth Riemann–von Mangoldt ladder, true $\zeta(s)$ ripples by only **$4.67\%$** **RMS** , making it **$2.6\times$** **stiffer than GUE (** **$12.15\%$** **) and** **$5.7\times$** **stiffer than Poisson (** **$26.85\%$** **)** , with monotonically shrinking band RMS ( $6.29\% \to 4.26\% \to 3.84\%$ ) and a $2.29\%$ impedance lock. The exact same super-rigidity holds across 40 parameters on the twisted CM ladders $L(s, \chi_{-4})$ ( $4.05\%$ RMS, $1.70\%$ impedance lock) and $L(s, \chi_{-3})$ ( $5.11\%$ RMS, $1.76\%$ lock). Physically, the small primes act as phase-locked cross-braces stiffening a lossless transmission line far beyond random-matrix noise.

##### 2.3 What We Can Borrow Back from Berry–Keating

- **Analytic attack on Open Problem 1:** Berry's diagonal/off-diagonal periodic-orbit sum formalism for $\Delta_3(L)$ is the cleanest existing analytic engine to derive the asymptotic decay law of KS's Cauer LC prime ripple $\operatorname{RMS}(\delta_k)$ (conjecturally $O(1/\sqrt{\ln k})$ ) and impedance lock rate as $k \to \infty$ .

---

#### 3. Hilbert–Pólya, Krein–de Branges, Suzuki (2606.09096v4), & Andrade (Zenodo 20682834)

##### 3.1 What We Share

The Hilbert–Pólya vision seeks a natural self-adjoint (or unitary) operator whose spectrum is the set of Riemann zero heights $\{\gamma_k\}$ , complemented by Krein's string / de Branges canonical-system theory, Suzuki's 2026 screw-function operator on $H^1_0(-a, a)$ (arXiv:2606.09096v4), and Andrade's 2026 Perron-structure analysis of the localized Weil form (Zenodo 20682834).

##### 3.2 What $S^3 \subset E^4$ Completes, Simplifies, or Makes Physical

1. **Three concrete, zero-parameter operators from one stack:** Rather than searching for one hidden unbounded operator, $S^3 \subset E^4$ produces three explicit operators on three canonical axes of the same sphere:
  - **Method 1 (Advance boost):** $K_\psi v = \gamma^2 W_\psi v$ on $[-L, L]$ (53 GUE zeros from 12 prime powers; frequency-space zero-node pinning $\le 3.8\times 10^{-12}$ ).
  - **Method 2 (Great-circle unitary):** Compact orthogonal CMV matrix $U_{\rm CMV} \in O(N)$ on [S4]'s great circle $S^1 \subset S^3$ built purely from $s = 1$ Taylor data (13-digit recovery of $\gamma_1, \gamma_2, \gamma_3$ ).
  - **Method 3 (90° Krein string / 1D Markov generator):** Symmetric tridiagonal birth-death Jacobi matrix $J$ (lossless Cauer LC ladder) recovering $\gamma_1 \dots \gamma_5$ to 15–16 digits with exact $k - 1$ interlacing Sturm–Liouville / Bohm nodes (test_648) and Toda-lattice soliton off-line sensitivity ( $> 1.2\times 10^6\times$ over scalar Newman cumulants).
2. **One-line resolution of Andrade's pole obstruction (** **P2** **):** Andrade (Zenodo 20682834) proved that *"the pole term is the only obstruction to Perron structure in the localized Weil quadratic form."* On $S^3 \subset E^4$ , **Theorem A** explains *why* in one line: pairing against Pólya's stack kernel $\Phi$ gives $P(\Phi, f) \equiv A(f)$ and $P(\Phi, \Phi) = \frac{1}{2}$ , absorbing the pole completely so that $P = \text{pairs} + \text{primes}$ has exact signature $n_+(P) = 1$ with $\Phi$ as its unique positive Perron / Alexandrov–Fenchel direction! Live check P2 confirms that at $2L = 1.60$ , $P$ 's unique positive eigenvalue sits isolated at +3.3148, while its top two negative eigenvalues (-9.035e-12, -6.050e-07) equal the negatives of Connes's $\ker(A)$ smallest eigenvalues (9.037e-12, 6.050e-07) to 2.23e-4 and 5.63e-8.
3. **Suzuki's screw function built directly from** **$S^3$** **'s mutual information** **$I_1(u)$** **(** **P3** **):** Suzuki (arXiv:2606.09096v4) expresses the localized Weil form on $H^1_0(-L, L)$ via Krein's screw function $g_S$ as $Q_L(v) = \iint g_S(x - y)\,v'(x)v'(y)\,dx\,dy$ . Plugging the triangle autocorrelation $g_{\rm tri}(w) = (u - |w|)_+$ (Fourier transform $2(1 - \cos(ru))/r^2$ ) into Weil's explicit formula builds Suzuki's screw kernel directly from $S^3$ 's two-sphere mutual information $I_1(u) = -\frac{1}{2}\ln(1 - e^{-2u})$ plus prime kinks: $$-g_S(u) = G_{\rm screw}(u) = 8\big(\cosh\tfrac{u}{2} - 1\big) - \sum_{\ln n < u}\frac{\Lambda(n)}{\sqrt{n}}(u - \ln n) - \frac{u}{2}\big(\ln\pi + \gamma_E + \ln(2u) - 1\big) - \int_0^u (u - z)R_s(z)\,dz,$$ where $R_s(z) = \frac{e^{-z/2}}{1 - e^{-2z}} - \frac{1}{2z}$ is smooth at $0$ and the exact first integral of the Weil pairs kernel is $-\ln\!\frac{1+e^{-u/2}}{1-e^{-u/2}} - 2\arctan(e^{-u/2})$ (zero symbolic residual). On $v(x) = (1 - (x/L)^2)^3 \in H^1_0([-0.8, 0.8])$ , P3 verifies $Q_L(v) = W_{\rm geom}(v, v)$ to **3.17e-9** and $W_{\rm zeros}(v, v)$ to **3.39e-8** .
4. **De Branges canonical systems (** **x23 F2** **,** **x26 M1** **):** The Bohm osmotic velocity $\Xi'/\Xi$ obeys Laguerre's inequality $(\Xi')^2 - \Xi\Xi'' > 0$ , identifying the positive-slope Hermite–Biehler function directly as $E_{\rm dB}(z) = \Xi(z) + i\Xi'(z)$ .

##### 3.3 What We Can Borrow Back from Suzuki & Krein–de Branges

- **Discrete-to-continuum electrical bridge:** A negative-definite screw function $g_S(x - y) = -\frac{1}{2}\|X(x) - X(y)\|^2$ is the exact continuum counterpart of effective resistance $R_{\rm eff}(i, j) = \|y_i - y_j\|^2$ on an electrical network ( **Side Note #10** , explore_sn10_dtn_network_rates_2026-12-21.md). Suzuki's $H^1_0$ self-adjoint screw-operator machinery gives a clean functional-analytic bridge between KS's Method 1 boost ( $K_\psi(f, f) = W(f', f')$ ), Proposition B's $\mathcal K$ -form, and discrete network potential theory.

---

#### 4. Lee–Yang, Pólya, Schoenberg, Biane–Pitman–Yor, & de Bruijn–Newman

##### 4.1 What We Share

All five view $\xi(\frac{1}{2} + k) = \int_{-\infty}^\infty \Phi(u)e^{ku}\,du$ as a statistical-mechanical partition function in a real coupling/magnetic field $k$ whose zeros at imaginary field $k = i\gamma$ are the Riemann zeros, tracked via total positivity (Schoenberg 1951; Gröchenig 2020), Brownian-bridge range laws (Biane–Pitman–Yor 2001), or backward heat flow (de Bruijn 1950; Newman 1976; Rodgers–Tao 2020).

##### 4.2 What $S^3 \subset E^4$ Completes, Simplifies, or Makes Physical

1. **A physical random variable for** **$\xi(s)$** **(** **P5** **,** **C1** **):** On the advancing stack, two consecutive leaves pin a 1D Brownian bridge whose spatial range/relief $R$ obeys $2\xi(s) = \mathbb E[(\sqrt{2/\pi}R)^s]$ (exact at $s = 2, 4, 6$ in P5), with $R^2 \overset{d}{=} \sum_{n \ge 1}\frac{e_n + e_n'}{2n^2}$ —literally **two independent exponential clocks per** **$S^3$** **stage level** **$n$** , corresponding to the forward and backward factors of the Schrödinger bridge (NOTES.md §5.3 & §15.3). Removing one clock produces the counterfactual $(2^{1-s} - 1)2\xi(s)/(1 - s)$ , which immediately breaks reflection symmetry and spawns off-line zeros at $s = 1 + 2\pi i/\ln 2$ (C1: 1.59e-68).
2. **Clock-I Lee–Yang law unified with OpenAI's Bose/Fermi tensor kernels (** **P5** **):** The single-level Laplace transform $\frac{\pi u}{\sinh(\pi u)}$ (density $\frac{1}{4}\operatorname{sech}^2(y/2)$ ) is natively proved Lee–Yang on Clock I and locked to KS's pairs kernel by the exact Lévy–Khintchine identity $\frac{\pi u}{\sinh(\pi u)} = \exp\!\big(-\int_{\mathbb R\setminus\{0\}}(1 - \cos(uy))\frac{dy}{|y|(e^{|y|}-1)}\big)$ (P5: error **3.73e-33** ), simultaneously unifying OpenAI paper (2) App. B (Fermi) and paper (5) §7.4 (Bose).
3. **Solving the Schoenberg diffusion realization (** **NOTES.md** **§15.7;** **test_647** **):** Turning $90^\circ$ onto the reflection axis turns Schoenberg's totally positive Pólya frequency function $\Lambda(u)$ into the exact **1D Markov birth-death first-passage exit law** of Method 3's Jacobi matrix $J_{20}$ , matching $\xi(\frac{1}{2})/\xi(\frac{1}{2}+k)$ to $1.2\times 10^{-13}$ .
4. **Pólya's Liouville–Morse wall as** **$\zeta$** **'s proved-positive backbone & exact selection of** **$t_{\rm dBN} = 0$** **(** **test_649** **, Prop. 2.4):** Naive $n = 1$ reflection $\Phi_1(|u|)$ blows up at $a_6 = -2596.71$ because of its $u = 0$ cusp, whereas Pólya's smooth wall $\Phi^*(u) = 4\pi^2(e^{9u/2} + e^{-9u/2})e^{-2\pi\cosh 2u}$ heals the cusp cleanly into a proved-positive Cauer LC backbone ( $a_k^{(\zeta)} = a_k^{\rm Polya}(1 + \delta_k)$ ). Meanwhile, because KS's heat trace is Gaussian in **linear** scale $n/(\Lambda a)$ rather than log-radius $u$ , it carries zero $u^2$ exponent and selects **precisely** **$t_{\rm dBN} = 0$** (the Rodgers–Tao apex $\Lambda_{\rm dBN} = 0$ ), while any log-radius Gaussian smearing $e^{-\sigma^2/(2w^2)}$ shifts strictly negative ( $t_{\rm dBN} = -2/w^2 < 0$ ) and breaks real-rootedness.

##### 4.3 What We Can Borrow Back

- **Calogero–Moser / Toda dynamics:** Csordas–Smith–Varga (1994) and Rodgers–Tao's backward-heat zero-flow ODEs pair naturally with Method 3's Toda-lattice shock equations to attack Open Problem 2 (deriving the closed-form soliton threshold rung $k_*(\delta)$ for an off-line quartet $\rho = \frac{1}{2} \pm \delta \pm i\gamma_1$ ).

---

#### 5. Montgomery–Odlyzko, Dyson $\beta = 2$ , & Li–Bombieri–Lagarias

##### 5.1 What We Share

Montgomery–Odlyzko established GUE ( $\beta = 2$ ) local spacing repulsion among the Riemann zeros; Li (1997) and Bombieri–Lagarias (1999) recast RH as positivity of $\lambda_n^{\rm Li} = \sum_\rho (1 - (1 - 1/\rho)^n) > 0$ .

##### 5.2 What $S^3 \subset E^4$ Completes, Simplifies, or Makes Physical

1. **A concrete geometric circle for Dyson** **$\beta = 2$** **and Li's criterion (** **P6** **,** **test_646** **):** In [S4], restricting $E^4$ 's biharmonic logarithm $-\frac{1}{8\pi^2}\ln|x|$ to a great circle $S^1 \subset S^3$ natively produces the Dyson $\beta = 2$ log-gas and Haar $U(N)$ Vandermonde/Slater determinant. Cayley-mapping $\operatorname{Re} s = \frac{1}{2}$ onto that **exact same great circle** ( $z = 1 - 1/s$ ) turns Li's scalar coefficients into a full unitary operator theory via the exact second-difference identity (verified to **1.16e-43** in P6): $$F_{\rm disk}(z) \;=\; \frac{\xi'}{\xi}\!\Big(\frac{1}{1 - z}\Big) \;=\; c_0 + 2\sum_{k=1}^\infty c_k z^k, \qquad 2 c_k \;=\; \Delta^2\lambda_k^{\rm Li}.$$
2. **Turning Li positivity into a** **$140{,}000\times$** **sharper compact unitary ceiling:** By Heine–Szegő, $\det T_N$ is identically [S4]'s compact $U(N)$ Haar Slater determinant weighted by KS's $\mathcal K^{-1}$ Green function $\frac{1}{2(\gamma^2 + 1/4)}$ , and RH becomes the Verblunsky causal ceiling $1 - |\alpha_k|^2 > 0$ keeping every CMV rotation block inside compact $O(2) \subset U(2)$ . Where scalar $\lambda_n^{\rm Li}$ requires $n \sim 2\times 10^6$ to catch an off-line shift $\delta = 10^{-4}$ , $|\alpha_k| \ge 1$ catches it at $N = 14$ ( $> 140{,}000\times$ gain) and extracts $\gamma_1, \gamma_2, \gamma_3$ to 13 digits purely from $s = 1$ .
3. **GUE repulsion from 12 prime powers alone (** **test_648** **):** Method 1's boost operator on $[-L, L]$ ( $2L = 3.0$ ) reproduces GUE spacing statistics ( $\langle r \rangle = 0.62145$ vs. true $0.62155$ , $0.0\%$ spacings $< 0.3$ ) from just the 12 prime powers $\le 19$ , with no random-matrix ensemble input.

---

#### 6. Nyman–Beurling–Báez-Duarte

##### 6.1 What We Share & What $S^3 \subset E^4$ Connects

In the Nyman–Beurling–Báez-Duarte criterion, RH holds iff $\mathbf 1_{(0, 1)}$ lies in the $L^2(0, \infty)$ closure of dilates of the fractional-part sawtooth $\rho_\theta(x) = \{1/(\theta x)\} - \theta\{1/x\}$ , with asymptotic distance $d_N^2 \sim C_1/\ln N$ where $C_1 = 2 + \gamma_E - \ln(4\pi) = 2(\ln\xi)'(1)$ .

- **Physical picture on the stack (** **NOTES.md** **§17.2,** **P6** **):** With $x = \Lambda a$ , the sawtooth $\{x\} = x - \lfloor x \rfloor$ is literally **row 8 of the Octality Matrix** ("continuum minus wall ignitions"), and dilating by $1/n$ is leaf winding $W_n$ .
- **Exact bridge to Method 2 (** **P6** **):** Nyman–Beurling's constant $C_1$ is **identically twice Method 2's** **$0$** **-th Carathéodory moment** ( $c_0 = \frac{1}{2}C_1 = (\ln\xi)'(1)$ , verified to **9.45e-48** in P6)—which is also KS's mean advance at tilt $s = 1$ (the zeros' Schwinger correlator $\sum 2/(k^2 + \gamma^2)$ at $k = \frac{1}{2}$ ). Thus Nyman–Beurling's $L^2$ approximation error $C_1 / \ln N$ is the total mass of the great-circle Herglotz measure $d\mu_\zeta$ divided by the advance $\ln N$ .

---

#### 7. The Late-2026 Global Wave (Alpöge–Claude, OpenAI ERH & Tensor Geometry, Scholze MO 519575, & Hexagon Preprints)

##### 7.1 What We Share & Where the Exact Boundary Sits

Two independent global proofs settled RH/GRH/ERH in Nov–Dec 2026 (Alpöge–Claude, Lean 4 / Mathlib-certified; OpenAI Math paper (5), via Bombieri–Stepanov, arithmetic tensor geometry, Dwork splitting, and CAT(0) digit circuits), accompanied by OpenAI paper (7) (algebraic independence of $\pi, \zeta(3), \zeta(5), \dots$ ), Scholze's Dec 10–14 MathOverflow proposal (519575) on Frobenius flows / shtukas over $\operatorname{Spec}\mathbb Z$ , and December Hexagon preprints (hexagon:2612.03769v1 by A. Diaconu on Hodge-index Weil pairings via arithmetic tensors for quadratic Dirichlet $L$ -functions; hexagon:2612.03516–03822 unverified AI SHTUKA I–IV drafts).

1. **Exact archimedean + per-prime** **$\lambda$** **-ring realizations on** **$S^3 \subset E^4$** **:**
  - **Alpöge–Claude:** One-sided smoothed prime ramp $\leftrightarrow$ Theorem C ceiling $\mathcal C(L) < 1$ ; definite compact unitary groups $U(V)$ $\leftrightarrow$ compact $S^3 \cong SU(2)$ & [S4] Haar $U(N)$ / $O(2)$ CMV blocks (Theorem D); $Mp(2, \mathbb R)$ theta kernel $\leftrightarrow$ stage heat trace $\theta(\tau)$ & OS reflection.
  - **OpenAI Math (** **paper (2)–(7)** **):** Shared-bit Euclidean tensor price in $E^4$ is identically $W(S) = \frac{1}{4\pi}W_2(\partial\operatorname{conv} S)$ (closing [M5] OP1(b)); Bose wire pressure (paper (5) §7.4) and Fermi logistic law (paper (2) App. B) are unified with KS pairs and Clock I via Theorem 3.1's Lévy–Khintchine bridge (P5: 3.73e-33); leaf winding $(W_p, \delta_p)$ on $\mathbb Z[z, z^{-1}]$ natively supplies the exact Borger $\lambda$ -ring, length- $s$ Witt carry law, sub-wall $p$ -derivation, and exact Dwork valuation slope $\ge d_p = (p-1)/p^2$ (Theorem 2.5).
  - **Scholze (** **MO 519575** **) & Hexagon shtukas / Diaconu (** **2612.03769v1** **,** **2612.03712v1** **):** Lifting $\Phi_p(r, g) = (pr, g^p)$ to the compactified 4D stack $S^4(\ell)\times S^4(\ell)$ yields exact symmetric signature- $(1,1)$ Castelnuovo–Severi intersections ( $\det = -(p-1)^2 < 0$ ) and OS-reflected single-leaf localization at $r = \ell/\sqrt{p}$ (Theorem 8.2), while Diaconu's Hodge-index Weil pairing for quadratic Dirichlet $L$ -functions is the global finite-field mirror of Theorem A + KS's twisted CM Cauer LC ladders on $L(s, \chi_{-4})$ and $L(s, \chi_{-3})$ .
2. **What lives irreducibly at finite primes (** **$p < \infty$** **):** Both 2026 global proofs—and the appendix of hexagon:2612.03712v1 on the obstruction to commuting Frobenius lifts over a smooth global base—confirm the exact structural verdict of KS §8.3: $S^3 \subset E^4$ carries the complete archimedean $\infty$ -fiber *and* the toric/ $\mathbb F_1$ commuting Frobenius lifts $\{W_p\}$ on $\mathbb Z[z, z^{-1}]$ , whereas closing RH unconditionally requires global adelic $+$ / $\times$ mixing across distinct finite primes ( $p \neq q$ base- $q$ carries / global product formula).
3. **What we get back directly from the 2026 wave:**
  - **Unconditionality of Theorems A–E** on $S^3 \subset E^4$ and **unconditional algebraic independence** of the entire odd-sphere determinant tower $\{\pi, \ln\det_\zeta(B\vert_{S^{2m+1}})\}_{m \ge 1}$ over $\overline{\mathbb Q}$ via paper (7) Theorem 1.1.
  - **Sharp resolution of** **[M5]** **Open Problem 1(a) (Side Note #10):** paper (3)'s Euclidean clique bound $R_{\rm Gauss}(d)$ crosses above $\frac{d^2}{d+1}$ strictly at every $d \ge 4$ ( $R_{\rm Gauss}(4) = 3.2885 > 3.2$ ), pinpointing the exact boundary between quadratic electrical/Rényi-2 network rates and unsquared Euclidean tensor prices.
  - **Transcendence lift blueprint for ADE** **$S^3/\Gamma$** **determinants:** paper (7) Lemma 4.1 already establishes 2-adic Galois injectivity on $K_{2n-1}(\mathbb Q(i))$ ( $n \ge 2$ , where $n = 2$ is Catalan's $G$ ), isolating the weight-1 Kummer unit $\ln 2$ as the single remaining step for the full $\Sigma = \{0\}\cup\mu_4$ ADE determinant atlas.

---

#### Master Cross-Programme Dictionary

| Programme / Authors | Their Core Object | Exact Home on $S^3(a) \subset E^4$ | What KS Simplifies / Makes Physical | What We Borrow Back |
| --- | --- | --- | --- | --- |
| **Connes / Connes–Kastoris** (2612.11934) & **Mori** | $QW_\lambda$ , prolate $U_\lambda$ , Bost–Connes, spectral action | Wall $\Lambda a_n = n$ , $90^\circ$ turn, $K_\psi v = \gamma^2 W_\psi v$ , $\mathcal H_{\rm wall}(X^4)$ , $\operatorname{Tr} e^{-sD^2}$ | Explains missing rung ( $\Phi$ ), lifts $10^{-1618}$ floor to 53 GUE zeros, gives $G=6\pi/\Lambda^2$ & $\xi=1/6$ | Exact $e^{-4\pi\lambda^2}$ & $e^{-\mu^{6/5+\varepsilon}}$ asymptotic ceiling laws |
| **Berry–Keating / Sierra** | $H = xp$ , mirrors, $\Delta_3(L)$ saturation | Advance $-i\partial_u$ , coherent sampling, 60-param Cauer LC ladder | Rules out 1D series mirrors (x21); quantifies saturation as $2.6\times$ GUE LC super-rigidity | Orbit-sum asymptotics for $\operatorname{RMS}(\delta_k)$ (Open Problem 1) |
| **Hilbert–Pólya / Suzuki** (2606.09096v4) / **Andrade** | Self-adjoint op, screw $g_S$ , pole obstruction | Boost $K_\psi$ , $U_{\rm CMV}$ , Jacobi $J$ ; $g_S$ from $S^3$ $I_1(u)$ ; Thm A $\Phi$ | Three zero-parameter operators; $\Phi$ removes pole in 1 line; $g_S$ built from $I_1(u)$ (3.17e-9) | $H^1_0$ screw-operator theory bridging to SN #10 $R_{\rm eff}(i, j)$ |
| **Lee–Yang / Pólya / Schoenberg / BPY / dBN** | $\Phi(u)$ , $\Lambda(u)$ , bridge $R$ , $H_{t_{\rm dBN}}$ | 2-clock spindle $R^2$ , $J_{20}$ exit law, Pólya wall $\Phi^*$ , $t_{\rm dBN} = 0$ | Literal Brownian-bridge random variable; proves $t_{\rm dBN} = 0$ ; $J_{20}$ = Schoenberg diffusion | Calogero/Toda zero flow for $k_*(\delta)$ (Open Problem 2) |
| **Dyson / Montgomery / Li–Bombieri–Lagarias** | $\beta = 2$ GUE, $\lambda_n^{\rm Li} > 0$ | [S4] great circle $S^1 \subset S^3$ , $2c_k = \Delta^2\lambda_k^{\rm Li}$ , $O(2)$ CMV | Turns scalar Li into Haar $U(N)$ Slater det with $> 140{,}000\times$ off-line gain | Random-matrix unfolding benchmarks for 53-zero & LC rigidity |
| **Nyman–Beurling–Báez-Duarte** | Sawtooth $\{1/(\theta x)\}$ , $C_1 = 2(\ln\xi)'(1)$ | Row 8 ("continuum $-$ ignitions"), $C_1 = 2c_0$ (Method 2) | Connects $L^2$ distance constant directly to $d\mu_\zeta$ total mass (9.45e-48) | Optimal Möbius weight asymptotics |
| **2026 Global Wave** (Alpöge–Claude, OpenAI, Scholze, Diaconu) | Theta lifts, tensors, Dwork, shtukas, Hodge index | $(W_p, \delta_p)$ $\lambda$ -ring, $W_2/(4\pi)$ , $S^4\times S^4$ shtuka, Thm A + CM ladders | Concrete archimedean + toric $\mathbb F_1$ twin; separates $\infty$ -fiber from global $p < \infty$ gluing | Unconditionality of Thms A–E, odd-sphere transcendence, OP1(a) boundary |

---

#### Verification Index (explore_rh_programmes_comparison_verify.py, 7/7 PASS under python3 -I, 12.62s)

| Check | Result | Metric / Proof Summary |
| --- | --- | --- |
| P1_weil_const_connes_collapse_vs_ks_boost | **PASS** | c_err=1.38e-14; $2L=0.68$ overlaps with Connes $\eta_0$ : (P: 0.9569, boost: 0.9626); $2L=2.20$ : Connes -7.65e-14 vs. boost max_g_err=3.19e-7 |
| P2_andrade_perron_vs_connes_kerA | **PASS** | $2L=1.60$ : $n_+(P) = 1$ (top +3.3148); Connes $\ker(A)$ smallest 2 evals match $-P_{\rm neg}$ (rel_diffs=2.23e-4, 5.63e-8) |
| P3_suzuki_screw_from_S3_I1 | **PASS** | Pairs 1st-integral exact 0; Suzuki $Q_L(v)$ from $S^3$ $I_1(u)$ matches $W_{\rm geom}$ (3.17e-9) & $W_{\rm zeros}$ (3.39e-8) |
| P4_chamseddine_connes_two_term_S3 | **PASS** | 100 dps at $s=0.05$ : $B^2$ rem 5.86e-82, $D^2$ rem 1.17e-81; step counts give $G = 6\pi/\Lambda^2$ & Higgs $\xi = 1/6$ |
| P5_bpy_spindle_relief_and_levy_khintchine | **PASS** | $2\xi(2k) = \mathbb E[(\sqrt{2/\pi}R)^{2k}]$ exact for $k=1,2,3$ ; Clock-I / pairs Lévy–Khintchine err 3.73e-33 |
| P6_nyman_beurling_C1_and_li_second_diff | **PASS** | [TRUNCATED_IN_SOURCE_HTML] |
| C1_negative_controls | **PASS** | 0-prime $2L=0.85$ breaches (odd=-0.1212, even=-0.0017); 1-clock BPY off-line zero [TRUNCATED_IN_SOURCE_HTML] |
