### Easy Wins Batch 2 — Four Exact Analytical Theorems (12 December 2026)

  
*All four theorems below are proved in closed form and gated to 55+ digits (10/10 PASS, exit 0) by* *explore_easy_wins_batch2_verify.py* *under* *python3 -I* *.*

  

---

  

#### 1. explore_lens_5d_ikeda_cl3 (5D Lens Spaces $S^5/\mathbb Z_p$ : Multiplicity Hierarchy, Pure- $\mathrm{Cl}_3$ Sasakian Determinants, & Ikeda Isospectral Identities)

  
**Theorem 1.1 (Universal odd-sphere lens-space partial fraction & multiplicity-weight jump on** **$S^5/\mathbb Z_p$** **).** *Let* *$L(p; q_1, q_2, q_3) = S^5/\mathbb Z_p$* *with generator* *$g(z_1, z_2, z_3) = (e^{2\pi i q_1/p}z_1, e^{2\pi i q_2/p}z_2, e^{2\pi i q_3/p}z_3)$* *and* *$x_a := k q_a/p \bmod 1$* *,* *$c_a := \cos(2\pi x_a)$* *(* *$a = 1, 2, 3$* *).*

  
1. **(Generic distinct-cosine elements: automatic** **$N = 1$** **zero-padding & universal weight-1 regulators.)** Whenever $c_1, c_2, c_3$ are pairwise distinct, the exact $SO(6)$ harmonic character trace at $B = N = \ell + 2 \ge 1$ is degree $0$ in $N$ and vanishes identically at $N = 1$ by Lagrange interpolation: $$\operatorname{Tr}_{\mathcal H_{N-2}(S^5)}(g^k) \;=\; \frac{1}{2}\sum_{a=1}^3 \frac{\cos(2\pi N x_a)}{\prod_{b \ne a}(c_a - c_b)},$$ with universal Casimir contribution and digamma/regulator determinant $$E_{g^k} \;=\; -\frac{1}{64\sin^2(\pi x_1)\sin^2(\pi x_2)\sin^2(\pi x_3)}, \qquad C_{g^k} \;=\; -\frac{1}{16}\sum_{a=1}^3 \frac{\psi(x_a) + \psi(1 - x_a)}{\prod_{b \ne a}(c_a - c_b)}.$$ *(More generally, on every odd sphere* *$S^{2m+1}/\mathbb Z_p$* *, distinct-cosine elements give* *$\operatorname{Tr}_{\mathcal H_{N-m}}(g^k) = 2^{1-m}\sum_{a=1}^{m+1}\cos(2\pi N x_a)/\prod_{b \ne a}(c_a - c_b)$* *, automatically zero-padded for* *$N = 0, \dots, m - 1$* *, remaining weight-2* *$\wp$* */ weight-1 unit regulators in every odd dimension!)*
2. **(Coalescence-multiplicity weight jump & 5D Sasakian** **$L(p; 1, 1, 1)$** **$\to$** **weight-3** **$\mathrm{Cl}_3$** **.)** Higher polylogarithm weight enters strictly through **repeated rotation cosines** (multiplicity $r \implies$ Weierstrass $\wp^{(r-1)}$ of weight $r + 1$ and polylogarithm $\mathrm{Cl}_r$ ). For triple coalescence ( $r = 3$ , Sasakian $L(p; 1, 1, 1)$ with $\theta = 2\pi x \in (0, \pi)$ ), differentiating $(1 - t^2)/(1 - 2ct + t^2)$ twice with respect to $c$ gives $$\operatorname{Tr}_{\mathcal H_{N-2}(S^5)}(g^k) \;=\; -\frac{N^2\cos(N\theta)}{4\sin^2\theta} + \frac{N\cos\theta\sin(N\theta)}{4\sin^3\theta}, \qquad E_{g^k} \;=\; -\frac{1}{64\sin^6(\pi x)},$$ $$C_{g^k} \;=\; \frac{\zeta_H(3, x) + \zeta_H(3, 1 - x)}{64\pi^2\sin^2(2\pi x)} \;+\; \frac{\cos(2\pi x)\big(\zeta_H(2, x) - \zeta_H(2, 1 - x)\big)}{64\pi\sin^3(2\pi x)}.$$
3. **(Exact closed forms with complete radical cancellation, motivic transcendence at** **$p = 4$** **, and pure-** **$\mathrm{Cl}_3$** **at** **$p = 5$** **):**
  - **$\mathbb{RP}^5 = L(2; 1, 1, 1)$** **:** $E_{\rm Cas} = -\frac{61}{7560}$ , $C_{\mathbb{RP}^5} = \frac{\zeta(5)}{2\pi^4} + \frac{\zeta(3)}{24\pi^2}$ (purely motivic, unconditionally transcendental by OpenAI paper (7) Thm 1.1).
  - **$L(3; 1, 1, 1)$** **:** $C_{L(3; 1, 1, 1)} = \frac{\zeta(5)}{96\pi^4} + \frac{35\zeta(3)}{96\pi^2} - \frac{1}{12\pi}\mathrm{Cl}_2\!\big(\frac{2\pi}{3}\big)$ .
  - **$L(4; 1, 1, 1)$** **(purely motivic jewel —** **$\cos(\frac{\pi}{2}) = 0$** **kills** **$\mathrm{Cl}_2$** **identically!):** $$C_{L(4; 1, 1, 1)} \;=\; \frac{\zeta(5)}{4\pi^4} + \frac{11\zeta(3)}{24\pi^2} \qquad (\text{unconditionally transcendental by OpenAI paper (7) Thm 1.1}).$$
  - **$L(5; 1, 1, 1)$** **(all** **$\sqrt{5}$** **and** **$\sqrt{10 \pm 2\sqrt{5}}$** **cancel identically into weight-3** **$\mathrm{Cl}_3$** **+ weight-2** **$\mathrm{Cl}_2$** **!):** $$C_{L(5; 1, 1, 1)} \;=\; \frac{\zeta(5)}{160\pi^4} + \frac{149\zeta(3)}{96\pi^2} - \frac{5}{8\pi^2}\!\left[\mathrm{Cl}_3\!\Big(\frac{2\pi}{5}\Big) - \mathrm{Cl}_3\!\Big(\frac{4\pi}{5}\Big)\right] - \frac{1}{4\pi}\mathrm{Cl}_2\!\Big(\frac{2\pi}{5}\Big) + \frac{1}{2\pi}\mathrm{Cl}_2\!\Big(\frac{4\pi}{5}\Big).$$
4. **(Ikeda 5D isospectral non-isometric lens spaces** **$\implies$** **exact nontrivial cyclotomic digamma identities.)** On Ikeda's 5D isospectral pairs $L(11; 1, 2, 3) \sim L(11; 1, 2, 4)$ and $L(13; 1, 2, 3) \sim L(13; 1, 2, 4)$ , the per-element determinant contributions $\{C_{g^k}\}$ form **strictly distinct multisets** ( $\max\lvert\Delta\rvert \ge 0.178$ ), yet their averages agree identically ( $C_A = C_B$ , $E_A = E_B$ to $< 10^{-55}$ ), generating exact nontrivial identities among cyclotomic digamma / log-sine values (verified against non-isospectral control $L(13; 1, 2, 5)$ ).

  

---

  

#### 2. explore_beta_codazzi_hierarchy (Resolves Side Note #12 Completely: The $A_n$ Gelfand–Dikii / Frobenius-Manifold Hierarchy)

  
**Theorem 2.1 (Complete all-** **$n$** **, all-** **$r$** **constant-trace** **$\beta$** **-branch Codazzi hierarchy via Gelfand–Dikii fractional powers).** *Let* *$L$* *be a symmetric Codazzi tensor on* *$(M^n, g)$* *(* *$n \ge 3$* *) on the constant-trace flat-pencil* *$\beta$* *-branch (* *$\operatorname{tr}_g L = \sigma_1 = \text{const}$* *,* *$e_k(p(z)) = -\beta_k q_k'(z)$* *, where* *$p(z) = \det(zI - L)$* *and* *$q_k(z) = p(z)/(z - \lambda_k)$* *). Define the monic* *$A_n$* *Landau–Ginzburg superpotential* $$\mathcal P(z) \;:=\; (n + 1)\int_0^z p(w)\,dw \;=\; \sum_{m=0}^{n} (-1)^m\,\frac{n + 1}{n + 1 - m}\,\sigma_m(L)\,z^{n + 1 - m}.$$

  
1. **(Exact Whitham / Frobenius-manifold Lax evolution.)** Integrating $e_k(p(z)) = -\beta_k q_k'(z)$ with respect to $z$ gives $$e_k\big(\mathcal P(z)\big) \;=\; -\beta_k\,\frac{\mathcal P'(z)}{z - \lambda_k} \pmod{\text{const in } z}.$$
2. **(Universal closed-form degree-** **$r$** **Codazzi companion for every** **$n \ge 3$** **and every** **$r \ge 1$** **.)** Let $W_r(z) := \big[\mathcal P(z)^{\frac{r+1}{n+1}}\big]_+$ denote the polynomial part at $z = \infty$ . Then the Gelfand–Dikii fractional-power polynomial $$S_\beta^{(n, r)}(L) \;:=\; \frac{1}{r + 1}\,\frac{d}{dz}\Big[\,\mathcal P(z)^{\frac{r + 1}{n + 1}}\,\Big]_+\Big|_{z = L}$$ satisfies $\operatorname{Cod}_g\!\big(S_\beta^{(n, r)}(L)\big) \equiv 0$ identically on the entire $\beta$ -branch (for arbitrary constant $\sigma_1 \in \mathbb R$ ), terminates cleanly at $r = n$ via Cayley–Hamilton ( $S_\beta^{(n, n)}(L) = p(L) \equiv 0$ ), and is shift-invariant when centered on $L_0 := L - \frac{\sigma_1}{n}g$ :
  - $r = 2$ : $S_\beta^{(n, 2)}(L_0) = L_0^2 + \frac{1}{n - 1}\sigma_2(L_0)\,g$ (reproducing SN #12);
  - $r = 3$ : $S_\beta^{(n, 3)}(L_0) = L_0^3 + \frac{2}{n - 1}\sigma_2(L_0)L_0 - \frac{1}{n - 2}\sigma_3(L_0)\,g$ (reproducing SN #12 modulo constant-trace terms);
  - $r = 4$ ( **first nonlinear-in-** **$\sigma$** **term required for** **$n \ge 5$** **!** ): $$S_\beta^{(n, 4)}(L_0) \;=\; L_0^4 + \frac{3}{n - 1}\sigma_2 L_0^2 - \frac{2}{n - 2}\sigma_3 L_0 + \frac{1}{n - 3}\sigma_4\,g - \frac{n - 4}{2(n - 1)^2}\,\sigma_2^2\,g;$$
  - $r = 5$ : $S_\beta^{(n, 5)}(L_0) = L_0^5 + \frac{4}{n-1}\sigma_2 L_0^3 - \frac{3}{n-2}\sigma_3 L_0^2 + \big(\frac{2}{n-3}\sigma_4 - \frac{n-5}{(n-1)^2}\sigma_2^2\big)L_0 + \big(-\frac{1}{n-4}\sigma_5 + \frac{n-5}{(n-1)(n-2)}\sigma_2\sigma_3\big)g$ .
3. **(Exact obstruction of linear-in-** **$\sigma$** **ansätze for** **$r \ge 4$** **.)** Because the $\sigma_2^2$ coefficient $-\frac{(r - 3)(n - r)}{2(n - 1)^2}$ is strictly nonzero for every $4 \le r \le n - 1$ , **no** purely linear-in- $\sigma_m$ Codazzi companion $\sum c_j \sigma_j L^{r-j}$ exists at degree $r \ge 4$ in any dimension $n \ge 5$ (verified with negative control C2).  
*Proof (4 lines).* Applying $e_k$ to $\mathcal P(z)^{\frac{r+1}{n+1}} = W_r(z) + O(z^{-1})$ yields $e_k(\mathcal P^{\frac{r+1}{n+1}}) = -\beta_k \partial_z(\mathcal P^{\frac{r+1}{n+1}})/(z - \lambda_k) = -\beta_k W_r'(z)/(z - \lambda_k) + O(z^{-3})$ . Taking $[\,\cdot\,]_+$ gives $e_k(W_r(z)) = -\beta_k\frac{W_r'(z) - W_r'(\lambda_k)}{z - \lambda_k}$ . Differentiating in $z$ and evaluating at $z = \lambda_i$ ( $i \ne k$ ) gives $e_k(S_\beta^{(n, r)}(\lambda_i)) = \beta_k\frac{S_\beta^{(n, r)}(\lambda_i) - S_\beta^{(n, r)}(\lambda_k)}{(\lambda_i - \lambda_k)^2} = (\mu_i - \mu_k)\Gamma_{kii}$ , i.e. $\operatorname{Cod}_g S_\beta^{(n, r)}(L) \equiv 0$ . $\square$

  

---

  

#### 3. explore_abel_plana_and_plough (Resolves NOTE_counting_and_the_turn Q3 & NOTE_the_plough Scripts 1–3)

  

##### 3.1 Exact Abel–Plana vs. Euler–Maclaurin Identity for $31/(240 a)$

  
On the round leaf $S^3(a)$ , the Abel–Plana Planck integral at the ladder temperature $T = \frac{1}{2\pi a}$ agrees **term by term** with every Euler–Maclaurin Bernoulli moment ( $k \ge 1$ ): $$\int_0^\infty \frac{t^{2k - 1}}{e^{2\pi t} - 1}\,dt \;=\; \frac{(-1)^{k - 1} B_{2k}}{4k} \qquad \Big(k = 1, 2, 3, 4, 5 \;\longrightarrow\; \frac{1}{24},\; \frac{1}{240},\; \frac{1}{504},\; \frac{1}{480},\; \frac{1}{264}\Big).$$ In KS's walled zero-point sum (Remark 34j.9, Remark 34j.11), the total $1/a$ term $31/(240 a)$ splits cleanly into two exact pieces: $$\underbrace{\frac{1}{a}\int_0^\infty \frac{t^3}{e^{2\pi t} - 1}\,dt}_{\text{Abel–Plana Planck term } = \frac{1}{240 a}} \;+\; \underbrace{\frac{1}{8a}}_{\substack{\text{continuum curvature shift}\\ X^4/(8a),\ X^2 = (\Lambda a)^2 + 1}} \;=\; \frac{31}{240 a}.$$

  

##### 3.2 De Bruijn–Newman Plough & Exact Selection of $t = 0$ by KS's Stage Heat Trace

  
1. **Exact KS heat-trace-to-** **$\Phi(u)$** **identity (fixing** **$t = 0$** **):** Writing KS's stage heat-trace tail (§54.4) as $\psi(x) := \sum_{n \ge 1} e^{-\pi n^2 x}$ at $x := (a/\ell)^2 = e^{2\sigma} = e^{4u}$ (so the de Bruijn–Newman variable is $u = \frac{1}{2}\sigma = \frac{1}{2}\ln(a/\ell)$ ): $$\Phi(u) \;=\; 2\,x^{3/4}\,\frac{d}{dx}\!\Big(x^{3/2}\,\psi'(x)\Big)\Big|_{x = e^{4u}}.$$ Because KS's measure is a Gaussian in the **linear** scale $n/(\Lambda a)$ rather than in log-radius $\sigma = \ln(a/\ell)$ , it has **zero quadratic** **$u^2$** **exponent** , landing at **exactly** **$t = 0$** (the Rodgers–Tao apex $\Lambda = 0$ , $H_0(z) = \frac{1}{8}\Xi(z/2)$ ).
2. **Sign of log-radius Gaussian smearing (negative control):** Multiplying the advance kernel by a decaying Gaussian window $e^{-\sigma^2/(2 w^2)} = e^{-2 u^2/w^2}$ corresponds to **negative** de Bruijn–Newman time $t = -2/w^2 < 0$ (forward Gaussian convolution in frequency $z$ , which pushes real zeros off the real axis — e.g. $e^{-t\partial_z^2}(z^2 - 1) = z^2 + (4/w^2 - 1)$ becomes complex for $w < 2$ , and breaks RH for every $w < \infty$ by Rodgers–Tao).
3. **Plough numerical checks:** Verified $H_0(z) = \Xi(z/2)/8$ to $< 10^{-57}$ , tracked $z_1(t)$ monotonically across $t \in [-0.1, 0.5]$ (28.327 -> 28.269 -> 28.212 -> 27.980), and verified de Bruijn's parabolic bound $\lvert\operatorname{Im} z\rvert^2 \le \Delta^2 - 2t$ on the exact quartet flow $P_t(z) = e^{-t\partial_z^2} P_0(z)$ .

  

---

  

#### 4. explore_wick_quarter_turn_W1 (Completes NOTES.md §§2.1, 3.2, 12.5 + Extension 4)

  
1. **Exact** **$\pi$** **-free ratio between Ashtekar–Thiemann's Wick generator and KS's entropy** **$S$** **(** **NOTES.md** **§2.1(a)):** With the standard canonical GR symplectic form $\Omega = \frac{1}{8\pi G}\int \delta K_a^i \wedge \delta E^a_i\,d^3x$ ( $\{K_a^i(x), E^b_j(y)\} = 8\pi G\,\delta_a^b\delta^i_j\delta^3(x, y)$ ), the canonical generator of the generalized Wick quarter turn $(E^a_i, K_a^i) \mapsto (i E^a_i, -i K_a^i)$ is $$T_{\rm Wick} \;=\; \frac{i\pi}{2}\cdot\frac{1}{8\pi G}\int_{\Sigma^3} K_a^i E^a_i\,d^3x \;=\; \frac{i}{16 G}\,W_1 \;=\; \frac{i}{4}\,S \;=\; \frac{3i}{16 G}\,A_{\rm Cl},$$ where $S = \frac{W_1}{4G} = \frac{3 A_{\rm Cl}}{4G}$ is KS's §34f entropy rung! **$\pi$** **cancels identically** , and a full $2\pi$ turn (four quarter turns) has generator **$4\,T_{\rm Wick} = i\,S$** (equivalently $T_{\rm Wick} = -\frac{i\pi}{2} I_{\rm GHY}$ ).
2. **Rigid vs. curved stack &** **§46** **identification (** **NOTES.md** **§§3.2, 12.5):** On a general conformal stack $a(s)^2(ds^2 + d\Omega^2)$ , the stack extrinsic curvature satisfies $\int \operatorname{tr} K_{\rm stack}\,dV = \frac{d\ln a}{ds}\,W_1$ , so $T_{\rm Wick} = \frac{i}{4}S$ holds **strictly on the rigid similarity stack** **$a(s) = e^s$** (matching §46's $\tau = it$ quarter turn via $K \to -iK$ per normal derivative; Extension 4's Euclidean-to-Lorentzian Gauss sign flip $R_\Gamma + \beta^2 b \wedge b = 0$ at $\beta = 1 \to i$ is the exact same $(-i)^2 = -1$ flip).
3. **Extension 4** **Chern–Simons transgression on unit** **$S^3$** **:** For $A^\pm(\beta) = \Gamma \pm \beta b = (1 \pm \beta)\theta^i T_i$ , $$\mathrm{CS}\big(A^+(\beta)\big) - \mathrm{CS}\big(A^-(\beta)\big) \;=\; \frac{\beta(3 - \beta^2)}{2} \;=\; \begin{cases} 1 = \deg\nu = \frac{W_3}{2\pi^2} & (\beta = 1,\ \text{flat in } E^4), \\ 2i & (\beta = i,\ F_{A^\pm(i)} = -2\,b\wedge b \ne 0), \end{cases}$$ confirming cleanly why KS's Euclidean $A^\pm(1)$ are flat on $S^3$ while Ashtekar's Lorentzian $A^\pm(i)$ are curved on $S^3$ (and become flat on the Wick-rotated hyperbolic slice $H^3$ ).
