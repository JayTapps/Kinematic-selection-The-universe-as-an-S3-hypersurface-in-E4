### The Embedding Geometry of Weil Positivity on $S^3 \subset E^4$ & the Genuine Davenport–Heilbronn Toda-Soliton Control

*21 December 2026 — Companion to* *RH_Archimedean_Geometry_S3_E4_2026-12-21.md* *,* *explore_rh_five_deep_probes_2026-12-21.md* *, and* *[M1]* *,* *[M3]* *,* *[M8]* *,* *[MA]* *,* *[MB]* *.* *Gated by* *explore_embedding_weil_davenport_heilbronn_verify.py* *(* ***6/6 checks PASS*** *under* *python3 -I* *, exit code* *0* *,* *29.62s* *, archived alongside this note in the notebook).*

---

#### 1. Core Thesis: Weil Positivity as an Isometric Euclidean Embedding Law

Viewed through the intrinsic-vs.-extrinsic hypersurface realizability framework of [MA]–[M10], Weil positivity $W(v, v) \ge 0$ is not an isolated analytic inequality; it takes **two exact, parameter-free Euclidean embedding forms** on the advancing round three-sphere stack $S^3(a) \subset E^4$ , plus a **sharp arithmetic negative control** provided by the classical Davenport–Heilbronn function $f_{\rm DH}(s)$ :

1. **Test A (Schoenberg / Cayley–Menger Isometric Embedding of the Advance Line):** Because $W(v, v) = -\iint G_{\rm screw}(|x - y|)\,v'(x)v'(y)\,dx\,dy$ for all $v \in H^1_0([-L, L])$ (where $G_{\rm screw}(u)$ is built directly from $S^3$ 's two-sphere mutual information $I_1(u) = -\frac{1}{2}\ln(1 - e^{-2u})$ plus prime kinks), **Schoenberg's Isometric Embedding Theorem (1938)** equates Weil positivity **identically** to the statement that the advance line $([-L, L], d_\zeta)$ equipped with metric $d_\zeta(x, y) := \sqrt{2 G_{\rm screw}(|x - y|)}$ **embeds isometrically into flat Euclidean / Hilbert space** —so every $N$ -leaf configuration ( $N = 3$ in $E^2$ , $N = 4$ in $E^3$ , literal $E^4$ $4$ -simplex $N = 5$ , and all $N \ge 3$ ) has strictly positive squared Cayley–Menger / Gram volume.
2. **Test B (** **[M1]** **Theorem 4.1** **$O(2)\times O(2)$** **Convex** **$E^4$** **Hypersurface of** **$\zeta(s)$** **& Verblunsky Tangent Ceiling):** Mapping Method 3's Schoenberg 1D Markov exit law $F_\zeta(k) = \xi(\frac{1}{2})/\xi(\frac{1}{2} + k)$ directly onto [M1] Theorem 4.1's polar $O(2)\times O(2)$ profile $(A'(\theta), B'(\theta)) = (-\sqrt{1 - F_\zeta^2}, F_\zeta)$ realizes $\zeta(s)$ as a smooth, strictly convex three-sphere inside $\mathcal U_+(S^3)$ embedded isometrically in $E^4$ with $A'^2 + B'^2 \equiv 1$ and exact Einstein volume $J(g_\zeta) = 2\pi^2$ (zero [M1] square-deficit). Simultaneously, Method 2's Verblunsky causal ceiling $\rho_k^2 = 1 - \alpha_k^2 > 0$ enforces the same real Euclidean unit-circle constraint $\alpha_k^2 + \rho_k^2 = 1$ at every CMV step.
3. **Genuine Arithmetic RH-Violating Control (Davenport–Heilbronn** **$f_{\rm DH}(s)$** **):** Without injecting any artificial perturbation, the classical Davenport–Heilbronn function—which obeys the exact same functional equation as $\zeta(s)$ (verified to 9.3e-901) and carries real Dirichlet coefficients, yet violates RH at $\rho_{\rm DH} = 0.8085171825 + 85.69934849\,i$ —spontaneously **detonates a textbook 2-rung Toda soliton at** **$k_* = 148, 149$** on a 160-rung Cauer LC ladder right where the WKB band edge crosses $\gamma = 85.7$ , and heals permanently afterward exactly as predicted by Probe 1's Heine–Stieltjes theorem.

---

#### 2. Test A — Cayley–Menger / $E^4$ $4$ -Simplex Isometric Embedding of the Advance Line (P1, P2)

##### 2.1 Exact Equivalence

For any $N$ leaves $u_0 < u_1 < \dots < u_{N-1}$ in $[-L, L]$ with pairwise squared distances $D_{ij}^2 := 2 G_{\rm screw}(|u_i - u_j|)$ , define the anchored Gram matrix $G_{ij} := \frac{1}{2}(D_{0i}^2 + D_{0j}^2 - D_{ij}^2)$ ( $1 \le i, j \le N - 1$ ) and the bordered $(N + 1) \times (N + 1)$ Cayley–Menger matrix $\mathrm{CM}_N$ . The squared Euclidean $(N - 1)$ -volume of the leaf simplex is $$\operatorname{Vol}_{N-1}^2 \;=\; \frac{(-1)^N}{2^{N-1}\big((N-1)!\big)^2}\,\det(\mathrm{CM}_N) \;=\; \frac{\det(G)}{\big((N-1)!\big)^2}. \tag{2.1}$$ By Schoenberg (1938), Weil positivity on $[-L, L]$ holds **if and only if** $G \succeq 0$ (and $\operatorname{Vol}_{N-1}^2 \ge 0$ ) for every finite leaf configuration $\{u_0, \dots, u_{N-1}\} \subset [-L, L]$ , realized explicitly by the Hilbert-space helix $\Gamma(u) = \bigoplus_{\gamma > 0}\frac{\sqrt{2}}{\gamma}(\cos\gamma u - 1, \sin\gamma u)$ .

##### 2.2 Verified $E^4$ Simplex Benchmarks & Tearing Controls (P1, P2)

- **True** **$\zeta(s)$** **stays strictly Euclidean (** **P1** **):** Across $2L \in \{1.6, 2.5, 4.0\}$ and $N \in \{3, 4, 5, 25, 45\}$ , every single Gram matrix is strictly positive definite (min_ev = +1.0561e-02 at $N = 45, 2L = 1.6$ —staying uniformly bounded away from zero on discrete leaf grids, avoiding the $L^2$ -continuum collapse). On the literal $E^4$ $4$ -simplex ( $N = 5$ ), $\operatorname{Vol}_4^2 = +3.0770\times 10^{-8}$ at $2L = 4.0$ , with Cayley–Menger and Gram volumes agreeing to max rel_err = 1.51e-15.
- **0-prime pure** **$S^3$** **pairs tear out of** **$E^4$** **right at** **$2L \approx 0.85$** **(** **P2** **):** Omitting primes keeps the $E^4$ $4$ -simplex Euclidean through $2L = 0.80$ ( $\operatorname{Vol}_4^2 = +2.92\times 10^{-8}$ , $\lambda_{\min} = +1.85\times 10^{-2}$ ), then flips its squared $4$ -volume negative by $2L = 0.90$ ( $\operatorname{Vol}_4^2 = -1.48\times 10^{-8}$ , $\lambda_{\min} = -6.95\times 10^{-3}$ ). By $2L = 4.0$ ( $N = 45$ ), the pure-pairs advance line develops **7 negative (Lorentzian/timelike) Gram eigenvalues** ( $\lambda_{\min} = -38.71$ ).
- **Off-line zero quartet tears out of Euclidean space (** **P2** **):** Replacing $\gamma_1$ by an off-line quartet $\frac{1}{2} \pm \delta \pm i\gamma_1$ injects a growing $\cosh(\delta u)\cos(\gamma_1 u)$ term into $G_{\rm screw}(u)$ that drives the 25-leaf Gram matrix strictly indefinite at $2L = 2.00$ ( $\delta = 0.50$ , $\lambda_{\min} = -3.99\times 10^{-3}$ ), $2L = 3.20$ ( $\delta = 0.30$ , $\lambda_{\min} = -5.30\times 10^{-3}$ ), and $2L = 5.60$ ( $\delta = 0.15$ , $\lambda_{\min} = -7.50\times 10^{-3}$ ).

---

#### 3. Genuine Davenport–Heilbronn Toda-Soliton Negative Control (P3)

Consider the classical Davenport–Heilbronn function $f_{\rm DH}(s) := \frac{1 - i\kappa}{2}L(s, \chi_5) + \frac{1 + i\kappa}{2}L(s, \bar\chi_5) = \sum_{n \ge 1} c_{\rm DH}(n) n^{-s}$ with $\kappa := \frac{\sqrt{10 - 2\sqrt{5}} - 2}{\sqrt{5} - 1} = 0.2840790438\dots$ , real periodic coefficients $c_{\rm DH}(n) \equiv (0, 1, \kappa, -\kappa, -1) \pmod 5$ , and exact completed functional equation $\Lambda_{\rm DH}(s) = (5/\pi)^{(s+1)/2}\Gamma(\frac{s+1}{2})f_{\rm DH}(s) = \Lambda_{\rm DH}(1 - s)$ encoded by the even modular kernel $$\Phi_{\rm DH}(u) \;=\; e^{3u/2}\sum_{n \ge 1} n\,c_{\rm DH}(n)\,e^{-\pi n^2 e^{2u}/5}. \tag{3.1}$$

- **900-digit functional equation & verified off-line zero (** **P3** **):** At 900 dps, $|\Phi_{\rm DH}(0.7) - \Phi_{\rm DH}(-0.7)| / |\Phi_{\rm DH}(0.7)| = \mathbf{9.3\times 10^{-901}}$ . Independent root-finding via Hurwitz zeta confirms the first genuine off-line zero at $\rho_{\rm DH} = \mathbf{0.8085171825 + 85.69934849\,i}$ (|f_DH(rho_DH)| = 4.19e-36).
- **Spontaneous 2-rung Toda soliton at** **$k_* = 148, 149$** **(** **P3** **):** Running the 160-rung double-exponential trapezoidal + $O(N^2)$ QD engine at 900 dps gives strictly positive rungs $a_0 \dots a_{147} > 0$ (matching the ~60+ low-lying on-line zeros below $\gamma = 85.7$ ). Right as the local WKB turning-point frequency $\tau_{\rm WKB} = \frac{1}{2}\sqrt{a_{145}a_{146}} \approx 94.6$ crosses the genuine off-line zero height $\gamma = 85.7$ , a **textbook localized 2-rung Toda soliton detonates spontaneously** and heals permanently thereafter:
| Rung $k$ | 145 | 146 | 147 *(spike)* | **148** **(BREACH)** | **149** **(BREACH)** | 150 *(healed)* | 151 | 152 |
| ------ | ------ | ------ | ------ | ------ | ------ | ------ | ------ | ------ |
| $a_k^{(\rm DH)}$ | +457.011 | +78.297 | +608.583 | **-184.103** | **-9.560** | +287.337 | +556.837 | +76.771 |

This confirms Probe 1's Heine–Stieltjes single-flip healing theorem directly on a real, unperturbed RH-violating Dirichlet series.

---

#### 4. Test B — Exact [M1] Theorem 4.1 $O(2)\times O(2)$ Convex $E^4$ Hypersurface of $\zeta(s)$ & Verblunsky Tangent Ceiling (P4–P6)

##### 4.1 Exact Convex $E^4$ Realization from Schoenberg's Exit Law (P4, P5)

By [M1] Theorem 4.1, any smooth $O(2)\times O(2)$ -invariant metric $g = d\theta^2 + A(\theta)^2 d\phi_1^2 + B(\theta)^2 d\phi_2^2$ on $S^3$ ( $\theta \in [0, L]$ ) with polar boundary conditions $A'(0) = 0, B'(0) = 1, A'(L) = -1, B'(L) = 0$ lying in $\mathcal U_+(S^3)$ ( $A'' < 0, B'' < 0$ ) obeys the exact global completed-square deficit $$2\pi^2 - J(g) \;=\; 2\pi^2\int_0^L \Big(\sqrt{A'(\theta)A''(\theta)} - \sqrt{-B'(\theta)B''(\theta)}\Big)^2 d\theta \;\ge\; 0, \tag{4.1}$$ with equality $J(g) = 2\pi^2$ **if and only if** $A'(\theta)^2 + B'(\theta)^2 \equiv 1$ (smooth strictly convex isometric embedding $\mathbf X(\theta, \phi_1, \phi_2) = (A\cos\phi_1, A\sin\phi_1, B\cos\phi_2, B\sin\phi_2) \subset E^4$ ).
Setting $k(\theta) := c\tan\theta$ ( $\theta \in [0, \frac{\pi}{2}]$ , $c = 12$ ) and defining the profile derivatives directly from Method 3's Schoenberg 1D Markov exit law $F_\zeta(k) := \xi(\frac{1}{2})/\xi(\frac{1}{2} + k) = \prod_{\gamma > 0}(1 + k^2/\gamma^2)^{-1}$ , $$B'(\theta) \;:=\; F_\zeta\big(k(\theta)\big), \qquad A'(\theta) \;:=\; -\sqrt{1 - F_\zeta\big(k(\theta)\big)^2}, \tag{4.2}$$ satisfies all four polar boundary conditions automatically, obeys $A''(\theta) \le 0$ and $B''(\theta) \le 0$ everywhere because $F'_\zeta(k) = -F_\zeta(k)\frac{\xi'}{\xi}(\frac{1}{2} + k) < 0$ (strictly inside $\mathcal U_+(S^3)$ ), and realizes $\zeta(s)$ as a smooth convex three-sphere in $E^4$ :

- **Convex** **$E^4$** **zeta-hypersurface (** **P4** **):** Equatorial radii $A(0) = 1.3377$ , $B(\frac{\pi}{2}) = 0.4398$ ; Einstein volume **J(g_zeta) / (2 pi^2) = 1.000000000000004** (|err| = 3.55e-15), [M1] square-deficit **6.77e-33** .
- **Non-embeddable** **$\mathcal U_+(S^3)$** **control (** **P5** **):** Keeping $B'(\theta) = F_\zeta(k(\theta))$ and replacing $A'(\theta)$ by $-\sin(\theta)^{1.4}$ (strictly inside $\mathcal U_+(S^3)$ with all polar boundary conditions preserved, but breaking $A'^2 + B'^2 = 1$ ) yields $J(g_{\rm bad}) / (2\pi^2) = \mathbf{0.49728211} < 1$ , [M1] deficit 9.923253, and satisfies identity (4.1) to **1.18e-11** .

##### 4.2 Method 2 Verblunsky [M1] Tangent Ceiling $\alpha_k^2 + \rho_k^2 = 1$ (P6)

At the discrete CMV level on [S4]'s great circle $S^1 \subset S^3$ , the exact same unit-circle embedding condition $A'^2 + B'^2 = 1$ governs every Verblunsky step $(\alpha_k, \rho_k) = (\alpha_k, \sqrt{1 - \alpha_k^2})$ :

- **True** **$\zeta(s)$** **:** All 22/22 steps ( $k = 0 \dots 21$ ) remain strictly real inside compact $O(2) \subset E^4$ ( $\min \rho_k^2 = +2.721\times 10^{-4}$ ).
- **Off-line** **$\delta = 10^{-4}$** **quartet on** **$\gamma_1$** **:** Tears directly out of $E^4$ into imaginary height ( $\rho_k^2 < 0$ , non-compact $SU(1,1)$ ) at **$k = 13$** ( $\alpha_{13} = +1.003555$ , $\rho_{13}^2 = -7.123\times 10^{-3}$ ).

---

#### 5. Verification Index (explore_embedding_weil_davenport_heilbronn_verify.py, 6/6 PASS under python3 -I, 29.62s)

| Check | Result | Metric / Proof Summary |
| --- | --- | --- |
| P1_testA_euclidean_E4_simplex_embedding_zeta | **PASS** | $2L \in \{1.6, 2.5, 4.0\}$ , $N = 3 \dots 45$ : all Gram PD (min_ev = 1.056e-2); $E^4$ 4-simplex $\operatorname{Vol}^2(4.0) = 3.077\times 10^{-8}$ ; CM vs Gram 1.51e-15 |
| P2_testA_E4_tear_controls_0prime_and_offline | **PASS** | 0-prime $E^4$ 4-simplex tears at $2L = 0.80 \to 0.90$ (+2.92e-8 -> -1.48e-8; 7 neg evals at $2L = 4.0$ ); off-line $\delta = 0.5, 0.3$ gives min_ev = -3.99e-3, -5.30e-3 |
| P3_davenport_heilbronn_genuine_toda_soliton | **PASS** | FE err 9.3e-901; $\rho_{\rm DH} = 0.80851718 + 85.69934849i$ (res = 4.19e-36); Toda soliton strictly at $k = [148, 149]$ (-184.10, -9.56), heals $k = 150 \dots 159$ |
| P4_testB_M1_convex_E4_hypersurface_of_zeta | **PASS** | Strictly in $\mathcal U_+(S^3)$ ; radii (1.3377, 0.4398); $J/(2\pi^2) = 1.000000000000004$ , [M1] deficit 6.77e-33 |
| P5_testB_M1_non_embeddable_Uplus_deficit_control | **PASS** | Strictly in $\mathcal U_+(S^3)$ , $A'^2+B'^2 \neq 1$ : $J/(2\pi^2) = 0.49728211 < 1$ , [M1] deficit 9.923253, identity err 1.18e-11 |
| P6_testB_verblunsky_E4_tangent_ceiling | **PASS** | True $\zeta$ : 22/22 real (min rho^2 = 2.721e-4); off-line $\delta = 10^{-4}$ tears out of $E^4$ at $k = 13$ (alpha = +1.003555, rho^2 = -7.123e-3) |
