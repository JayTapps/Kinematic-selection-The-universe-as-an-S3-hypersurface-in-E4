### Exact 6-Gear X-Ray: OpenAI paper (4).pdf ( *The abc Conjecture* ) vs. the KS 4D Stack

  
*Compiled 13 December 2026 from direct reading of* *paper (4).pdf* *(pp. 1–18, 49–53) and gated by* *explore_abc_paper4_vs_ks_verify.py* *(5/5 PASS under* *python3 -I* *).*

  

---

  

#### 1. Gear-by-Gear Audit: What KS Already Has vs. Exactly What Is Missing

  
OpenAI's direct proof of $abc$ (paper (4).pdf, Dec 11, 2026) runs through **six explicit mathematical gears** . Two of them (plus the base number field $K = \mathbb Q(i)$ ) match KS's existing constructions **verbatim** ; the remaining four name the exact missing machinery with zero ambiguity:

  

| Gear in paper (4).pdf | Exact Mathematics in paper (4).pdf | Status in KS 4D Stack | Exact Match or Exact Gap |
| --- | --- | --- | --- |
| **Gear 1 — Radical-excess saving (§1.6, §4.2, eq. 4.3)** | For primitive $A + B = C$ ( $H = \ln C$ , $R = \ln\operatorname{rad}(ABC)$ , $\eta = 1 - R/H$ ), factor $A_\ell = \prod_{e=1}^E G_{\ell,e}^e$ with $R \le \sum\ln G_{\ell,e} \le R + 3H/E$ ; target per-unit- $T$ saving is $\frac{H + \ln A}{2} - \frac{\ln A + \ln B + \ln C - R}{2} = \frac{R - H}{2} + O(1) = -\frac{\eta H}{2}$ ( $\ln A$ cancels identically). | **Exact dictionary** | $H = \ln C$ is advance position $u_C$ ; $R = \sum_{p\mid ABC}\ln p$ is the sum of prime ignition steps on the 4D stack. |
| **Gear 2A — Length-** **$s$** **$p$** **-typical Witt ring** **$W_s$** **(§2.1, §2.3)** | Ghost recursion $p^j F_j = C_j - \sum_{i<j} p^i F_i^{p^{j-i}}$ ; length-2 addition $(z + \Delta)_1 = z_1 + \Delta_1 - \sum_{a=1}^{p-1}\frac{\binom{p}{a}}{p} z_0^{p-a}\Delta_0^a$ . | **EXACT MATCH (base layer)** | On $S^3 = SU(2)$ 's torus ring $T = \mathbb Z[z, z^{-1}]$ , $W_p : z \mapsto z^p$ is a commuting arithmetic Frobenius lift for all $p$ ; $\delta_p(f) = (W_p f - f^p)/p$ is verbatim slot-1 Witt addition, and iterating $\delta_p$ canonically builds the full Borger $W_s(T)$ tower. |
| **Gear 2B — Two-weight energy simplex & multi-directional auxiliary polynomial (§3, Lem. 3.2, Prop. 3.1)** | Assign slot $j$ both **degree** $p^j$ and **energy** $j p^j$ on $W_s(\mathbb F_p)$ ( $s \ge 2\lceil 10^6/\epsilon\rceil$ ). On the energy simplex ( $m = s - 1$ , $h_m = \sum_{j=1}^m 1/j$ ), 4th-moment concentration $\|Z_X - \nu\|_4 \le 4/h_m$ forces a 50/50 split of positive-slot degree across $(X_1, X_2)$ , $(X_2, X_1)$ , $(X_1+X_2, X_2)$ simultaneously, extracting $\frac{e-1}{2}$ copies of $G_0$ from $X = G^e$ . | **MISSING GEAR A** | Depth-1 $\delta_p$ ( $s = 2$ ) has $h_1 = 1$ ( $\|Z_X - \nu\|_4 = 0.4392$ , no concentration). You need the iterated $W_s$ tower at large $s$ ( $h_{s-1} \sim \ln s \to \infty$ , e.g. $0.1294$ at $s = 1000$ ) plus the energy-weighted polynomial vanishing lemma. |
| **Gear 3 — Digit-base encoding & disjoint-row integral probes (§4.2, Thm 2.1)** | Encode $G_{\ell,e}$ in base $b = \lceil e^{H/k}\rceil$ into $z_i \in \mathbb Z^f$ ( $\|z_i\|_\infty \le e^{2H/k}$ ), separate $(z_0 + \xi_0)^P - (z_0 + u) = \xi_0^P - u$ into integral probe matrices $S_{i,1}, S_{i,2}, S_{i,3} \in \mathrm{Mat}_{r\times d}(\mathcal O_K)$ over **$K = \mathbb Q(i)$** across $N$ widely spaced triples $H_{i+1} \ge \Lambda H_i$ . | **MISSING GEAR B** *(field* *$K = \mathbb Q(i)$* *matches* *$T_{\rm Cl}/S^3/Q_8$* *)* | KS has $K = \mathbb Q(i)$ natively on $T_{\rm Cl}$ and $S^3/Q_8$ , and has $u_i = \ln C_i$ , but does not build the digit-encoded probe matrices $S_{i,\ell}$ or multi-triple spacing $H_{i+1} \ge \Lambda H_i$ . |
| **Gear 4 — Koszul polarization + Carnot packet transport + Hermite interpolation (§§5–8)** | Polarize Witt identities into $n$ signed-sum channels via a Koszul complex (§5), embed values into the center of an upper-unitriangular group over $W_s$ with masks $m_\pm$ (§6), and use fixed characteristic- $0$ rational Hermite interpolation matrices $R_{i,j}$ (§§7–8) so prime-dependent certificates $G$ act with bounded error rank independent of $N$ . | **MISSING GEAR C** | Pure characteristic- $0$ algebraic-combinatorial transport converting a prime-dependent $\mathbb F_p$ -certificate $G$ into fixed $\mathbb Q$ -matrices independent of $p$ . |
| **Gear 5 — 4-point planar trapezoid & half-perimeter gain (§11.1, Fig. 3, eqs. 11.1–11.2)** | Four points $A = (-1,0)$ , $L = (0,t)$ , $M = (\ell, t)$ , $T = (\ell + G, 0)$ in $\mathbb R^2$ . Base wire $s_A = \|AT\| = 1 + \ell + G$ ; 4-point shared-label cost is half-perimeter $w = \frac{1}{2}(s_A + \|TL\|)$ . | **MISSING GEAR D (geometric bridge exists)** | KS has $W_2/(4\pi)$ trapezoid identity in $E^4$ , corresponding to the 4-point shared-label gain. |
| **Gear 6 — Adelic Comparison Theorem for Tensors (§§9–12, from** **paper (2)** **&** **paper (3)** **)** | Global functional $H$ couples the product formula $\sum_v n_v \ln F_v(E_v) \le -\sigma_0 h$ across all places $v$ of $K = \mathbb Q(i)$ (killing $E_v$ in $X_m = E_v + Y_v$ ) to the residue-field tensor functional $H_p$ at large primes $p$ , where the trapezoid gain $e\ln m > 0$ contradicts $H(X_m) \le m H(U) + O(1)$ . | **MISSING GEAR D** | The global multi-place tensor product formula coupling finite-prime norms $F_v$ to characteristic- $p$ residue rank $H_p$ (paper (2) + paper (3)). |

  

---

  

#### 2. Concrete Verified Numbers (explore_abc_paper4_vs_ks_verify.py, 5/5 PASS)

  
1. **Four high-quality triples (Gear 1, P1):**
  - $3 + 5^3 = 2^7$ : $q = 1.4266$ , $\eta = 0.2990$ , saving $= -0.7136$ .
  - $1 + 2\cdot 3^7 = 5^4\cdot 7$ : $q = 1.5679$ , $\eta = 0.3622$ , saving $= -1.5182$ .
  - **Reyssat** ( $2 + 3^{10}\cdot 109 = 23^5$ ): $q = 1.6299$ , $\eta = 0.3865$ , saving $= -3.0294$ , $\sum\ln G_{\ell,e} = 10.7172 \in [9.6186, 19.0251]$ ( $E = 5$ ).
  - **de Weger** ( $11^2 + 3^2\cdot 5^6\cdot 7^3 = 2^{21}\cdot 23$ ): $q = 1.6260$ , $\eta = 0.3850$ , saving $= -3.4055$ .
2. **Length-4 Witt vectors on Reyssat's triple & KS leaf** **$\delta_p$** **(Gear 2A, P2):**
  - $p = 3$ ( $3^{10} \mid B$ ): $W_4(A) = (2,1,0,0)$ , $W_4(B) = (0,0,0,0)$ , $W_4(C) = (2,1,0,0)$ .
  - $p = 23$ ( $23^5 \mid C$ ): $W_4(A) = (2,12,10,11)$ , $W_4(B) = (21,11,13,12)$ , $W_4(C) = (0,0,0,0)$ .
  - Split $p = 5$ in $\mathbb Q(i)$ : $W_4(A) = (2,4,3,0)$ , $W_4(B) = (1,3,0,3)$ , $W_4(C) = (3,0,1,2)$ (slot-1 KS $\delta_5$ carry $= 2$ ).
  - Split $p = 13$ in $\mathbb Q(i)$ : $W_4(A) = (2,7,12,7)$ , $W_4(B) = (2,5,0,1)$ , $W_4(C) = (4,0,1,8)$ (slot-1 KS $\delta_{13}$ carry $= 12$ ).
  - In KS's leaf ring $T = \mathbb Z[z, z^{-1}]$ , single modes $z^A, z^B, z^C$ are Teichmüller ( $\delta_p = 0$ ), so $z^A z^B = z^C$ has zero carry, whereas $z^A + z^B$ fires strictly sub-wall carries $\delta_p(z^A + z^B) = -\sum_{k=1}^{p-1}\frac{\binom{p}{k}}{p} z^{(p-k)A + kB}$ with every exponent strictly inside $(pA, pB)$ .
3. **Energy-simplex concentration (Gear 2B, P3):** $\|Z_X - \nu\|_4$ shrinks from 0.4392 ( $s = 2$ , $h_1 = 1$ , no concentration) $\to$ 0.3067 ( $s = 5$ ) $\to$ 0.2356 ( $s = 20$ ) $\to$ 0.1800 ( $s = 100$ ) $\to$ 0.1294 ( $s = 1000$ ).
4. **$E^4$** **Kubota trapezoid identity (Gear 5, P4):** At paper (4) §11.1 parameters ( $\ell = 0.01$ , $C_{\rm mask} = 10$ , $G = 20$ , $t_h \approx 2.463\times 10^{-10}$ ): $$\left|\frac{W_2(\partial\operatorname{conv}\{A,L,M,T\})}{4\pi} - w\right| \;=\; 3.263\times 10^{-55}, \qquad e \;=\; 1.59249\times 10^{-20}, \qquad \frac{\text{detour}}{e} \;=\; 0.01886 \;\le\; 0.1.$$ Flattening $t \to 0$ collapses $e = 0$ identically (control C1).
