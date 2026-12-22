### Side Note #15 ([M7] OP1 & Higher-Dimensional $k$ -Convex Thresholds) — Lawson Negative- $W_2$ , Multi-Cone Obstruction in $\mathbb R^4$ , & Exact Star-Shaped $\Gamma_1 / \Gamma_2$ Refutations in $\mathbb R^5$ – $\mathbb R^8$

  
*Side label:* *[M]* *(pure differential and integral geometry of closed embedded hypersurfaces in* *$E^N$* *; zero physical time or advance variable).*  
*Gated by* *explore_sn15_tropical_kconvex_thresholds_verify.py* *(7/7 PASS under* *python3 -I* *, exit* *0* *; exact closed-form logit parameterization verifying Gauss–Bonnet degree to* *< 6e-14* *).*

  

---

  

#### 1. Exact General Cone+Cap Formula in $\mathbb R^4$ & Two Sharp $\mathbb R^4$ Theorems (P1, P2, P3)

  
For any smooth domain $K \subset S^3$ with boundary $M = \partial K$ and outward mean curvature $H_M$ in $S^3$ , the capped cone $\Omega_K = \{r\omega : 0 \le r \le 1,\ \omega \in K\} \subset \mathbb R^4$ satisfies $V(\Omega_K) = \frac{1}{4}\operatorname{Vol}_3(K)$ , $W_0(\partial\Omega_K) = \operatorname{Vol}_3(K) + \frac{1}{3}\operatorname{Area}(M)$ , and $$W_2(\partial\Omega_K) \;=\; 3\operatorname{Vol}_3(K) \;+\; \operatorname{Area}(M) \;+\; \int_M H_M\,dA_M \;+\; 2\pi\chi(M).$$ On the Clifford torus $T_{\alpha_0}$ ( $\chi = 0$ , $\tan\alpha_0 = c$ ), this reproduces [M7]'s exact asymptotes identically (W2_diff = 0) and the extremal $H = 0$ star-shaped barrier ODE reproduces [M7]'s $c_{\min}(2, 2, \Gamma_1) = 1.08874 > c_A = 1.02037$ (P1).

  
1. **Lawson genus-** **$g$** **strengthening of** **[M7]** **Theorem 4.3 (** **P2** **):** On Lawson's genus- $g$ minimal surfaces $\xi_{g, 1} \subset S^3$ ( $\operatorname{Vol}_3(K) = \pi^2$ , $H_M = 0 \to +\varepsilon > 0$ , $\chi = 2 - 2g$ , Kusner's strict upper bound $\operatorname{Area}(\xi_{g, 1}) < 8\pi$ ), $$W_2(\partial\Omega_{\xi_{g, 1}}) \;<\; 3\pi^2 + 12\pi - 4\pi g.$$ Already at $g = 2$ , $Q_A \le 0.51458 < 1$ , and for every **$g \ge 6$** , **$W_2(\partial\Omega_{\xi_{g,1}}) \le -8.0903 < 0$** **is strictly negative** while remaining strictly mean-convex ( $\Gamma_1$ , non-star-shaped).
2. **Sharp** **$\mathbb R^4$** **multi-cone obstruction diagnostic (** **P3** **):** Intersecting two rotated strictly star-shaped mean-convex Clifford cones $K_1 \cap K_2 \subset S^3$ (at $c = 1.09 > c_{\min}$ ) adds strictly positive curvature from the 2D cone-cone intersection ridge (edge_cone = +25.133 = +8\pi) and the 3-face corner curve (3face_vtx = +30.429) while shrinking $V(\Omega)$ , pushing $Q_A = 22.904 \gg 1$ . Breaking $SO(2)\times SO(2)$ by naive multi-cone intersection raises $Q_A$ in $\mathbb R^4$ , confirming why $N = 4$ is uniquely tight for Formulation A inside Regime IIa.

  

---

  

#### 2. Higher-Dimensional Star-Shaped $\Gamma_1$ & $\Gamma_2$ ( $R_g > 0$ ) Refutations of Formulation A ( $Q_A^{(N, k)} < 1$ ) in $\mathbb R^5$ – $\mathbb R^8$ (P4, P5, P6, C1)

  
In $\mathbb R^N = \mathbb R^p \times \mathbb R^q$ ( $N = p + q \ge 5$ ), the elementary quadratic hyperboloid $$F_1(x) \;=\; |x''|^2 - c^2|x'|^2 + 1 \;\ge\; 0$$ is **strictly star-shaped (** **$\langle X, \nu\rangle > 0$** **) for every** **$c > 0$** , with exact scaled principal curvatures $(-c^2,\; c^2 D\text{ [mult }p-1\text{]},\; -D\text{ [mult }q-1\text{]})$ ( $D = (c^2 + 1)|x''|^2 + c^2 \ge c^2$ ). Intersecting with $F_0(x) = \frac{1}{2}(R^2 - |x|^2) \ge 0$ and applying Paper 3's real-analytic Maslov $\Gamma_j$ tropical smoothing $e^{-p F_0} + e^{-p F_1} = 1$ refutes **both Formulation A (** **$Q_A^{(N, k)} < 1$** **) and Formulation B (** **$Q_B^{(N, k)} < 1$** **) inside Regime IIa** across every dimension $N \ge 5$ , including **strictly** **$2$** **-convex (** **$R_g = 2\sigma_2 > 0$** **everywhere!)** real-analytic counterexamples in $\mathbb R^6$ and $\mathbb R^7$ :

  

| Ambient & Cone | Class & Threshold | Slope $c$ | Exact Asymptotic $Q_A^{(N, k)}$ | Exact Asymptotic $Q_B^{(N, k)}$ | Finite $(R=30, p=80)$ Exact Logit Check |
| --- | --- | --- | --- | --- | --- |
| **$\mathbb R^5$** **,** **$(3, 2) \to W_3$** | Quad. hyp., star-shaped + **$\Gamma_1$** ( $c > 1$ ) | $\frac{21}{20}$ | **$0.87898 < 1$** | $0.63061 < 1$ | $Q_A = 0.9536$ , $Q_B = 0.6886$ , $\min\sigma_1 = +1.305$ , deg_err = 5.0e-14 |
| **$\mathbb R^6$** **,** **$(4, 2) \to W_4$** | Quad. hyp., star-shaped + **$\Gamma_1$** ( $c > \sqrt{\frac{2}{3}}$ ) | $1$ | **$4\big(\frac{43}{60}\big)^6 = 0.54195 < 1$** | $0.42012 < 1$ | $Q_A = 0.6274$ , $Q_B = 0.4884$ , $\min\sigma_1 = +2.258$ , deg_err = 5.8e-14 |
| **$\mathbb R^6$** **,** **$(4, 2) \to W_4$** | ODE hyp., star-shaped + **$\Gamma_2$** **(** **$R_g > 0$** **)** | $1.0416$ | **$0.6359 < 1$** | $0.4777 < 1$ | Exact ODE barrier $c_{\min} = 1.04155 < c_A = 1.17448$ |
| **$\mathbb R^7$** **,** **$(5, 2) \to W_5$** | Quad. hyp., star-shaped + **$\Gamma_2$** **(** **$R_g > 0$** **)** ( $c > 1.0926$ ) | $\frac{11}{10}$ | **$0.55781 < 1$** | $0.41991 < 1$ | $Q_A = 0.6547$ , $Q_B = 0.4985$ , **$\min\sigma_2 = +4.151 > 0$** , deg_err = 4.6e-14 |
| **$\mathbb R^8$** **, Simons** **$(4, 4) \to W_6$** | Minimal leaf ( $x_* = \infty$ ), star-shaped + **$\Gamma_1$** | $1$ | **$0.7577 < 1$** | $0.5987 < 1$ | Area-minimizing Simons leaf never crosses ray: $c_{\min} = 1 < c_A = 1.0926$ |

  
*(Controls* *C1* *: sub-threshold* *$c = \frac{9}{10}$* *in* *$\mathbb R^5$* *fails* *$\Gamma_1$* *at the waist [* *-1539/5000 < 0* *], and* *$c = 1$* *in* *$\mathbb R^7$* *fails* *$\Gamma_2$* *at the waist [* *-1 < 0* *].)*
