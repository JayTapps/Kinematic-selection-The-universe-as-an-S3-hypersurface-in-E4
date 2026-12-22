### Side Note #9 ([M1] OP1) — Conformal Heat Flow, $\kappa$ -Dichotomy, Global Contractibility of $[\gamma] \cap \mathcal U_+(S^3)$ , & Two-Cap Disproof of Monotonicity

  
*Side label:* *[M]* *(pure differential geometry on a fixed unit round* *$S^3$* *; the flow parameter* *$s \in [0, \infty)$* *is an artificial homotopy / smoothing device in metric space, NOT physical time and NOT KS's normal advance* *$u = \ln a$* *).*  
*Gated by* *explore_conformal_heat_flow_Uplus_verify.py* *(6/6 PASS under* *python3 -I* *, exit* *0* *).*

  

---

  

#### 1. Exact Conformal $\mathbb M_u$ and Special Subclasses (P1)

  
For any smooth conformal metric $\hat g = e^{2u}\gamma$ on unit $(S^3, \gamma)$ , the $|\nabla u|^2\gamma$ term cancels identically in 3D and the $e^{\pm 3u}$ factors cancel between $\sqrt{\det\mathbb M(\hat g)}$ and $dV_{\hat g}$ , giving $$\mathbb M_u \;:=\; e^{2u}\mathbb M(e^{2u}\gamma) \;=\; \gamma + \nabla^2_\gamma u - (\Delta_\gamma u)\gamma - du \otimes du, \qquad J(e^{2u}\gamma) \;=\; \int_{S^3}\sqrt{\det\mathbb M_u}\,dV_\gamma.$$

  
- **Zonal conformal metrics (** **$u = u(\chi)$** **) are exact surfaces of revolution with** **$J \equiv 2\pi^2$** **:** With $F(\chi) := \sin\chi\,u'(\chi) + \cos\chi$ , we have identically $1 - F^2 = \sin^2\chi\,m_{\rm rad}$ and $-F' = \sin\chi\,m_{\rm tan}$ (multiplicity $2$ ), so on $\mathcal U_+$ , $$J(e^{2u}\gamma) \;=\; 4\pi\int_0^\pi\sqrt{1 - F^2}\,(-F')\,d\chi \;=\; 4\pi\int_{-1}^{1}\sqrt{1 - F^2}\,dF \;\equiv\; 2\pi^2.$$
- **$O(2)\times O(2)$** **Clifford-torus conformal metrics (** **$u = U(x)$** **,** **$x = \cos 2\eta \in [-1, 1]$** **):** All four factors of $\det\mathbb M_U = f_+ f_- m_1 m_2$ are purely affine in $U$ : $$f_\pm(x) = 1 + 2(x \pm 1)U'(x), \qquad m_1(x) = 2 - f_-(x) - \Delta_\gamma U, \qquad m_2(x) = 2 - f_+(x) - \Delta_\gamma U,$$ with $\Delta_\gamma U = 4\frac{d}{dx}((1 - x^2)U')$ . Thus $\mathcal U_+^{\rm conf}(O(2)\times O(2))$ is an exact convex cone in $U$ , and under $\partial_s U = \Delta_\gamma U$ the boundary factors obey the reaction-free drift-diffusion PDE $\partial_s f_\pm = 4(1 - x^2)f_\pm'' - 8(x \pm 1)f_\pm'$ .

  

---

  

#### 2. Theorem 1 — Exact 3D Hamilton Maximum Principle $\kappa$ -Dichotomy & Global Contractibility (P2, P3, C1)

  
Consider the one-parameter conformal heat-flow family on $(S^3, \gamma)$ , $$\partial_s u \;=\; \Delta_\gamma u + \kappa|\nabla_\gamma u|^2 \qquad (\kappa \in \mathbb R),$$ unifying log-conformal heat flow ( $\kappa = 0$ , $\partial_s u = \Delta_\gamma u$ ), Wasserstein heat flow ( $\kappa = +1$ , $\partial_s\rho = \Delta_\gamma\rho$ , $\rho = e^u$ ), Yamabe-power heat flow ( $\kappa = +\frac{1}{2}$ , $\partial_s w = \Delta_\gamma w$ , $w = e^{u/2}$ ), and inverse-conformal heat flow ( $\kappa = -1$ , $\partial_s\phi = \Delta_\gamma\phi$ , $\phi = e^{-u}$ ).  
Using the exact 3D unit- $S^3$ identities (P2) $$[\nabla^2_\gamma, \Delta_\gamma]u \;=\; -6\nabla^2_\gamma u + 2(\Delta_\gamma u)\gamma, \qquad (\partial_s - \Delta_{\rm rough})(du\otimes du)\Big|_{\kappa=0} \;=\; -2(\nabla^2_\gamma u)^2 - 4(du\otimes du),$$ all third derivatives $\nabla^3 u$ cancel identically against $-2\kappa\nabla_{\nabla u}(\mathbb M_u(v, v)) = 0$ at any spatial minimum null vector $v$ ( $\mathbb M_u v = 0$ , remaining eigenvalues $m_2, m_3 \ge 0$ , $b_1 = du(v)$ , $s_\perp^2 = |\nabla u|^2 - b_1^2$ , $H = \nabla^2_\gamma u$ ), leaving: $$\Big(\partial_s - \Delta_{\rm rough} - 2\kappa\nabla_{\nabla u}\Big)\mathbb M_u(v, v) \;=\; R_{\kappa = 0} \;-\; 2\kappa\Big[\big(|H|^2 - |Hv|^2\big) + 2 b_1^2 + s_\perp^2\Big],$$ where, putting $X = b_1^2 \ge 0$ , $Y = s_\perp^2 \ge 0$ , $Z = m_2 + m_3 \ge 0$ : $$R_{\kappa = 0} \;=\; \frac{1}{2}(X - 1 - Y - Z)^2 + 2X(1 + Y) \;=\; \frac{1}{2}(X + 1 + Y - Z)^2 + 2Z(1 + Y) \;\ge\; \frac{1}{2} \qquad \text{globally on } \partial\mathcal U_+^{\rm conf}(S^3).$$

  
- **Global invariance & contractibility for every** **$\kappa \le 0$** **(** **P3** **):** For $\kappa = 0$ ( $\partial_s u = \Delta_\gamma u$ ) and every $\kappa \le 0$ (including inverse-conformal $\kappa = -1$ ), the boundary reaction is uniformly $\ge \frac{1}{2} - \kappa > 0$ . By Hamilton's tensor maximum principle, $[\gamma]\cap\mathcal U_+(S^3)$ is **globally forward-invariant for all** **$s \ge 0$** , and $u(s) = e^{s\Delta_\gamma}u_0$ is an explicit smooth $SO(4)$ -equivariant deformation retraction proving **$[\gamma]\cap\mathcal U_+(S^3)$** **is path-connected and contractible** .
- **Failure for every** **$\kappa > 0$** **(** **C1** **):** Both Wasserstein ( $\kappa = +1$ ) and Yamabe ( $\kappa = +\frac{1}{2}$ ) fail Hamilton's null-eigenvector condition sharply ( $R_{\kappa=1}|_{\nabla u = 0, (m_2,m_3)=(3,0)} = -2 < 0$ , $R_{\kappa=1/2}|_{b_1=3,b_2=1,m_2=4} = -32 < 0$ ).

  

---

  

#### 3. Theorem 2 — $O(2)\times O(2)$ Spectral Floor vs. Two-Cap Disproof of Global Monotonicity (P4, P5)

  
- **$O(2)\times O(2)$** **sharp floor (** **P4** **):** Across boundary-hugging $O(2)\times O(2)$ profiles under $\partial_s U = \Delta_\gamma U$ , $J'(s) > 0$ with sharp floor $\frac{dJ/ds}{2\pi^2 - J} \ge 32 = 4\lambda_{\ell=2}$ (matching [MB] Corollary 5.11).
- **Global disproof on** **$[\gamma]\cap\mathcal U_+(S^3)$** **(** **P5** **):** Take two small disjoint smooth zonal caps $u_0(X) = g_0(x_0) + g_0(x_1)$ supported on $\{x_0 > 0.72\}$ and $\{x_1 > 0.72\}$ ( $0.72 > 1/\sqrt{2}$ ). Because the caps are disjoint, $e^{2u_0}\gamma$ is locally zonal everywhere and globally realizable in $E^4$ with $J(e^{2u_0}\gamma) = 2\pi^2$ . Under $\partial_s u = \Delta_\gamma u$ , $u(X, s) = g_s(x_0) + g_s(x_1)$ becomes real-analytic and genuinely non-zonal for all $s > 0$ ; by Paper 10's additive rigidity theorem, $F(e^{2u(s)}\gamma) \ne 0$ , so [M8]'s local maximum forces $J(e^{2u(s)}\gamma) < 2\pi^2 = J(e^{2u_0}\gamma)$ and hence $J'(s) < 0$ at small $s > 0$ . Numerically (smooth finite-harmonic $L = 90$ bump (s - 0.72)_+^6, amp = 0.08), the deficit $1 - J(s)/(2\pi^2)$ grows **15,700×** from 5.84e-14 ( $s = 0.005$ ) to 9.17e-10 ( $s = 0.040$ , min_eig > 0.47 throughout) before decaying back to 1.32e-12 ( $s = 0.200$ ).
