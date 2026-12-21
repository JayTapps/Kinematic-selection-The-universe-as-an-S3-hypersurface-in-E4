# Weil Positivity on KS Objects: Sharp-Wall Ignition Shells, the Exact §69.4 $\Phi_1$ Kernel, and Off-Line Zero Detection

**Working Note (November 2026)** — Companion write-up for `test_641_weil_sharp_wall_slater.py` and `test_642_weil_phi1_schauder.py`.  
**Targets:** KS §44 (Propositions 44.1–44.3), §54.8, §62, §67.5, §69.4, S4; ledger rows 53–54; Octality Matrix cells **5.8, 7.8, 9.8, 23.8**.  
**Scope:** Exploratory symbolic and numerical study testing internal consistency, positivity, free-fermion Slater-determinant factorisation, and off-line zero falsification sensitivity of Weil's explicit-formula functional $W(g * \Theta g)$ built exclusively from objects already present in KS. Graded under §37a (**C0–C3**). Does **not** constitute a proof of the Riemann Hypothesis.

---

## 1. Motivation: Moving from Linear Positivity to Gram Determinants on KS Objects

In KS §54.8, linear positivity breaks once the continuum is subtracted ($\Lambda(n) - 1$ is negative for 1,676 of the first 1,999 integers, and Pólya's kernel $\Phi(u)$ falls faster than any exponential, preventing raw OS reflection positivity on $\Phi$ itself).

Two complementary mechanisms motivate testing **quadratic Gram/determinant positivity** directly on KS's own advance basis:
1. **Compact unitary / Slater determinant positivity (Rows 7, 8, 23, 24, 26):** KS's hard ceiling fixes the sharp step wall (§54.5, §62), Proposition 44.3 places ignition leaves at $\Delta\sigma_n = \ln n$, and S4 / §67.5 identifies the Paneitz $\beta = 2$ circular log-gas / filled lowest Landau level on the Hopf bundle $S^3 \to S^2$ with squared Slater/Vandermonde determinants and Haar unitaries on $U(N)$. Forming Gram determinants $\det W_m$ keeps positivity alive even when the linear weights carry minus signs.
2. **Pole-cancelling shifted basis along the advance $G = \mathbb{R}_{>0}$ (Row 26 / §69.4):** In §69.4, Pólya's kernel factors along the advance as $\Phi = (\sum n^{-1/2}\delta_{\ln n}) * \Phi_1$, where $\Phi_1(u) = (\partial_u^2 - \frac{1}{4})\psi_1(u)$ and $\psi_1(u) = e^{u/2}e^{-\pi e^{2u}}$. Shifting $\Phi_1$ across the ignition steps yields a non-orthogonal exponentially decaying basis $\psi_k(u) = \Phi_1(u - \ln k)$ on $\mathbb{R}_{>0}$ with continuum pole removal built into every basis element.

---

## 2. Exact Closed-Form Identities on KS §69.4's $\Phi_1$ Kernel (`test_642` P1, Grade C2)

Direct symbolic and 25-digit numerical evaluation of $\Phi_1(u) = (\partial_u^2 - \frac{1}{4})(e^{u/2}e^{-\pi e^{2u}})$ yields three exact results:

* **Exact Mellin transform:**
  $$\mathcal{M}[\Phi_1](s) = \int_{-\infty}^{\infty} \Phi_1(u)\,e^{(s - 1/2)u}\,du = (s - 1)\,\pi^{-s/2}\Gamma\!\left(1 + \frac{s}{2}\right).$$
  At $s = 1$, $\mathcal{M}[\Phi_1](1) = 0$ (verified to $5.5 \times 10^{-26}$); at $s = 0$, $\mathcal{M}[\Phi_1](0) = -1$ (verified to $4.0 \times 10^{-17}$). Under OS reflection $\Theta\psi_k(u) = \psi_k(-u)$, the product $\mathcal{M}[\psi_j * \Theta\psi_k](s) = (j/k)^{s-1/2}\mathcal{M}[\Phi_1](s)\mathcal{M}[\Phi_1](1-s)$ vanishes identically at **both** $s = 0$ and $s = 1$. Thus KS's advance operator $\mathcal{K} = -\partial_u^2 + \frac{1}{4}$ removes both continuum pole terms $F(0) + F(1)$ from Weil's explicit formula automatically.
* **Elementary closed-form autocorrelation:** Because $(\psi_1 * \Theta\psi_1)(u) = \frac{1}{2\sqrt{2\cosh u}}$ and $\partial_u^2 - \frac{1}{4}$ commutes with OS reflection,
  $$H_0(u) = (\Phi_1 * \Theta\Phi_1)(u) = \Big(\partial_u^2 - \frac{1}{4}\Big)^2\!\left(\frac{1}{2\sqrt{2\cosh u}}\right) = -\frac{3\sqrt{2}\big(12\cosh(2u) - 23\big)}{64\,\cosh^{9/2} u}.$$
  Verified symbolically (`sym_diff == 0`) and against 25-digit direct convolution: residual $6.20 \times 10^{-25}$ at $u = 0$ ($H_0(0) = 0.729203868098627$), $1.10 \times 10^{-25}$ at $u = 0.7$, and $4.85 \times 10^{-27}$ at $u = 2.0$.
* **Exact $L^2$ Gram matrix and tail decay:** $G_{jk} = \langle \psi_j, \psi_k \rangle_{L^2} = H_0(\ln(j/k))$, and $H_0(u) \sim e^{-5|u|/2}$ at large $|u|$, so the arithmetic prime sum converges as $n^{-3}\ln n$.

---

## 3. Results of `test_641`: Sharp-Wall Probe, Inter-Ignition Shells, and Slater Determinants

### P0 — Pipeline Calibration (Grade C1)
On the Gaussian $h(u) = e^{-25u^2}$ against the first 60 Riemann zeros (`mpmath.zetazero`):
* $W_{\text{spec}} = 0.106133126607863555$
* Frequency-space $W_\infty$: $|W_{\text{spec}} - W_{\text{arith}}| = 7.35 \times 10^{-17}$
* Position-space $W_\infty$: $|W_{\text{spec}} - W_{\text{arith}}| = 9.36 \times 10^{-14}$

### P1 — Two-Step Sharp-Wall Probe (Grade C2)
For $g_{X,\eta} = \mathbf{1}_{[0, \ln X]} + X^\eta\mathbf{1}_{[0, 1/X]}$, the autocorrelation is compactly supported and piecewise linear, so the prime sum is **strictly finite with zero truncation error**.

| $X$ | $L = \ln X$ | $\det(G_2)$ | Eigenvalues of $G_2$ | $W(\eta=0)$ | $W(\eta=0.25)$ | $W(\eta=0.50)$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $10$ | $2.303$ | $5.880 \times 10^{-3}$ | $[0.04153,\; 0.14159]$ | $0.278755$ | $0.582955$ | $1.441903$ |
| $50$ | $3.912$ | $3.678 \times 10^{-3}$ | $[0.04055,\; 0.09070]$ | $0.171464$ | $0.545610$ | $2.896882$ |
| $200$ | $5.298$ | $1.487 \times 10^{-3}$ | $[0.01871,\; 0.07947]$ | $0.111602$ | $0.404409$ | $4.160555$ |

### P2 — KS Inter-Ignition Shell Matrix $W_m$ (Grade C2)
On Proposition 44.3 shells $\chi_k = \mathbf{1}_{[\ln k, \ln(k+1)]}$ ($k = 1, \dots, m$), $W_{jk} = W(\chi_j * \Theta\chi_k)$ uses only prime powers $\le m + 1$ with zero truncation error and diagonal $L^2$ Gram matrix $G_{jk} = \ln\big(\frac{k+1}{k}\big)\delta_{jk}$:

| Shells $m$ | $\lambda_{\min}(W_m)$ | $\lambda_{\max}(W_m)$ | $\lambda_{\min}(W_m, G_m)$ | $\mathrm{sgn}\det(W_m)$ | $\ln\det(W_m)$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $4$ | $+1.819 \times 10^{-2}$ | $2.129 \times 10^{-1}$ | $+5.171 \times 10^{-2}$ | $+1$ | $-10.459$ |
| $8$ | $+4.057 \times 10^{-3}$ | $3.197 \times 10^{-1}$ | $+1.738 \times 10^{-2}$ | $+1$ | $-23.025$ |
| $12$ | $+1.503 \times 10^{-3}$ | $3.516 \times 10^{-1}$ | $+8.925 \times 10^{-3}$ | $+1$ | $-36.158$ |
| $16$ | $+7.516 \times 10^{-4}$ | $3.709 \times 10^{-1}$ | $+5.580 \times 10^{-3}$ | $+1$ | $-49.625$ |
| $20$ | $+4.255 \times 10^{-4}$ | $3.763 \times 10^{-1}$ | $+3.719 \times 10^{-3}$ | $+1$ | $-63.527$ |

### P3 — Cauchy–Binet / Free-Fermion Slater Determinant Identity (Grade C2)
In the Weil–OS inner product on the shifted $\Phi_1$ basis, $\det(M_m) = \|\psi_1 \wedge \dots \wedge \psi_m\|_W^2$ equals the Pauli-excluded Cauchy–Binet sum over distinct $m$-tuples of Riemann zeros weighted by squared Slater/Vandermonde determinants $|\det(k^{i\gamma_r})|^2$:

| $m$ | Direct $\det(M_m)$ | Pauli/Slater Cauchy–Binet Sum | Relative Error |
| :--- | :--- | :--- | :--- |
| $2$ | $4.901351827451 \times 10^{-12}$ | $4.901351827451 \times 10^{-12}$ | $4.45 \times 10^{-15}$ |
| $3$ | $1.954967242573 \times 10^{-21}$ | $1.954967242561 \times 10^{-21}$ | $5.95 \times 10^{-12}$ |
| $4$ | $3.453427019988 \times 10^{-31}$ | $3.453427019725 \times 10^{-31}$ | $7.60 \times 10^{-11}$ |

---

## 4. Results of `test_642`: Shifted-$\Phi_1$ Basis, Truncation-Floor Catch, and Off-Line Zero Sensitivity

### P2 — Arithmetic-vs-Spectral Match on $M_{jk}$ (Grade C2)
Computed from primes up to $N_{\max} = 300{,}000$ plus the exact PNT integral tail against 80 Riemann zeros (zero pole terms):

| $(j, k)$ | $M_{jk}$ (Arithmetic + PNT tail) | $M_{jk}$ (Spectral) | $|M_{\text{arith}} - M_{\text{spec}}|$ |
| :--- | :--- | :--- | :--- |
| $(1, 1)$ | $+6.07870083590978 \times 10^{-6}$ | $+6.07870106026277 \times 10^{-6}$ | $2.24 \times 10^{-13}$ |
| $(1, 2)$ | $-5.66120677700233 \times 10^{-6}$ | $-5.66120612171897 \times 10^{-6}$ | $6.55 \times 10^{-13}$ |
| $(1, 5)$ | $-4.41522315591802 \times 10^{-6}$ | $-4.41521687264219 \times 10^{-6}$ | $6.28 \times 10^{-12}$ |
| $(1, 10)$ | $+2.59051102111801 \times 10^{-6}$ | $+2.59054655387751 \times 10^{-6}$ | $3.55 \times 10^{-11}$ |

### P3 — Eigenvalue Doublets & Truncation-Floor Diagnostic (Grade C3 Catch)
On the exact spectral matrix $M_s$, eigenvalues are strictly positive for $m = 2, 4, 6, 8$ and pair cleanly into sine/cosine doublets tracking $\gamma_1, \gamma_2, \gamma_3, \gamma_4$ ($\lambda_{\min} = 4.18 \times 10^{-7},\; 1.29 \times 10^{-11},\; 4.52 \times 10^{-15},\; 7.22 \times 10^{-18}$). On the truncated arithmetic matrix $M_a$, positivity holds cleanly at $m = 2$ ($+4.18 \times 10^{-7}$) and $m = 4$ ($+9.80 \times 10^{-12}$), then hits the $O(10^{-11})$ prime-truncation noise floor at $m = 6$ ($-9.50 \times 10^{-12}$), because $|\mathcal{M}[\Phi_1](\frac{1}{2}+i\gamma)|^2$ decays exponentially as $\gamma^3 e^{-\pi\gamma/2}$. This exposes the exact structural trade-off between the two KS bases: $\Phi_1$ gives automatic pole cancellation and extreme low-zero resolution at the cost of exponential conditioning, whereas sharp-wall shells $\chi_k$ have zero prime truncation error and polynomial conditioning.

### P4 — Synthetic Off-Line Zero Detection (Grade C3 Falsification Controls)
Injecting a functional-equation-preserving off-line quartet $\rho = \frac{1}{2} \pm \delta \pm i\gamma_1$ ($\gamma_1 = 14.134725$, with $\delta = 0$ verified to `0.0` exact cancellation):

**KS $\Phi_1$ Gram Matrix $M_m$ (splitting $\gamma_1$):**

| $m$ | True $\lambda_{\min}$ ($\delta = 0$) | $\delta = 10^{-4}$ ($\operatorname{Re}\rho = 0.5001$) | $\delta = 10^{-3}$ | $\delta = 10^{-2}$ | $\delta = 0.05$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $4$ | $+1.292 \times 10^{-11}$ | $+1.29 \times 10^{-11}$ | $+1.15 \times 10^{-11}$ | $-2.39 \times 10^{-10}$ | $-1.13 \times 10^{-8}$ |
| $6$ | $+4.518 \times 10^{-15}$ | $-2.94 \times 10^{-15}$ | $-4.96 \times 10^{-12}$ | $-9.22 \times 10^{-10}$ | $-2.53 \times 10^{-8}$ |
| $8$ | $+7.220 \times 10^{-18}$ | $-7.44 \times 10^{-14}$ | $-1.46 \times 10^{-11}$ | $-1.51 \times 10^{-9}$ | $-3.81 \times 10^{-8}$ |

**Compactly Supported KS Shell Matrices (`test_641` P4, zero prime truncation error):**

| Basis / Advance Window | True $\lambda_{\min}$ ($\delta = 0$) | First negative flip (add quartet) | First negative flip (split $\gamma_1$) |
| :--- | :--- | :--- | :--- |
| Inter-ignition shells ($m = 20$, $u \in [0, 3.04]$) | $+4.255 \times 10^{-4}$ | $\delta = 0.35$ ($-3.814 \times 10^{-3}$) | $\delta = 0.45$ ($-1.504 \times 10^{-3}$) |
| Uniform advance shells ($m = 25$, $u \in [0, 5.00]$) | $+6.633 \times 10^{-4}$ | $\delta = 0.20$ ($-6.244 \times 10^{-3}$) | $\delta = 0.35$ ($-8.825 \times 10^{-2}$) |

---

## 5. Summary of What Holds and What Remains Open

* **Established:** (1) KS's §69.4 single-mode kernel $\Phi_1$ satisfies an elementary autocorrelation identity $H_0(u) = -3\sqrt{2}(12\cosh 2u - 23)/(64\cosh^{9/2}u)$ and cancels both Weil pole terms identically under OS reflection; (2) KS's sharp-wall inter-ignition shells yield strictly finite, exact, positive-definite Weil Gram matrices $W_m$ up to $m = 20$; (3) $\det(M_m)$ obeys the exact free-fermion Slater/Cauchy–Binet identity over distinct zero tuples; (4) both bases pass sharp C3 falsification controls against synthetic off-line zeros, with $\Phi_1$ detecting $\delta = 10^{-4}$ at $m = 6$ and sharp-wall shells exhibiting kinematic resolution tightening $\delta_{\min} \sim \ln(\gamma_0)/L$.
* **Still open (Ledger row 53):** Proving analytically that $W_m > 0$ (or $M_m > 0$) holds for **all** $m \to \infty$ from KS's Euclidean measure alone without assuming RH.
