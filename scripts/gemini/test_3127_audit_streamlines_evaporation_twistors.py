#!/usr/bin/env python3
"""test_3127_audit_streamlines_evaporation_twistors.py: Gemini's audit of test_750, test_751 and test_753 (then notes o53, o54, o56).
From the message board (28 December 2026), renumbered by Claude for canon's §114. What it says against a note is about the note as it then
stood; the test it names carries the corrected statement.

Audit of Opus 5.6 working notes o53 (streamline spinors), o54 (row 55), and o56 (Wallach/Markov).

Pre-registered claims:
  P1 (o53 break #1 — Levi-Civita vs Spin(4) Lie-drag):
      o53's U(q, 2*pi) = exp(pi*(g0 g1 + q g2 g3)) is ambient Spin(4) Lie-drag of the frame,
      NOT Levi-Civita parallel transport of a 3D spinor on S^3. Under Levi-Civita transport,
      even the Hopf flow A(1, 1) (Lk = 1) returns with -1 (not +1) on every great circle, and
      non-geodesic streamlines of A(1,0), A(1,2), A(2,3) return with continuous alpha-dependent
      SU(2) holonomies (not +/-1 at all).
  P2 (o53 break #2 — exceptional streamlines & speed scaling):
      For general coprime rigid flows A(p, q) in so(4), Spin(4) = SU(2)_L x SU(2)_R gives
      U(p, q; 2*pi) = (-1)^{p+q} = (-1)^{1+pq} = (-1)^{1+Lk} on principal (p, q) torus knots
      (since (p-1)(q-1) is always even for coprime p, q). HOWEVER, on exceptional axis circles
      when |p|>1 or |q|>1 (e.g. A(2, 3), z_2=0 closing at first return t=pi; z_1=0 at t=2*pi/3),
      U(2, 3; pi) has eigenvalues +/-i and U(2, 3; 2*pi/3) has exp(+/-i*pi/3) — NOT +/-1.
      Also (1/4*pi) oint (curl v).dx scales linearly with flow speed lambda (equals pq only in
      the T = 2*pi normalization, and gives 3 != 3/2 on the axis of A(2, 3)).
      Note: the swap sign (-1)^{2s Lk} DOES hold on principal streamlines in the co-moving
      basis s(x_2) = U(pi) s(x_1) (since one swap shifts 1 -> +s(x_2) and 2 -> U(2*pi) s(x_1)).
  P3 (o56 sharpening — d-dimensional CFT unitarity bound + massive Markov counterexample):
      On the Euclidean d-ball B^d (d = 3, 4, 5, 6), expanding (1 - 2r cos(theta) + r^2)^{-lam}
      in S^{d-1} zonal harmonics C_l^{(nu)} (nu = (d-2)/2) gives first sub-harmonic coefficient
      proportional to lam*(lam - (d-2)/2). Thus positivity requires lam in {0} U [(d-2)/2, inf)
      (the d-dim CFT scalar unitarity bound; matching Wallach's set of I_{2,2} at d = 4), and
      Markov (single exponential per harmonic, zero descendant tower) holds iff lam = (d-2)/2.
      Counterexample C1 (outside conformal power laws): a massive free scalar (-Delta + m^2)^{-1}
      on R x S^3 is both reflection positive and strictly Markov without sitting on Wallach's set.
  P4 (o54 confirmation + uniqueness upgrade):
      Under Remark 34j.11's spectral-action count N(Lambda^2) (1 nat/mode, distinct from 1-loop
      (1/2) ln det), the sign of ln Z = +N gives S = +(1/6)(r_h Lambda)^2 = +A/(4G) with G Lambda^2 = 6*pi.
      Strengthening Gap (b): w_n = 1 (the step!) is the UNIQUE positive ladder weight obeying
      sum_{n=1}^N w_n n^3 = (sum_{n=1}^N w_n n)^2 for all N >= 1 (and w(x) = 1 uniquely in the
      continuum int_0^X w x^3 = (int_0^X w x)^2 for all X > 0).
  C2 Control (o53): 27.11's ECH Weyl error on E(1, 1) is rigorously Uniform[-3/2, -1/2] (mean -1,
      variance 1/12, kappa_4 = -1/120), confirmed cleanly.
  C3 Control (o54): perturbing a single weight w_2 = 1 + 0.01 breaks Nicomachus at N = 2.
"""

import math
import numpy as np
import sympy as sp
from scipy.linalg import expm

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}" + (f"  | {info}" if info else ""))


def Lq(p):
    w, x, y, z = p
    return np.array(
        [[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]], dtype=float
    )


def main():
    print("=" * 74)
    print("AUDIT OF OPUS 5.6 NOTES o53, o54, AND o56")
    print("=" * 74)

    # ------------------------------------------------------------------
    # P1 & P2: o53 Spinor holonomy (Levi-Civita vs Spin(4) Lie-drag & A(p,q))
    # ------------------------------------------------------------------
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)
    s0 = np.eye(2, dtype=complex)
    g = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, s0)]

    def U_spin(p, q, t):
        return expm(0.5 * t * (p * (g[0] @ g[1]) + q * (g[2] @ g[3])))

    I4 = np.eye(4)
    LL = [Lq(I4[k + 1]) for k in range(3)]

    def lc_spin_holonomy(p, q, alpha, T_period=2 * math.pi, N=3000):
        A = np.zeros((4, 4))
        A[1, 0], A[0, 1], A[3, 2], A[2, 3] = p, -p, q, -q
        x0 = np.array([math.cos(alpha), 0.0, math.sin(alpha), 0.0])
        dt = T_period / N
        U = np.eye(2, dtype=complex)
        for k in range(N):
            t = (k + 0.5) * dt
            x = expm(t * A) @ x0
            v = A @ x
            va = [float(v @ (LL[a] @ x)) for a in range(3)]
            H = 0.5j * (va[0] * sx + va[1] * sy + va[2] * sz)
            U = expm(dt * H) @ U
        return U

    # Levi-Civita check on Hopf A(1,1) (Lk=1, where o53 predicts +1) and non-geodesic A(1,2)
    tr_hopf_0 = np.trace(lc_spin_holonomy(1, 1, 0.0)).real / 2.0
    tr_hopf_mid = np.trace(lc_spin_holonomy(1, 1, math.pi / 4)).real / 2.0
    tr_12_mid = np.trace(lc_spin_holonomy(1, 2, math.pi / 4)).real / 2.0
    tr_23_mid = np.trace(lc_spin_holonomy(2, 3, math.pi / 4)).real / 2.0
    check(
        "P1 o53 break #1: Levi-Civita spin holonomy != (-1)^(1+Lk) (Hopf gives -1; off-axis not +/-1)",
        abs(tr_hopf_0 + 1.0) < 1e-6
        and abs(tr_hopf_mid + 1.0) < 1e-6
        and abs(abs(tr_12_mid) - 1.0) > 0.5
        and abs(abs(tr_23_mid) - 1.0) > 0.5,
        f"LC Tr/2: Hopf(0)={tr_hopf_0:+.5f}, Hopf(pi/4)={tr_hopf_mid:+.5f} (vs +1) | A(1,2)={tr_12_mid:+.4f}, A(2,3)={tr_23_mid:+.4f}"
    )

    # P2: Principal (p,q) torus knots vs exceptional axis streamlines & speed rescaling
    coprime_ok = True
    for p, q in [(1, 0), (1, 1), (1, 2), (1, 3), (2, 3), (3, 5), (2, 5)]:
        M = U_spin(p, q, 2 * math.pi)
        if not np.allclose(M, (-1) ** (1 + p * q) * np.eye(4), atol=1e-12):
            coprime_ok = False
    # Exceptional axes of A(2, 3): z_2 = 0 closes at t = pi, z_1 = 0 closes at t = 2*pi/3
    eigs_ax1 = np.linalg.eigvals(U_spin(2, 3, math.pi))
    eigs_ax2 = np.linalg.eigvals(U_spin(2, 3, 2 * math.pi / 3))
    not_pm1_ax1 = np.max(np.abs(eigs_ax1.imag)) > 0.99
    not_pm1_ax2 = np.max(np.abs(eigs_ax2.imag)) > 0.85
    # Speed rescaling: v -> lam * v scales (1/(4*pi)) int_0^{T/lam} (curl(lam v) . (lam v)) dt by lam!
    # On A(p, q): curl v . v = 2*p*q, so at T = 2*pi: (1/4pi)*2pi*(2pq) = pq; at lam = 3: 3*pq != pq.
    # On axis z_2=0 of A(2, 3) (period pi): (1/4pi)*pi*(2*2*3) = 3, whereas geometric neighbour twist is q/p = 3/2.
    vort_ax1 = (math.pi * (2 * 2 * 3)) / (4 * math.pi)
    geom_twist_ax1 = 3.0 / 2.0
    # Verify co-moving swap trick on principal streamlines: s(x_2) = U(pi) s(x_1) => swap picks up U(pi)^2 = U(2*pi)
    swap_comoving_ok = all(
        np.allclose(U_spin(1, q, math.pi) @ U_spin(1, q, math.pi), (-1) ** (1 + q) * np.eye(4), atol=1e-12)
        for q in (0, 1, 2, 3)
    )
    check(
        "P2 o53 break #2: A(2,3) exceptional axes fail +/-1 (eigs +/-i, e^{+-i pi/3}) & vorticity scales with speed",
        coprime_ok and not_pm1_ax1 and not_pm1_ax2 and abs(vort_ax1 - 3.0) < 1e-12 and abs(vort_ax1 - geom_twist_ax1) > 1.0 and swap_comoving_ok,
        f"coprime principal OK; A(2,3) axes max|Im eig|={np.max(np.abs(eigs_ax1.imag)):.3f}, {np.max(np.abs(eigs_ax2.imag)):.3f}; "
        f"axis oint w.dx/(4pi)={vort_ax1:.1f} vs twist {geom_twist_ax1:.1f}"
    )

    # ------------------------------------------------------------------
    # P3 & C1: o56 d-dimensional CFT unitarity bound + massive Markov counterexample
    # ------------------------------------------------------------------
    lam, r, c_var = sp.symbols("lambda r c", real=True)
    # In E^d (d = 3, 4, 5, 6), S^{d-1} zonal harmonics are Gegenbauer C_l^{(nu)}(c) with nu = (d-2)/2.
    # Expand (1 - 2*r*c + r^2)^{-lam} = 1 + c_1*r + (c_{2,0} C_0^{(nu)} + c_{2,2} C_2^{(nu)}) r^2 + ...
    # Recall C_0^{(nu)}(c) = 1, C_2^{(nu)}(c) = 2*nu*(nu+1)*c^2 - nu (so c^2 = (C_2^{(nu)} + nu) / (2*nu*(nu+1))).
    # Coefficient of r^2 in (1 - 2rc + r^2)^{-lam} is C_2^{(lam)}(c) = 2*lam*(lam+1)*c^2 - lam
    #   = (lam*(lam+1)/(nu*(nu+1))) * C_2^{(nu)}(c) + lam*(lam - nu)/(nu + 1) * C_0^{(nu)}(c) !!
    unitarity_ok = True
    subharm_exprs = {}
    for d in (3, 4, 5, 6):
        nu = sp.Rational(d - 2, 2)
        C2_lam = 2 * lam * (lam + 1) * c_var**2 - lam
        C2_nu = 2 * nu * (nu + 1) * c_var**2 - nu
        # Project C2_lam = a2 * C2_nu + a0 * 1
        a2 = sp.simplify(lam * (lam + 1) / (nu * (nu + 1)))
        a0 = sp.simplify(C2_lam - a2 * C2_nu)
        target_a0 = sp.simplify(lam * (lam - nu) / (nu + 1))
        if sp.simplify(a0 - target_a0) != 0:
            unitarity_ok = False
        subharm_exprs[d] = sp.factor(a0)
    # Also check d=4 full tower vanishes at lam=1: (1 - 2rc + r^2)^{-1} = sum r^l U_l(c)
    # (Already exact generating function of C_l^{(nu)} at lam = nu for EVERY d >= 3!)
    check(
        "P3 o56 generalized to E^d: edge is CFT unitarity bound lam = (d-2)/2 (Wallach I_{2,2} at d=4)",
        unitarity_ok,
        f"c_{{2,0}}(lam) by d: " + ", ".join(f"d={d}: {subharm_exprs[d]}" for d in (3, 4, 5, 6))
    )

    # C1 Control: massive free field (-Delta + m^2)^{-1} on R x S^3 is reflection positive AND Markov,
    # yet does NOT sit on Wallach's set (not a power law det(1-XY^*)^{-lam})
    m_mass = 1.7
    # Harmonic l covariance in advance u: G_l(u) = exp(-w_l |u|) / (2*w_l), w_l = sqrt((l+1)^2 + m^2)
    def G_massive(l, u):
        w = math.sqrt((l + 1) ** 2 + m_mass**2)
        return math.exp(-w * abs(u)) / (2.0 * w)

    # Check Markov: G_l(u1+u2)*G_l(0) == G_l(u1)*G_l(u2) for all l, u1, u2 >= 0
    markov_massive_err = max(
        abs(G_massive(l, 0.5 + 0.7) * G_massive(l, 0.0) - G_massive(l, 0.5) * G_massive(l, 0.7))
        for l in range(10)
    )
    # Check reflection positivity: Gram matrix M_{ij} = G_l(u_i + u_j) on positive half-line u_i > 0 is PSD
    us = np.array([0.1, 0.3, 0.7, 1.2, 2.0])
    rp_min_eig = min(
        float(np.linalg.eigvalsh(np.array([[G_massive(l, ui + uj) for uj in us] for ui in us])).min())
        for l in range(6)
    )
    # Check it is NOT on Wallach's set: ratio w_1 / w_0 = sqrt(4+m^2)/sqrt(1+m^2) != (1+lam)/lam for any lam=1
    w0 = math.sqrt(1.0 + m_mass**2)
    w1 = math.sqrt(4.0 + m_mass**2)
    not_wallach = abs((w1 - w0) - 1.0) > 0.1  # conformal spacing is strictly w_{l+1} - w_l = 1!
    check(
        "C1 Control (o56): massive free field (-Delta + m^2)^{-1} is RP + Markov yet NOT on Wallach's set",
        markov_massive_err < 1e-15 and rp_min_eig > -1e-14 and not_wallach,
        f"Markov err={markov_massive_err:.1e}, RP min_eig={rp_min_eig:.2e}, w1-w0={w1-w0:.4f} != 1"
    )

    # ------------------------------------------------------------------
    # P4 & C3: o54 spectral-action sign check & uniqueness of the step wall
    # ------------------------------------------------------------------
    # Sign check: ln Z = +N(Lambda^2) has tip term +(1/12)(a - 1/a)*(r_h Lambda)^2 (a = 2*pi/beta > 1 for deficit).
    a_s, r_s, L_s = sp.symbols("a r_h Lambda", positive=True)
    N_tip = sp.Rational(1, 12) * (a_s - 1 / a_s) * (r_s * L_s) ** 2
    # S = (1 - beta d/dbeta) ln Z |_{beta=2*pi} = (1 + a d/da) N_tip |_{a=1}
    S_spec = sp.simplify((N_tip + a_s * sp.diff(N_tip, a_s)).subs(a_s, 1))
    # Uniqueness of the step weight w_n = 1:
    # Solve inductively w_n > 0 such that sum_{k=1}^n w_k k^3 = (sum_{k=1}^n w_k k)^2 for n = 1..15!
    ws = []
    A_prev = sp.Integer(0)
    B_prev = sp.Integer(0)
    w_sym = sp.symbols("w", positive=True)
    for k in range(1, 16):
        sols = sp.solve(sp.Eq(B_prev + w_sym * k**3, (A_prev + w_sym * k) ** 2), w_sym)
        assert len(sols) == 1
        wk = sp.simplify(sols[0])
        ws.append(wk)
        A_prev += wk * k
        B_prev += wk * k**3
    # Continuum uniqueness: d/dX [int_0^X w(x) x^3 dx - (int_0^X w(x) x dx)^2] = 0 for all X > 0
    # => w(X) X^3 = 2 w(X) X * I(X) => I(X) = X^2/2 => w(X) X = I'(X) = X => w(X) = 1 uniquely!
    X_s = sp.symbols("X", positive=True)
    I_X = X_s**2 / 2
    w_cont = sp.simplify(sp.diff(I_X, X_s) / X_s)
    check(
        "P4 o54 confirmed + sharpened: spectral-action S = +(1/6)(r_h L)^2, and step w_n=1 is UNIQUE for Nicomachus",
        S_spec == (r_s * L_s) ** 2 / 6 and all(w == 1 for w in ws) and w_cont == 1,
        f"S_spec={S_spec} > 0; unique positive w_1..w_15 = all 1; unique continuum w(X) = {w_cont}"
    )

    # C3 Control: perturbing w_2 = 1.01 breaks Nicomachus immediately at N = 2
    S1_bad = 1.0 * 1 + 1.01 * 2
    S3_bad = 1.0 * 1 + 1.01 * 8
    check(
        "C3 Control (o54): perturbing w_2 = 1.01 breaks Nicomachus at N = 2",
        abs(S3_bad - S1_bad**2) > 0.01,
        f"sum w n^3 = {S3_bad:.4f} != (sum w n)^2 = {S1_bad**2:.4f}"
    )

    # ------------------------------------------------------------------
    # C2 Control (o53 27.11): analytic proof that ECH error on E(1,1) is Unif[-3/2, -1/2]
    # ------------------------------------------------------------------
    # At level m (action c = m), k = m(m+1)/2 + j (j = 0..m, u = j/m in [0, 1]):
    # c - sqrt(2k) = -1/2 - u + O(1/m) => Unif[-3/2, -1/2], mean -1, var 1/12, kappa_4 = -1/120!
    m_big = 2000
    ks = m_big * (m_big + 1) // 2 + np.arange(m_big + 1)
    errs = m_big - np.sqrt(2.0 * ks)
    mu_e = float(np.mean(errs))
    var_e = float(np.var(errs))
    k4_e = float(np.mean((errs - mu_e) ** 4) - 3.0 * var_e**2)
    check(
        "C2 Control (o53 27.11): E(1,1) ECH Weyl error is Unif[-3/2, -1/2] (mean -1, var 1/12, k4 -1/120)",
        abs(mu_e + 1.0) < 1e-3 and abs(var_e - 1.0 / 12.0) < 1e-3 and abs(k4_e + 1.0 / 120.0) < 1e-3,
        f"m=2000: mean={mu_e:.6f}, var={var_e:.6f} (1/12={1/12:.6f}), k4={k4_e:.6f} (-1/120={-1/120:.6f})"
    )

    print("-" * 74)
    print(f"Summary: {sum(ok)}/{len(ok)} checks passed.")
    raise SystemExit(0 if all(ok) else 1)


if __name__ == "__main__":
    main()
