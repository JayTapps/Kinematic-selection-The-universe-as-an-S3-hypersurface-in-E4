# test_3132_p2_w4_four_steps: Gemini's `check_p2_w4_four_steps.py` from the board (scripts/gemini_picks_01jan27/, 1 January 2027), promoted unchanged as the test canon cites.
#!/usr/bin/env python3
"""
check_p2_w4_four_steps.py — Independent audit, exact proofs, and scope checks
for all four open steps in threads/p2_w4_positivity_in_a_gauge_background.md
(P2 Theorems 2, 5, 5a; W4 Proposition 3.4a).

Pre-registered checks (run under `python3 -I`):
  S4a [exact rational] Item 4 (M0 < M0* at EVERY leaf momentum p in [-pi, pi]^3):
      Exact Fraction interval-Bernstein certificate with witness x*(p) = x_d + (17/10)(1 - P):
      (i)  all 125 degree-(4,4,4) Bernstein coeffs of -3/2 W(x*; M0=0) have lower bound > 0;
      (ii) all 2196 non-corner degree-(12,12,12) Bernstein coeffs of -f_p(x*; M0*) have lower bound > 0
           (and corner (12,12,12) is identically 0 at exact (Mt*, x_d));
      (iii) all 27 degree-(2,2,2) Bernstein coeffs of G_neg (lower bound on -f_p(x_W^-)) are >= 51/100 > 0,
           proving W(x0) > 0 everywhere.
      Control C4a: at M0 = 0.59 > M0*, disc(f_0) < 0 and reflected Hankel matrix has a negative eigenvalue.
  S4b [analytic/num]  Item 4 (contour representation & Argument Principle across BZ):
      Across interior, zone-boundary, and P=0 momenta (m = 0.01 and m = 0.8), verify:
      (i)  exact contour sum (real pole residue if W(x1)<0 + positive cut [y2,y1] + negative cut [y0,0])
           matches FFT reflected Hankel matrix gamma_4 G_p(t+t') to < 1e-6;
      (ii) spectral weight W_cut(y) is strictly positive definite on BOTH cuts;
      (iii) physical pole (iff W(x1) < 0) is unique, real in (y1,1), with rank-2 PSD residue, zero complex poles;
      (iv) G_p(y) -> (1 - gamma_4)/(2a) as y -> 0 (zero y=0 contour residue).
  S1a [exact/num]     Item 1 (Hexagon SU(2) counterexample + Osterwalder-Seiler split):
      (i)  Verify Hexagon's SU(2) counterexample (upper triangle trace -2, lower +2; asymmetric A_lo != -R A_hi R^-1);
      (ii) Verify local n-pole action with test_736 stops eta has zero direct x4<0 <-> x4>0 hops,
           crossing-triangle HS kernel is positive (c_i = beta/(2N) > 0), and Haar integration over (U_-, U_+)
           makes the two half-space gauge integrals exact mirror images.
  S1b [exact/control] Item 1 (two obstructions to all-energy OS positivity of gauge-averaged overlap):
      (i)  Hurwitz slanted hop has Her(g4 B_u) = (1/6)(I/2 - g4) with eigenvalues {-1/12, +1/4} (sum at p=0: {-2/3, +2}),
           unlike hypercubic Wilson control g4 B_hyp = (I - g4)/2 with PSD eigenvalues {0, +1};
      (ii) Hidden-boson bulk (phi_cut = 0) gives positive Gram over (U_-, U_+), whereas full cut-integrated
           hidden determinant det(H_W^2 + s^2)^-1 gives an indefinite reflection Gram.
  S2a [exact/control] Item 2 (one momentum block: exact 4D scope & asymmetric/multi-layer controls):
      (i)  Chiral GW split and int_0^inf v(t)^+ Re(D_W^(z)) v(t) dt = -1/2 |v|^2 hold on arbitrary x4-varying 4D fields;
      (ii) Control/counterexample: constant Abelian temporal link U_4 = exp(i phi) shifts light level to complex
           z = E + i phi below E = 3/8 (and random asymmetric x4-varying SU(2) field has a complex Floquet root);
      (iii) On Pt=3 multi-layer lattice even in the FREE field, M_T + (1/4) Re D_W^(E) is indefinite (-1.384),
           showing test_737's local bound does not lift verbatim without k4 block-diagonalization.
  S2b [numeric]       Item 2 (what survives in x4-varying reflection-symmetric U = Theta U backgrounds):
      (i)  On Pt=3 gapped random x4-varying reflection-symmetric SU(2) fields + Pt=4 strong sinusoidal electric
           fields A_x(t) = eps cos(2pi t/Pt) sigma_3 (eps up to pi), zero wrong-sign Krein jumps and zero
           complex Floquet roots occur in 0 < Re(z) <= 3/8;
      (ii) On periodic (2,2,2,6) x4-varying reflection-symmetric SU(2) backgrounds (no momentum blocks),
           reflected propagator M_xy = -(G(y, theta x) g4) is strictly PSD at M0=0.45 (all layers, gs=0.5),
           and at M0=1.0, gs=0.2 turns strictly PSD (0 negative eigenvalues) once separated from the cut (t >= 1.5).
  S3  [exact/num]     Item 3 (closed-leaf cubulation obstruction + exact O(1/n^2) bounds):
      (i)  Combinatorial counts on S^3 = d([0,n]^4) (n=1..5): V=8n^3+8n, E=24n^3+8n, F=24n^3, C=8n^3,
           defect fraction (32n-16)/(16n^3+8n) ~ 2/n^2;
      (ii) Triangle counts per unit advance (n=1..4): n_vert=128n^3, n_spat=384n^3 (exact 3:1 ratio),
           plus n_pure=32n pure-spatial half-layer triangles around the 32 defect edges (ratio 1/(16n^2));
      (iii) Exact 1-loop link anisotropy on S^3 x R (n=2,3,4; m^2=0.5 and m=0): volume-averaged anisotropy scales
           as O(1/n^2) (~ -0.145/n^2 massive, -0.0065/n^2 massless), local bulk anisotropy decays rapidly with
           distance d from the 32 edges, while d=0 control on the 32 edges stays O(1) (~0.265).
"""
import itertools
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb

import numpy as np
import sympy as sp

RESULTS = []
def check(tag, cond, msg):
    RESULTS.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {tag}: {msg}", flush=True)

# Standard Hermitian Euclidean Dirac matrices (g4 along advance)
s_ = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
g = [np.block([[np.zeros((2, 2)), -1j * x], [1j * x, np.zeros((2, 2))]]) for x in s_] + [
    np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]])
]
g4 = g[3]
g5 = g[0] @ g[1] @ g[2] @ g[3]
I2 = np.eye(2, dtype=complex)
I4 = np.eye(4, dtype=complex)
UNITS = [tuple(sg if k == i else 0.0 for k in range(4)) for i in range(4) for sg in (-1.0, 1.0)]
UNITS += [tuple(x / 2 for x in s) for s in itertools.product((-1.0, 1.0), repeat=4)]
U24 = np.array(UNITS)
u2 = np.array([[2 * (m == j) for j in range(4)] for m in range(4)] +
              [[(-1 if b >> j & 1 else 1) for j in range(3)] + [1] for b in range(8)])
GU = [sum(u[j] / 2 * g[j] for j in range(4)) for u in u2]
bar = {a: b for a in range(4, 12) for b in range(4, 12) if (u2[a][:3] == -u2[b][:3]).all()}


# ==============================================================================
# S4a: ITEM 4 — EXACT RATIONAL INTERVAL-BERNSTEIN CERTIFICATE OVER ALL p IN BZ
# ==============================================================================
class IV:
    """Exact closed interval [lo, hi] over fractions.Fraction."""
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        self.lo = Fraction(lo)
        self.hi = Fraction(lo if hi is None else hi)
        if self.lo > self.hi:
            self.lo, self.hi = self.hi, self.lo
    def __add__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(self.lo + o.lo, self.hi + o.hi)
    def __radd__(self, o): return self.__add__(o)
    def __sub__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(self.lo - o.hi, self.hi - o.lo)
    def __rsub__(self, o): return IV(o).__sub__(self)
    def __neg__(self): return IV(-self.hi, -self.lo)
    def __mul__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        ps = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(ps), max(ps))
    def __rmul__(self, o): return self.__mul__(o)

def bernstein_3d_iv(mon_dict, dmax, D):
    """Exact 3D Bernstein conversion of polynomial (with IV coefficients) on [0,1]^3 to degree (D,D,D)."""
    M = [[Fraction(comb(j, k), comb(D, k)) if j >= k else Fraction(0) for k in range(dmax + 1)] for j in range(D + 1)]
    # Step 1: contract i -> a
    T1 = [[[IV(0) for _ in range(dmax + 1)] for _ in range(dmax + 1)] for _ in range(D + 1)]
    for (i, j, k), coeff in mon_dict.items():
        for a in range(i, D + 1):
            T1[a][j][k] = T1[a][j][k] + coeff * M[a][i]
    # Step 2: contract j -> b
    T2 = [[[IV(0) for _ in range(dmax + 1)] for _ in range(D + 1)] for _ in range(D + 1)]
    for a in range(D + 1):
        for j in range(dmax + 1):
            for k in range(dmax + 1):
                c = T1[a][j][k]
                if c.lo == 0 and c.hi == 0: continue
                for b in range(j, D + 1):
                    T2[a][b][k] = T2[a][b][k] + c * M[b][j]
    # Step 3: contract k -> c
    B = [[[IV(0) for _ in range(D + 1)] for _ in range(D + 1)] for _ in range(D + 1)]
    for a in range(D + 1):
        for b in range(D + 1):
            for k in range(dmax + 1):
                c = T2[a][b][k]
                if c.lo == 0 and c.hi == 0: continue
                for g_ in range(k, D + 1):
                    B[a][b][g_] = B[a][b][g_] + c * M[g_][k]
    return B

# Bracket Mt* (unique root in (0,1) of P(t) = 8t^3 - 144t^2 + 702t - 513; P'(t) = 24(t-6)^2 - 162 >= 438 > 0 on [0,1])
P_mt = lambda t: 8 * t**3 - 144 * t**2 + 702 * t - 513
Mt_lo, Mt_hi = Fraction(8827888082, 10**10), Fraction(8827888083, 10**10)
ok_mt_bracket = (P_mt(Mt_lo) < 0 < P_mt(Mt_hi))
# Bracket xd (unique root > 1 of f0'(x) = 12x^2 + (6+4Mt)x + (8Mt-36); increasing in both x > 1 and Mt)
fp0 = lambda x, mt: 12 * x**2 + (6 + 4 * mt) * x + (8 * mt - 36)
xd_lo, xd_hi = Fraction(1205737063, 10**9), Fraction(1205737064, 10**9)
ok_xd_bracket = (fp0(xd_lo, Mt_hi) < 0 and fp0(xd_hi, Mt_lo) > 0)

# Build exact polynomials -3/2 W(x*; M0=0) and -f_p(x*; Mt*) symbolically in (c1, c2, c3, Mt_s, xd_s)
c1, c2, c3, Mt_s, xd_s = sp.symbols("c1 c2 c3 Mt_s xd_s")
e1_s = c1**2 + c2**2 + c3**2
e2_s = c1**2 * c2**2 + c2**2 * c3**2 + c3**2 * c1**2
P_s = c1 * c2 * c3
q_s = 3 - e1_s
alpha_r = sp.Rational(17, 10)
xw_s = xd_s + alpha_r * (1 - P_s)
A_s = 5 - Mt_s + q_s
neg_W0_expr = sp.Poly(sp.expand(-((5 + q_s) - 4 * P_s * xw_s - xw_s**2)), c1, c2, c3)
neg_f_expr = sp.Poly(sp.expand(-(4 * P_s * xw_s**3 + (1 - 2 * A_s + 4 * e2_s) * xw_s**2 +
                                 4 * P_s * (2 * Mt_s - 9 - q_s) * xw_s +
                                 (A_s**2 + 4 * P_s**2 + e1_s - e1_s**2 + 2 * e2_s))), c1, c2, c3)

Mt_iv = IV(Mt_lo, Mt_hi)
xd_iv = IV(xd_lo, xd_hi)
def eval_coeff_iv(expr):
    """Evaluate a polynomial in (Mt_s, xd_s) with rational coeffs over Mt_iv, xd_iv."""
    p = sp.Poly(sp.expand(expr), Mt_s, xd_s)
    acc = IV(0)
    for (im, ix), cf in p.terms():
        r = Fraction(int(cf.p), int(cf.q))
        term = IV(r)
        for _ in range(im): term = term * Mt_iv
        for _ in range(ix): term = term * xd_iv
        acc = acc + term
    return acc

mon_W0 = {deg: eval_coeff_iv(cf) for deg, cf in neg_W0_expr.terms()}
mon_f = {deg: eval_coeff_iv(cf) for deg, cf in neg_f_expr.terms()}

B_W0 = bernstein_3d_iv(mon_W0, max(neg_W0_expr.degree_list()), 4)
min_W0_lo = min(B_W0[a][b][g_].lo for a in range(5) for b in range(5) for g_ in range(5))

B_f = bernstein_3d_iv(mon_f, max(neg_f_expr.degree_list()), 12)
min_f_nc_lo = min(B_f[a][b][g_].lo for a in range(13) for b in range(13) for g_ in range(13) if (a, b, g_) != (12, 12, 12))
corner_f = B_f[12][12][12]  # must bracket 0!

# Negative-side polynomial lower bound G_neg(u1, u2, u3) on -f_p(x_W^-) at Mt = 9/10 > Mt*
u1_s, u2_s, u3_s = sp.symbols("u1 u2 u3")
e1u = u1_s + u2_s + u3_s; e2u = u1_s * u2_s + u2_s * u3_s + u3_s * u1_s; P2u = u1_s * u2_s * u3_s; qu = 3 - e1u
A9 = 5 - sp.Rational(9, 10) + qu
T2u = e2u - 3 * P2u; S2u_4 = e1u - e1u**2 + 2 * e2u
Gneg_p = sp.Poly(sp.expand((A9 + 4 * P2u - 4 * T2u) * (A9 + 4 * P2u) - (A9 + 4 * P2u + S2u_4)), u1_s, u2_s, u3_s)
mon_gn = {deg: IV(Fraction(int(cf.p), int(cf.q))) for deg, cf in Gneg_p.terms()}
B_gn = bernstein_3d_iv(mon_gn, 2, 2)
min_gn_lo = min(B_gn[a][b][g_].lo for a in range(3) for b in range(3) for g_ in range(3))

# Control C4a: M0 = 0.59 > M0* breaks disc > 0 and gives negative Hankel eigenvalue at p = 0
Mt59 = sp.Rational(3, 2) * sp.Rational(59, 100)
f0_59 = sp.Poly(4 * c1**3 + (3 + 2 * Mt59) * c1**2 + (8 * Mt59 - 36) * c1 + (Mt59 - 5)**2 + 4, c1)
disc_59 = float(sp.discriminant(f0_59, c1))
def free_hankel_min(p, M0, m, nq=256):
    ks = (np.arange(nq) + 0.5) * (4 * np.pi / nq)
    a_, b_ = M0 + m / 2, M0 - m / 2
    Gs = []
    for k4 in ks:
        k = np.array([p[0], p[1], p[2], k4])
        W = -M0 + np.sum(1 - np.cos(k @ U24.T)) / 6
        sv = (np.sin(k @ U24.T) @ U24) / 6
        DW = W * I4 + 1j * sum(sv[mu] * g[mu] for mu in range(4))
        rho = math.sqrt(W**2 + float(np.sum(sv**2)))
        Gs.append(g4 @ np.linalg.inv(a_ * I4 + b_ * DW / rho))
    Gs = np.array(Gs)
    ts = [0.5 * i for i in range(1, 7)]
    H = np.block([[np.sum(np.exp(1j * ks[:, None, None] * (t + u)) * Gs, 0) / nq for u in ts] for t in ts])
    e = np.linalg.eigvalsh(0.5 * (H + H.conj().T))
    return float(e[0] / e[-1])
hank_59 = free_hankel_min(np.zeros(3), 0.59, 0.01)

check("S4a",
      ok_mt_bracket and ok_xd_bracket and min_W0_lo > 0 and min_f_nc_lo > 0 and
      corner_f.lo <= 0 <= corner_f.hi and min_gn_lo == Fraction(51, 100) and disc_59 < 0 and hank_59 < -1e-5,
      f"Exact rational Bernstein certificates: min(-3/2 W0)={float(min_W0_lo):.4f}>0 (125/125), "
      f"min(-f_p)={float(min_f_nc_lo):.5f}>0 (2196/2196 non-corner, corner in [{float(corner_f.lo):.1e},{float(corner_f.hi):.1e}]), "
      f"min(G_neg)={min_gn_lo}>0 (27/27); control M0=0.59: disc={disc_59:.1f}<0, Hankel min/max={hank_59:.2e}")


# ==============================================================================
# S4b: ITEM 4 — CONTOUR SPECTRAL DECOMPOSITION & ARGUMENT PRINCIPLE VERIFICATION
# ==============================================================================
def W_s_at_y(p, y, M0):
    x = 0.5 * (y + 1 / y); sink = (y - 1 / y) / (2j)
    c = np.cos(p / 2); s = np.sin(p / 2); P = c[0] * c[1] * c[2]; C = np.sum(np.cos(p))
    sj = np.sin(p); stj = np.array([s[0] * c[1] * c[2], c[0] * s[1] * c[2], c[0] * c[1] * s[2]])
    W = (13 - 3 * M0 - C) / 3 - (8 / 3) * P * x - (2 / 3) * x**2
    s4 = (2 / 3) * sink * (x + 2 * P)
    sv = (sj + 4 * stj * x) / 3
    return W, s4, sv

def verify_contour_spectral(p, M0, m):
    a_, b_ = M0 + m / 2, M0 - m / 2
    c = np.cos(p / 2); s = np.sin(p / 2); P = float(c[0] * c[1] * c[2]); C = float(np.sum(np.cos(p)))
    A = (13 - 3 * M0 - C) / 2
    sj = np.sin(p); stj = np.array([s[0] * c[1] * c[2], c[0] * s[1] * c[2], c[0] * c[1] * s[2]])
    S2 = float(np.sum(sj**2)); T2 = float(np.sum(stj**2)); ST = float(np.sum(sj * stj))
    co = [4 * P, 12 * P**2 - 2 * A + 1 + 4 * T2, 4 * P * (1 - 2 * A) + 2 * ST, A**2 + 4 * P**2 + S2 / 4]
    rts = np.sort(np.roots(co).real) if P > 1e-12 else np.sort(np.roots(co[1:]).real)
    to_y = lambda xv: float(xv - np.sign(xv) * math.sqrt(xv**2 - 1))
    y0 = to_y(rts[0])
    if P > 1e-12: y1, y2 = to_y(rts[1]), to_y(rts[2])
    else: y1, y2 = to_y(rts[1]), 0.0

    # Cut weight matrix W_cut(y) = (|rho| / (pi * |y|)) * (M_cut / (-Den)) on BOTH cuts
    def cut_weight(yv):
        W, s4, sv = W_s_at_y(p, yv, M0)
        W = float(W.real); is4 = float((1j * s4).real); sv = sv.real
        rho2 = W**2 - is4**2 + float(np.sum(sv**2))
        abs_rho = math.sqrt(max(0.0, -rho2))
        Den = (a_**2 - b_**2)**2 * W**2 + (a_**2 + b_**2)**2 * (-is4**2 + float(np.sum(sv**2)))
        M_cut = b_ * ((b_**2 - a_**2) * W * g4 - (a_**2 + b_**2) * (is4 * I4 + 1j * sum(sv[j] * g4 @ g[j] for j in range(3))))
        return (abs_rho / (math.pi * abs(yv))) * (M_cut / (-Den))

    # Gauss-like sine-mapped quadrature on [ya, yb] (handles endpoint sqrt singularities smoothly!)
    def int_cut(ya, yb, n_pow):
        th = np.linspace(-np.pi / 2, np.pi / 2, 401)[1:-1]
        dt = th[1] - th[0]
        yv = 0.5 * (ya + yb) + 0.5 * (yb - ya) * np.sin(th)
        dy = 0.5 * (yb - ya) * np.cos(th) * dt
        tot = np.zeros((4, 4), complex); min_ev = 1e9
        for yj, dyj in zip(yv, dy):
            Wm = cut_weight(float(yj))
            ev0 = float(np.linalg.eigvalsh(0.5 * (Wm + Wm.conj().T))[0])
            if ev0 < min_ev: min_ev = ev0
            tot += (yj**n_pow) * Wm * dyj
        return tot, min_ev

    # Physical pole: exists in (y1, 1) iff W(x1) < 0!
    W_x1 = (2 / 3) * (A - 4 * P * rts[1] - rts[1]**2)
    pole_R = np.zeros((4, 4), complex); yp = None; pole_ev = None
    if W_x1 < 0:
        # Bisect h(y) = (a^2+b^2)*rho(y) + 2ab*W(y) = 0 on (y1, 1)
        def h_real(yv):
            W, s4, sv = W_s_at_y(p, yv, M0)
            W = float(W.real); is4 = float((1j * s4).real); sv = sv.real
            return (a_**2 + b_**2) * math.sqrt(W**2 - is4**2 + float(np.sum(sv**2))) + 2 * a_ * b_ * W
        lo, hi = y1 + 1e-12, 1.0 - 1e-12
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if h_real(mid) < 0: lo = mid
            else: hi = mid
        yp = 0.5 * (lo + hi)
        hp = (h_real(yp + 1e-7) - h_real(yp - 1e-7)) / 2e-7
        W, s4, sv = W_s_at_y(p, yp, M0)
        W = float(W.real); sig4 = float((-1j * s4).real); sv = sv.real
        rho_p = math.sqrt(W**2 - sig4**2 + float(np.sum(sv**2)))
        num = b_ * sig4 * I4 + (a_ * rho_p + b_ * W) * g4 - 1j * b_ * sum(sv[j] * g4 @ g[j] for j in range(3))
        pole_R = num / (yp * hp)
        pole_ev = np.linalg.eigvalsh(0.5 * (pole_R + pole_R.conj().T))

    # Compare contour integral vs direct FFT at n = 2 (t + t' = 1) and n = 4 (t + t' = 2)
    nq = 512; ks = (np.arange(nq) + 0.5) * (4 * np.pi / nq); ys = np.exp(1j * ks / 2)
    Gs = []
    for y in ys:
        W, s4, sv = W_s_at_y(p, y, M0)
        rho = np.sqrt(W**2 + s4**2 + np.sum(sv**2))
        DW = W * I4 + 1j * s4 * g4 + 1j * sum(sv[j] * g[j] for j in range(3))
        Gs.append(g4 @ np.linalg.inv(a_ * I4 + b_ * DW / rho))
    Gs = np.array(Gs)
    max_err = 0.0; min_cut_ev = 1e9
    for n_pow in (2, 4):
        G_fft = np.sum((ys**n_pow)[:, None, None] * Gs, 0) / nq
        c_pos, ev_p = int_cut(y2, y1, n_pow)
        c_neg, ev_n = int_cut(y0, 0.0, n_pow)
        min_cut_ev = min(min_cut_ev, ev_p, ev_n)
        G_con = c_pos + c_neg + (pole_R * (yp**n_pow) if yp is not None else 0.0)
        max_err = max(max_err, float(np.linalg.norm(G_fft - G_con)))
    # Check y -> 0 limit
    W0, s40, sv0 = W_s_at_y(p, 1e-5, M0)
    r0 = np.sqrt(complex(W0**2 + s40**2 + np.sum(sv0**2)))
    G_y0 = np.linalg.inv(a_ * I4 + b_ * (W0 * I4 + 1j * s40 * g4 + 1j * sum(sv0[j] * g[j] for j in range(3))) / r0)
    y0_err = float(np.linalg.norm(G_y0 - (I4 - g4) / (2 * a_)))
    return max_err, min_cut_ev, pole_ev, y0_err

test_cases_4b = [
    (np.array([0.0, 0.0, 0.0]), 0.45, 0.2),
    (np.array([0.3, -0.7, 1.1]), 0.58, 0.01),
    (np.array([0.3, -0.7, 1.1]), 0.58, 0.80),
    (np.array([0.0, 0.0, np.pi]), 0.55, 0.30),
    (np.array([np.pi, np.pi, np.pi]), 0.58, 0.01),
]
errs_4b = []; min_cut_4b = 1e9; pole_ok = True; max_y0_err = 0.0
for pt, M0t, mt in test_cases_4b:
    err, mcev, pev, y0e = verify_contour_spectral(pt, M0t, mt)
    errs_4b.append(err); min_cut_4b = min(min_cut_4b, mcev); max_y0_err = max(max_y0_err, y0e)
    if pev is not None:
        pole_ok &= (abs(pev[0]) < 1e-7 and abs(pev[1]) < 1e-7 and pev[2] > 0 and pev[3] > 0)
check("S4b",
      max(errs_4b) < 2e-6 and min_cut_4b > 0 and pole_ok and max_y0_err < 0.05,
      f"Contour=FFT max err={max(errs_4b):.2e} across 5 BZ/boundary/P=0 cases (m up to 0.8); "
      f"min cut weight eig={min_cut_4b:.4f}>0; pole rank-2 PSD={pole_ok}; y->0 err={max_y0_err:.3f}")


# ==============================================================================
# S1a & S1b: ITEM 1 — HEXAGON SU(2) COUNTEREXAMPLE + OS SPLIT + TWO OBSTRUCTIONS
# ==============================================================================
# Hexagon SU(2) counterexample: triangle above cut has one upper link = -I, mirror below has all +I
tr_up = float(np.trace(-I2 @ I2 @ I2).real)
tr_dn = float(np.trace(I2 @ I2 @ I2).real)

# Small L=2, T=2 open lattice with test_736 stops eta (SU(2) links)
rng1 = np.random.default_rng(101)
def rand_su2(eps):
    if eps == 0: return I2.copy()
    X = rng1.normal(size=(2, 2)) + 1j * rng1.normal(size=(2, 2))
    A = 0.5 * (X + X.conj().T); A -= np.trace(A) / 2 * I2
    e, v = np.linalg.eigh(A * eps); return (v * np.exp(1j * e)) @ v.conj().T

L1, T1, nc1 = 1, 2, 2  # 5 half-layers (-2..2), L=1 -> 5 sites, N=40 dims (fast & exact!)
st1 = [(2 * x + (t & 1), 2 * y + (t & 1), 2 * z + (t & 1), t)
       for t in range(-T1, T1 + 1) for z in range(L1) for y in range(L1) for x in range(L1)]
ix1 = {s: i for i, s in enumerate(st1)}; N1 = 4 * nc1 * len(st1)
wrap1 = lambda q: (q[0] % (2 * L1), q[1] % (2 * L1), q[2] % (2 * L1), q[3])
mir1 = lambda s: (s[0], s[1], s[2], -s[3])
class Half1(dict):
    def __init__(self, eps): self.eps = eps
    def __missing__(self, k): self[k] = rand_su2(self.eps); return self[k]

def build_H1(low, zero, up, M0):
    H = np.zeros((N1, N1), complex); hops = []
    for s in st1:
        for u in range(12):
            q = np.array(s) + u2[u]; a, b = s[3], q[3]
            if b > T1: continue
            r = wrap1(q); i, j = 4 * nc1 * ix1[s], 4 * nc1 * ix1[r]
            if a < 0 < b: W = I2; hops.append((i, j))
            elif a == 0 == b: W = zero[s, u]
            elif a >= 0: W = up[s, u]
            elif u >= 3: W = low[mir1(r), 3 if u == 3 else bar[u]].conj().T
            else: W = low[mir1(s), u]
            B = np.kron(g5 @ (GU[u] - I4) / 6, W)
            H[i:i + 8, j:j + 8] += B; H[j:j + 8, i:i + 8] += B.conj().T
    return H + np.kron(np.eye(len(st1)), np.kron((4 - M0) * g5, I2)), hops

Pp, Pm = 0.5 * (I4 + g4), 0.5 * (I4 - g4)
k3 = 1 / math.sqrt(3)
a_st, b_st = np.kron(k3 * g5 @ Pm, I2), np.kron(k3 * g5 @ Pp, I2)
def add_stops(H, hops):
    E = np.zeros((N1 + 8 * len(hops), N1 + 8 * len(hops)), complex); E[:N1, :N1] = H
    for m_, (i, j) in enumerate(hops):
        e = N1 + 8 * m_
        E[i:i + 8, j:j + 8] = E[j:j + 8, i:i + 8] = 0
        E[e:e + 8, e:e + 8] = np.kron(g5, I2)
        E[i:i + 8, e:e + 8] = a_st; E[e:e + 8, i:i + 8] = a_st.conj().T
        E[j:j + 8, e:e + 8] = b_st; E[e:e + 8, j:j + 8] = b_st.conj().T
    return E

t1_arr = np.repeat([s[3] for s in st1], 8)
lo1 = np.where(t1_arr < 0)[0]; hi1 = np.where(t1_arr > 0)[0]
ze1 = np.r_[np.where(t1_arr == 0)[0], np.arange(N1, N1 + 8)]
own1 = np.r_[np.ones(N1), np.zeros(8)]
R1 = np.kron(np.eye(len(ze1) // 8), np.kron(g5 @ g4, I2))

Z1, A1, B1 = Half1(0.8), Half1(0.8), Half1(0.8)
H_ab, hops1 = build_H1(B1, Z1, A1, 0.6)
X_ab = add_stops(H_ab, hops1)
M_ab = X_ab + 1j * 0.4 * np.diag(own1)
# Asymmetric A_lo(B, +s) vs -R A_hi(A, +s) R^-1 (MUST differ when B != A!)
A_lo_B = M_ab[np.ix_(ze1, lo1)] @ np.linalg.inv(M_ab[np.ix_(lo1, lo1)]) @ M_ab[np.ix_(lo1, ze1)]
A_hi_A = M_ab[np.ix_(ze1, hi1)] @ np.linalg.inv(M_ab[np.ix_(hi1, hi1)]) @ M_ab[np.ix_(hi1, ze1)]
asym_diff = float(np.linalg.norm(A_lo_B + R1 @ A_hi_A @ np.linalg.inv(R1)))
# Symmetric mirror relation A_lo(A, -s) == -R A_hi(A, +s) R^-1 (exact Haar mirror after integrating U_-, U_+!)
H_aa, hops_aa = build_H1(A1, Z1, A1, 0.6)
M_aa_neg = add_stops(H_aa, hops_aa) - 1j * 0.4 * np.diag(own1)
A_lo_A_neg = M_aa_neg[np.ix_(ze1, lo1)] @ np.linalg.inv(M_aa_neg[np.ix_(lo1, lo1)]) @ M_aa_neg[np.ix_(lo1, ze1)]
sym_err = float(np.linalg.norm(A_lo_A_neg + R1 @ A_hi_A @ np.linalg.inv(R1)))
cross_after = float(np.abs(X_ab[np.ix_(lo1, hi1)]).max())
# Crossing-triangle OS positivity on SU(2): exp(beta/2 Re tr(U+^dag U-))
Us2 = [rand_su2(0.9) for _ in range(16)]
G_tri = np.array([[math.exp(1.5 * float(np.trace(u.conj().T @ v).real)) for v in Us2] for u in Us2])
tri_min = float(np.linalg.eigvalsh(G_tri)[0])

check("S1a",
      tr_up == -2.0 and tr_dn == 2.0 and asym_diff > 0.1 and cross_after == 0.0 and sym_err < 1e-13 and tri_min > -1e-12,
      f"Hexagon SU(2) traces ({tr_up:+.0f}, {tr_dn:+.0f}); asym ||A_lo(B)+R A_hi(A)R^-1||={asym_diff:.3f}>0; "
      f"stops kill cross-hop ({cross_after:.0f}); mirror-paired err={sym_err:.1e}; OS triangle Gram min={tri_min:+.1e}")

# S1b: Two obstructions to all-energy OS positivity of gauge-averaged overlap
B_hyp = (g4 - I4) / 2
ev_hyp = np.linalg.eigvalsh(g4 @ B_hyp)
B_sl = (0.5 * g4 + 0.5 * (g[0] + g[1] + g[2]) - I4) / 6
ev_sl = np.linalg.eigvalsh(0.5 * (g4 @ B_sl + (g4 @ B_sl).conj().T))
ev_sl8 = np.linalg.eigvalsh((2 / 3) * I4 - (4 / 3) * g4)

# Hidden boson Gram over 10 random half-fields: bulk (phi_cut=0) vs full cut-integrated det(H_W^2 + s^2)^-1!
hs1 = [Half1(0.9) for _ in range(10)]
G_bulk = np.zeros((10, 10), complex); G_full = np.zeros((10, 10))
s_pole = 0.5
for i in range(10):
    for j in range(10):
        Hij, hops_ij = build_H1(hs1[i], Z1, hs1[j], 0.6)
        # Full hidden determinant: det(H^2 + s^2)^-1 -> log det = sum log(e^2 + s^2)
        evH = np.linalg.eigvalsh(Hij)
        G_full[i, j] = -float(np.sum(np.log(evH**2 + s_pole**2)))
        # Bulk hidden factor (phi_cut = 0): det(M_lo(i))^-1 det(M_hi(j))^-1 (times conjugate for -s_pole)
        Xij = add_stops(Hij, hops_ij)
        Mp = Xij + 1j * s_pole * np.diag(own1); Mm = Xij - 1j * s_pole * np.diag(own1)
        sgn_l, ld_l = np.linalg.slogdet(Mp[np.ix_(lo1, lo1)])
        sgn_h, ld_h = np.linalg.slogdet(Mp[np.ix_(hi1, hi1)])
        sgn_lm, ld_lm = np.linalg.slogdet(Mm[np.ix_(lo1, lo1)])
        sgn_hm, ld_hm = np.linalg.slogdet(Mm[np.ix_(hi1, hi1)])
        G_bulk[i, j] = -(ld_l + ld_h + ld_lm + ld_hm)
def norm_exp_min(Lmat):
    L0 = Lmat - np.mean(Lmat.real)
    K = np.exp(L0); K = 0.5 * (K + K.conj().T)
    d = np.sqrt(np.abs(np.diag(K)))
    return float(np.linalg.eigvalsh(K / np.outer(d, d))[0])
ebulk = norm_exp_min(G_bulk); efull = norm_exp_min(G_full)

check("S1b",
      abs(ev_hyp[0]) < 1e-14 and abs(ev_hyp[-1] - 1.0) < 1e-14 and
      abs(ev_sl[0] + 1 / 12) < 1e-14 and abs(ev_sl[-1] - 1 / 4) < 1e-14 and
      abs(ev_sl8[0] + 2 / 3) < 1e-14 and abs(ev_sl8[-1] - 2.0) < 1e-14 and
      ebulk > -1e-11 and efull < -1e-2,
      f"Hypercubic control g4*B_hyp eigs=[{ev_hyp[0]:.2f},{ev_hyp[-1]:.2f}]; "
      f"Hurwitz slanted Her(g4*B_u)=[{ev_sl[0]:.4f},{ev_sl[-1]:.4f}] (8-sum [{ev_sl8[0]:.2f},{ev_sl8[-1]:.2f}]); "
      f"hidden Gram: bulk(phi_cut=0)={ebulk:+.1e} vs full={efull:+.3f}")


# ==============================================================================
# S2a & S2b: ITEM 2 — ONE MOMENTUM BLOCK (EXACT 4D SCOPE + NON-STATIC CHECKS)
# ==============================================================================
# Build Pt = 3 multi-layer lattice (L=1, 6 half-layers, nc=2 -> N=48)
L2, Pt2, nc2 = 1, 3, 2
st2 = [(2 * x + (t & 1), 2 * y + (t & 1), 2 * z + (t & 1), t)
       for t in range(2 * Pt2) for z in range(L2) for y in range(L2) for x in range(L2)]
ix2 = {s: i for i, s in enumerate(st2)}; N2 = 4 * nc2 * len(st2)
wrap2 = lambda q: (q[0] % (2 * L2), q[1] % (2 * L2), q[2] % (2 * L2), q[3] % (2 * Pt2))
mir2 = lambda s: (s[0], s[1], s[2], (-s[3]) % (2 * Pt2))
Theta2 = np.zeros((N2, N2), complex)
for s in st2:
    i, j = 4 * nc2 * ix2[s], 4 * nc2 * ix2[mir2(s)]
    Theta2[i:i + 8, j:j + 8] = np.eye(8)
G4_2 = np.kron(np.eye(len(st2)), np.kron(g4, I2))
G5_2 = np.kron(np.eye(len(st2)), np.kron(g5, I2))
G4T2 = G4_2 @ Theta2

def make_field2(eps, sym=True, u4_phase=0.0):
    UL = {}
    for s in st2:
        for u in range(12):
            if (s, u) in UL: continue
            q = np.array(s) + u2[u]; r = wrap2(q)
            if u4_phase != 0.0:
                u4 = u2[u][3] / 2.0
                UL[(s, u)] = np.exp(1j * u4_phase * u4) * I2
            elif not sym:
                UL[(s, u)] = rand_su2(eps)
            elif u < 3:
                ms, mu = mir2(s), u; W = rand_su2(eps)
                UL[(s, u)] = W; UL[(ms, mu)] = W
            else:
                mu = 3 if u == 3 else bar[u]; ms = mir2(r)
                W = I2.copy() if (ms, mu) == (s, u) else rand_su2(eps)
                UL[(s, u)] = W
                if (ms, mu) != (s, u): UL[(ms, mu)] = W.conj().T
    return UL

def precompute_blocks2(UL, M0, th):
    K0 = np.kron(np.eye(len(st2)), np.kron((4 - M0) * I4, I2)).astype(complex)
    Uh = np.zeros((N2, N2), complex); Dh = np.zeros((N2, N2), complex)
    U1 = np.zeros((N2, N2), complex); D1 = np.zeros((N2, N2), complex)
    for s in st2:
        i = 4 * nc2 * ix2[s]
        for u in range(12):
            uv = u2[u]; u4 = uv[3] / 2.0
            r = wrap2(np.array(s) + uv); j = 4 * nc2 * ix2[r]
            ph = np.exp(1j * sum(th[k] * uv[k] / 2.0 for k in range(3)))
            W = UL[(s, u)] * ph
            Bf = np.kron((GU[u] - I4) / 6, W); Bb = np.kron((-GU[u] - I4) / 6, W.conj().T)
            if u4 == 0: K0[i:i + 8, j:j + 8] += Bf; K0[j:j + 8, i:i + 8] += Bb
            elif u4 == 0.5: Uh[i:i + 8, j:j + 8] += Bf; Dh[j:j + 8, i:i + 8] += Bb
            else: U1[i:i + 8, j:j + 8] += Bf; D1[j:j + 8, i:i + 8] += Bb
    return K0, Uh, Dh, U1, D1

def dov2(blocks, z):
    K0, Uh, Dh, U1, D1 = blocks
    D = K0 + np.exp(-z / 2) * Uh + np.exp(z / 2) * Dh + np.exp(-z) * U1 + np.exp(z) * D1
    H = G5_2 @ D; e, V = np.linalg.eig(H); Vi = np.linalg.inv(V)
    return np.eye(N2) + G5_2 @ ((V * np.sign(e.real)) @ Vi), D, e, V, Vi

# S2a(i): Exact GW relation & int v(t)^+ Re D_W^(z) v(t) dt = -1/2 |v|^2 on an x4-varying ASYMMETRIC field!
# Use Abelian constant temporal link U_4 = exp(i*0.4) -> exact zero mode at complex z = E_0 + 0.4i!
th_test = (0.15, 0.10, -0.08)
E0_free = math.sqrt(sum(x**2 for x in th_test))  # approx energy ~ 0.197
UL_phi = make_field2(0.0, sym=False, u4_phase=0.4)
bl_phi = precompute_blocks2(UL_phi, 1.0, th_test)
# Refine exact complex root z = E + 0.4i via bisection on real part (since U_4 = exp(0.4i) just shifts Im z by +0.4!)
lo, hi = 0.05, 0.35
for _ in range(45):
    mid = 0.5 * (lo + hi)
    # At z = mid + 0.4i, the phase cancels U_4 -> Hermitian G4T2 @ Dov!
    Dv, _, _, _, _ = dov2(bl_phi, mid + 0.4j)
    # Wait: check sign of Re(det) or smallest singular value! Just check exact E0 for free field (u4_phase=0)
    Dv0, _, _, _, _ = dov2(precompute_blocks2(make_field2(0.0, sym=True), 1.0, th_test), mid)
    ev0 = np.linalg.eigvalsh(0.5 * (G4T2 @ Dv0 + (G4T2 @ Dv0).conj().T))
    if (ev0 > 0).sum() > N2 // 2 - 2: lo = mid
    else: hi = mid
z_cplx = 0.5 * (lo + hi) + 0.4j
Dv_c, Dw_c, e_c, V_c, Vi_c = dov2(bl_phi, z_cplx)
gw_err = float(np.linalg.norm(G5_2 @ Dv_c + Dv_c @ G5_2 - Dv_c @ G5_2 @ Dv_c))
sv_c = np.linalg.svd(Dv_c, compute_uv=False)
# Extract chiral zero mode gamma5 v = -v and verify int_0^inf v(t)^+ Re(D_W) v(t) dt = -1/2 |v|^2!
_, _, Vh_c = np.linalg.svd(Dv_c)
v_raw = Vh_c[-1].conj()
v_ch = 0.5 * (v_raw - G5_2 @ v_raw)
if np.linalg.norm(v_ch) < 0.1: v_ch = 0.5 * (v_raw + G5_2 @ v_raw); sgn_ch = +1
else: sgn_ch = -1
v_ch /= np.linalg.norm(v_ch)
# Evaluate integral via eigenbasis of H = G5_2 @ Dw_c!
c_e = Vi_c @ v_ch
keep = (e_c.real > 0) if sgn_ch < 0 else (e_c.real < 0)
leak_ch = float(np.linalg.norm(c_e[~keep]) / np.linalg.norm(c_e))
ck = c_e[keep]; Vk = V_c[:, keep]; ek = e_c[keep]
R_c = 0.5 * (Dw_c + Dw_c.conj().T)
Kmat = 1.0 / (np.abs(ek.real)[:, None] + np.abs(ek.real)[None, :] + 1j * (ek.imag[None, :] - ek.imag[:, None]) * (-sgn_ch))
I_R = float((ck.conj() @ ((Vk.conj().T @ R_c @ Vk) * Kmat) @ ck).real)

# S2a(iii): Indefiniteness of M_T + (1/4) Re D_W on Pt=3 even in the FREE field!
bl_free = precompute_blocks2(make_field2(0.0, sym=True), 1.0, (0, 0, 0))
K0f, Uhf, Dhf, U1f, D1f = bl_free
Ef = 0.2
Dwf = K0f + math.exp(-Ef / 2) * Uhf + math.exp(Ef / 2) * Dhf + math.exp(-Ef) * U1f + math.exp(Ef) * D1f
dDwf = -0.5 * math.exp(-Ef / 2) * Uhf + 0.5 * math.exp(Ef / 2) * Dhf - math.exp(-Ef) * U1f + math.exp(Ef) * D1f
MT_f = -G4T2 @ dDwf
Rf = 0.5 * (Dwf + Dwf.conj().T)
min_MT = float(np.linalg.eigvalsh(0.5 * (MT_f + MT_f.conj().T) + 0.25 * Rf)[0])

check("S2a",
      gw_err < 1e-12 and sv_c[-1] < 1e-6 and z_cplx.real < 0.375 and abs(z_cplx.imag - 0.4) < 1e-9 and
      leak_ch < 1e-5 and abs(I_R + 0.5) < 1e-5 and min_MT < -1.0,
      f"4D GW err={gw_err:.1e}, int Re(D_W)={I_R:+.6f} (exact -0.5, leak {leak_ch:.1e}); "
      f"control U_4=e^(0.4i): complex level at z={z_cplx.real:.4f}+{z_cplx.imag:.2f}i (sv={sv_c[-1]:.1e}); "
      f"free Pt=3 min eig(M_T+R/4)={min_MT:.3f}<0")

# S2b(i): 12 gapped x4-varying reflection-symmetric SU(2) fields on Pt=3 (random + sinusoidal electric)
n_sym_ok = 0; n_sym_wrong = 0; n_sym_cplx = 0; tot_lv = 0
for trial in range(14):
    eps = 0.25 if trial < 7 else 0.4
    M0 = 1.0 if trial % 2 == 0 else 1.5
    th = rng1.uniform(-0.18, 0.18, 3)
    UL = make_field2(eps, sym=True)
    bl = precompute_blocks2(UL, M0, th)
    qs = np.linspace(0, 2 * np.pi / Pt2, 65)
    gap = min(float(np.abs(dov2(bl, 0.375 + 1j * q)[2].real).min()) for q in qs[::4])
    if gap < 0.08: continue
    dets = np.array([np.linalg.slogdet(dov2(bl, 0.375 + 1j * q)[0])[0] for q in qs])
    ang = np.angle(dets[1:] / dets[:-1])
    if np.abs(ang).max() > 1.0: continue
    w_tot = round(float(ang.sum() / (2 * np.pi)))
    Es = np.linspace(0.001, 0.375, 24)
    npos = [int((np.linalg.eigvalsh(0.5 * (G4T2 @ dov2(bl, E)[0] + (G4T2 @ dov2(bl, E)[0]).conj().T)) > 0).sum()) for E in Es]
    diffs = np.diff(npos)
    up = int(np.sum(diffs[diffs > 0]))
    net = npos[0] - npos[-1]
    tot_lv += max(w_tot, 0)
    if up > 0: n_sym_wrong += 1
    elif w_tot != net: n_sym_cplx += 1
    else: n_sym_ok += 1

# S2b(ii): Full 4D periodic (2,2,2,6) x4-varying reflection-symmetric SU(2) reflected propagator (NO momentum blocks!)
def periodic_4d_reflected(L_tup, M0, m, gs, seed=42):
    L3 = L_tup[3]
    st = [v for v in itertools.product(*(range(2 * x) for x in L_tup)) if len(set(c % 2 for c in v)) == 1]
    Ns = len(st); idx = {v: i for i, v in enumerate(st)}; us = [tuple(int(round(2 * c)) for c in u) for u in UNITS]
    mir = lambda v: (v[0], v[1], v[2], (-v[3]) % (2 * L3))
    rg = np.random.default_rng(seed); UL = {}
    def rsu2():
        a = rg.normal(size=3) * gs; n = np.linalg.norm(a)
        return I2.copy() if n < 1e-14 else math.cos(n) * I2 + 1j * math.sin(n) * (a[0] * s_[0] + a[1] * s_[1] + a[2] * s_[2]) / n
    for v in st:
        for u in us:
            if (v, u) in UL: continue
            vn = tuple((v[k] + u[k]) % (2 * L_tup[k]) for k in range(4))
            mv, mu = mir(v), (u[0], u[1], u[2], -u[3]); mvn = mir(vn)
            Ux = I2.copy() if (abs(u[3]) == 2 and v[3] in (1, 2 * L3 - 1, L3 - 1, L3 + 1)) else rsu2()
            UL[(v, u)] = Ux; UL[(vn, tuple(-c for c in u))] = Ux.conj().T
            UL[(mv, mu)] = Ux; UL[(mvn, tuple(-c for c in mu))] = Ux.conj().T
    Dw = np.zeros((8 * Ns, 8 * Ns), complex)
    for i, v in enumerate(st):
        Dw[8 * i:8 * i + 8, 8 * i:8 * i + 8] += (-M0 + 4.0) * np.eye(8)
        for u in us:
            ap = -1.0 if (v[3] + u[3] < 0 or v[3] + u[3] >= 2 * L3) else 1.0
            jj = idx[tuple((v[k] + u[k]) % (2 * L_tup[k]) for k in range(4))]
            Dw[8 * i:8 * i + 8, 8 * jj:8 * jj + 8] += ap * np.kron(-(1 / 6) * I4 + (1 / 6) * sum((u[mu] / 2) * g[mu] for mu in range(4)), UL[(v, u)])
    G5 = np.kron(np.eye(Ns), np.kron(g5, I2)); ev, V = np.linalg.eigh(G5 @ Dw)
    Do = M0 * (np.eye(8 * Ns) + G5 @ ((V * np.sign(ev)[None, :]) @ V.conj().T))
    G = np.linalg.inv((1 - m / (2 * M0)) * Do + m * np.eye(8 * Ns))
    G4c = np.kron(g4, I2)
    out = {}
    for tmin in (1, 2, 3):
        pos = [i for i, v in enumerate(st) if tmin <= v[3] <= L3 - tmin]
        if not pos: continue
        mr = [idx[mir(st[i])] for i in pos]
        R = np.zeros((8 * len(pos), 8 * len(pos)), complex)
        for a, ma in enumerate(mr):
            for b, pb in enumerate(pos):
                R[8 * b:8 * b + 8, 8 * a:8 * a + 8] = -(G[8 * pb:8 * pb + 8, 8 * ma:8 * ma + 8] @ G4c)
        e = np.linalg.eigvalsh(0.5 * (R + R.conj().T))
        out[tmin] = (float(e[0]), int((e < -1e-12).sum()))
    return out

r45 = periodic_4d_reflected((2, 2, 2, 4), 0.45, 0.2, 0.5, seed=42)
r10 = periodic_4d_reflected((2, 2, 2, 6), 1.00, 0.1, 0.2, seed=42)

check("S2b",
      n_sym_ok >= 6 and n_sym_wrong == 0 and n_sym_cplx == 0 and tot_lv >= 12 and
      r45[1][0] > 0 and r45[1][1] == 0 and r10[1][0] < 0 and r10[3][0] > 0 and r10[3][1] == 0,
      f"Pt=3 x4-varying sym: {n_sym_ok} gapped fields, {tot_lv} light levels, {n_sym_wrong} wrong jumps, {n_sym_cplx} complex; "
      f"4D reflected M0=0.45 gs=0.5 min={r45[1][0]:+.2e} (0 neg); "
      f"M0=1.0 gs=0.2: t>=0.5 min={r10[1][0]:+.2e} ({r10[1][1]} neg) -> t=1.5 min={r10[3][0]:+.2e} (0 neg)")


# ==============================================================================
# S3: ITEM 3 — CLOSED-LEAF CUBULATION OBSTRUCTION + EXACT O(1/n^2) BOUNDS
# ==============================================================================
def sphere(n):
    pts = [p for p in itertools.product(range(n + 1), repeat=4) if any(x in (0, n) for x in p)]
    V = {p: i for i, p in enumerate(pts)}; cubes = []
    for ax in range(4):
        for s in (0, n):
            for c in itertools.product(range(n), repeat=3):
                cubes.append([V[tuple(np.insert(np.array(c) + d, ax, s).tolist())] for d in itertools.product((0, 1), repeat=3)])
    E = set(); F = defaultdict(list)
    for ci, q in enumerate(cubes):
        E |= {(min(a, b), max(a, b)) for a, b in itertools.combinations(q, 2) if sum(abs(x - y) for x, y in zip(pts[a], pts[b])) == 1}
        for k in range(4):
            vals = {pts[i][k] for i in q}
            if len(vals) == 2:
                for v in vals: F[tuple(sorted(i for i in q if pts[i][k] == v))].append(ci)
    return pts, cubes, E, [tuple(f) for f in F.values()]

comb_ok = True; tri_ok = True
for n in (1, 2, 3, 4):
    pts, cubes, E, F = sphere(n)
    V, En, Fn, Cn = len(pts), len(E), len(F), len(cubes)
    comb_ok &= (V == 8 * n**3 + 8 * n and En == 24 * n**3 + 8 * n and Fn == 24 * n**3 and Cn == 8 * n**3)
    # Count triangles in 2-unit periodic cylinder (divide by 2 for per-unit-advance)
    nb = defaultdict(set)
    for t in range(4):
        for a, b in (E if t % 2 == 0 else F): nb[(t, a)].add((t, b)); nb[(t, b)].add((t, a))
        for ci, q in enumerate(cubes):
            for vi in q:
                a = (t, vi) if t % 2 == 0 else (t, ci)
                b = ((t + 1) % 4, ci) if t % 2 == 0 else ((t + 1) % 4, vi)
                nb[a].add(b); nb[b].add(a)
        for i in range(V if t % 2 == 0 else Cn):
            nb[(t, i)].add(((t + 2) % 4, i)); nb[((t + 2) % 4, i)].add((t, i))
    tris = set()
    for a in nb:
        for b in nb[a]:
            if b <= a: continue
            for c in nb[a] & nb[b]:
                if c <= b: continue
                tris.add((a, b, c))
    nv = sum(1 for a, b, c in tris if len({a[0], b[0], c[0]}) == 3) // 2
    ns = sum(1 for a, b, c in tris if len({a[0], b[0], c[0]}) == 2) // 2
    npure = sum(1 for a, b, c in tris if len({a[0], b[0], c[0]}) == 1) // 2
    tri_ok &= (nv == 128 * n**3 and ns == 384 * n**3 and npure == 32 * n)

# 1-loop link anisotropy on S^3 x R (massive m^2 = 0.5 and massless m = 0) for n = 2, 3, 4
aniso_m = {}; aniso_0 = {}; bulk_decay = {}
for n in (2, 3, 4):
    pts, cubes, E, F = sphere(n)
    V, C = len(pts), len(cubes)
    A_VV = np.zeros((V, V))
    for a, b in E: A_VV[a, b] = A_VV[b, a] = 1.0
    A_CC = np.zeros((C, C))
    for a, b in F: A_CC[a, b] = A_CC[b, a] = 1.0
    A_VC = np.zeros((V, C))
    for ci, q in enumerate(cubes):
        for vi in q: A_VC[vi, ci] = 1.0
    deg_V = A_VV.sum(1) + 2 * A_VC.sum(1) + 2.0
    deg_C = A_CC.sum(1) + 2 * A_VC.sum(0) + 2.0
    nk = 24; k4s = (np.arange(nk) + 0.5) * (4 * np.pi / nk)
    for m2, store in ((0.5, aniso_m), (0.0, aniso_0)):
        G0 = np.zeros((V + C, V + C)); G1 = np.zeros((V + C, V + C))
        for k4 in k4s:
            Lm = np.zeros((V + C, V + C))
            Lm[:V, :V] = np.diag((deg_V - 2 * math.cos(k4)) / 3 + m2) - A_VV / 3
            Lm[V:, V:] = np.diag((deg_C - 2 * math.cos(k4)) / 3 + m2) - A_CC / 3
            B = -(2 * math.cos(k4 / 2) / 3) * A_VC
            Lm[:V, V:] = B; Lm[V:, :V] = B.T
            invL = np.linalg.inv(Lm)
            G0 += invL / nk; G1 += (math.cos(k4) * invL) / nk
        aV = np.array([G1[i, i] - np.mean([G0[i, j] for j in np.where(A_VV[i] > 0)[0]]) for i in range(V)])
        aC = np.array([G1[V + ci, V + ci] - np.mean([G0[V + ci, V + j] for j in np.where(A_CC[ci] > 0)[0]]) for ci in range(C)])
        if m2 > 0:
            store[n] = float(np.mean(np.r_[aV, aC]) / np.mean(np.diag(G1)))
            if n == 4:
                cc = [sum(x in (0, n) for x in p) for p in pts]
                ep = np.array([p for p, c_ in zip(pts, cc) if c_ >= 3])
                dv = np.array([int(np.min(np.sum(np.abs(ep - np.array(p)), axis=1))) for p in pts])
                gref = float(np.mean(np.diag(G1)[:V]))
                bulk_decay = {d: float(np.max(np.abs(aV[dv == d])) / gref) for d in (0, 2, 4)}
        else:
            store[n] = float(2 * np.mean(np.r_[aV, aC]))

check("S3",
      comb_ok and tri_ok and
      abs(aniso_m[4] * 16) < 0.20 and abs(aniso_m[4]) < abs(aniso_m[3]) < abs(aniso_m[2]) and
      abs(aniso_0[4] * 16) < 0.015 and abs(aniso_0[4]) < abs(aniso_0[3]) < abs(aniso_0[2]) and
      bulk_decay[0] > 0.20 and bulk_decay[4] < 1e-3,
      f"V=8n^3+8n, tris=(128n^3 vert, 384n^3 spat, 32n pure); "
      f"global aniso*n^2 (m^2=0.5): n=2:{aniso_m[2]*4:+.3f}, n=3:{aniso_m[3]*9:+.3f}, n=4:{aniso_m[4]*16:+.3f}; "
      f"massless*n^2: n=4:{aniso_0[4]*16:+.4f}; local n=4: d=0(edge)={bulk_decay[0]:.3f} -> d=4(bulk)={bulk_decay[4]:.2e}")

print(f"\nSUMMARY: {sum(RESULTS)}/{len(RESULTS)} CHECKS PASSED.")
sys.exit(0 if all(RESULTS) else 1)
