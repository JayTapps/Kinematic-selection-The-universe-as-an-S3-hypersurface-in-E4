#!/usr/bin/env python3
r"""test_718 -- filed from F3_P10's f3_checks, whose result numbers it uses.


f3_checks -- WHY PROBABILITY IS A SQUARE, HOW MANY KINDS OF PARTICLE A CLOSED LEAF ALLOWS, AND THE SPEED LIMIT OF GRAVITY'S ENTANGLEMENT

For draft F3 (with P10). Checks written before the first run; the number in P8 was found by a scratch calculation first.
Second version: P9 widened from two equal balls to any two, P8 compared with the paper's six-figure value, and P1b, P12, C1b and
the random starts of P7 added.

  P1 [exhaustive] A chain of 7 positions of the leaf with 5 values each, nearest-neighbour weights with a random real potential,
     mirror-symmetric about the middle. Every one of the 5^7 histories is summed. Given the middle value the two halves are
     independent. For random COMPLEX functionals F of the lower half, the weight of the middle value with F below and its
     mirror image above is |psi_F(q)|^2, psi_F(q) = E[F | q] sqrt(nu(q)), and its sum is the reconstruction's norm.
  P1b [linear algebra] Pair the preparation below with any linear map T of it above. The weight is non-negative for every
     preparation only if T multiplies by a function c(q) >= 0, and the chances add up to the norm only if c = 1: the mirror image.
     Every off-diagonal entry of T makes some preparation negative.
  P2 [exhaustive] Two preparations F, H give conj(psi_H) psi_F point by point, so the whole inner product is a sum over the leaf.
  P3 [symbolic] Forward and backward solutions u, v of the imaginary-time equation: d(uv)/du-time is a divergence. Turned to
     real time, v is the conjugate of u, uv = |psi|^2, and the velocity is Im(psi'/psi).
  P4 [Smith normal form] The ways to weigh exchanges of N identical nodes are the characters of the fundamental group of their
     configurations. S^3: 2 for every N = 2..7. RP^3: 4. Lens space L(5,1): 10. Three-torus: 2 and three free angles. A leaf
     that is a two-sphere: 2(N - 1), a number that depends on how many particles there are.
  P5 [random] One form: E(x, y) = int zeta[x] y on the closed leaf, sum over l >= 2 of 4 pi G a^5 x_l y_l/((l-1)(l+3)), is positive.
     E_G(x) = E(x, x)/2; the entangling energy of two masses is E(x_A, x_B); |E(x_A, x_B)| <= 2 sqrt(E_G(x_A) E_G(x_B)), with
     equality only for proportional differences.
  P6 [numeric] For Gaussian blobs in flat space the second difference of the pair energy equals E(x_A, x_B), and the bound holds
     (2000 random configurations). A controlled-Z gate takes tau >= (pi/2) sqrt(t_A t_B), t = hbar/E_G.
  P7 [exact + numeric] Diosi-Penrose dynamics on two masses each in two places: entangled at some time if and only if
     E(A,B)^2 > 2 E_G(A) E_G(B), that is, if the two differences are within 45 degrees of each other in the form (400 random
     cases, partial transpose); the generator's 2 x 2 matrix is [[E_A/2, X(-1+i)/4], [cc, E_B/2]]; beyond 45 degrees no
     random product start is ever entangled.
  P8 [numeric] That criterion reproduces the critical distance of Trillo and Navascues (2024), 0.850872 sigma.
  P9 [exact + search] Two balls of any sizes and masses that never overlap, each in two places that do not overlap: with R_A <= R_B
     and L = L_A, |E(A,B)| <= 2 G m m' L/(D(D + L)), D = R_A + R_B, and E_G = G m^2 (6/(5R) - 1/L), so the angle is always more than
     45 degrees and they are never entangled in that dynamics. Adversarial search over sizes and positions, overlapping places of
     one ball included, finds no counterexample.
  P10 [numeric] m = 1e-14 kg, diamond, 450 um between centres, 250 um splits: hbar/E_G = 12 ms, gate time 25 s, ratio 2100.
  P11 [exact] The Hilbert space of P1 and P2 for two spins: |S| = 2 sqrt 2 in the singlet, and Bob's state does not depend on Alice's axis.

  P12 [exact] A square has no three-path interference: Sorkin's third-order term vanishes for |a + b + c|^2 and not for |a + b + c|^4.
  P13 [exhaustive] Collapse as conditioning: two sites x and Y on each of 3 positions of the leaf, 3 values each, coupled within a position and
     between neighbours. For 40 preparations below and their mirror images above, the chance of x given Y is |psi_Y(x)|^2/sum_x. (Second pass.)

  C1 [control] A weight that couples positions on opposite sides of the leaf breaks P1: the density is no longer a square, and is
     negative for some F.
  C1b [control] The same with the sign that keeps reflection positivity: never negative, but a sum of several squares (a mixture).
  C2 [control] Pairing F with nothing above gives psi_F Omega, not a square: complex for complex F.
  C3 [control] A field sourced by the average density gives a product state: concurrence 0.
  C4 [control] With the bound's constant lowered from 2 to 1.9 random cases violate it.

Run: python3 -I f3_checks.py   (about half a minute)
"""
import itertools
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize
from sympy.matrices.normalforms import smith_normal_form

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""), flush=True)


rng = np.random.default_rng(124)

# ---------------------------------------------------------------- P1, P2, C1, C2
Q, K = 5, 3                                                   # values, half-length: positions -3..3
grid = np.linspace(-2, 2, Q)
V = rng.normal(size=Q)
W2 = np.exp(-0.5 * (grid[:, None] - grid[None, :]) ** 2 - 0.25 * (V[:, None] + V[None, :]))
end = np.exp(-rng.random(Q))
half = np.array(list(itertools.product(range(Q), repeat=K)))   # lower half: positions -1, -2, -3
nh = len(half)


def weight_half(q):
    """weight of each half-history joined to the middle value q."""
    w = W2[q, half[:, 0]] * end[half[:, -1]]
    for j in range(K - 1):
        w = w * W2[half[:, j], half[:, j + 1]]
    return w


def joint(q, across=0.0):
    """full weight matrix over (lower, upper) at middle value q; `across` couples positions -1 and +1 directly."""
    w = weight_half(q)
    J = np.outer(w, w)
    if across:
        x = grid[half[:, 0]]
        J = J * np.exp(across * np.outer(x, x))
    return J


tot = sum(joint(q).sum() for q in range(Q))
nu = np.array([joint(q).sum() for q in range(Q)]) / tot
ind = max(np.abs(joint(q) / joint(q).sum() - np.outer(joint(q).sum(1), joint(q).sum(0)) / joint(q).sum() ** 2).max() for q in range(Q))


def psi(F):
    return np.array([(weight_half(q) @ F) / weight_half(q).sum() for q in range(Q)]) * np.sqrt(nu)


def dens(F, H, across=0.0):
    """weight of each middle value with F below and the mirror image of H above, all 5^7 histories summed."""
    return np.array([H.conj() @ joint(q, across) @ F for q in range(Q)]) / tot


e1 = e2 = 0.0
for _ in range(40):
    F, H = (rng.normal(size=nh) + 1j * rng.normal(size=nh) for _ in range(2))
    e1 = max(e1, np.abs(dens(F, F) - np.abs(psi(F)) ** 2).max())
    e2 = max(e2, np.abs(dens(F, H) - psi(H).conj() * psi(F)).max(), abs(dens(F, H).sum() - np.vdot(psi(H), psi(F))))
check("P1 with a preparation below and its mirror image above, the weight on the leaf is a square", ind < 1e-15 and e1 < 1e-13,
      f"{Q**(2*K+1)} histories; independence {ind:.0e}; largest difference {e1:.0e}")
check("P2 two preparations: conj(psi_H) psi_F at every point of the leaf", e2 < 1e-13, f"{e2:.0e}")
neg = 0
for _ in range(200):
    F = rng.normal(size=nh) + 1j * rng.normal(size=nh)
    F = F - (weight_half(2) @ F) / weight_half(2).sum()
    neg += dens(F, F, across=-0.8).real.min() < -1e-12
rk = np.linalg.matrix_rank(joint(2, across=-0.8), tol=1e-9)
check("C1 [control] a weight that reaches across the leaf: no square, and negative chances", neg > 0 and rk > 1,
      f"{neg} of 200 preparations negative; rank at the middle value {rk} instead of 1")
mn = min(dens(F_, F_, across=0.8).real.min() for F_ in (rng.normal(size=nh) + 1j * rng.normal(size=nh) for _ in range(200)))
ev = np.linalg.eigvalsh(joint(2, across=0.8))
check("C1b [control] reaching across with reflection positivity kept: positive, but several squares", mn > 0 and ev[0] > -1e-12 * ev[-1]
      and (ev > 1e-9 * ev[-1]).sum() > 1, f"smallest weight {mn:.1e}; {(ev > 1e-9*ev[-1]).sum()} squares at the middle value")
# P1b: weight at q is conj((T psi)(q)) psi(q); find a negative or complex case for every off-diagonal T, none for T = diag(c >= 0)
broken = 0
for a_ in range(Q):
    for b_ in range(Q):
        if a_ != b_:
            T = np.eye(Q, dtype=complex); T[a_, b_] = 0.3 * np.exp(1j * rng.uniform(0, 2 * np.pi))
            z_ = -10 / T[a_, b_]
            v_ = np.zeros(Q, complex); v_[a_], v_[b_] = 1, z_
            broken += ((T @ v_).conj() * v_)[a_].real < 0
c_ = rng.uniform(0, 2, Q)
v_ = rng.normal(size=Q) + 1j * rng.normal(size=Q)
ok_ = ((c_ * v_).conj() * v_).real.min() >= 0
tot_dev = max(abs((c_[i] - 1)) for i in range(Q))              # total minus norm for the preparation at one point i is c_i - 1
check("P1b only the mirror image above gives a weight that is never negative and adds up to one", broken == Q * (Q - 1) and ok_ and tot_dev > 1e-3,
      f"{broken} of {Q*(Q-1)} off-diagonal terms make some preparation negative")
F = rng.normal(size=nh) + 1j * rng.normal(size=nh)
one = np.ones(nh)
d1 = dens(F, one)
check("C2 [control] nothing above: psi_F Omega, not a square", np.abs(d1 - psi(F) * np.sqrt(nu)).max() < 1e-13 and np.abs(d1.imag).max() > 1e-3
      and np.abs(d1 - np.abs(psi(F)) ** 2).max() > 1e-3, "complex")

# ---------------------------------------------------------------- P3
x, s = sp.symbols("x s", real=True)
u, v, U = sp.Function("u")(x, s), sp.Function("v")(x, s), sp.Function("U")(x)
lhs = sp.diff(u * v, s).subs({sp.Derivative(u, s): sp.diff(u, x, 2) / 2 - U * u, sp.Derivative(v, s): -sp.diff(v, x, 2) / 2 + U * v})
flux = (u * sp.diff(v, x) - v * sp.diff(u, x)) / 2
ps, pb = sp.Function("psi")(x, s), sp.Function("psibar")(x, s)
I = sp.I
lhs2 = sp.diff(ps * pb, s).subs({sp.Derivative(ps, s): I * sp.diff(ps, x, 2) / 2 - I * U * ps, sp.Derivative(pb, s): -I * sp.diff(pb, x, 2) / 2 + I * U * pb})
J = (pb * sp.diff(ps, x) - ps * sp.diff(pb, x)) / (2 * I)       # |psi|^2 Im(psi'/psi)
check("P3 forward times backward is conserved, and turns into |psi|^2 with velocity Im(psi'/psi)",
      sp.simplify(lhs + sp.diff(flux, x)) == 0 and sp.simplify(lhs2 + sp.diff(J, x)) == 0)

# ---------------------------------------------------------------- P4
def characters(gens, rels):
    """(torsion count, free rank) of the abelianised group: gens a number, rels exponent vectors."""
    M_ = sp.Matrix(rels) if rels else sp.zeros(1, gens)
    D = smith_normal_form(M_, domain=sp.ZZ)
    diag = [abs(D[i, i]) for i in range(min(D.shape))]
    diag += [0] * (gens - len(diag))
    return int(np.prod([int(k) for k in diag if k != 0] or [1])), sum(1 for k in diag if k == 0)


def config(N, h1):
    """abelianised fundamental group of N unordered points of a 3-manifold with H_1 generated with relations h1 (exponent rows):
    pi_1(M) wreath S_N. generators: s_1..s_{N-1}, then the g generators of pi_1(M) at each of the N points."""
    g = len(h1[0]) if h1 else 0
    n = (N - 1) + g * N
    rel = []
    def row(d):
        r = [0] * n
        for i_, c_ in d.items():
            r[i_] = c_
        rel.append(r)
    for i in range(N - 1):
        row({i: 2})
        if i + 1 < N - 1:
            row({i: 1, i + 1: -1})                              # braid relation, abelianised
        for k in range(g):                                     # s_i exchanges the loops of points i and i+1
            row({N - 1 + g * i + k: 1, N - 1 + g * (i + 1) + k: -1})
    for i in range(N):
        for h in h1:
            row({N - 1 + g * i + k: h[k] for k in range(g)})
    return characters(n, rel)


def sphere2(N):
    """braid group of the two-sphere: s_i s_{i+1} s_i = s_{i+1} s_i s_{i+1}, s_1 ... s_{N-1}^2 ... s_1 = 1."""
    rel = [[2] * (N - 1)]
    for i in range(N - 2):
        r = [0] * (N - 1); r[i], r[i + 1] = 1, -1
        rel.append(r)
    return characters(N - 1, rel)


s3 = [config(N, []) for N in range(2, 8)]
rp3 = [config(N, [[2]]) for N in range(2, 6)]
l51 = [config(N, [[5]]) for N in range(2, 6)]
t3 = [config(N, [[0, 0, 0]]) for N in range(2, 6)]
s2 = [sphere2(N) for N in range(2, 8)]
check("P4 two ways on the three-sphere, more on every other leaf tried",
      all(c == (2, 0) for c in s3) and all(c == (4, 0) for c in rp3) and all(c == (10, 0) for c in l51)
      and all(c == (2, 3) for c in t3) and s2 == [(2 * (N - 1), 0) for N in range(2, 8)],
      f"S^3 {s3[0][0]}; RP^3 {rp3[0][0]}; L(5,1) {l51[0][0]}; T^3 {t3[0][0]} and {t3[0][1]} angles; S^2 with N = 2..7: {[c[0] for c in s2]}")

# ---------------------------------------------------------------- P5
ls = np.arange(2, 40)
kern = 4 * np.pi / ((ls - 1) * (ls + 3))
worst, low = 0.0, 0
for _ in range(4000):
    a, b = rng.normal(size=ls.size) / ls, rng.normal(size=ls.size) / ls
    if rng.random() < .3:
        b = a * rng.normal() + 0.02 * b
    form = lambda p, q: float((kern * p * q).sum())
    r_ = abs(form(a, b)) / (2 * math.sqrt(form(a, a) / 2 * form(b, b) / 2))
    worst = max(worst, r_)
    low += abs(form(a, b)) > 1.9 / 2 * 2 * math.sqrt(form(a, a) / 2 * form(b, b) / 2)
a = rng.normal(size=ls.size)
check("P5 one positive form: the Diosi-Penrose energies on its diagonal bound the entangling energy off it",
      worst <= 1 + 1e-12 and worst > .999 and abs(abs((kern * a * 3 * a).sum()) / (2 * math.sqrt((kern * a * a).sum() / 2 * (kern * 9 * a * a).sum() / 2)) - 1) < 1e-12,
      f"largest ratio {worst:.6f} in 4000 cases, 1 for proportional differences")
check("C4 [control] the constant cannot be lowered to 1.9", low > 0, f"{low} cases above it")

# ---------------------------------------------------------------- P6
pair = lambda r, sA, sB: math.erf(r / math.sqrt(2 * (sA**2 + sB**2))) / r if r > 1e-12 else math.sqrt(2 / math.pi) / math.sqrt(sA**2 + sB**2)
self_E = lambda L, s_: pair(0, s_, s_) - pair(L, s_, s_)       # E_G/G m^2 for one mass in two places a distance L apart
worst, dif = 0.0, 0.0
for _ in range(2000):
    A = rng.normal(size=(2, 3)) * rng.uniform(.2, 3); B = rng.normal(size=(2, 3)) * rng.uniform(.2, 3) + rng.normal(size=3)
    sA, sB = rng.uniform(.1, 1.5, 2)
    r = [[np.linalg.norm(A[i] - B[j]) for j in (0, 1)] for i in (0, 1)]
    U_ = [[-pair(r[i][j], sA, sB) for j in (0, 1)] for i in (0, 1)]
    second = U_[0][0] + U_[1][1] - U_[0][1] - U_[1][0]
    cross = sum((-1) ** (i + j) * pair(r[i][j], sA, sB) for i in (0, 1) for j in (0, 1))
    dif = max(dif, abs(second + cross))
    worst = max(worst, abs(cross) / (2 * math.sqrt(self_E(np.linalg.norm(A[0] - A[1]), sA) * self_E(np.linalg.norm(B[0] - B[1]), sB))))
check("P6 the entangling phase is the same form, and the gate obeys tau >= (pi/2) sqrt(t_A t_B)", dif < 1e-12 and worst < 1,
      f"largest ratio {worst:.3f} in 2000 configurations")

# ---------------------------------------------------------------- P7
cfg = [(1, 1), (1, -1), (-1, 1), (-1, -1)]


def least_pt(EA, EB, X, ts, start=None):
    """smallest eigenvalue of the partial transpose, over times ts, from |+>|+> or a given product start; coherence between
    configurations decays at E_G of their difference, phases from the pair energy with second difference -X."""
    low_ = 1.0
    amp = np.ones(4) / 2 if start is None else start
    for t_ in ts:
        rho = np.zeros((4, 4), complex)
        for i, (p, q) in enumerate(cfg):
            for j, (p2, q2) in enumerate(cfg):
                da, db = (p - p2) / 2, (q - q2) / 2
                rho[i, j] = amp[i] * np.conj(amp[j]) * np.exp(-t_ * (EA * da**2 + EB * db**2 + X * da * db)) * np.exp(1j * t_ * X / 4 * (p * q - p2 * q2))
        pt = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
        low_ = min(low_, np.linalg.eigvalsh(pt)[0])
    return low_


bad = seen = 0
for _ in range(400):
    EA, EB = np.exp(rng.normal(size=2) * .7)
    X = 2 * math.sqrt(EA * EB) * rng.uniform(.3, 1) * rng.choice([-1, 1])
    crit = EA * EB - X**2 / 2
    if abs(crit) < 1e-2 * EA * EB:
        continue
    ent = least_pt(EA, EB, X, np.geomspace(1e-4, 20, 60) / max(EA, EB)) < -1e-12
    bad += ent != (crit < 0)
    seen += ent
worst_start = 0.0
for _ in range(200):
    EA, EB = np.exp(rng.normal(size=2) * .7)
    X = 2 * math.sqrt(EA * EB) * rng.uniform(.3, .999 / math.sqrt(2)) * rng.choice([-1, 1])
    a_, b_ = (rng.normal(size=2) + 1j * rng.normal(size=2) for _ in range(2))
    worst_start = min(worst_start, least_pt(EA, EB, X, np.geomspace(1e-3, 20, 40) / max(EA, EB), np.kron(a_ / np.linalg.norm(a_), b_ / np.linalg.norm(b_))))
za, zb, zc, zd = sp.symbols("a b c d")                          # configurations (a, b) and (c, d), each +-1; B transposed
eA, eB, xx = sp.symbols("E_A E_B X", real=True)
D = sp.Matrix([[eA / 2, xx * (-1 + I) / 4], [xx * (-1 - I) / 4, eB / 2]])
gen = lambda z_, w_: sum(D[i, j] * (z_[i] * w_[j] - z_[i] * z_[j] / 2 - w_[i] * w_[j] / 2) for i in (0, 1) for j in (0, 1))
def direct(a_, b_, c2, d2):                                     # transposing B exchanges b and d
    da, db = sp.Rational(a_ - c2, 2), sp.Rational(d2 - b_, 2)
    return -(eA * da**2 + eB * db**2 + xx * da * db) + I * xx / 4 * (a_ * d2 - c2 * b_)
prs = [(gen((p, q), (p2, q2)), direct(p, q, p2, q2)) for p, q in cfg for p2, q2 in cfg]
same = all(sp.expand(g_ - d_) == 0 for g_, d_ in prs) or all(sp.expand(sp.conjugate(g_) - d_) == 0 for g_, d_ in prs)
detD = sp.simplify(D.det() * 4 - (eA * eB - xx**2 / 2)) == 0
check("P7 Diosi-Penrose dynamics entangles if and only if the two differences are within 45 degrees", bad == 0 and 40 < seen < 360 and same and detD
      and worst_start > -1e-12, f"{seen} entangled, {bad} exceptions; beyond 45 degrees smallest eigenvalue {worst_start:.0e} over 200 product starts")

# ---------------------------------------------------------------- P8
Vg = lambda r: mp.erf(r / 2) / r
c0 = 1 / (6 * mp.sqrt(mp.pi))                                  # -V''(0), sigma = 1
dc = mp.findroot(lambda r: mp.diff(Vg, r, 2) - c0 / mp.sqrt(2), 0.85) if mp.diff(Vg, 0.85, 2) > 0 else mp.findroot(lambda r: abs(mp.diff(Vg, r, 2)) - c0 / mp.sqrt(2), 0.85)
check("P8 the critical distance of Trillo and Navascues", abs(dc - mp.mpf("0.850872")) < 1e-6, f"{float(dc):.6f} sigma against their 0.850872 sigma")

# ---------------------------------------------------------------- P9
# in units of the smaller radius: E_A E_B R_A R_B >= (6/5 - 1/L)(7/10) and X^2 R_A R_B/2 <= L^2/(2 (2 + L)^2), L >= 2, for any R_B >= R_A
gapf = lambda v_: .7 * (1.2 - 1 / v_) - v_**2 / (2 * (2 + v_) ** 2)
margin = min(gapf(v_) for v_ in np.concatenate([np.linspace(2, 100, 50000), np.geomspace(100, 1e7, 2000)]))
def e_ball(s_):                                                # E_G R/(G m^2) for one uniform ball in two places s_ radii apart
    return s_**2 / 2 - 3 * s_**3 / 16 + s_**5 / 160 if s_ < 2 else 1.2 - 1 / s_
def cos2(p):
    """minus the squared cosine of the angle for balls of radii 1 and R; overlap of the two different balls is penalised."""
    P, RB = p[:12].reshape(4, 3), 1 + abs(p[12])
    d_ = lambda i, j: np.linalg.norm(P[i] - P[j])
    Dm = 1 + RB
    pen = sum(max(0, Dm - d_(i, j)) for i, j in ((0, 2), (0, 3), (1, 2), (1, 3)))
    X = 1 / max(d_(0, 2), Dm) + 1 / max(d_(1, 3), Dm) - 1 / max(d_(0, 3), Dm) - 1 / max(d_(1, 2), Dm)
    EA, EB = e_ball(max(d_(0, 1), 1e-3)), e_ball(max(d_(2, 3) / RB, 1e-3)) / RB
    return -X**2 / (4 * EA * EB) + 10 * pen
best = min(minimize(cos2, rng.normal(size=13) * 3, method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-7, fatol=1e-10)).fun for _ in range(80))
ang = math.degrees(math.acos(math.sqrt(-best)))
check("P9 two balls that never overlap are never entangled in Diosi-Penrose dynamics", margin > 0.3 and abs(e_ball(2) - .7) < 1e-12 and ang > 45,
      f"margin of the bound {margin:.3f}; smallest angle found {ang:.1f} degrees")

# ---------------------------------------------------------------- P10
Gn, hb, m, rho_d = 6.6743e-11, 1.054571817e-34, 1e-14, 3510.
R = (3 * m / (4 * math.pi * rho_d)) ** (1 / 3)
d, L = 450e-6, 250e-6
EG = Gn * m**2 * (6 / (5 * R) - 1 / L)
Xc = Gn * m**2 * abs(2 / d - 1 / (d - L) - 1 / (d + L))
tG, tau = hb / EG, math.pi * hb / Xc
check("P10 the numbers of a proposed experiment", abs(tG / 0.0117 - 1) < .03 and abs(tau / 25 - 1) < .02 and tau > math.pi / 2 * tG,
      f"R = {R*1e6:.2f} um, hbar/E_G = {tG*1e3:.1f} ms, gate {tau:.1f} s, ratio {tau/tG:.0f}")

# ---------------------------------------------------------------- P13
g3 = np.linspace(-1, 1, 3)
sites = np.array(list(itertools.product(g3, repeat=2)))         # (x, Y) on one position of the leaf
A_ = rng.normal(size=(2, 2)); A_ = np.eye(2) + A_ @ A_.T
step = np.array([[math.exp(-0.5 * (u - w_) @ A_ @ (u - w_) - 0.4 * (u[0] * u[1] + w_[0] * w_[1])) for w_ in sites] for u in sites])
e13 = 0.0
for _ in range(40):
    F = rng.normal(size=9) + 1j * rng.normal(size=9)
    full = np.array([sum(step[a_, q_] * step[q_, b_] * np.conj(F[b_]) * F[a_] for a_ in range(9) for b_ in range(9)) for q_ in range(9)])
    p0 = step.sum(0) ** 2
    Psi = (np.sqrt(p0) * (F @ step) / step.sum(0)).reshape(3, 3)
    cond = full.reshape(3, 3) / full.reshape(3, 3).sum(0)
    e13 = max(e13, np.abs(cond - np.abs(Psi) ** 2 / (np.abs(Psi) ** 2).sum(0)).max())
check("P13 the chance of a part of the leaf, given the rest, is the square of the conditional wavefunction", e13 < 1e-13, f"largest difference {e13:.0e}")

# ---------------------------------------------------------------- P11, C3
sx, sz = np.array([[0, 1], [1, 0]]), np.diag([1, -1])
ax = lambda th: math.cos(th) * sz + math.sin(th) * sx
sing = np.array([0, 1, -1, 0]) / math.sqrt(2)
Ec = lambda p, q: sing @ np.kron(ax(p), ax(q)) @ sing
Sv = Ec(0, math.pi / 4) - Ec(0, 3 * math.pi / 4) + Ec(math.pi / 2, math.pi / 4) + Ec(math.pi / 2, 3 * math.pi / 4)
def bob(th):
    out = np.zeros((2, 2))
    for sgn in (1, -1):
        Pm = np.kron((np.eye(2) + sgn * ax(th)) / 2, np.eye(2))
        z = (Pm @ sing).reshape(2, 2); out = out + z.T @ z
    return out
check("P11 two spins: 2 sqrt 2, and no signal", abs(abs(Sv) - 2 * math.sqrt(2)) < 1e-12 and max(np.abs(bob(t_) - np.eye(2) / 2).max() for t_ in np.linspace(0, 3, 9)) < 1e-12,
      f"|S| = {abs(Sv):.6f}")
z1, z2, z3 = sp.symbols("z1 z2 z3", complex=True)
def third(P_):
    return sp.expand(P_(z1 + z2 + z3) - P_(z1 + z2) - P_(z1 + z3) - P_(z2 + z3) + P_(z1) + P_(z2) + P_(z3), complex=False)
sq = lambda z_: sp.expand(z_ * sp.conjugate(z_))
check("P12 no three-path interference for a square, and some for a fourth power", third(sq) == 0 and third(lambda z_: sp.expand(sq(z_) ** 2)) != 0)
conc = lambda z: 2 * abs(z[0] * z[3] - z[1] * z[2])
phi = 2.2
node = np.array([np.exp(1j * phi / 4 * p * q) for p, q in cfg]) / 2
mean = np.array([np.exp(1j * phi / 4 * (p * .3 + q * .1)) for p, q in cfg]) / 2
check("C3 [control] a field sourced by the average density entangles nothing", conc(mean) < 1e-12 and abs(conc(node) - abs(math.sin(phi / 2))) < 1e-12,
      f"concurrence {conc(node):.3f} configuration by configuration, {conc(mean):.0e} from the average")

bad = RESULTS.count(False)
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - bad} pass, {bad} fail")
sys.exit(1 if bad else 0)
