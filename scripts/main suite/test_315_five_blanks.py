#!/usr/bin/env python3
"""
test_315 -- FIVE BLANKS OF ROWS 31-37: THE TT SECTOR'S P_3, THE COUNT OF TEN, AND PLACEMENT AND SHELLS
            IN QFT AND HOLOGRAPHY

Write-up: KS_extensions_writeup_oct26.md, L32 (derivation §79). Fills cells 31.8, 36.8, 35.3, 35.5 and
34.3 of the matrix. Canon used: §13 and maths paper 1 (DF on TT = Cod o (-Delta+2)/2), maths paper 2
(delta^2 J on TT = -(mu+2)(mu+3)/16), Route 2 (§34j), §77.6 (sphere space; Szekeres as a Minkowski
vector), L31 (B = sqrt(D0); Branson's P_1 = B, P_3 = B(B^2-1)). On the unit S^3, TT tensors at level
n >= 3 have rough-Laplacian eigenvalue mu = n^2 - 3 and multiplicity 2(n^2 - 4).

PRE-REGISTERED:
  P1 [M] A level-3 TT tensor, h = e1 e1 - e2 e2 in a left-invariant orthonormal frame of the unit S^3
         (leafgeom): traceless, divergence-free, |grad h|^2 = 6|h|^2 (mu = 6) and |Cod h|^2 = 18|h|^2,
         i.e. Cod*Cod = 2(mu + 3) = 2n^2 on TT, as the commutator [grad_i, grad_j] h_ik = 3h_jk gives.
  P2 [M] Hence on TT, DF*DF = ((mu+2)/2)^2 * 2(mu+3) = P_3^2/2: the obstruction's singular values are
         Branson's P_3/sqrt2 = n(n^2-1)/sqrt2 (288 = 24^2/2 at n = 3).
  P3 [M] Maths paper 2's TT Hessian -(mu+2)(mu+3)/16 is -n^2(n^2-1)/16 = -P_1 P_3/16:
         -4.5, -15, -37.5, -78.75 at n = 3..6.
  P4 [M] The regularized counts. Continued in Hurwitz zetas, sum over TT of 2(n^2-4) lambda_n^{-s} has the
         value 10 at s = 0 for lambda = P_3 and for lambda = P_1 P_3/16 (= dim SO(4,1), the leaf's
         conformal Killing fields); the scalar shape sector of the dent operator gives -5 (minus the five
         first-leaf modes of row 24); the full stage operator gives zeta(-2) = 0. The continuation is
         checked against direct sums at s = 2, 3. ln det_zeta(P_3 on TT) is reported.
  P5 [E4] Placement in the field (35.3): the native covariance of level-l coefficients on leaves a, a'
         (Green function 1/4 pi^2 sigma |x-y|^2, Funk-Hecke) is e^{-n|ln a - ln a'|}/2 sigma n a a';
         the correlation is (a_</a_>)^n, 1/8 at n = 3 and a' = 2a.
  P6 [M] The space of leaves (35.5): S = (c, (1-|c|^2+R^2)/2, (1+|c|^2-R^2)/2)/R in R^{5,1} has <S,S> = 1,
         <dS,dS> = (|dc|^2 - dR^2)/R^2, <S1,S2> = inversive distance; the concentric stack has unit
         speed in ln R; a displaced straight stack between the same two leaves has less proper time.
  P7 [M] The shell as a Minkowski vector (34.3): V = (1/2S, -P/2S, -Q/2S, (P^2+Q^2+S^2)/2S) has
         Q(V) = 4(AC - B1^2 - B2^2) = 1 and -Q(dV) = (dP^2+dQ^2+dS^2)/S^2; E = (1/2)B(V,N) with
         N = (1, -p, -q, p^2+q^2) null; E'/E = -W.n is the log-derivative of that pairing.
"""
import sys
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad
from scipy.special import eval_chebyu

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "software" / "leafgeom"))
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------- P1, P2
print("P1  a level-3 TT tensor on the unit S^3: Cod*Cod = 2(mu + 3)")
from leafgeom import Metric
th, ph, ps = sp.symbols("theta phi psi", real=True)
X = (th, ph, ps)
# left-invariant 1-forms (Euler angles); unit S^3: gamma = (1/4) sum sigma_a^2
sig = [sp.Matrix([0, -sp.cos(ps) * sp.sin(th), 0]) + sp.Matrix([sp.sin(ps), 0, 0]),
       sp.Matrix([sp.cos(ps), sp.sin(ps) * sp.sin(th), 0]),
       sp.Matrix([0, sp.cos(th), 1])]
e = [s / 2 for s in sig]                                   # orthonormal coframe
g = sum((ei * ei.T for ei in e), sp.zeros(3, 3))
gm = Metric(sp.simplify(g), X)
h = e[0] * e[0].T - e[1] * e[1].T
D = gm.covariant_derivative_02(h)                         # D[c][a][b] = grad_c h_ab
gi = gm.ginv
pts = [(0.7, 0.4, 1.1), (1.9, 2.3, 0.3)]
ok_tt, ratios = True, []
for pt in pts:
    sub = dict(zip(X, pt))
    G = np.array(gi.subs(sub), float)
    H = np.array(h.subs(sub), float)
    DN = np.array([[[float(D[c][a][b].subs(sub)) for b in range(3)] for a in range(3)] for c in range(3)])
    tr = np.einsum("ab,ab->", G, H)
    div = np.einsum("ca,cab->b", G, DN)
    Hup = G @ H @ G
    hh = np.einsum("ab,ab->", H, Hup)
    dd = np.einsum("cab,def,cd,ae,bf->", DN, DN, G, G, G)
    C = DN - np.transpose(DN, (1, 0, 2))                  # Cod_{c a b} = grad_c h_ab - grad_a h_cb
    cc = np.einsum("cab,def,cd,ae,bf->", C, C, G, G, G)
    ok_tt &= abs(tr) < 1e-12 and np.max(np.abs(div)) < 1e-12
    ratios.append((dd / hh, cc / hh))
check("h is traceless and divergence-free (TT)", ok_tt)
check("|grad h|^2 = 6|h|^2 (mu = 6, n = 3) and |Cod h|^2 = 18|h|^2 = 2(mu+3)|h|^2, pointwise",
      all(abs(a - 6) < 1e-10 and abs(b - 18) < 1e-10 for a, b in ratios), f"{ratios}")
n, mu = sp.symbols("n mu", positive=True)
P1, P3 = n, n * (n ** 2 - 1)
DFDF = ((mu + 2) / 2) ** 2 * 2 * (mu + 3)
check("DF*DF on TT = ((mu+2)/2)^2 2(mu+3) = P_3^2/2 at mu = n^2 - 3; 288 at n = 3",
      sp.simplify(DFDF.subs(mu, n ** 2 - 3) - P3 ** 2 / 2) == 0 and DFDF.subs(mu, 6) == 288)

# ---------------------------------------------------------------- P3
print("P3  J's TT Hessian is -P_1 P_3/16")
JH = -(mu + 2) * (mu + 3) / 16
check("-(mu+2)(mu+3)/16 = -n^2(n^2-1)/16 = -P_1 P_3/16; -4.5, -15, -37.5, -78.75",
      sp.simplify(JH.subs(mu, n ** 2 - 3) + P1 * P3 / 16) == 0 and
      [float(JH.subs(mu, m)) for m in (6, 13, 22, 33)] == [-4.5, -15.0, -37.5, -78.75])

# ---------------------------------------------------------------- P4
print("P4  regularized counts: +10 on TT, -5 on the scalar shape sector")
mp.mp.dps = 30
hz = lambda s, a=3: mp.zeta(s, a)


def Z_tt(s, p, scale=1, K=60):
    """sum_{n>=3} 2(n^2-4) (scale^{-1} n^p (n^2-1))^{-s}, p = 1 (P_3) or 2 (P_1 P_3), continued."""
    tot = mp.mpf(0)
    for k in range(K):
        coef = mp.rf(s, k) / mp.factorial(k)
        tot += coef * 2 * (hz((p + 2) * s + 2 * k - 2) - 4 * hz((p + 2) * s + 2 * k))
    return mp.power(scale, s) * tot


def Z_dent(s, K=80):
    tot = mp.mpf(0)
    for k in range(K):
        tot += mp.rf(s, k) * mp.power(4, k) / mp.factorial(k) * hz(2 * s + 2 * k - 2)
    return tot


ok = True
for s in (2, 3):
    d3 = mp.nsum(lambda m: 2 * (m * m - 4) * (m * (m * m - 1)) ** (-s), [3, mp.inf])
    d13 = mp.nsum(lambda m: 2 * (m * m - 4) * (m * m * (m * m - 1) / 16) ** (-s), [3, mp.inf])
    ok &= abs(Z_tt(s, 1) - d3) < 1e-20 and abs(Z_tt(s, 2, 16) - d13) < 1e-20
check("the Hurwitz continuations agree with the direct sums at s = 2, 3", ok)
z3, z13, zd = Z_tt(mp.mpf(0), 1), Z_tt(mp.mpf(0), 2, 16), Z_dent(mp.mpf(0))
check("zeta(0) = 10 on TT for P_3 and for P_1 P_3/16: dim SO(4,1), the leaf's conformal Killing fields",
      abs(z3 - 10) < 1e-25 and abs(z13 - 10) < 1e-25, f"{mp.nstr(z3, 12)}, {mp.nstr(z13, 12)}")
check("zeta(0) = -5 for the dent operator on n >= 3 (the five first-leaf modes); zeta_{D0}(0) = zeta(-2) = 0",
      abs(zd + 5) < 1e-25 and mp.zeta(-2) == 0, f"{mp.nstr(zd, 12)}")
ld3 = -mp.diff(lambda s: Z_tt(s, 1), 0)
ld13 = -mp.diff(lambda s: Z_tt(s, 2, 16), 0)
ldd = -mp.diff(Z_dent, 0)
check("ln det_zeta: dent on n >= 3 reproduces 0.7686154466 (L31); P_3 on TT and P_1P_3/16 on TT reported",
      abs(ldd - mp.mpf("0.7686154466064964")) < 1e-15,
      f"dent {mp.nstr(ldd, 16)}; P_3|TT {mp.nstr(ld3, 16)}; P_1P_3/16|TT {mp.nstr(ld13, 16)}")

# ---------------------------------------------------------------- P5
print("P5  placement in the field: leaves are correlated, (a_</a_>)^n")
sg = 9 / 4


def C_level(l, a, ap):
    K = lambda t: 1 / (a * a + ap * ap - 2 * a * ap * t)
    fh = (2 / np.pi) * quad(lambda t: K(t) * eval_chebyu(l, t) / (l + 1) * np.sqrt(1 - t * t), -1, 1,
                            epsabs=1e-14, limit=400)[0]
    return 2 * np.pi ** 2 * fh / (4 * np.pi ** 2 * sg)


ok, det = True, []
for l, a, ap in ((2, 1.0, 2.0), (3, 1.0, 1.5), (5, 0.7, 2.9)):
    nn = l + 1
    want = np.exp(-nn * abs(np.log(a) - np.log(ap))) / (2 * sg * nn * a * ap)
    got = C_level(l, a, ap)
    ok &= abs(got / want - 1) < 1e-9
    det.append(f"l={l}: {got/want:.12f}")
check("Funk-Hecke covariance = e^{-n|ln a - ln a'|}/2 sigma n a a'", ok, ", ".join(det))
corr = C_level(2, 1.0, 2.0) / np.sqrt(C_level(2, 1.0, 1.0 + 1e-9) * C_level(2, 2.0, 2.0 + 1e-9))
check("correlation (a_</a_>)^n = 1/8 at n = 3, a' = 2a", abs(corr - 0.125) < 1e-6, f"{corr:.9f}")

# ---------------------------------------------------------------- P6
print("P6  the space of leaves is de Sitter; the concentric stack is a geodesic of most advance")
c = sp.symbols("c1:5", real=True); R = sp.symbols("R", positive=True)
def sph(cv, Rv):
    cc = sum(x ** 2 for x in cv)
    return [x / Rv for x in list(cv) + [(1 - cc + Rv ** 2) / 2, (1 + cc - Rv ** 2) / 2]]
ip = lambda A, B: sum(A[i] * B[i] for i in range(5)) - A[5] * B[5]
S1 = sph(c, R)
d = sp.symbols("d1:5", real=True); R2 = sp.symbols("R2", positive=True)
S2 = sph(d, R2)
t = sp.symbols("t", real=True)
cf = [sp.Function(f"c{i}")(t) for i in range(4)]; Rf = sp.Function("R")(t)
St = sph(cf, Rf); dSt = [sp.diff(x, t) for x in St]
s_ = sp.symbols("s", real=True)
Sc = [x.subs(R, sp.exp(s_)) for x in sph([0, 0, 0, 0], R)]
ok = (sp.simplify(ip(S1, S1)) == 1 and
      sp.simplify(ip(S1, S2) - (R ** 2 + R2 ** 2 - sum((c[i] - d[i]) ** 2 for i in range(4))) / (2 * R * R2)) == 0 and
      sp.simplify(ip(dSt, dSt) - (sum(sp.diff(x, t) ** 2 for x in cf) - sp.diff(Rf, t) ** 2) / Rf ** 2) == 0 and
      sp.simplify(ip([sp.diff(x, s_) for x in Sc], [sp.diff(x, s_) for x in Sc]) + 1) == 0)
check("<S,S> = 1; <S1,S2> = inversive distance; <dS,dS> = (|dc|^2 - dR^2)/R^2; concentric unit speed in ln R", ok)
a_, b_ = 1.0, 3.0
ok, det = True, []
for dd_ in (0.3, 1.0, 1.8):
    slope = dd_ / (b_ - a_)
    tau = quad(lambda Rv: np.sqrt(1 - slope ** 2) / Rv, a_, b_)[0]
    ok &= tau < np.log(b_ / a_)
    det.append(f"d={dd_}: {tau:.6f}")
check("a displaced straight stack between leaves a, b has proper time below ln(b/a)", ok,
      f"ln(b/a) = {np.log(b_/a_):.6f}; " + ", ".join(det))

# ---------------------------------------------------------------- P7
print("P7  each Szekeres shell is a unit vector of R^{1,3}, and E is its pairing with a null direction")
r = sp.symbols("r", positive=True); p, q = sp.symbols("p q", real=True)
P, Q, S = [sp.Function(x)(r) for x in ("P", "Q", "S")]
V = [1 / (2 * S), -P / (2 * S), -Q / (2 * S), (P ** 2 + Q ** 2 + S ** 2) / (2 * S)]
form = lambda U: 4 * (U[0] * U[3] - U[1] ** 2 - U[2] ** 2)
bil = lambda U, W: 2 * (U[0] * W[3] + U[3] * W[0]) - 4 * (U[1] * W[1] + U[2] * W[2])
dV = [sp.diff(x, r) for x in V]
E = ((p - P) ** 2 + (q - Q) ** 2 + S ** 2) / (2 * S)
N = [1, -p, -q, p ** 2 + q ** 2]
W = [sp.diff(P, r) / S, sp.diff(Q, r) / S, sp.diff(S, r) / S]
nhat = [(p - P) / E, (q - Q) / E, 1 - S / E]
ok = (sp.simplify(form(V) - 1) == 0 and
      sp.simplify(bil(dV, dV) + (sp.diff(P, r) ** 2 + sp.diff(Q, r) ** 2 + sp.diff(S, r) ** 2) / S ** 2) == 0 and
      sp.simplify(form(N)) == 0 and sp.simplify(E - bil(V, N) / 2) == 0 and
      sp.simplify(sp.diff(E, r) / E + sum(W[i] * nhat[i] for i in range(3))) == 0)
check("Q(V) = 1; -Q(dV) = (dP^2+dQ^2+dS^2)/S^2; N null; E = B(V,N)/2; E'/E = -W.n", ok)

print()
print(f"test_315: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
