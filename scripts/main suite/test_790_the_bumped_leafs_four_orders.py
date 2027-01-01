#!/usr/bin/env python3
"""test_790: the bumped leaf's sharp cut, with all four orders of its remainder (W1 Proposition 4.5, after Hexagon's note of
29 December 2026: with rho = 1/2, eps = 2/11 and X = 117(4j+1)/44 every chi_k vanishes, yet E_u - V X^4/8 = -3X/256 + 9/2048).

Band model (the proposition's hypothesis): level n of the round sphere spread into modes n(1 + eps s), s distributed by rho on
[-1, 1], each cut sharply at n <= X/w, w = 1 + eps s, X^2 = 1 + K^2. Then E_u(X) = < w S(X/w) >_rho with S(Y) = (1/2) sum_{n<=Y} n^3.

  P1 [exact]   S(Y) = (1/8)((Y - b)^2 - 1/4)^2, b = {Y} - 1/2, and this is
               (1/8)[Y^4 - 4 B1 Y^3 + 6 B2 Y^2 - 4 B3 Y + B4 + 1/30] with B_m the periodic Bernoulli functions. So, exactly,
               E_u = V(K^4/8 + K^2/4) + V/8 + <w>/240 + R,
               R = -(1/2)X^3 <B1 w^-2> + (3/4)X^2 <B2 w^-1> - (1/2)X <B3> + (1/8)<w B4>,  V = <w^-3>.
  P2 [exact]   so |R| <= sum_k [X^3|chi_k^(-2)|/2 pi k + 3X^2|chi_k^(-1)|/(2 pi k)^2 + 6X|chi_k^(0)|/(2 pi k)^3 + 6|chi_k^(1)|/(2 pi k)^4],
               chi_k^(p) = < w^p e^(2 pi i k X/w) >; the proposition's chi_k is chi_k^(-2), and its bound kept the first order only.
  P3 [exact]   Hexagon's example (rho = 1/2, eps = 2/11, X = 117(4j+1)/44, j = 0 ... 5): every chi_k^(-2) is zero, E_u is
               V X^4/8 - 3X/256 + 9/2048 to 30 digits, the first-order bound (zero) fails, and the four-order bound holds.
  P4 [numeric] at random X, for the uniform, parabolic and a generic kinked band and eps = 0.05 ... 0.2, R is the four-order sum
               to 1e-12 and inside the four-order bound.
  P5 [numeric] for bands with no jump (the generic case: parabolic, and a kinked one with no symmetry) R = O(X/eps^2), so the
               Einstein-Hilbert coefficient V/4 is definite and the constant is not; the uniform band jumps at its ends, is not
               generic, and leaves R of order X^2/eps.
  C1 [control] the first-order bound alone is violated at Hexagon's X, where R = -3X/256 + const exactly: the B3 order.
Runs under python3 -I with mpmath, numpy and sympy, in a few minutes.
"""
import sys, itertools, numpy as np, sympy as sp, mpmath as mp
mp.mp.dps = 40
R_ = []
def check(t, ok, msg): R_.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {t}: {msg}", flush=True)

# P1: the pointwise identity
x, Y = sp.symbols('x Y', real=True)                      # x = {Y} in [0, 1), b = x - 1/2
b = x - sp.Rational(1, 2)
B = {m: sp.bernoulli(m, x) for m in (1, 2, 3, 4)}
lhs = sp.Rational(1, 8)*((Y - b)**2 - sp.Rational(1, 4))**2
rhs = sp.Rational(1, 8)*(Y**4 - 4*B[1]*Y**3 + 6*B[2]*Y**2 - 4*B[3]*Y + B[4] + sp.Rational(1, 30))
N = Y - x
ok1 = sp.expand(lhs - rhs) == 0 and sp.expand(lhs - N**2*(N + 1)**2/8) == 0
check("P1", ok1, "S(Y) = N^2(N+1)^2/8 = (1/8)[Y^4 - 4 B1 Y^3 + 6 B2 Y^2 - 4 B3 Y + B4 + 1/30] exactly, B_m at {Y}")

mp.mp.dps = 30
def _gauss(nq):                                           # Gauss-Legendre nodes refined by Newton in mpmath
    out = []
    for x0 in np.polynomial.legendre.leggauss(nq)[0]:
        x_ = mp.mpf(x0)
        for _ in range(6):
            p0, p1 = mp.mpf(1), x_
            for kq in range(2, nq + 1): p0, p1 = p1, ((2*kq - 1)*x_*p1 - (kq - 1)*p0)/kq
            dp = nq*(x_*p1 - p0)/(x_*x_ - 1); x_ -= p1/dp
        out.append((x_, 2/((1 - x_*x_)*dp*dp)))
    return out
GL = _gauss(24)
GLm = None
def gl(f, a, c):                                           # 24-point Gauss-Legendre on [a, c], mpmath
    h = (c - a)/2; m_ = (c + a)/2
    return h*sum(wn*f(m_ + h*xn) for xn, wn in GL)
def Bt(m, y): return mp.bernpoly(m, y - mp.floor(y))

def averages(rho, eps, X, kinks=()):
    """band averages, split where floor(X/w) changes (and at rho's kinks); exact for E_u, Gauss elsewhere."""
    w = lambda s: 1 + eps*s
    lo, hi = X/(1 + eps), X/(1 - eps)
    cuts = sorted(set([mp.mpf(-1), mp.mpf(1)] + [mp.mpf(k) for k in kinks] +
                      [(X/n - 1)/eps for n in range(int(mp.floor(lo)) + 1, int(mp.floor(hi)) + 1)]))
    tot = dict.fromkeys(("E", "V", "w", "b1", "b2", "b3", "b4"), mp.mpf(0))
    for a_, c_ in zip(cuts, cuts[1:]):
        if c_ - a_ < mp.mpf(10)**-25: continue
        Nn = mp.floor(X/w((a_ + c_)/2)); Sn = Nn*Nn*(Nn + 1)**2/8
        tot["E"] += gl(lambda s: rho(s)*w(s), a_, c_)*Sn
        tot["V"] += gl(lambda s: rho(s)/w(s)**3, a_, c_); tot["w"] += gl(lambda s: rho(s)*w(s), a_, c_)
        fr = lambda s: X/w(s) - Nn
        tot["b1"] += gl(lambda s: rho(s)*mp.bernpoly(1, fr(s))/w(s)**2, a_, c_)
        tot["b2"] += gl(lambda s: rho(s)*mp.bernpoly(2, fr(s))/w(s), a_, c_)
        tot["b3"] += gl(lambda s: rho(s)*mp.bernpoly(3, fr(s)), a_, c_)
        tot["b4"] += gl(lambda s: rho(s)*w(s)*mp.bernpoly(4, fr(s)), a_, c_)
    return tot
def remainder(t, X): return -X**3*t["b1"]/2 + 3*X**2*t["b2"]/4 - X*t["b3"]/2 + t["b4"]/8
xg, wg = np.polynomial.legendre.leggauss(12)
def chi_np(rho_np, eps, X, p, k):
    M = max(60, int(6*k*X*eps)); ed = np.linspace(-1, 1, M + 1); h = np.diff(ed)/2; mid = (ed[1:] + ed[:-1])/2
    s = (mid[:, None] + h[:, None]*xg[None, :]); w = 1 + eps*s
    return np.sum(h[:, None]*wg[None, :]*rho_np(s)*w**p*np.exp(2j*np.pi*k*X/w))
def bound(rho_np, eps, X, var, kmax=150):
    """four-order bound; tail k > kmax by one integration by parts: |chi^(p)_k| <= var/(2 pi k X eps), var the total
    variation (plus end values) of rho w^(p+2) in v."""
    X = float(X); eps = float(eps); tot = 0.0
    for k in range(1, kmax + 1):
        c = [abs(chi_np(rho_np, eps, X, p, k)) for p in (-2, -1, 0, 1)]; tk = 2*np.pi*k
        tot += X**3*c[0]/tk + 3*X**2*c[1]/tk**2 + 6*X*c[2]/tk**3 + 6*c[3]/tk**4
    C = var/(2*np.pi*X*eps); z = lambda m: float(mp.zeta(m, kmax + 1))
    tot += X**3*C*z(2)/(2*np.pi) + 3*X**2*C*z(3)/(2*np.pi)**2 + 6*X*C*z(4)/(2*np.pi)**3 + 6*(1 + eps)*z(4)/(2*np.pi)**4
    return tot

# P3: Hexagon's example
eps = mp.mpf(2)/11; uni = lambda s: mp.mpf(1)/2; uni_np = lambda s: 0.5*np.ones_like(s)
rows = []; ok3 = True
v1, v2 = 1/(1 + eps), 1/(1 - eps)
for j in range(0, 6):
    X = mp.mpf(117)*(4*j + 1)/44
    t = averages(uni, eps, X); V = t["V"]; K2 = X**2 - 1
    target = V*X**4/8 - mp.mpf(3)*X/256 + mp.mpf(9)/2048
    c2 = max(abs((mp.expj(2*mp.pi*k*X*v2) - mp.expj(2*mp.pi*k*X*v1))/(2*eps*2j*mp.pi*k*X)) for k in range(1, 50))
    Rexact = t["E"] - V*(K2**2/8 + K2/4) - V/8 - t["w"]/240; Rv = remainder(t, X)
    bd = bound(uni_np, eps, X, var=2*0.5/float(eps)*4) if j < 3 else None
    ok3 &= abs(t["E"] - target) < mp.mpf(10)**-20 and c2 < mp.mpf(10)**-25 and abs(Rexact - Rv) < mp.mpf(10)**-18 and (bd is None or abs(Rexact) <= bd)
    rows.append((j, float(X), float(Rexact), bd, float(abs(t["E"] - target))))
check("P3", ok3, "rho = 1/2, eps = 2/11: " + "; ".join(f"j = {j}: X = {X:.3f}, every chi^(-2)_k = 0, R = {Rr:+.5f}" + ("" if bd is None else f", inside the four-order bound {bd:.3f}") for j, X, Rr, bd, _ in rows[:3]) + f"; E_u = V X^4/8 - 3X/256 + 9/2048 to {max(r[4] for r in rows):.0e} at all six")
lin = [(r[2] + 3*r[1]/256) for r in rows]
check("C1", all(abs(r[2]) > 0.02 for r in rows) and max(lin) - min(lin) < 1e-6, "the first-order bound is zero there while |R| = " + ", ".join(f"{abs(r[2]):.3f}" for r in rows) + f": it fails; R + 3X/256 is the constant {lin[0]:.6f} at every j, so the X term is the B3 order")
check("P2", all(r[3] is None or abs(r[2]) <= r[3] for r in rows), "the four-order bound holds where the first-order one fails")

# P4, P5: random X, three bands, several eps
rng = np.random.default_rng(790)
par = lambda s: mp.mpf(3)/4*(1 - s*s); par_np = lambda s: 0.75*(1 - s*s)
g0 = lambda s: (1 + 0.6*s - 0.3*s*s)*(1 - abs(s))             # kinked at 0, no symmetry
ng = float(mp.quad(lambda s: (1 + mp.mpf(0.6)*s - mp.mpf(0.3)*s*s)*(1 - abs(s)), [-1, 0, 1]))
gen = lambda s: (1 + mp.mpf(0.6)*s - mp.mpf(0.3)*s*s)*(1 - abs(s))/ng; gen_np = lambda s: g0(s)/ng
worst = 0; inside = True; ratio = {}; gro = []
for rho, rho_np, name, kk, var in ((uni, uni_np, "uniform", (), 4.0), (par, par_np, "parabolic", (), 6.0), (gen, gen_np, "generic", (0,), 8.0)):
    for e_ in (0.05, 0.1, 0.2):
        X = mp.mpf(rng.uniform(20, 80)); e_m = mp.mpf(e_)
        t = averages(rho, e_m, X, kk); V = t["V"]; K2 = X**2 - 1
        Rexact = t["E"] - V*(K2**2/8 + K2/4) - V/8 - t["w"]/240; Rv = remainder(t, X)
        worst = max(worst, float(abs(Rexact - Rv))); bd = bound(rho_np, e_, X, var/e_); inside &= abs(float(Rexact)) <= bd
        ratio.setdefault(name, []).append(float(abs(Rexact)/K2))
        if name != "uniform":                              # generic: R = O(X/eps^2)
            gro.append(float(abs(Rexact)/X*e_**2))
check("P4", worst < 1e-15 and inside, f"R equals the four-order sum to {worst:.0e} and lies inside the four-order bound, 9 cases")
gm = max(ratio["parabolic"] + ratio["generic"]); um = max(ratio["uniform"])
check("P5", max(gro) < 0.05,
      f"bands with no jump (parabolic, generic): |R| eps^2/X at most {max(gro):.3f} (|R|/K^2 at most {gm:.3f} at X >= 20, falling as 1/eps^2 X), so R = O(X/eps^2) and the Einstein-Hilbert coefficient V/4 is definite (the constant is not); the uniform band, which jumps at its ends and is not generic, has |R|/K^2 up to {um:.3f}")
print(f"\n{sum(R_)}/{len(R_)} checks pass"); sys.exit(0 if all(R_) else 1)
