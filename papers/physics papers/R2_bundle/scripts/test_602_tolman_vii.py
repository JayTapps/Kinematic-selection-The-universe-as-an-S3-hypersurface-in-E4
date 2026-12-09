#!/usr/bin/env python3
"""
test_602 -- TOLMAN VII IN CLOSED FORM: THE LAPSE IS THE TILT TIMES THE FOCUSING ON A NON-UNIFORM STAR, THE CENTRE'S
            REDSHIFT IS ALL FOCUSING, AND THE WEAK-FIELD LIMIT IS NEWTON'S INNER-PLUS-OUTER SPLIT

For R2 ("Clocks inside a star"), Proposition 6.1, Example 6.2, and the Tolman VII rows of Corollary 3.4 and
Proposition 4.1.

Conventions. G = c = 1, R = 1. Density rho = rho_c (1 - r^2). Z := 1/g_rr = 1 - 2m/r = 1 - a x + b x^2 with x = r^2,
a = 8 pi rho_c/3, b = 8 pi rho_c/5. Compactness q = 2M/R, so M = q/2 and rho_c = 15 q/(16 pi). Riemann conventions as
in test_600. The lapse equation and the closed form are checked exactly (symbolic). The star's constants are exact
expressions; they, the pressure, the quadrature for F and all comparisons are evaluated with mpmath at 40 significant
digits (mp.dps = 40); the quadrature is mp.quad (tanh-sinh) on [r, 1].

PRE-REGISTERED:
  P1 [OS] (Proposition 6.1) (i) For -N^2 dt^2 + dr^2/Z + r^2 dOmega^2 with general N(r), Z(r), the Einstein tensor
     (computed from the curvature) gives, with N(r) = n(r^2), Z(r) = Z(r^2):
     N (G^r_r - G^theta_theta) = -x [4 Z n'' + 2 Z' n' + ((x Z' - Z + 1)/x^2) n] (primes d/dx), and
     rho = -G^t_t/8 pi = (1 - Z - 2 x Z')/(8 pi x) ... checked as rho = m'/(4 pi r^2) with m = r(1 - Z)/2.
     (ii) For Z = 1 - a x + b x^2: (x Z' - Z + 1)/x^2 = b, the density is rho_c (1 - r^2), and with
     phi = (1/2) ln(2 sqrt(b Z) + 2 b x - a): dphi/dx = sqrt(b)/(2 sqrt Z), and n = C1 cos(phi) + C2 sin(phi)
     satisfies the isotropy equation identically (symbolic in a, b, C1, C2).
     (iii) Matching to Schwarzschild at R = 1, N(1) = sqrt(1 - q), N'(1) = (q/2)/sqrt(1 - q), gives
     C1 = N1 cos(phi1) - (N1'/phi1') sin(phi1), C2 = N1 sin(phi1) + (N1'/phi1') cos(phi1), and then p(1) = 0 exactly
     (p = G^r_r/8 pi), for every q (symbolic).
  P2 [OS] (Example 6.2) At q = 3/10: a = 3/4, b = 9/20, Z(1) = 7/10. p > 0, rho + p > 0 on [0, 1) and N > 0 on [0, 1]
     (r = 1e-5 and 100 points k/100). The embedding is not umbilic: P - Q = 4 pi (rho - rhobar) = -(8 pi/5) rho_c r^2, and
     4 pi (rhobar - rho) at r = 1/2 is 9/80 exactly.
  P3 [OS] (Example 6.2, Corollary 3.4) N(r) = sqrt(Z(r)) exp(-4 pi int_r^1 s (rho + p)/Z ds) at r = 1e-25, 1/4, 1/2,
     3/4, to better than 1e-30; N <= sqrt(Z) there; at the centre sqrt(Z) = 1 and N(0) = F(0) = 0.6925 to 4 digits.
  P4 [Newtonian] (Proposition 4.1) For q = 1e-4 and q = 1e-5, at r = 1e-25, 1/4, 1/2, 3/4, the largest of
     |ln N - Phi_in - Phi_out|, |ln sqrt(Z) - Phi_in| and |ln F - Phi_out| is O(q^2): the ratio of the two maxima lies in
     [50, 200]. Phi_in = -m(r)/r = -4 pi rho_c (r^2/3 - r^4/5), Phi_out = -4 pi rho_c [(1 - r^2)/2 - (1 - r^4)/4].

Re-posed checks (first run, 1 November 2026): the first version checked isotropy by simplifying the full Einstein tensor
of the closed-form metric, and solved the matching with sp.solve; it did not finish in 2 minutes. P1 now checks the
same statement through the reduced equation (i), and the matching through the explicit inverse (iii). No claim changed.
Second run: P2's near-centre pressure sample was at r = 1e-25, where p = [Z(2N'/rN + 1/r^2) - 1/r^2]/8 pi cancels two
terms of size 1e50 at 40 digits and returned 0.0. The sample is now at r = 1e-5 (1/r^2 = 1e10). No claim changed.
"""
import sys
import time
import sympy as sp
import mpmath as mp

T0 = time.time()
FAILURES = []
mp.mp.dps = 40


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def einstein(g, X):
    n = len(X)
    gi = g.inv()
    Gam = [[[sp.simplify(sum(gi[a, e] * (sp.diff(g[e, b], X[c]) + sp.diff(g[e, c], X[b]) - sp.diff(g[b, c], X[e]))
                             for e in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]

    def Rm(a, b, c, d):
        return (sp.diff(Gam[a][d][b], X[c]) - sp.diff(Gam[a][c][b], X[d])
                + sum(Gam[a][c][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][c][b] for e in range(n)))
    Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(Rm(a, b, a, d) for a in range(n))))
    Rs = sp.simplify(sum(gi[b, d] * Ric[b, d] for b in range(n) for d in range(n)))
    return sp.simplify(gi * Ric - Rs / 2 * sp.eye(n))


t, r, th, ph = sp.symbols("t r theta phi", positive=True)
x = sp.Symbol("x", positive=True)
a, b = sp.symbols("a b", positive=True)
C1, C2 = sp.symbols("C1 C2", real=True)

# ------------------------------------------------------------------------------------------------- P1 the closed form
print("P1  [OS] the lapse equation in x = r^2; Tolman VII's closed form; the matching")
Nr = sp.Function("N")(r)
Zr = sp.Function("Z")(r)
Gud = einstein(sp.diag(-Nr ** 2, 1 / Zr, r ** 2, r ** 2 * sp.sin(th) ** 2), [t, r, th, ph])
n_, Zx_ = sp.Function("n"), sp.Function("Zx")
iso_r = sp.simplify(Nr * (Gud[1, 1] - Gud[2, 2]))
iso_x = sp.simplify(iso_r.subs({Nr: n_(r ** 2), Zr: Zx_(r ** 2)}).doit().subs(r, sp.sqrt(x)))
nn, ZZ = n_(x), Zx_(x)
red = -x * (4 * ZZ * sp.diff(nn, x, 2) + 2 * sp.diff(ZZ, x) * sp.diff(nn, x)
            + (x * sp.diff(ZZ, x) - ZZ + 1) / x ** 2 * nn)
ok_i = sp.simplify(iso_x - red) == 0
m_r = r * (1 - Zr) / 2
ok_i &= sp.simplify(-Gud[0, 0] / (8 * sp.pi) - sp.diff(m_r, r) / (4 * sp.pi * r ** 2)) == 0
Zt = 1 - a * x + b * x ** 2
ok_ii = sp.simplify((x * sp.diff(Zt, x) - Zt + 1) / x ** 2 - b) == 0
rhoc = sp.Symbol("rho_c", positive=True)
mT = (r * (1 - Zt.subs(x, r ** 2)) / 2).subs({a: 8 * sp.pi * rhoc / 3, b: 8 * sp.pi * rhoc / 5})
ok_ii &= sp.simplify(sp.diff(mT, r) / (4 * sp.pi * r ** 2) - rhoc * (1 - r ** 2)) == 0
phx = sp.log(2 * sp.sqrt(b * Zt) + 2 * b * x - a) / 2
ok_ii &= sp.simplify(sp.diff(phx, x) - sp.sqrt(b) / (2 * sp.sqrt(Zt))) == 0
ncand = C1 * sp.cos(phx) + C2 * sp.sin(phx)
# isotropy equation with dphi/dx substituted: d/dx = phi_x d/dphi
P_ = sp.Symbol("P_")
nP = C1 * sp.cos(P_) + C2 * sp.sin(P_)
phi_x = sp.sqrt(b) / (2 * sp.sqrt(Zt))
dn = sp.diff(nP, P_) * phi_x
d2n = sp.diff(nP, P_, 2) * phi_x ** 2 + sp.diff(nP, P_) * sp.diff(phi_x, x)
lhs = 4 * Zt * d2n + 2 * sp.diff(Zt, x) * dn + b * nP
ok_ii &= sp.simplify(lhs) == 0
# matching (iii), symbolic in q
q = sp.Symbol("q", positive=True)
ph1, dph1, N1, dN1 = sp.symbols("phi1 dphi1 N1 dN1", real=True)
C1m = N1 * sp.cos(ph1) - (dN1 / dph1) * sp.sin(ph1)
C2m = N1 * sp.sin(ph1) + (dN1 / dph1) * sp.cos(ph1)
ok_iii = sp.simplify(C1m * sp.cos(ph1) + C2m * sp.sin(ph1) - N1) == 0
ok_iii &= sp.simplify((-C1m * sp.sin(ph1) + C2m * sp.cos(ph1)) * dph1 - dN1) == 0
Z1 = 1 - q
p1 = (Z1 * (2 * ((q / 2) / sp.sqrt(1 - q)) / sp.sqrt(1 - q) + 1) - 1) / (8 * sp.pi)
ok_iii &= sp.simplify(p1) == 0
ok_iii &= sp.simplify((Gud[1, 1] - (Zr * (2 * sp.diff(Nr, r) / (r * Nr) + 1 / r ** 2) - 1 / r ** 2))) == 0
check("N (G^r_r - G^th_th) = -x [4 Z n'' + 2 Z' n' + ((x Z' - Z + 1)/x^2) n]; rho = m'/(4 pi r^2)", ok_i)
check("Tolman VII: (x Z' - Z + 1)/x^2 = b; rho = rho_c(1 - r^2); n = C1 cos phi + C2 sin phi solves it", ok_ii)
check("matching inverse; p(1) = 0 for every q", ok_iii)


# ------------------------------------------------------------------------------------------------- the star at q
class Star:
    def __init__(self, qv):
        assert isinstance(qv, sp.Rational)
        self.q = mp.mpf(qv.p) / qv.q
        self.rc = 15 * self.q / (16 * mp.pi)
        self.a = 8 * mp.pi * self.rc / 3
        self.b = 8 * mp.pi * self.rc / 5
        N1 = mp.sqrt(1 - self.q)
        dN1 = (self.q / 2) / mp.sqrt(1 - self.q)          # d/dr at r = 1
        ph1 = self.phi(1)
        dph1 = self.dphi_dr(1)
        self.C1 = N1 * mp.cos(ph1) - (dN1 / dph1) * mp.sin(ph1)
        self.C2 = N1 * mp.sin(ph1) + (dN1 / dph1) * mp.cos(ph1)

    def Z(self, r):
        x = r * r
        return 1 - self.a * x + self.b * x * x

    def phi(self, r):
        x = r * r
        return mp.log(2 * mp.sqrt(self.b * self.Z(r)) + 2 * self.b * x - self.a) / 2

    def dphi_dr(self, r):
        return 2 * r * mp.sqrt(self.b) / (2 * mp.sqrt(self.Z(r)))

    def N(self, r):
        p = self.phi(r)
        return self.C1 * mp.cos(p) + self.C2 * mp.sin(p)

    def dN(self, r):
        p = self.phi(r)
        return (-self.C1 * mp.sin(p) + self.C2 * mp.cos(p)) * self.dphi_dr(r)

    def rho(self, r):
        return self.rc * (1 - r * r)

    def p(self, r):
        return (self.Z(r) * (2 * self.dN(r) / (r * self.N(r)) + 1 / r ** 2) - 1 / r ** 2) / (8 * mp.pi)

    def F(self, r):
        return mp.e ** (-4 * mp.pi * mp.quad(lambda s: s * (self.rho(s) + self.p(s)) / self.Z(s), [r, 1]))


print("P2  [OS] the star at 2M/R = 3/10")
S = Star(sp.Rational(3, 10))
ok_par = (abs(S.a - mp.mpf(3) / 4) < mp.mpf("1e-38") and abs(S.b - mp.mpf(9) / 20) < mp.mpf("1e-38")
          and abs(S.Z(1) - mp.mpf(7) / 10) < mp.mpf("1e-38") and abs(S.p(mp.mpf(1))) < mp.mpf("1e-36"))
grid = [mp.mpf(k) / 100 for k in range(1, 101)]
ok_pos = all(S.p(v) > 0 and S.rho(v) + S.p(v) > 0 for v in grid[:-1]) and all(S.N(v) > 0 for v in grid)
ok_pos &= S.p(mp.mpf("1e-5")) > 0
rcs = sp.Symbol("rho_c", positive=True)
rr = sp.Symbol("r", positive=True)
mr = 4 * sp.pi * rcs * (rr ** 3 / 3 - rr ** 5 / 5)
PmQ = sp.simplify(4 * sp.pi * (rcs * (1 - rr ** 2) - 3 * mr / (4 * sp.pi * rr ** 3)))
ok_um = sp.simplify(PmQ + sp.Rational(8, 5) * sp.pi * rcs * rr ** 2) == 0
ok_um &= sp.simplify(-PmQ.subs({rr: sp.Rational(1, 2), rcs: 15 * sp.Rational(3, 10) / (16 * sp.pi)}) - sp.Rational(9, 80)) == 0
check("a = 3/4, b = 9/20, Z(1) = 7/10, p(1) = 0 (40 digits)", ok_par, f"p(1) = {mp.nstr(S.p(mp.mpf(1)), 3)}")
check("p > 0, rho + p > 0, N > 0 on [0, 1) (101 points)", ok_pos, f"p(1e-5) = {mp.nstr(S.p(mp.mpf('1e-5')), 10)}")
check("not umbilic: P - Q = -(8 pi/5) rho_c r^2; 4 pi (rhobar - rho)(1/2) = 9/80", ok_um)

print("P3  [OS] tilt times focusing, 40 digits")
pts = (mp.mpf("1e-25"), mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4)
errs, below = [], True
for rv in pts:
    lhs, tilt = S.N(rv), mp.sqrt(S.Z(rv))
    errs.append(abs(lhs - tilt * S.F(rv)))
    below &= lhs <= tilt
N0 = S.N(pts[0])
ok_fac = max(errs) < mp.mpf("1e-30")
ok_c = abs(mp.sqrt(S.Z(pts[0])) - 1) < mp.mpf("1e-40") and abs(N0 - mp.mpf("0.6925")) < mp.mpf("5e-5")
check("N = sqrt(Z) F at r = 0, 1/4, 1/2, 3/4", ok_fac, f"max |N - sqrt(Z) F| = {mp.nstr(max(errs), 3)}")
check("N <= sqrt(Z); centre: sqrt(Z) = 1, N(0) = F(0)", below and ok_c, f"N(0) = {mp.nstr(N0, 12)}")

print("P4  [Newtonian] weak field: each factor its own half of Newton's potential")


def dev(qv):
    Sx = Star(qv)
    out = []
    for rv in pts:
        Pin = -4 * mp.pi * Sx.rc * (rv ** 2 / 3 - rv ** 4 / 5)
        Pout = -4 * mp.pi * Sx.rc * ((1 - rv ** 2) / 2 - (1 - rv ** 4) / 4)
        out.append(max(abs(mp.log(Sx.N(rv)) - Pin - Pout), abs(mp.log(mp.sqrt(Sx.Z(rv))) - Pin),
                       abs(mp.log(Sx.F(rv)) - Pout)))
    return max(out)


d4, d5 = dev(sp.Rational(1, 10 ** 4)), dev(sp.Rational(1, 10 ** 5))
ratio = d4 / d5
check("deviations are O(q^2): ratio between q = 1e-4 and 1e-5 in [50, 200]", 50 < ratio < 200,
      f"dev(1e-4) = {mp.nstr(d4, 3)}, dev(1e-5) = {mp.nstr(d5, 3)}, ratio = {mp.nstr(ratio, 5)}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_602: FAILURES:", FAILURES)
    sys.exit(1)
print("test_602: ALL PASS")
