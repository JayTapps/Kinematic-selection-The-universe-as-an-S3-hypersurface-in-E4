#!/usr/bin/env python3
"""
test_321 -- THE COSMOLOGICAL SECTOR: THE CONCENTRIC STACK WITH MATTER IS CLOSED FRW, FRIEDMANN AND
            ACCELERATION FROM THE INDUCED EQUATIONS; H FALLS BY rho + p; THE STACK IS E^4 UP TO a^2/r^2

Write-up: KS_extensions_writeup_oct26.md, L37 (derivation §84). Canon used: Theorem 25.4 (concentric
placement), §25a (the rate equation from the induced action), §4a.2c (the stack in u = ln a; the advance
as conformal time), L36.5 (in a uniform star the conformal factor sits on the leaf). G = c = 1.

PRE-REGISTERED:
  P1 [OS] On ds^2 = a(eta)^2 (-d eta^2 + d chi^2 + sin^2 chi dOmega^2) the field equations give
          Friedmann, H^2 + 1/a^2 = 8 pi rho/3 (H = a'/a^2), and isotropic pressure
          8 pi p = -(2 a a'' - a'^2 + a^2)/a^4; together dH/dt - 1/a^2 = -4 pi (rho + p) and
          (d^2a/dt^2)/a = -(4 pi/3)(rho + 3p).
  P2 [OS] Dust a = A(1 - cos eta) (rho a^3 constant, p = 0), radiation a = A sin eta (p = rho/3, rho a^4
          constant) and the reflection leaf's de Sitter a = 1/(H0 cos eta) (p = -rho, rho constant) all solve them.
  P3 [M]  The Weyl tensor vanishes for every a(eta), and the Euclidean stack a(s)^2 (ds^2 + dOmega_3^2)
          is (a(ln r)^2/r^2) delta on E^4 with s = ln r: the advance is the dilation, the leaves concentric
          spheres, and the conformal factor sits along the advance (a uniform star's sits on the leaf,
          L36.5).
  P4 [OS] Light in the stack: for radial null k, R_ab k^a k^b = 8 pi (rho + p)(u.k)^2 = 8 pi T_kk: the
          same rho + p focuses light here as in a star (L36), and it is what makes H fall (P1); for the
          vacuum term (rho + p = 0) neither happens.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


et, chi, th, ph = sp.symbols("eta chi theta phi", positive=True)
X = [et, chi, th, ph]


def geometry(gdiag, x=X):
    n = len(x)
    g = sp.diag(*gdiag)
    gi = sp.diag(*[1 / gg for gg in gdiag])
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
                             for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]

    def Rup(a, b, c, d):
        return (sp.diff(Gam[a][b][d], x[c]) - sp.diff(Gam[a][b][c], x[d])
                + sum(Gam[a][c][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][c] for e in range(n)))

    Rl = {}
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(n):
                for d in range(c + 1, n):
                    if (a, b) <= (c, d):
                        Rl[(a, b, c, d)] = sp.simplify(g[a, a] * Rup(a, b, c, d))

    def Riem(a, b, c, d):
        s = 1
        if a > b:
            a, b, s = b, a, -s
        if c > d:
            c, d, s = d, c, -s
        if a == b or c == d:
            return 0
        if (a, b) > (c, d):
            a, b, c, d = c, d, a, b
        return s * Rl[(a, b, c, d)]

    Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(gi[a, a] * Riem(a, b, a, d) for a in range(n))))
    Rs = sp.simplify(sum(gi[a, a] * Ric[a, a] for a in range(n)))

    def Weyl(a, b, c, d):
        val = Riem(a, b, c, d)
        val -= sp.Rational(1, 2) * (g[a, c] * Ric[b, d] - g[a, d] * Ric[b, c] - g[b, c] * Ric[a, d] + g[b, d] * Ric[a, c])
        val += Rs / 6 * (g[a, c] * g[b, d] - g[a, d] * g[b, c])
        return sp.simplify(val)

    return dict(g=g, gi=gi, Ric=Ric, R=Rs, Weyl=Weyl)


a = sp.Function("a")(et)
geo = geometry([-a ** 2, a ** 2, a ** 2 * sp.sin(chi) ** 2, a ** 2 * sp.sin(chi) ** 2 * sp.sin(th) ** 2])
Gmix = [sp.simplify(geo["gi"][i, i] * geo["Ric"][i, i] - geo["R"] / 2) for i in range(4)]
rho = sp.simplify(-Gmix[0] / (8 * sp.pi))
p = sp.simplify(Gmix[1] / (8 * sp.pi))

# ---------------------------------------------------------------- P1
print("P1  Friedmann and acceleration from the induced field equations")
ap, app = a.diff(et), a.diff(et, 2)
H = ap / a ** 2                                                     # (da/dt)/a with dt = a d eta
dHdt = sp.diff(H, et) / a
addot_over_a = (sp.diff(ap / a, et) / a) / a                         # d^2 a/dt^2 / a
ok = sp.simplify(H ** 2 + 1 / a ** 2 - 8 * sp.pi * rho / 3) == 0
ok &= sp.simplify(p + (2 * a * app - ap ** 2 + a ** 2) / (8 * sp.pi * a ** 4)) == 0
ok &= all(sp.simplify(Gmix[i] - Gmix[1]) == 0 for i in (2, 3))
ok &= sp.simplify(dHdt - 1 / a ** 2 + 4 * sp.pi * (rho + p)) == 0
ok &= sp.simplify(addot_over_a + sp.Rational(4, 3) * sp.pi * (rho + 3 * p)) == 0
check("H^2 + 1/a^2 = 8 pi rho/3; isotropic p; dH/dt - 1/a^2 = -4 pi (rho + p); a''/a = -(4 pi/3)(rho + 3p)", ok)

# ---------------------------------------------------------------- P2
print("P2  dust, radiation and the reflection leaf's de Sitter")
A0, H0 = sp.symbols("A H_0", positive=True)
cases = {"dust": (A0 * (1 - sp.cos(et)), 3, 0), "radiation": (A0 * sp.sin(et), 4, sp.Rational(1, 3)),
         "de Sitter": (1 / (H0 * sp.cos(et)), 0, -1)}
ok = True
for name, (asol, power, wv) in cases.items():
    r_ = sp.simplify(rho.subs(a, asol).doit())
    p_ = sp.simplify(p.subs(a, asol).doit())
    ok &= sp.simplify(sp.diff(r_ * asol ** power, et)) == 0
    ok &= sp.simplify(p_ - wv * r_) == 0
check("a = A(1 - cos eta), A sin eta, 1/(H0 cos eta): rho a^3, rho a^4, rho constant with p = 0, rho/3, -rho", ok)

# ---------------------------------------------------------------- P3
print("P3  conformally flat; the Euclidean stack is E^4 up to a^2/r^2")
okW = True
for i in range(4):
    for j in range(i + 1, 4):
        for k in range(4):
            for l in range(k + 1, 4):
                if (i, j) <= (k, l):
                    okW &= sp.simplify(geo["Weyl"](i, j, k, l)) == 0
rr, s = sp.symbols("r s", positive=True)
af = sp.Function("a")
# a(s)^2 (ds^2 + dOmega^2) with s = ln r: ds = dr/r, so a^2 (dr^2/r^2 + dOmega^2) = (a(ln r)^2/r^2)(dr^2 + r^2 dOmega^2)
lhs_rr = af(sp.log(rr)) ** 2 * (1 / rr) ** 2                         # coefficient of dr^2
rhs_rr = af(sp.log(rr)) ** 2 / rr ** 2 * 1
lhs_ang = af(sp.log(rr)) ** 2                                         # coefficient of dOmega^2
rhs_ang = af(sp.log(rr)) ** 2 / rr ** 2 * rr ** 2
okE = sp.simplify(lhs_rr - rhs_rr) == 0 and sp.simplify(lhs_ang - rhs_ang) == 0
check("Weyl = 0 for every a(eta); a(s)^2 (ds^2 + dOmega_3^2) = (a(ln r)^2/r^2) delta_E4", okW and okE)

# ---------------------------------------------------------------- P4
print("P4  the same rho + p focuses light and makes H fall")
k0 = sp.symbols("k0")
kv = [k0, k0, 0, 0]                                                   # radial null: g(k,k) = a^2(-k0^2 + k0^2) = 0
Rkk = sp.simplify(sum(geo["Ric"][i, i] * kv[i] ** 2 for i in range(4)))
Tkk = (rho + p) * (a * k0) ** 2                                       # T_ab k^a k^b = (rho + p)(u_a k^a)^2, u_a = (-a, 0, 0, 0)
ok = sp.simplify(Rkk - 8 * sp.pi * Tkk) == 0
ok &= sp.simplify((rho + p).subs(a, 1 / (H0 * sp.cos(et))).doit()) == 0
check("R_kk = 8 pi (rho + p)(u.k)^2 for radial light; zero for the vacuum term", ok)

print()
print(f"test_321: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
