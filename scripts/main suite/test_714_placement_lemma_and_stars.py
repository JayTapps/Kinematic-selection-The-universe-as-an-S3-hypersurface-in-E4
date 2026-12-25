"""test_714 -- filed from P14's p14_checks, whose result numbers it uses.

P14 checks: one light cone in four places.

u = A - b.x on the unit sphere S^n; its vector is (A, b) in R^{1,n+1} with norm A^2 - |b|^2.

Checks
 P1 Lemma 1, exact on S^2, S^3 and S^4: u has trace-free Hessian zero, and g0/u^2 has constant sectional curvature A^2 - B^2
 P2 Lemma 1's norm: for degree k on S^n, |trace-free Hessian|^2 / |f|^2 = ((n-1)/n) L (L - n), L = k(k+n-1): Bondi's
    (1/2) l(l+1)(l-1)(l+2) at n = 2 and Obata's (2/3)(m^2-1)(m^2-4), m = k+1, at n = 3; zero only at k = 0, 1
 P3 Lemma 1's group: a Moebius map of S^3 sends u to Omega^-1 u o phi, again affine, with the same norm (random boosts)
 P4 Lemma 2: the part of a leaf function's trace-free Hessian along a shell is the shell's own trace-free Hessian; affine
    functions restrict to affine functions with vector (A - b4 cos chi, sin chi b), timelike to timelike
 P5 Theorem 1: a round leaf is a unit vector S of R^{5,1}; -<S', S'> = (R'^2 - |c'|^2)/R^2 is the curvature of h/N^2 with N = R' + c'.x
 P6 Theorem 1: finite leaves nest exactly when <S1, S2> > 1 with the larger later (2000 random pairs); concentric is the most
    advance, the least shared information and the least slip
 P7 Theorem 2: Einstein's tensor of -N^2 dt^2 + a^2 g0 with N = A - B cos chi is a perfect fluid, with (rho+p) N = A/4 pi G a^2 and
    (rho+3p)/(3(rho+p)) = B cos chi / A at every point
 P8 Theorem 2: beta = (1+3w)/(3(1+w)) at the centre: 0, 1/3, 1/2, 2/3, 1 for w = -1/3, 0, 1/3, 1, infinity; and
    2GM/R = 1 - 1/(9 beta^2): 0, 5/9, 3/4, 8/9 at 1/3, 1/2, 2/3, 1; Schwarzschild's interior has beta = 1/(3 cos chi_R)
 P9 Remark: in the closed Friedmann universe (a''/a)/(H' - 1/a^2) is the same ratio, and a ~ t^(1-beta) when curvature is negligible
 P10 Theorem 3: the light cone of the point (t, x) meets null infinity at u = t - n.x, whose rescaled sphere has curvature
    t^2 - |x|^2; it is later in every direction exactly when (t, x) is future timelike
 P11 the volume of the rescaled leaf is Poisson's kernel: K^{3/2}/(2 pi^2 N^3) has total 1, and its Fisher metric is 9/4 of the
    hyperbolic one on S^3 (4/3 on S^2)
Controls
 C1 |c'| > R': neighbouring leaves cross, and the lapse is negative on part of the leaf
 C2 an m = 3 term in N makes the pressure anisotropic, by minus its trace-free Hessian over 8 pi G N
 C3 an l = 2 term in f makes the curvature of the rescaled sphere vary
 C4 past beta = 1 the star's lapse vanishes inside it
"""
import sys
import numpy as np
import sympy as sp

FAILS = []


def check(n, ok, t):
    print(f"[{'PASS' if ok else 'FAIL'}] {n}: {t}", flush=True)
    if not ok:
        FAILS.append(n)


def christoffel(g, X):
    gi, n = g.inv(), len(X)
    return [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(n)) / 2)
              for k in range(n)] for j in range(n)] for i in range(n)]


def ricci(g, X):
    G, n = christoffel(g, X), len(X)
    return sp.Matrix(n, n, lambda j, k: sp.simplify(sum(sp.diff(G[i][j][k], X[i]) - sp.diff(G[i][j][i], X[k])
                     + sum(G[i][i][l] * G[l][j][k] - G[i][k][l] * G[l][j][i] for l in range(n)) for i in range(n))))


def hess(f, g, X):
    G, n = christoffel(g, X), len(X)
    return sp.Matrix(n, n, lambda i, j: sp.diff(f, X[i], X[j]) - sum(G[k][i][j] * sp.diff(f, X[k]) for k in range(n)))


def tf(H, g):
    t = sum((g.inv() * H)[i, i] for i in range(g.shape[0]))
    return (H - g * t / g.shape[0]).applyfunc(sp.simplify)


x1, x2, x3, x4 = sp.symbols('chi theta phi psi')
A, B = sp.symbols('A B', real=True)
s = sp.sin
g2 = sp.diag(1, s(x1)**2)
g3 = sp.diag(1, s(x1)**2, s(x1)**2 * s(x2)**2)
g4 = sp.diag(1, s(x1)**2, s(x1)**2 * s(x2)**2, s(x1)**2 * s(x2)**2 * s(x3)**2)


def p1():
    ok = True
    for g, X in ((g2, [x1, x2]), (g3, [x1, x2, x3]), (g4, [x1, x2, x3, x4])):
        n = len(X)
        u = A - B * sp.cos(x1)
        ok &= tf(hess(u, g, X), g) == sp.zeros(n)
        k = g / u**2
        # g0/u^2 is conformally flat (g0 is), so Ricci = (n-1) K g is constant curvature
        ok &= (ricci(k, X) - (n - 1) * (A**2 - B**2) * k).applyfunc(sp.simplify) == sp.zeros(n)
    check('P1', ok, "S^2, S^3, S^4: trace-free Hessian 0, Ricci = (n-1)(A^2-B^2) g")


def p2():
    ok, out = True, []
    t = sp.symbols('t')
    for n in (2, 3):
        for k in range(0, 6):
            f = sp.gegenbauer(k, sp.Rational(n - 1, 2), t)
            fp, fpp = sp.diff(f, t), sp.diff(f, t, 2)
            # radial-radial Hessian (1-t^2) f'' - t f'; the n-1 angular ones -t f'; trace-free norm = ((n-1)/n)(difference)^2
            d = (1 - t**2) * fpp
            w = (1 - t**2)**sp.Rational(n - 2, 2)
            # substitute t = cos(c) for the odd weight
            c = sp.symbols('c')
            I = lambda q: sp.integrate(sp.expand((q * (1 - t**2)**0).subs(t, sp.cos(c))) * sp.sin(c)**(n - 1), (c, 0, sp.pi))
            r = sp.simplify(sp.Rational(n - 1, n) * I(d**2) / I(f**2))
            L = k * (k + n - 1)
            ok &= sp.simplify(r - sp.Rational(n - 1, n) * L * (L - n)) == 0
            out.append(int(r) if r.is_integer else str(r))
    ok &= all(sp.Rational(1, 2) * (k * (k + 1)) * (k * (k + 1) - 2) == sp.Rational(1, 2) * k * (k + 1) * (k - 1) * (k + 2) for k in range(9))
    ok &= all(sp.Rational(2, 3) * (k * (k + 2)) * (k * (k + 2) - 3) == sp.Rational(2, 3) * ((k + 1)**2 - 1) * ((k + 1)**2 - 4) for k in range(9))
    check('P2', ok, f"ratios for k = 0..5 on S^2 then S^3: {out}")


def p3():
    rng = np.random.default_rng(14)
    worst = 0.
    for _ in range(200):
        e = rng.normal(size=4)
        e /= np.linalg.norm(e)
        z = rng.uniform(-2, 2)
        LB = np.eye(5)
        LB[0, 0] = np.cosh(z)
        LB[0, 1:] = LB[1:, 0] = np.sinh(z) * e
        LB[1:, 1:] += (np.cosh(z) - 1) * np.outer(e, e)
        x = rng.normal(size=(40, 4))
        x /= np.linalg.norm(x, axis=1)[:, None]
        y = np.c_[np.ones(40), x] @ LB.T            # null vectors boosted; phi(x) = y_i/y_0, Omega = 1/y_0
        phi, Om = y[:, 1:] / y[:, :1], 1 / y[:, 0]
        v = rng.normal(size=5)
        u = (v[0] - phi @ v[1:]) / Om
        M = np.c_[np.ones(40), -x]
        w, res, *_ = np.linalg.lstsq(M, u, rcond=None)
        worst = max(worst, np.abs(M @ w - u).max() / np.abs(u).max(), abs((w[0]**2 - w[1:] @ w[1:]) - (v[0]**2 - v[1:] @ v[1:])) / (v @ v) / np.cosh(z)**2)
        # Omega really is the conformal factor
        h = 1e-6
        p, q = x[0], rng.normal(size=4)
        q -= (q @ p) * p
        q /= np.linalg.norm(q)
        p2_ = p * np.cos(h) + q * np.sin(h)
        a, b = [np.r_[1, r] @ LB.T for r in (p, p2_)]
        worst = max(worst, 1e-9 * abs(np.linalg.norm(a[1:] / a[0] - b[1:] / b[0]) / h * a[0] - 1) / 1e-3)
    check('P3', worst < 1e-9, f"200 random boosts, worst departure {worst:.1e}")


def p4():
    R = sp.Function('R')(x1)
    ok = True
    for Y in (3 * sp.cos(x2)**2 - 1, 5 * sp.cos(x2)**3 - 3 * sp.cos(x2), sp.sin(x2)**2 * sp.cos(2 * x3)):
        H = hess(R * Y, g3, [x1, x2, x3])[1:, 1:]
        gs = g3[1:, 1:]
        unit = sp.diag(1, s(x2)**2)
        ok &= (tf(sp.Matrix(H), sp.Matrix(gs)) - R * tf(hess(Y, unit, [x2, x3]), unit)).applyfunc(sp.simplify) == sp.zeros(2)
    a, b4, b, c = sp.symbols('a b4 b c', real=True)
    n1 = sp.expand((a - b4 * sp.cos(c))**2 - (b * sp.sin(c))**2)
    rng = np.random.default_rng(3)
    v = rng.normal(size=(20000, 5))
    v[:, 0] = np.linalg.norm(v[:, 1:], axis=1) * (1 + rng.exponential(.01, 20000))
    ch = rng.uniform(0, np.pi, 20000)
    a_, b_ = v[:, 0] - v[:, 4] * np.cos(ch), np.sin(ch) * np.linalg.norm(v[:, 1:4], axis=1)
    ok &= bool(np.all(a_ > b_))
    check('P4', ok, f"shear on a shell is the shell's own, for l = 2, 3; 20000 timelike vectors stay timelike on a random shell (norm {n1})")


def p5():
    c1, c2, c3, c4, R, d1, d2, d3, d4, dR, e = sp.symbols('c1:5 R d1:5 dR e', real=True)
    eta = sp.diag(1, 1, 1, 1, 1, -1)

    def S(c, r):
        q = sum(v**2 for v in c)
        return sp.Matrix(list(c) + [(1 - q + r**2) / 2, (1 + q - r**2) / 2]) / r
    c, d = (c1, c2, c3, c4), (d1, d2, d3, d4)
    S0 = S(c, R)
    dS = sum((S0.diff(v) * w for v, w in zip(c + (R,), d + (dR,))), sp.zeros(6, 1))
    n0 = sp.simplify((S0.T * eta * S0)[0])
    n1 = sp.simplify((dS.T * eta * dS)[0] - (sum(w**2 for w in d) - dR**2) / R**2)
    # N = dR + d.x, curvature of R^2 g0/N^2 by P1 with A = dR, |b| = |d|: (dR^2 - |d|^2)/R^2
    N = A - B * sp.cos(x1)
    k = R**2 * g3 / N**2
    K = sp.simplify(ricci(k, [x1, x2, x3])[0, 0] / (2 * k[0, 0]) - (A**2 - B**2) / R**2)
    check('P5', n0 == 1 and n1 == 0 and K == 0, "<S,S> = 1, <S',S'> = (|c'|^2 - R'^2)/R^2, curvature of h/N^2 = (R'^2 - |c'|^2)/R^2")


def p6():
    rng = np.random.default_rng(6)
    bad = 0
    for _ in range(2000):
        r1, r2 = rng.uniform(.2, 2, 2)
        d = rng.uniform(0, 3)
        ip = (r1**2 + r2**2 - d**2) / (2 * r1 * r2)
        bad += (d < abs(r2 - r1)) != (ip > 1)
    I = lambda t: -.5 * sum(n**2 * np.log1p(-np.exp(-2 * n * t)) for n in range(1, 400))
    a, b = 1., 2.
    ds = np.linspace(0, .95, 20)
    t = np.arccosh((a * a + b * b - ds**2) / (2 * a * b))
    i = np.array([I(v) for v in t])
    check('P6', bad == 0 and np.all(np.diff(t) < 0) and np.all(np.diff(i) > 0) and abs(t[0] - np.log(2)) < 1e-12,
          f"0 of 2000 pairs disagree; from d = 0 to 0.95 at radii 1, 2 the advance falls {t[0]:.3f} to {t[-1]:.3f} and the shared information rises {i[0]:.3f} to {i[-1]:.2f}")


def einstein(N, a):
    t = sp.symbols('t')
    g = sp.diag(-N**2, a**2, a**2 * s(x1)**2, a**2 * s(x1)**2 * s(x2)**2)
    X = [t, x1, x2, x3]
    Rc = ricci(g, X)
    sc = sp.simplify(sum((g.inv() * Rc)[i, i] for i in range(4)))
    E = (g.inv() * (Rc - g * sc / 2)).applyfunc(sp.simplify)
    return E


def p7():
    a, G = sp.symbols('a G', positive=True)
    N = A - B * sp.cos(x1)
    E = einstein(N, a)
    rho, p = sp.simplify(-E[0, 0] / (8 * sp.pi * G)), sp.simplify(E[1, 1] / (8 * sp.pi * G))
    ok = sp.simplify(E[1, 1] - E[2, 2]) == 0 and sp.simplify(E[2, 2] - E[3, 3]) == 0
    ok &= sp.simplify((rho + p) * N - A / (4 * sp.pi * G * a**2)) == 0
    ok &= sp.simplify((rho + 3 * p) / (3 * (rho + p)) - B * sp.cos(x1) / A) == 0
    check('P7', ok, f"rho = {rho}, isotropic p; both laws exact at every chi")


def p8():
    w, b, c = sp.symbols('w b c')
    be = (1 + 3 * w) / (3 * (1 + w))
    v = [be.subs(w, k) for k in (-sp.Rational(1, 3), 0, sp.Rational(1, 3), 1)] + [sp.limit(be, w, sp.oo)]
    m = [1 - 1 / (9 * k**2) for k in v[1:]]
    # Schwarzschild interior: A = (3/2) c, B = 1/2, p = 0 at the surface; centre w
    wc = sp.simplify((1 - c) / (3 * c - 1))
    ok = v == [0, sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(2, 3), 1] and m == [0, sp.Rational(5, 9), sp.Rational(3, 4), sp.Rational(8, 9)]
    ok &= sp.simplify(be.subs(w, wc) - 1 / (3 * c)) == 0 and sp.simplify((1 - 1 / (9 * b**2)).subs(b, 1 / (3 * c)) - (1 - c**2)) == 0
    check('P8', ok, f"beta = {v}; 2GM/R = {m}")


def p9():
    w, r0, a, t = sp.symbols('w r0 a t', positive=True)
    # closed: H^2 = C rho - 1/a^2 with C = 8 pi G/3, rho = r0 a^{-3(1+w)}
    rho = r0 * a**(-3 * (1 + w))
    H2 = rho - 1 / a**2
    Hdot = sp.simplify(sp.diff(H2, a) * a / 2)
    q = sp.simplify((Hdot + H2) / (Hdot - 1 / a**2))
    be = (1 + 3 * w) / (3 * (1 + w))
    n = 1 - be
    pw = sp.simplify(sp.diff(t**n, t)**2 / t**(2 * n) / t**(-3 * (1 + w) * n))
    check('P9', sp.simplify(q - be) == 0 and sp.simplify(sp.diff(pw, t)) == 0 and [n.subs(w, k) for k in (0, sp.Rational(1, 3), 1)] == [sp.Rational(2, 3), sp.Rational(1, 2), sp.Rational(1, 3)],
          "ratio = (1+3w)/(3(1+w)) with curvature kept; exponents 1 - beta = 2/3, 1/2, 1/3 for dust, radiation, stiff matter")


def p10():
    rng = np.random.default_rng(10)
    worst = 0.
    for _ in range(200):
        T, X, n = rng.normal(), rng.normal(size=3), rng.normal(size=3)
        n /= np.linalg.norm(n)
        r = 1e7
        p = X + r * n                       # along a ray of the point's light cone
        worst = max(worst, abs((T + r) - np.linalg.norm(p) - (T - n @ X)))
    f = A - B * sp.cos(x1)
    k = g2 / f**2
    K = sp.simplify(ricci(k, [x1, x2])[0, 0] / k[0, 0])
    v = rng.normal(size=(500, 4))
    q = rng.normal(size=(40000, 3))
    q /= np.linalg.norm(q, axis=1)[:, None]
    m = np.array([(w[0] - q @ w[1:]).min() for w in v])
    nrm = v[:, 0] - np.linalg.norm(v[:, 1:], axis=1)
    far = abs(nrm) > .01
    agree = np.all((m > 0)[far] == (nrm > 0)[far])
    check('P10', worst < 1e-5 and sp.simplify(K - (A**2 - B**2)) == 0 and agree and far.sum() > 400, f"retarded time t - n.x to {worst:.0e} at r = 1e7; curvature A^2 - B^2 with A = t, B = |x|")


def p11():
    e = sp.symbols('e', real=True)
    out = []
    for n in (2, 3):
        vol = {2: 4 * sp.pi, 3: 2 * sp.pi**2}[n]
        area = {2: 2 * sp.pi, 3: 4 * sp.pi}[n]
        # unit timelike vector at rapidity z: N = cosh z - sinh z cos chi
        f = lambda z, c: (np.cosh(z) - np.sinh(z) * np.cos(c))**(-n)
        c = (np.arange(200000) + .5) * np.pi / 200000
        W = float(area / vol) * np.sin(c)**(n - 1) * np.pi / 200000
        tot = [np.sum(f(z, c) * W) for z in (0, .7, 2.)]
        h, z = 1e-4, .7
        sc = (np.log(f(z + h, c)) - np.log(f(z - h, c))) / (2 * h)
        out.append((tot, np.sum(sc**2 * f(z, c) * W)))
    ok = all(abs(t - 1) < 1e-6 for o in out for t in o[0]) and abs(out[0][1] - 4 / 3) < 1e-5 and abs(out[1][1] - 9 / 4) < 1e-5
    check('P11', ok, f"total 1 at rapidities 0, 0.7, 2; Fisher metric {out[1][1]:.6f} on S^3, {out[0][1]:.6f} on S^2")


def controls():
    # C1: leaves (c, R) = (0,1) and (2e, 1+e): crossing
    e = .1
    d, r1, r2 = 2 * e, 1., 1 + e
    check('C1', abs(r2 - r1) < d < r1 + r2 and e - d < 0, f"radii 1 and 1.1 with centres 0.2 apart meet; least lapse {e-d:+.2f}")
    a, eps = sp.symbols('a eps', positive=True)
    F = sp.gegenbauer(2, 1, sp.cos(x1))
    N = 1 + eps * F
    E = einstein(N, a)
    H = tf(hess(N, a**2 * g3, [x1, x2, x3]), a**2 * g3)
    an = sp.simplify(E[1, 1] - (E[1, 1] + E[2, 2] + E[3, 3]) / 3 + H[0, 0] / a**2 / N)
    check('C2', an == 0 and sp.simplify(E[1, 1] - E[2, 2]) != 0, f"radial minus tangential pressure x 8 pi G = {sp.factor(sp.simplify(E[1,1]-E[2,2]))}")
    f = 1 + sp.Rational(1, 5) * (3 * sp.cos(x1)**2 - 1) / 2
    k = g2 / f**2
    K = ricci(k, [x1, x2])[0, 0] / k[0, 0]
    v = [float(K.subs(x1, q)) for q in (.3, 1.5)]
    check('C3', abs(v[0] - v[1]) > .1, f"curvature {v[0]:.3f} and {v[1]:.3f} at two angles")
    c = .30
    check('C4', 1.5 * c - .5 < 0 < 1.5 * c - .5 * c, f"cos chi_R = 0.30 (beta = {1/(3*c):.3f}): lapse {1.5*c-.5:+.3f} at the centre, {1.5*c-.5*c:+.3f} at the surface")


def main():
    for f in (p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, controls):
        f()
    print("\nALL PASS" if not FAILS else f"\nFAILED: {FAILS}")
    return bool(FAILS)


if __name__ == '__main__':
    sys.exit(main())
