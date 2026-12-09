#!/usr/bin/env python3
"""
t110 -- the third-family prefactor D, measured from the full nonlinear chain.

PURPOSE.  t108 derived the corrected closed form

    D  =  -d/dr(sqrt(Q)/P)  +  (Phi'/Phi)(sqrt(Q)/P)  -  A Phi'/sqrt(A^2-Phi'^2)      (2.2)
       =  (1/k_mer) d/dr log(k_mer/k_sph)                                             (3.2)

from the recorded components of h~ (f = -sqrt(Q)/P on T_ab, j = A Phi'/sqrt(A^2-Phi'^2)
on dY).  Those two components were taken from the corpus rather than re-derived, which
was the one inherited link in the argument.  This test removes it: f, j and D are all
read off the full chain

    g  ->  Gamma  ->  Ric  ->  M = -G  ->  Ktilde = sqrt(det M) M^-1  ->  Cod

with no closed form used anywhere upstream of the comparison.

METHOD.  Exact rational (eps, x, u)-jets about a rational point on the circle
(bijet.py).  No symbolic trigonometry, no simplification in the chain.  The
perturbation is the pure lapse multipole  A -> A(1 + eps Y_ell(theta)), carried
exactly as (1+eps Y)^2 in g_rr.  Background values (M0 = diag(Q,P,P), Ktilde0 =
diag(P/sqrt Q, sqrt Q, sqrt Q)) are asserted before any derived quantity is used.

PASS CRITERIA (per configuration)
  P1  background M0 = diag(Q,P,P), off-diagonal zero
  P2  background Ktilde0 = diag(P/sqrt Q, sqrt Q, sqrt Q)
  P3  first family reproduces Theorem D:
          C_rthr^(1) = -((Lam-2)/2) A^3/(Phi sqrt(A^2-Phi'^2)) dY        [positive control]
  P4  C_rab^(1) is pure trace-free: C_rphph/sin^2(th) + C_rthth = 0
          (i.e. C_rab really is D T_ab with no trace part)
  P5  MEASURED j  ==  A Phi'/sqrt(A^2-Phi'^2)                            [inherited link 1]
  P6  MEASURED f  ==  -sqrt(Q)/P                                        [inherited link 2]
  P7  MEASURED D  ==  corrected closed form (2.2)
  P8  MEASURED D  ==  curvature form (3.2)
  P9  MEASURED D  !=  recorded form (1.1)                                [the error]

ACROSS configurations
  P10 D is ell-independent            (ell = 2 vs ell = 3, same base and radius)
  P11 D is angle-independent          (two rational points on the circle)
  P12 D == 0 on a constant-curvature-ratio base   (A = 2, Phi = 2r - r^2, ratio = 1/2)

USAGE:  python3 t110_D_bijet.py
"""
import sympy as sp, time
from sympy import Rational as R
import bijet as B

r = sp.Symbol('r')
RESULTS, VERDICTS = [], []


def rec(tag, ok, note=""):
    VERDICTS.append((tag, bool(ok)))
    print(f"    [{'PASS' if ok else 'FAIL'}] {tag}" + (f"  {note}" if note else ""))


def to_eps(a, n):
    """move the eps^0 content of a jet into the eps^n slot"""
    out = B.zero()
    for j in range(B.JX + 1):
        for k in range(B.JU + 1):
            out[n][j][k] = a[0][j][k]
    return out


def legendre_jet(ell):
    """Y_ell = P_ell(cos theta) as a u-jet, and its S^2 eigenvalue Lam."""
    c = B.cos_u()
    if ell == 2:
        Y = B.smul(R(1, 2), B.sub(B.smul(3, B.mul(c, c)), B.const(1)))
    elif ell == 3:
        Y = B.smul(R(1, 2), B.sub(B.smul(5, B.mul(c, B.mul(c, c))), B.smul(3, c)))
    else:
        raise ValueError(ell)
    return Y, R(ell * (ell + 1))


def run(label, Af, Ff, r0, ell, point):
    t0 = time.time()
    B.set_point(*point)
    print(f"\n--- {label}   r0={r0}  ell={ell}  (cos th0, sin th0) = {point}")

    # ---------- base Taylor data (must be rational) ----------
    Ax = [R(sp.nsimplify(sp.diff(Af, r, k).subs(r, r0) / sp.factorial(k))) for k in range(B.JX + 1)]
    Fx = [R(sp.nsimplify(sp.diff(Ff, r, k).subs(r, r0) / sp.factorial(k))) for k in range(B.JX + 1)]
    A0, F0 = Ax[0], Fx[0]
    Ap = R(sp.nsimplify(sp.diff(Af, r).subs(r, r0)))
    Fp = R(sp.nsimplify(sp.diff(Ff, r).subs(r, r0)))
    Fpp = R(sp.nsimplify(sp.diff(Ff, r, 2).subs(r, r0)))
    Q = (A0**2 - Fp**2) / (A0**2 * F0**2)
    P = (Ap * Fp - A0 * Fpp) / (A0**3 * F0)
    assert Q > 0 and P > 0, "off the positive branch"

    A_ = B.poly_x(Ax)
    F_ = B.poly_x(Fx)
    sin_t = B.sin_u()
    Y, Lam = legendre_jet(ell)
    dY = B.du(Y)                                   # d_theta Y
    T = B.add(B.du(dY), B.smul(Lam / 2, Y))        # traceless Hessian T_thth[Y], unit S^2
    T0, dY0 = T[0][0][0], dY[0][0][0]
    assert T0 != 0 and dY0 != 0, "harmonic degenerate at this angular point"

    # ---------- metric:  A -> A(1 + eps Y),  exact ----------
    one_plus = B.add(B.const(1), to_eps(Y, 1))
    A2 = B.mul(B.mul(A_, A_), B.mul(one_plus, one_plus))
    F2 = B.mul(F_, F_)
    g = [[B.zero() for _ in range(3)] for _ in range(3)]
    g[0][0] = A2
    g[1][1] = F2
    g[2][2] = B.mul(F2, B.mul(sin_t, sin_t))

    # ---------- inverse metric, verified ----------
    ginv = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        ginv[i][i] = B.inv(g[i][i])
    for i in range(3):
        acc = B.mul(g[i][i], ginv[i][i])
        assert acc[0][0][0] == 1 and acc[1][0][0] == 0, "ginv bad"

    D = [B.dx, B.du, lambda a: B.zero()]

    # ---------- Christoffels ----------
    dg = [[[D[k](g[i][j]) for k in range(3)] for j in range(3)] for i in range(3)]
    Gam = [[[None] * 3 for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for j in range(3):
                acc = B.zero()
                for m in range(3):
                    t = B.sub(B.add(dg[m][i][j], dg[m][j][i]), dg[i][j][m])
                    acc = B.add(acc, B.mul(ginv[l][m], t))
                Gam[l][i][j] = B.smul(R(1, 2), acc)

    # ---------- Ricci, scalar, M ----------
    Ric = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = B.zero()
            for l in range(3):
                acc = B.add(acc, D[l](Gam[l][i][j]))
                acc = B.sub(acc, D[j](Gam[l][i][l]))
                for m in range(3):
                    acc = B.add(acc, B.mul(Gam[l][l][m], Gam[m][i][j]))
                    acc = B.sub(acc, B.mul(Gam[l][j][m], Gam[m][i][l]))
            Ric[i][j] = acc
    Rs = B.zero()
    for i in range(3):
        for j in range(3):
            Rs = B.add(Rs, B.mul(ginv[i][j], Ric[i][j]))
    Mlow = [[B.smul(-1, B.sub(Ric[i][j], B.smul(R(1, 2), B.mul(Rs, g[i][j]))))
             for j in range(3)] for i in range(3)]
    M = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = B.zero()
            for m in range(3):
                acc = B.add(acc, B.mul(ginv[i][m], Mlow[m][j]))
            M[i][j] = acc

    # P1 background
    okM = all(M[i][i][0][0][0] == t for i, t in enumerate([Q, P, P])) \
        and M[0][1][0][0][0] == 0 and M[1][0][0][0][0] == 0
    rec("P1", okM, f"M0 = diag({Q}, {P}, {P})")

    # ---------- Ktilde = sqrt(det M) M^-1, lowered with g ----------
    def det3(X):
        t = B.zero()
        for (p, q, s2, sg) in [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
                               (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]:
            t = B.add(t, B.smul(sg, B.mul(X[0][p], B.mul(X[1][q], X[2][s2]))))
        return t

    def adj3(X):
        Aj = [[B.zero() for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                r1, r2 = [a for a in range(3) if a != i]
                c1, c2 = [a for a in range(3) if a != j]
                cof = B.sub(B.mul(X[r1][c1], X[r2][c2]), B.mul(X[r1][c2], X[r2][c1]))
                Aj[j][i] = B.smul((-1)**(i + j), cof)
        return Aj

    dM = det3(M)
    sq = B.sqrtj(dM)
    invM = [[B.mul(adj3(M)[i][j], B.inv(dM)) for j in range(3)] for i in range(3)]
    Kmix = [[B.mul(sq, invM[i][j]) for j in range(3)] for i in range(3)]
    K = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = B.zero()
            for m in range(3):
                acc = B.add(acc, B.mul(g[i][m], Kmix[m][j]))
            K[i][j] = acc

    # P2 background Ktilde
    sQ = sp.sqrt(Q)
    tgt = [P / sQ, sQ, sQ]
    okK = all(sp.simplify(Kmix[i][i][0][0][0] - tgt[i]) == 0 for i in range(3))
    rec("P2", okK, f"Ktilde0 = diag({sp.nsimplify(tgt[0])}, {sp.nsimplify(sQ)}, {sp.nsimplify(sQ)})")

    # ---------- Codazzi ----------
    def cod(a, j, k):
        t = B.sub(D[a](K[j][k]), D[j](K[a][k]))
        for m in range(3):
            t = B.sub(t, B.mul(Gam[m][a][j], K[m][k]))
            t = B.sub(t, B.mul(Gam[m][a][k], K[j][m]))
            t = B.add(t, B.mul(Gam[m][j][a], K[m][k]))
            t = B.add(t, B.mul(Gam[m][j][k], K[a][m]))
        return t

    C_rthr = B.val(cod(0, 1, 0), 1)
    C_rthth = B.val(cod(0, 1, 1), 1)
    C_rphph = B.val(cod(0, 2, 2), 1)
    s2 = (B.mul(sin_t, sin_t))[0][0][0]

    # P3 first family (Theorem D positive control)
    pred1 = -(Lam - 2) / 2 * A0**3 / (F0 * sp.sqrt(A0**2 - Fp**2)) * dY0
    rec("P3", sp.simplify(C_rthr - pred1) == 0,
        f"C_rthr = {sp.nsimplify(sp.simplify(C_rthr))}")

    # P4 pure trace-free
    rec("P4", sp.simplify(C_rphph / s2 + C_rthth) == 0, "no trace part in C_rab")

    # ---------- measured f, j, D ----------
    j_meas = sp.simplify(B.val(K[0][1], 1) / dY0)
    Kth, Kph = B.val(K[1][1], 1), B.val(K[2][2], 1)
    f_meas = sp.simplify((Kth - (Kth + Kph / s2) / 2) / T0)
    D_meas = sp.simplify(C_rthth / T0)

    j_form = A0 * Fp / sp.sqrt(A0**2 - Fp**2)
    f_form = -sp.sqrt(Q) / P
    rec("P5", sp.simplify(j_meas - j_form) == 0, f"j = {sp.nsimplify(j_meas)}")
    rec("P6", sp.simplify(f_meas - f_form) == 0, f"f = {sp.nsimplify(f_meas)}")

    # closed forms evaluated at r0
    sQf, Pf = sp.sqrt((Af**2 - sp.diff(Ff, r)**2) / (Af**2 * Ff**2)), \
        (sp.diff(Af, r) * sp.diff(Ff, r) - Af * sp.diff(Ff, r, 2)) / (Af**3 * Ff)
    uf = sQf / Pf
    D_corr = (-sp.diff(uf, r) + (sp.diff(Ff, r) / Ff) * uf
              - Af * sp.diff(Ff, r) / sp.sqrt(Af**2 - sp.diff(Ff, r)**2)).subs(r, r0)
    k_sph, k_mer = sQf, Pf / sQf
    D_curv = ((1 / k_mer) * sp.diff(sp.log(k_mer / k_sph), r)).subs(r, r0)
    D_rec = (-sp.diff(uf, r) - 2 * (sp.diff(Ff, r) / Ff) * uf
             + Af * sp.diff(Ff, r) / (Ff**2 * sp.sqrt(Af**2 - sp.diff(Ff, r)**2))).subs(r, r0)

    rec("P7", sp.simplify(D_meas - D_corr) == 0, f"D_measured = {sp.nsimplify(D_meas)}")
    rec("P8", sp.simplify(D_meas - D_curv) == 0, "== (1/k_mer) d/dr log(k_mer/k_sph)")
    rec("P9", sp.simplify(D_meas - D_rec) != 0,
        f"recorded form gives {sp.nsimplify(sp.simplify(D_rec))}  (measured {sp.nsimplify(D_meas)})")

    print(f"    [{time.time()-t0:.1f}s]")
    RESULTS.append(dict(label=label, r0=r0, ell=ell, point=point,
                        D=sp.simplify(D_meas), f=f_meas, j=j_meas,
                        ratio=sp.nsimplify(sp.simplify((Pf / sQf / sQf).subs(r, r0)))))
    return RESULTS[-1]


# ============================ configurations ============================
print(__doc__.split("PASS CRITERIA")[0].strip())

B2 = (1 + r**2 / 4, r - r**3 / 12)
B3 = (2 + r**2, r + r**2 / 5)
B4 = (1 + r**2 / 2, r - r**3 / 8)
BC = (sp.Integer(2), 2 * r - r**2)          # constant-ratio member: k_mer/k_sph = 1/2

p1, p2 = (R(3, 5), R(4, 5)), (R(5, 13), R(12, 13))

a = run("B2", *B2, R(1, 2), 2, p1)
b = run("B2 (ell=3)", *B2, R(1, 2), 3, p1)
c = run("B2 (second angle)", *B2, R(1, 2), 2, p2)
d = run("B2 (r=3/4)", *B2, R(3, 4), 2, p1)
e = run("B4", *B4, R(1, 2), 2, p1)
f = run("B3  [parity-breaking]", *B3, R(1, 2), 2, p1)
gc = run("BC  [constant ratio]", *BC, R(1, 2), 2, p1)

print("\n--- cross-configuration criteria")
rec("P10", sp.simplify(a["D"] - b["D"]) == 0,
    f"ell=2 and ell=3 agree: D = {sp.nsimplify(a['D'])}")
rec("P11", sp.simplify(a["D"] - c["D"]) == 0,
    f"two angular points agree: D = {sp.nsimplify(a['D'])}")
rec("P12", gc["D"] == 0 and gc["ratio"] == R(1, 2),
    f"constant-ratio base: k_mer/k_sph = {gc['ratio']}, D = {gc['D']}")

print("\n" + "=" * 72)
print(f"  {'configuration':26s} {'r0':6s} {'k_mer/k_sph':14s} {'D (measured)'}")
for x in RESULTS:
    print(f"  {x['label']:26s} {str(x['r0']):6s} {str(x['ratio']):14s} {sp.nsimplify(x['D'])}")
print("=" * 72)
for tag, ok in VERDICTS:
    pass
n_fail = sum(1 for _, ok in VERDICTS if not ok)
print(f"  {len(VERDICTS)} criteria, {n_fail} failures")
print("  OVERALL:", "PASS" if n_fail == 0 else "FAIL")
