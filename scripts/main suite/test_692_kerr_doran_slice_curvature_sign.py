#!/usr/bin/env python3
"""
test_692 -- THE SIGN OF THE KERR FREE-FALL SLICE'S SCALAR CURVATURE, FROM BINI, GERALICO AND JANTZEN'S OWN METRIC

For R3 Theorem 3.4, after Hexagon's moderation of 22 December 2026 asked R3 to compare with Bini, Geralico and Jantzen
(arXiv:1408.5259, eqs. (35)-(39), (45)-(46)) and explain the opposite sign of the scalar curvature. Their eq. (37) reads
3R = +2a^2 M r (3 cos^2 theta - 1)/Sigma^3 = +4 M a^2 r P_2/Sigma^3; R3 has -4 M a^2 r P_2/Sigma^3. This test computes the
scalar curvature directly from their induced metric (45),

    gamma_RR = Sigma/(r^2 + a^2),  gamma_RPhi = a sin^2(theta) sqrt(2 M r/(r^2 + a^2)),  gamma_thth = Sigma,  gamma_PhiPhi = g_phiphi,

with the convention in which a round sphere has positive scalar curvature (R_jk = d_i G^i_jk - d_k G^i_ji + ...).

PRE-REGISTERED:
  P1 Convention check: the round three-sphere of radius 2 gives R = 6/4 = 3/2.
  P2 Their metric (45) gives R = -4 M a^2 r P_2(cos theta)/Sigma^3 at three points (r, cos theta, a, M) =
     (3, 1/3, 3/5, 1), (5, 1/2, 1, 2), (7/2, 0, 1/2, 1), exactly.
  P3 The same values are minus their eq. (37): the geometry agrees and only the sign of (37) differs.
CONTROL:
  C1 Dropping the cross term gamma_RPhi changes the curvature (so P2 tests the metric, not a coincidence).
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def scalar_curvature(g, X):
    gi = sp.simplify(g.inv())
    n = len(X)
    G = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l]))
               for l in range(n)) / 2 for k in range(n)] for j in range(n)] for i in range(n)]
    Ric = lambda j, k: sum(sp.diff(G[i][j][k], X[i]) - sp.diff(G[i][j][i], X[k])
                           + sum(G[i][i][l] * G[l][j][k] - G[i][k][l] * G[l][j][i] for l in range(n)) for i in range(n))
    return sum(gi[j, k] * Ric(j, k) for j in range(n) for k in range(n))


r, th, ph, M, a = sp.symbols("r theta phi M a", positive=True)
X = [r, th, ph]

print("P1  convention: round S^3 of radius 2")
chi, t1, t2 = sp.symbols("chi t1 t2", positive=True)
g_s3 = sp.diag(4, 4 * sp.sin(chi) ** 2, 4 * sp.sin(chi) ** 2 * sp.sin(t1) ** 2)
R_s3 = sp.simplify(scalar_curvature(g_s3, [chi, t1, t2]))
check("R(S^3(2)) = 3/2", R_s3 == sp.Rational(3, 2), str(R_s3))

S = r**2 + a**2 * sp.cos(th) ** 2
D = r**2 - 2 * M * r + a**2
gpp = ((r**2 + a**2) ** 2 - a**2 * D * sp.sin(th) ** 2) / S * sp.sin(th) ** 2
cross = a * sp.sin(th) ** 2 * sp.sqrt(2 * M * r / (r**2 + a**2))
g45 = sp.Matrix([[S / (r**2 + a**2), 0, cross], [0, S, 0], [cross, 0, gpp]])
g_nocross = sp.Matrix([[S / (r**2 + a**2), 0, 0], [0, S, 0], [0, 0, gpp]])
R45 = scalar_curvature(g45, X)
R_nc = scalar_curvature(g_nocross, X)

R3_value = lambda rv, xv, av, Mv: -4 * Mv * av**2 * rv * (3 * xv**2 - 1) / 2 / (rv**2 + av**2 * xv**2) ** 3
BGJ37 = lambda rv, xv, av, Mv: 2 * av**2 * Mv * rv * (3 * xv**2 - 1) / (rv**2 + av**2 * xv**2) ** 3
pts = [(3, sp.Rational(1, 3), sp.Rational(3, 5), 1), (5, sp.Rational(1, 2), 1, 2), (sp.Rational(7, 2), 0, sp.Rational(1, 2), 1)]
ok2, ok3, okc, det = True, True, True, []
for rv, xv, av, Mv in pts:
    sub = {r: rv, th: sp.acos(xv), a: av, M: Mv}
    v = sp.nsimplify(sp.simplify(R45.subs(sub)))
    want = sp.Rational(R3_value(sp.Rational(rv), sp.Rational(xv), sp.Rational(av), Mv))
    ok2 &= sp.simplify(v - want) == 0
    ok3 &= sp.simplify(v + BGJ37(sp.Rational(rv), sp.Rational(xv), sp.Rational(av), Mv)) == 0
    vc = sp.N(R_nc.subs(sub), 30)
    okc &= abs(vc - sp.N(want, 30)) > 1e-6
    det.append(f"{v}")
print("P2  their metric (45) gives R3's value")
check("R = -4 M a^2 r P_2/Sigma^3 at three points, exactly", ok2, ", ".join(det))
print("P3  the values are minus their eq. (37)")
check("R(45) = -(37)", ok3)
print("C1  control: dropping the cross term changes R")
check("no-cross metric differs", okc)

print(f"test_692: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
