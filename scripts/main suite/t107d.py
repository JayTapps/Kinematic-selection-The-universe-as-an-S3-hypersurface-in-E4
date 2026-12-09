"""test_107d — Theorem E on a SECOND non-round base. One (r,s) pair per run.

CLAIM UNDER TEST.  On a general base the drift-class second-order obstruction is
quadratic in the drift scale s with a DOUBLE ROOT at the predicted amplitude
    beta_pred = -Phi A^2 lambda / Phi'      (lambda = 1 here, so s=1 is the root).
Quadratic dependence is forced by order counting (s is first-order data entering
an O(eps^2) residual), so f(s) = a(s-1)^2 and three evaluations suffice:
    f(1) = 0,   f(0) = f(2) = a != 0.
Equality of f(0) and f(2) is what distinguishes a double root from a simple one;
a != 0 is what distinguishes it from an identically vanishing residual.

BASE: A = 1 + r^2/4,  Phi = r - r^3/12   (so A^2 - Phi'^2 = r^2).
Disjoint from test 105's base (A=(1+r^2)/2, Phi=r/2-r^3/6).

METHOD.  Exact rational (eps,x,u)-jets, expanded about x = r-r0 and
u = theta-theta0 with cos t0 = 3/5, sin t0 = 4/5 a rational point on the circle.
No symbolic trig, no simplification, no symbolic s.  See bijet.py.

USAGE:  python3 t107d.py <r_num> <r_den> <s>
Writes res_<r>_<s>.json and exits.  Run once per (r,s).
"""
import sympy as sp, sys, json, time
from sympy import Rational as R
import bijet as B

t0 = time.time()
rn, rd, sv = int(sys.argv[1]), int(sys.argv[2]), R(sys.argv[3])
r0 = R(rn, rd)

# ---- base and its Taylor data about r0 ---------------------------------
r = sp.Symbol('r')
Af, Ff = 1 + r**2/4, r - r**3/12
Ax = [R(sp.nsimplify(sp.diff(Af, r, k).subs(r, r0)/sp.factorial(k))) for k in range(B.JX+1)]
Fx = [R(sp.nsimplify(sp.diff(Ff, r, k).subs(r, r0)/sp.factorial(k))) for k in range(B.JX+1)]
A0, F0 = Ax[0], Fx[0]
F1 = R(sp.nsimplify(sp.diff(Ff, r).subs(r, r0)))

cpr = A0**2/F1                       # c' producing unit lapse amplitude
beta_pred = -F0*cpr                  # the general-base prediction
beta = sv*beta_pred
mu = cpr**2                          # eps^2 companion carried by the drift

A_ = B.poly_x(Ax)
F_ = B.poly_x(Fx)
cos_t, sin_t = B.cos_u(), B.sin_u()

# ---- metric jets --------------------------------------------------------
A2 = B.mul(A_, A_)
g = [[B.zero() for _ in range(3)] for _ in range(3)]
g[0][0] = B.add(A2, B.add(B.smul(2, B.mul(A2, B.smul(1, cos_t))) and
                          [[[2*A2[i][j][k] if False else 0 for k in range(B.JU+1)]
                            for j in range(B.JX+1)] for i in range(B.NE)], B.zero()))
# build g_rr properly: A^2 (1 + 2 eps cos th) + eps^2 mu
grr = B.zero()
two_A2_cos = B.smul(2, B.mul(A2, cos_t))
for j in range(B.JX+1):
    for k in range(B.JU+1):
        grr[0][j][k] = A2[0][j][k]
        grr[1][j][k] = two_A2_cos[0][j][k]
grr[2][0][0] += mu
g[0][0] = grr

grt = B.zero()
beta_sin = B.smul(beta, sin_t)
for j in range(B.JX+1):
    for k in range(B.JU+1):
        grt[1][j][k] = beta_sin[0][j][k]
g[0][1] = g[1][0] = grt

F2 = B.mul(F_, F_)
g[1][1] = F2
g[2][2] = B.mul(F2, B.mul(sin_t, sin_t))

D = [B.dx, B.du, lambda a: B.zero()]

# ---- inverse metric, verified -------------------------------------------
ginv = [[B.zero() for _ in range(3)] for _ in range(3)]
ginv[2][2] = B.inv(g[2][2])
det2 = B.sub(B.mul(g[0][0], g[1][1]), B.mul(g[0][1], g[0][1]))
di = B.inv(det2)
ginv[0][0] = B.mul(g[1][1], di)
ginv[1][1] = B.mul(g[0][0], di)
ginv[0][1] = ginv[1][0] = B.smul(-1, B.mul(g[0][1], di))
for i in range(3):
    for j in range(3):
        acc = B.zero()
        for m in range(3):
            acc = B.add(acc, B.mul(g[i][m], ginv[m][j]))
        tgt = 1 if i == j else 0
        assert acc[0][0][0] == tgt and acc[1][0][0] == 0, f"ginv bad at {i}{j}"

# ---- Christoffels -------------------------------------------------------
dg = [[[D[k](g[i][j]) for k in range(3)] for j in range(3)] for i in range(3)]
Gam = [[[None]*3 for _ in range(3)] for _ in range(3)]
for l in range(3):
    for i in range(3):
        for j in range(3):
            acc = B.zero()
            for m in range(3):
                t = B.sub(B.add(dg[m][i][j], dg[m][j][i]), dg[i][j][m])
                acc = B.add(acc, B.mul(ginv[l][m], t))
            Gam[l][i][j] = B.smul(R(1, 2), acc)

# ---- Ricci / Einstein / M^a_b -------------------------------------------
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

# background assertion: M0 = diag(Q,P,P)
Ap, Fp = R(sp.nsimplify(sp.diff(Af, r).subs(r, r0))), F1
Fpp = R(sp.nsimplify(sp.diff(Ff, r, 2).subs(r, r0)))
Q = (A0**2 - Fp**2)/(A0**2*F0**2)
P = (Ap*Fp - A0*Fpp)/(A0**3*F0)
for i, tgt in enumerate([Q, P, P]):
    assert M[i][i][0][0][0] == tgt, f"background M0[{i}]: {M[i][i][0][0][0]} vs {tgt}"
assert M[0][1][0][0][0] == 0 and M[1][0][0][0][0] == 0, "background M0 not diagonal"

# ---- Ktilde = sqrt(det M) M^-1, lowered ---------------------------------
def det3(X):
    t = B.zero()
    for (p, q, s2, sg) in [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
                           (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]:
        t = B.add(t, B.smul(sg, B.mul(X[0][p], B.mul(X[1][q], X[2][s2]))))
    return t

def adj3(X):
    A_ = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r1, r2 = [a for a in range(3) if a != i]
            c1, c2 = [a for a in range(3) if a != j]
            cof = B.sub(B.mul(X[r1][c1], X[r2][c2]), B.mul(X[r1][c2], X[r2][c1]))
            A_[j][i] = B.smul((-1)**(i+j), cof)      # transpose
    return A_

dM = det3(M)
sq = B.sqrtj(dM)
adjM = adj3(M)
invM = [[B.mul(adjM[i][j], B.inv(dM)) for j in range(3)] for i in range(3)]
Kmix = [[B.mul(sq, invM[i][j]) for j in range(3)] for i in range(3)]
K = [[B.zero() for _ in range(3)] for _ in range(3)]
for i in range(3):
    for j in range(3):
        acc = B.zero()
        for m in range(3):
            acc = B.add(acc, B.mul(g[i][m], Kmix[m][j]))
        K[i][j] = acc

# ---- Codazzi ------------------------------------------------------------
def cod(a, j, k):
    t = B.sub(D[a](K[j][k]), D[j](K[a][k]))
    for m in range(3):
        t = B.sub(t, B.mul(Gam[m][a][j], K[m][k]))
        t = B.sub(t, B.mul(Gam[m][a][k], K[j][m]))
        t = B.add(t, B.mul(Gam[m][j][a], K[m][k]))
        t = B.add(t, B.mul(Gam[m][j][k], K[a][m]))
    return t

comps = {"C_rthr": (0, 1, 0), "C_rthth": (0, 1, 1),
         "C_rphph": (0, 2, 2), "C_thphph": (1, 2, 2)}
out = {"r": str(r0), "s": str(sv), "beta_pred": str(beta_pred), "comp": {}}
print(f"r={r0}  s={sv}   beta_pred={beta_pred}")
for name, (a, j, k) in comps.items():
    C = cod(a, j, k)
    o1, o2 = B.val(C, 1), B.val(C, 2)
    # only low-order jet coefficients are exact: each derivative shifts the
    # truncation boundary down, so coefficients above JX-3 / JU-3 are noise.
    o1lo = all(C[1][j][k] == 0 for j in range(B.JX-2) for k in range(B.JU-2))
    out["comp"][name] = {"o1_val": str(o1), "o1_zero_reliable": bool(o1lo),
                         "o2_val": str(o2)}
    print(f"  {name:10s} O(eps)={o1} (reliable jet zero: {o1lo})   O(eps^2) = {o2}")

fn = f"res_{rn}_{rd}_s{sv}.json"
open(fn, 'w').write(json.dumps(out))
print(f"  -> {fn}   [{time.time()-t0:.0f}s]")
