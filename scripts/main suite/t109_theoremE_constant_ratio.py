#!/usr/bin/env python3
"""
t109 -- Theorem E multiplicity on a CONSTANT-CURVATURE-RATIO base.

HYPOTHESIS UNDER TEST.  Theorem E currently attributes the round base's tangential
(double-root) second-order behaviour to "a degeneracy of maximal symmetry".  By
Theorem D-prime (t108/t110),

    D  =  (1/k_mer) d/dr log(k_mer/k_sph),

so D == 0 iff the principal-curvature ratio is constant -- a two-parameter class of
which the round base is only the umbilic member.  If the corrected attribution is
right, the tangential behaviour should appear on ANY constant-ratio base, with no
extra symmetry present.

PREDICTION, made before running (and REFUTED by the run -- see the banner in the
output and section 5.2 of the findings note).  On the base

    A = 2,   Phi = 2r - r^2      (Phi'^2 = 4(1-r)^2 = A^2(1-Phi):  c = 1/2, C = 1)

which has k_mer/k_sph = 1/2 identically and D == 0 (measured on the full chain,
t110 P12), all four second-order components acquire a DOUBLE root at s = 1 --
exactly as on the round base -- whereas on B2, B3, B4 the C_rthth / C_rphph slots
cross transversally.

  This is not automatic and the test is not a formality.  What Theorem E calls
  "the D family" is a label for the C_rthth and C_rphph SLOTS.  That those slots
  carry a factor of D at FIRST order does not establish that their SECOND-order
  content is proportional to D: it could carry D', or a quadratic combination, or
  radial structure that survives when D vanishes.  A simple root here would refute
  the corrected attribution and leave the Theorem E scope sentence open.

OUTCOME.  Refuted.  On both constant-ratio bases tested, at every radius, the
C_rthth / C_rphph slots cross TRANSVERSALLY exactly as on B2/B3/B4, while the
(Lam-2) slots are tangential.  D == 0 is therefore NOT sufficient for the
tangential behaviour, and the round base's double root has some other cause.
Within the shell class umbilic implies round (Codazzi forces k2 constant when
k1 = k2, hence constant curvature), so "degeneracy of maximal symmetry" survives
as a description; what does not survive is the CAUSAL reading, that the double
root follows from the third family being absent.  The two facts are true of the
round base independently.

CONTROL.  B2 (A = 1+r^2/4, Phi = r-r^3/12) is run in the same process with the same
code path.  It must reproduce the recorded behaviour -- (Lam-2) families tangential,
D family transversal -- or the machinery is not trustworthy on the new base either.

METHOD.  Exact rational (eps,x,u)-jets (bijet.py), expanded about a rational point
on the circle.  Perturbation as in t107d, so the results are directly comparable:

    g_rr    = A^2 (1 + 2 eps cos th) + eps^2 mu        mu = (c')^2, spherically symmetric
    g_rth   = eps beta sin th                          beta = s * beta_pred
    g_thth  = Phi^2 ,  g_phph = Phi^2 sin^2 th
    beta_pred = -Phi A^2 lambda / Phi'   (lambda = 1)

Dependence on s is exactly quadratic by order counting (s is first-order data
entering an O(eps^2) residual), so s in {0,1,2} determines the quadratic and
s in {3,-1} over-determine it.  Multiplicity is then read off:

    double root at s=1  <=>  f(0) == f(2)          [f(s) = a(s-1)^2]
    simple root         <=>  f(0) != f(2),  second root  s2 = 2 f(0)/(f(0)+f(2))

USAGE:  python3 t109_theoremE_constant_ratio.py
"""
import sympy as sp, time
from sympy import Rational as R
import bijet as B

r = sp.Symbol('r')
COMPS = ["C_rthr", "C_rthth", "C_rphph", "C_thphph"]
FAMILY = {"C_rthr": "(Lam-2)", "C_thphph": "(Lam-2)",
          "C_rthth": "D T_ab", "C_rphph": "D T_ab"}
VERDICTS = []


def rec(tag, ok, note=""):
    VERDICTS.append((tag, bool(ok)))
    print(f"  [{'PASS' if ok else 'FAIL'}] {tag}" + (f"  {note}" if note else ""))


def D_closed(Af, Ff):
    """corrected closed form (t108 eq 2.2)"""
    Ap, Fp, Fpp = sp.diff(Af, r), sp.diff(Ff, r), sp.diff(Ff, r, 2)
    Q = (Af**2 - Fp**2)/(Af**2*Ff**2)
    P = (Ap*Fp - Af*Fpp)/(Af**3*Ff)
    u = sp.sqrt(Q)/P
    return -sp.diff(u, r) + (Fp/Ff)*u - Af*Fp/sp.sqrt(Af**2 - Fp**2)


def ratio_closed(Af, Ff):
    Ap, Fp, Fpp = sp.diff(Af, r), sp.diff(Ff, r), sp.diff(Ff, r, 2)
    Q = (Af**2 - Fp**2)/(Af**2*Ff**2)
    P = (Ap*Fp - Af*Fpp)/(Af**3*Ff)
    return P/Q                       # k_mer/k_sph


def run_one(Af, Ff, r0, sv):
    """one (base, radius, drift-scale) evaluation of the full nonlinear chain"""
    B.set_point(R(3, 5), R(4, 5))
    Ax = [R(sp.nsimplify(sp.diff(Af, r, k).subs(r, r0)/sp.factorial(k))) for k in range(B.JX+1)]
    Fx = [R(sp.nsimplify(sp.diff(Ff, r, k).subs(r, r0)/sp.factorial(k))) for k in range(B.JX+1)]
    A0, F0 = Ax[0], Fx[0]
    Ap = R(sp.nsimplify(sp.diff(Af, r).subs(r, r0)))
    Fp = R(sp.nsimplify(sp.diff(Ff, r).subs(r, r0)))
    Fpp = R(sp.nsimplify(sp.diff(Ff, r, 2).subs(r, r0)))
    Q = (A0**2 - Fp**2)/(A0**2*F0**2)
    P = (Ap*Fp - A0*Fpp)/(A0**3*F0)
    assert Q > 0 and P > 0, "off the positive branch"

    cpr = A0**2/Fp                       # c' giving unit lapse amplitude
    beta_pred = -F0*cpr                  # = -Phi A^2 lambda / Phi'
    beta = sv*beta_pred
    mu = cpr**2

    A_, F_ = B.poly_x(Ax), B.poly_x(Fx)
    cos_t, sin_t = B.cos_u(), B.sin_u()
    A2, F2 = B.mul(A_, A_), B.mul(F_, F_)

    g = [[B.zero() for _ in range(3)] for _ in range(3)]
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
    g[1][1] = F2
    g[2][2] = B.mul(F2, B.mul(sin_t, sin_t))

    D = [B.dx, B.du, lambda a: B.zero()]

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
            assert acc[0][0][0] == (1 if i == j else 0) and acc[1][0][0] == 0, "ginv bad"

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

    for i, tgt in enumerate([Q, P, P]):
        assert M[i][i][0][0][0] == tgt, f"background M0[{i}]"
    assert M[0][1][0][0][0] == 0 and M[1][0][0][0][0] == 0, "background M0 not diagonal"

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
                Aj[j][i] = B.smul((-1)**(i+j), cof)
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

    def cod(a, j, k):
        t = B.sub(D[a](K[j][k]), D[j](K[a][k]))
        for m in range(3):
            t = B.sub(t, B.mul(Gam[m][a][j], K[m][k]))
            t = B.sub(t, B.mul(Gam[m][a][k], K[j][m]))
            t = B.add(t, B.mul(Gam[m][j][a], K[m][k]))
            t = B.add(t, B.mul(Gam[m][j][k], K[a][m]))
        return t

    idx = {"C_rthr": (0, 1, 0), "C_rthth": (0, 1, 1),
           "C_rphph": (0, 2, 2), "C_thphph": (1, 2, 2)}
    out = {"beta_pred": beta_pred}
    for name, (a, j, k) in idx.items():
        C = cod(a, j, k)
        o1_reliable = all(C[1][jj][kk] == 0 for jj in range(B.JX-2) for kk in range(B.JU-2))
        out[name] = (sp.simplify(B.val(C, 1)), o1_reliable, sp.simplify(B.val(C, 2)))
    return out


# =================================================================== main
print(__doc__.split("USAGE")[0].strip())

BC = (sp.Integer(2), 2*r - r**2)          # constant ratio 1/2, D == 0
BC2 = (4*r, 2*r**2 - r**4)                # a SECOND member of the same c = 1/2 family
B2 = (1 + r**2/4, r - r**3/12)            # control: D != 0
SVALS = [R(0), R(1), R(2), R(3), R(-1)]
CONFIGS = [("BC   [const ratio, D=0]", BC, R(1, 4)),
           ("BC   [const ratio, D=0]", BC, R(1, 3)),
           ("BC   [const ratio, D=0]", BC, R(1, 2)),
           ("BC   [const ratio, D=0]", BC, R(3, 4)),
           ("BC2  [const ratio, D=0]", BC2, R(1, 2)),
           ("BC2  [const ratio, D=0]", BC2, R(3, 4)),
           ("B2   [control, D!=0]", B2, R(1, 2))]

print("\n" + "="*74)
print("0. base data")
for lbl, (Af, Ff), r0 in CONFIGS:
    Dv = sp.nsimplify(sp.simplify(D_closed(Af, Ff).subs(r, r0)))
    rv = sp.nsimplify(sp.simplify(ratio_closed(Af, Ff).subs(r, r0)))
    print(f"  {lbl:28s} r0={r0}   k_mer/k_sph = {rv}   D = {Dv}")
# D_closed on these bases does not reduce under sp.simplify (nested surds); it is
# evaluated exactly at each radius instead, which is the load-bearing statement.
_rad = [R(1, 4), R(1, 3), R(1, 2), R(3, 4)]
rec("P0", all(sp.simplify(D_closed(*bb).subs(r, v)) == 0 for bb in (BC, BC2) for v in _rad)
    and sp.simplify(ratio_closed(*BC)) == R(1, 2) and sp.simplify(ratio_closed(*BC2)) == R(1, 2),
    "both test bases: D = 0 at every radius, curvature ratio identically 1/2")
rec("P0b", sp.simplify(D_closed(*B2).subs(r, R(1, 2))) != 0, "control base B2 has D != 0")

DATA = {}
for lbl, (Af, Ff), r0 in CONFIGS:
    print("\n" + "="*74)
    print(f"{lbl}   r0 = {r0}")
    DATA[(lbl, r0)] = {}
    for sv in SVALS:
        t0 = time.time()
        res = run_one(Af, Ff, r0, sv)
        DATA[(lbl, r0)][sv] = res
        vals = "  ".join(f"{c}={sp.nsimplify(res[c][2])}" for c in COMPS)
        print(f"  s={str(sv):4s} [{time.time()-t0:4.1f}s]  O(eps^2): {vals}")
    # first order must vanish at every s
    ok1 = all(DATA[(lbl, r0)][sv][c][0] == 0 and DATA[(lbl, r0)][sv][c][1]
              for sv in SVALS for c in COMPS)
    rec(f"P1 {lbl[:2]} r={r0}", ok1, "first order vanishes at every s (reliable jet zero)")

print("\n" + "="*74)
print("multiplicity analysis   f(s) = a + b s + c s^2")
SUMMARY = []
for (lbl, r0), d in DATA.items():
    print(f"\n{lbl}   r0 = {r0}")
    for cmp_ in COMPS:
        f = {sv: d[sv][cmp_][2] for sv in SVALS}
        c2 = sp.simplify((f[R(2)] - 2*f[R(1)] + f[R(0)])/2)
        b1 = sp.simplify((4*f[R(1)] - 3*f[R(0)] - f[R(2)])/2)
        a0 = f[R(0)]
        pred3 = sp.simplify(a0 + 3*b1 + 9*c2)
        predm1 = sp.simplify(a0 - b1 + c2)
        quad_ok = sp.simplify(pred3 - f[R(3)]) == 0 and sp.simplify(predm1 - f[R(-1)]) == 0
        root1 = sp.simplify(f[R(1)]) == 0
        double = sp.simplify(f[R(0)] - f[R(2)]) == 0
        s2 = None if (double or sp.simplify(f[R(0)]+f[R(2)]) == 0) \
            else sp.nsimplify(sp.simplify(2*f[R(0)]/(f[R(0)]+f[R(2)])))
        kind = "DOUBLE (tangential)" if double else f"simple (transversal), s2 = {s2}"
        print(f"  {cmp_:9s} [{FAMILY[cmp_]:8s}]  f(0)={sp.nsimplify(a0)}  f(2)={sp.nsimplify(f[R(2)])}"
              f"  quadratic-validated: {quad_ok}  root at s=1: {root1}  ->  {kind}")
        SUMMARY.append((lbl, r0, cmp_, quad_ok, root1, double, s2, a0))

print("\n" + "="*74)
print("verdicts")
rec("P2", all(x[3] for x in SUMMARY), "dependence on s is exactly quadratic in every case (f(3), f(-1) predicted)")
rec("P3", all(x[4] for x in SUMMARY), "s = 1 is a root of every component on every base")
bc = [x for x in SUMMARY if x[0].startswith("BC")]
b2 = [x for x in SUMMARY if x[0].startswith("B2")]
rec("P4", all(x[5] for x in b2 if FAMILY[x[2]] == "(Lam-2)")
    and all(not x[5] for x in b2 if FAMILY[x[2]] == "D T_ab"),
    "CONTROL B2 reproduces the recorded split: (Lam-2) tangential, D family transversal")
b2s2 = {x[6] for x in b2 if FAMILY[x[2]] == "D T_ab"}
rec("P5", len(b2s2) == 1 and list(b2s2)[0] == R(9615, 25508),
    f"control B2 second root reproduces the recorded value 9615/25508: {b2s2}")
rec("P6", all(x[5] for x in bc if FAMILY[x[2]] == "(Lam-2)"),
    "constant-ratio bases: the (Lam-2) families are tangential, as everywhere else")
rec("P7", all(x[7] != 0 for x in bc),
    "the second-order response on the constant-ratio bases is nonzero (refutation is not vacuous)")

# --- the prediction, and its refutation ---------------------------------
dfam = [x for x in bc if FAMILY[x[2]] == "D T_ab"]
refuted = all(not x[5] for x in dfam)
print("\n" + "#"*74)
print("#  PREDICTION:  D == 0  =>  DOUBLE root in the C_rthth / C_rphph slots")
print("#  OUTCOME:    " + ("REFUTED -- every one is a SIMPLE (transversal) root"
                           if refuted else "confirmed"))
print("#"*74)
for lbl, r0, cmp_, _, _, dbl, s2, _ in dfam:
    if cmp_ == "C_rthth":
        print(f"   {lbl:24s} r={str(r0):5s}  second root s2 = {s2}")
rec("P8", refuted,
    "the refutation is uniform: every constant-ratio configuration crosses transversally")

# --- s2 is not a function of the curvature ratio ------------------------
s2_by = {}
for lbl, r0, cmp_, _, _, dbl, s2, _ in dfam:
    if cmp_ == "C_rthth":
        s2_by[(lbl.split()[0], r0)] = s2
shared = [k[1] for k in s2_by if k[0] == "BC"]
clash = [(v, s2_by[("BC", v)], s2_by[("BC2", v)]) for v in shared if ("BC2", v) in s2_by]
rec("P9", all(a != b for _, a, b in clash) and len(clash) >= 2,
    "BC and BC2 share k_mer/k_sph == 1/2 (hence Q/P == 2) at every radius, yet s2 differs: "
    + "; ".join(f"r={v}: {a} vs {b}" for v, a, b in clash))

# --- a failed conjecture, recorded rather than dropped ------------------
conj = {v: sp.nsimplify((1 - v)/(6*v)) for v in [R(1, 4), R(1, 3), R(1, 2), R(3, 4)]}
hits = [(v, s2_by[("BC", v)], conj[v]) for v in conj if ("BC", v) in s2_by]
rec("P10", not all(a == b for _, a, b in hits),
    "the two-point fit s2 = (1-r)/(6r) is refuted at the other radii: "
    + "; ".join(f"r={v}: {a} vs {b}" for v, a, b in hits))

print("\n" + "="*74)
n_fail = sum(1 for _, ok in VERDICTS if not ok)
for tag, ok in VERDICTS:
    print(f"  {tag:22s} {'PASS' if ok else 'FAIL'}")
print(f"  {len(VERDICTS)} criteria, {n_fail} failures")
print("  OVERALL:", "PASS" if n_fail == 0 else "FAIL")
print("  FINDING: the stated prediction is REFUTED; see the banner above.")
