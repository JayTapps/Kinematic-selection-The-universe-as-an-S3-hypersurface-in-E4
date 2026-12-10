#!/usr/bin/env python3
"""
test_354 -- THEOREM C AT EVERY SHAPE OPERATOR, THEOREM 7.7 ON EVERY BASE, AND THE SCOPE EXAMPLES OF MA

For MA, §4 (Theorem C(3)-(4)), §6 (Theorem E(3)), §7 (Theorems G and 7.7), §8 (§8.2 and Theorem 8.4). Conventions as
in MA: sigma(xi) = Cod_xi o (D adj_K)^{-1} o sigma_2(DM)(xi) is the symbol of F at a point with shape operator K, in an
orthonormal frame; g_q is the kernel of sigma(d) on homogeneous symmetric polynomial tensors of degree q; M_K^q is
{d(.)omega + phi K}, omega of degree q + 1, phi of degree q; g_{q,k} is the part independent of the first k coordinates.

PRE-REGISTERED:
  P1 (the two identities the proof of Theorem C(3) uses) For a general symmetric K and covector xi:
     sigma_2(DM)(xi) K = -1/2 D adj_K(xi xi^T)  (MA Lemma 4.1 at the level of symbols), D adj_K is the derivative of adj,
     and Y -> (tr(KY) K/2 - KYK)/det K inverts D adj_K (symbolic). The potentials: for S = sym-grad(omega0) with omega0
     a general homogeneous 1-form of degree q + 1 (q = 2, 3), omega = (2/q) S x - grad(x^T S x)/(q(q+1)) has
     sym-grad(omega) = S; for L = Hess(f0) with f0 general homogeneous of degree q (q = 3, 4), f = x^T L x/(q(q-1)) has
     Hess(f) = L (symbolic).
  P2 (g_3 = M_K^3, element by element) At K = diag(2, 3, -3) (TT-characteristic) and at the non-diagonal
     K = [[1,1,0],[1,0,1],[0,1,2]] (det -3): every element of an exact basis of g_3 is written as sym-grad(omega) + phi K
     with phi = -2 x^T L x/6, L = (D adj_K)^{-1} sigma_2(DM)(d) h, and omega from the formula of P1 (exact).
  P3 (Cartan's test away from the sixteen) At three shape operators not among MA's sixteen -- the non-diagonal K above,
     K = [[2,1,1],[1,-1,0],[1,0,3]] and K = diag(1, 1, -1/2) -- in the given (non-principal where K is non-diagonal)
     frame: dim g_3 = 55, dim g_{3,1} = 19, dim g_{3,2} = 4, dim g_4 = 78 (exact rank over Q).
  P4 (the fifteen functionals) At the same three K and at K = I: the twelve prolongations of the four algebraic
     identities of Lemma 4.6 and the three symbols of the cyclic identity have rank 15 on T* (x) (Lambda^2 (x) T*) (exact).
  P5 (Theorem 7.7's combined family) With a = (eps s A^2/Phi') e_3, b = (eps (1-s) A^2/(alpha Phi)) e_3, alpha^2 = A^2 - Phi'^2:
     |a + Phi' n|^2 + (alpha + Phi b.n)^2 = A^2 + 2 eps A^2 cos(theta) + eps^2 [s^2 A^4/Phi'^2 + (1-s)^2 A^4 cos^2(theta)/alpha^2],
     Phi a.d_theta n = eps s beta_pred sin(theta) with beta_pred = -Phi A^2/Phi', and the difference from the target
     g_rr = A^2(1 + 2 eps cos(theta)) + eps^2 A^4/Phi'^2 is eps^2 [(s^2-1) A^4/Phi'^2 + (1-s)^2 A^4 cos^2(theta)/alpha^2]
     (symbolic).
  P6 (scope examples) (a) f = cos(2r)/sin(r) solves f'' + 2 cot(r) f' + 3 f = 0 on the punctured S^3, and
     Hess f + f gamma has eigenvalues -csc^3 r (twice) and 2 csc^3 r: a local trace-free Codazzi tensor that is not
     zero, so Theorem E(3) needs the global argument. (b) The tilt of Theorem G(1),
     g = [cos^2 r + (sin r + eps cos(theta)/sin r)^2] dr^2 + sin^2 r dOmega^2, has R = 146/25 at r = pi/4, theta = pi/2,
     eps = 1/5: a deformation, not the round sphere. (c) K = diag(-1, 1, -t), xi = e_3, h = diag(-1, 1, 0): h is TT at xi
     and sigma(xi) h = 0 for every t > 0. (d) With B = I in Theorem 8.4, B K_perp = K_perp B^T is automatic and the
     constraints det K_perp = 1, B K_perp - K_perp B^T = 0 have Jacobian rank 1 at K_perp = I (symbolic).
"""
import sys
import itertools
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


x = sp.symbols("x0:3")
X = sp.Matrix(x)
I3 = sp.eye(3)
PAIRS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def zero(A):
    return all(sp.expand(v) == 0 for v in A)


def dadj(K, A):
    return K * A + A * K - K.trace() * A - A.trace() * K + (K.trace() * A.trace() - (K * A).trace()) * I3


def invdadj(K, Y):
    return ((K * Y).trace() * K / 2 - K * Y * K) / K.det()


def esym(Xi, H):
    """principal symbol of the linearised negative Einstein endomorphism (flat frame)"""
    z = (Xi.T * Xi)[0]
    hx = H * Xi
    Ric = (Xi * hx.T + hx * Xi.T - z * H - H.trace() * Xi * Xi.T) / 2
    R = (Xi.T * H * Xi)[0] - z * H.trace()
    return -Ric + R * I3 / 2


def E_op(H):
    """the constant-coefficient operator sigma_2(DM)(d) applied to a polynomial tensor H"""
    Ric = sp.Matrix(3, 3, lambda i, j: (sum(sp.diff(H[k, j], x[i], x[k]) + sp.diff(H[k, i], x[j], x[k]) for k in range(3))
                                        - sum(sp.diff(H[i, j], z, 2) for z in x) - sp.diff(H.trace(), x[i], x[j])) / 2)
    R = sum(sp.diff(H[k, l], x[k], x[l]) for k in range(3) for l in range(3)) - sum(sp.diff(H.trace(), z, 2) for z in x)
    return -Ric + R * I3 / 2


def symgrad(om):
    return sp.Matrix(3, 3, lambda i, j: (sp.diff(om[i], x[j]) + sp.diff(om[j], x[i])) / 2)


def gen_poly(deg, name):
    mons = [m for m in itertools.product(range(deg + 1), repeat=3) if sum(m) == deg]
    cs = sp.symbols(f"{name}0:{len(mons)}")
    return sum(c * x[0]**m[0] * x[1]**m[1] * x[2]**m[2] for c, m in zip(cs, mons))


# ------------------------------------------------------------------------------------------------------------- P1
print("P1  the identities behind Theorem C(3)")
a = sp.symbols("a0:6")
K = sp.zeros(3)
for v, (i, j) in zip(a, PAIRS):
    K[i, j] = K[j, i] = v
ok1 = zero(esym(X, K) + dadj(K, X * X.T) / 2)
tt_ = sp.Symbol("t")
Ag = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"A{min(i, j)}{max(i, j)}"))
ok1 &= zero(((K + tt_ * Ag).adjugate()).diff(tt_).subs(tt_, 0) - dadj(K, Ag))
Kn = sp.Matrix([[2, 1, 1], [1, -1, 0], [1, 0, 3]])
ok1 &= zero(invdadj(Kn, dadj(Kn, Ag)) - Ag)
for q in (2, 3):
    om0 = [gen_poly(q + 1, f"w{c}_") for c in range(3)]
    S = symgrad(om0)
    om = (2 * S * X / q) - sp.Matrix([sp.diff((X.T * S * X)[0], z) for z in x]) / (q * (q + 1))
    ok1 &= zero(symgrad(om) - S)
for q in (3, 4):
    f0 = gen_poly(q, "f")
    L = sp.hessian(f0, x)
    f = (X.T * L * X)[0] / (q * (q - 1))
    ok1 &= zero(sp.hessian(f, x) - L)
check("Einstein symbol on K = -D adj_K(xi xi)/2; D adj and its inverse; the omega and Hessian potentials", ok1)


# ------------------------------------------------------------------------------------------------------------- prolongation
def monomials(q, d=3):
    return [m for m in itertools.product(range(q + 1), repeat=3) if sum(m) == q and all(m[i] == 0 for i in range(3 - d))]


def symbol_matrix(K):
    cols = []
    for (i, j) in PAIRS:
        H = sp.zeros(3)
        H[i, j] = H[j, i] = 1
        L = invdadj(K, esym(X, H))
        cols.append([sp.expand(x[a_] * L[b_, c_] - x[b_] * L[a_, c_]) for a_, b_ in [(0, 1), (0, 2), (1, 2)] for c_ in range(3)])
    return sp.Matrix.hstack(*[sp.Matrix(c) for c in cols])


def prolong(K, q, d=3):
    Sm = symbol_matrix(K)
    ins, outs = monomials(q, d), monomials(q - 3)
    ri = {m: k for k, m in enumerate(outs)}
    Mx = sp.zeros(9 * len(outs), 6 * len(ins))
    for w in range(6):
        for row in range(9):
            for b_, c_ in sp.Poly(Sm[row, w], *x).terms():
                if c_ == 0:
                    continue
                for ci, m in enumerate(ins):
                    if all(m[k] >= b_[k] for k in range(3)):
                        g_ = tuple(m[k] - b_[k] for k in range(3))
                        fac = sp.prod([sp.factorial(m[k]) / sp.factorial(g_[k]) for k in range(3)])
                        Mx[row * len(outs) + ri[g_], w * len(ins) + ci] += c_ * fac
    return Mx, ins


# ------------------------------------------------------------------------------------------------------------- P2
print("P2  g_3 = M_K^3 element by element")
ok2 = True
for Kt in (sp.diag(2, 3, -3), sp.Matrix([[1, 1, 0], [1, 0, 1], [0, 1, 2]])):
    Mx, ms = prolong(Kt, 3)
    basis = Mx.nullspace()
    ok2 &= len(basis) == 55
    for v in basis:
        H = sp.zeros(3)
        for w, (i, j) in enumerate(PAIRS):
            H[i, j] = H[j, i] = sum(v[w * len(ms) + c] * x[0]**m[0] * x[1]**m[1] * x[2]**m[2] for c, m in enumerate(ms))
        L = invdadj(Kt, E_op(H))
        f = sp.expand((X.T * L * X)[0] / 6)
        ok2 &= zero(sp.hessian(f, x) - L)
        S = H + 2 * f * Kt
        A_ = sp.expand((X.T * S * X)[0])
        om = 2 * S * X / 3 - sp.Matrix([sp.diff(A_, z) for z in x]) / 12
        ok2 &= zero(symgrad(om) - S)
check("every element of an exact basis of g_3 is sym-grad(omega) + phi K, at diag(2,3,-3) and a non-diagonal K", ok2)

# ------------------------------------------------------------------------------------------------------------- P3
print("P3  Cartan's test at shape operators not among the sixteen")
NEW_K = [sp.Matrix([[1, 1, 0], [1, 0, 1], [0, 1, 2]]), sp.Matrix([[2, 1, 1], [1, -1, 0], [1, 0, 3]]),
         sp.diag(1, 1, sp.Rational(-1, 2))]
ok3, det3 = True, []
for Kt in NEW_K:
    dims = []
    for q, d in ((3, 3), (3, 2), (3, 1), (4, 3)):
        Mx, _ = prolong(Kt, q, d)
        dims.append(Mx.cols - Mx.rank())
    ok3 &= dims == [55, 19, 4, 78]
    det3.append(str(dims))
check("dim g_3, g_{3,1}, g_{3,2}, g_4 = 55, 19, 4, 78", ok3, "; ".join(det3))

# ------------------------------------------------------------------------------------------------------------- P4
print("P4  the fifteen functionals of the left null space of tau_4")
idx = {}
for (p_, q_) in [(0, 1), (0, 2), (1, 2)]:
    for c_ in range(3):
        idx[(p_, q_, c_)] = len(idx)


def Ccoord(a_, b_, c_):
    """C_abc as (sign, index) in the 9-dimensional space Lambda^2 (x) T*"""
    if a_ == b_:
        return 0, None
    return (1, idx[(a_, b_, c_)]) if a_ < b_ else (-1, idx[(b_, a_, c_)])


def alg_functionals(K):
    rows = []
    r = [0] * 9
    for (a_, b_, c_) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        s_, k_ = Ccoord(a_, b_, c_)
        r[k_] += s_
    rows.append(r)
    s1 = K.trace()
    for b_ in range(3):
        r = [0] * 9
        for a_ in range(3):
            for c_ in range(3):
                s_, k_ = Ccoord(a_, c_, a_)          # K^c_b C^a_ca
                if k_ is not None:
                    r[k_] += K[c_, b_] * s_
                s_, k_ = Ccoord(a_, b_, a_)          # - sigma_1 C^a_ba
                if k_ is not None and c_ == 0:
                    r[k_] += -s1 * s_
                s_, k_ = Ccoord(a_, b_, c_)          # K^ac C_abc
                if k_ is not None:
                    r[k_] += K[a_, c_] * s_
        rows.append(r)
    return rows


def fifteen(K):
    rows = []
    for r in alg_functionals(K):
        for d_ in range(3):                           # prolongations: functional on the d-th derivative block
            big = [0] * 27
            for k_ in range(9):
                big[9 * d_ + k_] = r[k_]
            rows.append(big)
    for c_ in range(3):                               # cyclic identity: sum over cyclic (d, a, b) of d_d C_abc
        big = [0] * 27
        for (d_, a_, b_) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
            s_, k_ = Ccoord(a_, b_, c_)
            big[9 * d_ + k_] += s_
        rows.append(big)
    return sp.Matrix(rows)


ok4, det4 = True, []
for Kt in NEW_K + [sp.eye(3)]:
    rk = fifteen(Kt).rank()
    ok4 &= rk == 15
    det4.append(str(rk))
check("twelve prolonged algebraic identities and three cyclic symbols: rank 15", ok4, ", ".join(det4))

# ------------------------------------------------------------------------------------------------------------- P5
print("P5  Theorem 7.7: the combined drift and tilt")
A, Phi, Pp, eps, s_, th = sp.symbols("A Phi Phip epsilon s theta", positive=True)
alpha = sp.sqrt(A**2 - Pp**2)
n = sp.Matrix([sp.sin(th), 0, sp.cos(th)])
dn = sp.Matrix([sp.cos(th), 0, -sp.sin(th)])
av = sp.Matrix([0, 0, eps * s_ * A**2 / Pp])
bv = sp.Matrix([0, 0, eps * (1 - s_) * A**2 / (alpha * Phi)])
grr = ((av + Pp * n).T * (av + Pp * n))[0] + (alpha + Phi * (bv.T * n)[0])**2
want = A**2 + 2 * eps * A**2 * sp.cos(th) + eps**2 * (s_**2 * A**4 / Pp**2 + (1 - s_)**2 * A**4 * sp.cos(th)**2 / alpha**2)
ok5 = sp.simplify(sp.expand(grr - want)) == 0
grt = Phi * (av.T * dn)[0]
ok5 &= sp.simplify(grt - eps * s_ * (-Phi * A**2 / Pp) * sp.sin(th)) == 0
target = A**2 * (1 + 2 * eps * sp.cos(th)) + eps**2 * A**4 / Pp**2
diff = eps**2 * ((s_**2 - 1) * A**4 / Pp**2 + (1 - s_)**2 * A**4 * sp.cos(th)**2 / alpha**2)
ok5 &= sp.simplify(sp.expand(want - target - diff)) == 0
check("radial coefficient, cross term and difference from the target, exactly", ok5)

# ------------------------------------------------------------------------------------------------------------- P6
print("P6  scope examples")
r = sp.symbols("r", positive=True)
f = sp.cos(2 * r) / sp.sin(r)
oka = sp.simplify(f.diff(r, 2) + 2 * sp.cot(r) * f.diff(r) + 3 * f) == 0
oka &= sp.simplify(f.diff(r) * sp.cot(r) + f + 1 / sp.sin(r)**3) == 0 and sp.simplify(f.diff(r, 2) + f - 2 / sp.sin(r)**3) == 0
ph = sp.Symbol("phi")
q_ = [r, th, ph]
e5 = sp.Rational(1, 5)
g = sp.diag(sp.cos(r)**2 + (sp.sin(r) + e5 * sp.cos(th) / sp.sin(r))**2, sp.sin(r)**2, sp.sin(r)**2 * sp.sin(th)**2)
gi = g.inv()
Gm = [[[sum(gi[i, l] * (g[l, k].diff(q_[j]) + g[l, j].diff(q_[k]) - g[j, k].diff(q_[l])) for l in range(3)) / 2
        for k in range(3)] for j in range(3)] for i in range(3)]
Ric = sp.zeros(3)
for i in range(3):
    for j in range(3):
        Ric[i, j] = sum(Gm[k][i][j].diff(q_[k]) - Gm[k][i][k].diff(q_[j])
                        + sum(Gm[k][k][l] * Gm[l][i][j] - Gm[k][j][l] * Gm[l][i][k] for l in range(3)) for k in range(3))
Rval = sp.radsimp(sp.simplify((gi * Ric).trace().subs({r: sp.pi / 4, th: sp.pi / 2})))
okb = Rval == sp.Rational(146, 25)
tau = sp.Symbol("tau", positive=True)
Ki = sp.diag(-1, 1, -tau)
Xi = sp.Matrix([0, 0, 1])
Hh = sp.diag(-1, 1, 0)
L = invdadj(Ki, esym(Xi, Hh))
okc = (Xi.T * Hh)[0, :] == sp.zeros(1, 3) and Hh.trace() == 0
okc &= all(sp.simplify(Xi[a_] * L[b_, c_] - Xi[b_] * L[a_, c_]) == 0 for a_, b_ in [(0, 1), (0, 2), (1, 2)] for c_ in range(3))
p1, p2, p3, lam = sp.symbols("p1 p2 p3 lambda")
Kp = sp.Matrix([[p1, p2], [p2, p3]])
B = lam * sp.eye(2)
okd = zero(B * Kp - Kp * B.T)
Jac = sp.Matrix([p1 * p3 - p2**2 - 1, (B * Kp - Kp * B.T)[0, 1]]).jacobian([p1, p2, p3])
okd &= Jac.subs({p1: 1, p2: 0, p3: 1}).rank() == 1
check("(a) local Helmholtz tensor; (b) R = 146/25 for the tilt; (c) TT kernel at a characteristic covector for all t; "
      "(d) scalar B leaves two parameters", oka and okb and okc and okd,
      f"(a) {oka}, (b) R = {Rval}, (c) {okc}, (d) {okd}")

if FAILURES:
    print("test_354: FAILURES:", FAILURES)
    sys.exit(1)
print("test_354: ALL PASS")
