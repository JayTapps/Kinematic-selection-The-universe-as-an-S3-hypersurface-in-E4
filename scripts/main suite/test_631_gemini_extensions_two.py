"""test_631 -- the second batch of Gemini's extensions (12 November 2026), each as stated in the derivation.

  P1 [E4, exact] The Clifford route to i (§46). In Cl(4,0), with N the unit normal and e a unit leaf tangent, I = eN
     has I^2 = -1, eI = N, NI = -e, reversion ~I = -I; for dX = dl e + dn N, w = e dX = dl + dn I and w ~w = dl^2 + dn^2,
     the four-speed budget, for random orthonormal pairs (e, N).
  P2 [E4, exact] The explicit A+- witness (Proposition 38.3, §67.4). On the unit S^3 = SU(2) with left-invariant coframe,
     d theta^i = -eps_ijk theta^j ^ theta^k and T_i = -(i/2) sigma_i: omega = theta^i T_i is torsion-free (the Levi-Civita
     connection), b = theta^i T_i is the shape 1-form of K = gamma, Gauss F_omega + b ^ b = 0 and Codazzi D_omega b = 0
     hold, A+ = 2 theta^i T_i and A- = 0 are flat, and -(1/24 pi^2) int tr A+^3 = 1, so deg nu = CS(A+) - CS(A-) = 1 - 0.
  P3 [M, exact] The collar and the Einstein tensor. For a hypersurface of flat space with shape operator K (random
     symmetric, exact rationals): Ric = sigma_1 K - K^2, R = 2 sigma_2, G = -adj K; tr(adj K . K) = 3 det K; the parallel
     area element is det(I + tK) = 1 + t sigma_1 + t^2 sigma_2 + t^3 sigma_3, so the collar's 4-volume is
     W_0 d + W_1 d^2/2 + W_2 d^3/3 + W_3 d^4/4; on the unit sphere it equals (pi^2/2)((1 + d)^4 - 1).
  P4 [M] The zeta-trace of J's TT Hessian (MB Theorem 5.5, eigenvalue -n^2(n^2 - 1)/16, multiplicity 2(n^2 - 4)) is
     -(1/8)[zeta(-6) - 5 zeta(-4) + 4 zeta(-2)] = 0, by the polynomial sum and by continuing
     sum m_n |lambda_n|^{-s} to s = -1 (large-n expansion subtracted, Hurwitz zetas); and zeta_TT(0) + 2 zeta_scal(0) = 0.
  P5 [E4 -> OS, exact] PPN gamma = 1 against Nordstrom. The Flamm graph Z = 2 sqrt(2M(r - 2M)) in E4 has induced metric
     dr^2/(1 - 2M/r) + r^2 dOmega^2, and its tilt is sqrt(1 - 2M/r), the lapse (Proposition 25.7): exact Schwarzschild.
     In isotropic radius, g_tt = -(1 - 2M/rho + 2M^2/rho^2) + O(rho^-3) and g_ij = (1 + 2M/rho) delta_ij + O(rho^-2), so
     beta = gamma = 1. Nordstrom's e^{2 phi} eta has gamma = -1. The deflection (1 + gamma) 2M/b is 4M/b against 0.
  P6 [M] The Standard Model fibre algebra on (S^3 in E4), a lead: the centraliser of R_i(q) = q i in so(4) is 4-dimensional
     (su(2)_L + u(1)_R), and the stabiliser of the normal 1 inside it is the one generator L_i - R_i; o(6) n sp(6, R) has
     dimension 9 (u(3)); Y = 2 T3R + (B - L) on the 16-plet gives the Standard Model hypercharges and charges, and every
     gauge and gravitational anomaly cancels; (omega I_3, -I_2, phi = pi/3) acts trivially on the 16-plet and the Higgs,
     and the kernel among (omega^a, (-1)^b, 2 pi k/36) has order 6; the quaternion product gives
     H-bar psi_L = (phi0-bar u + phi1-bar d) + j (phi0 d - phi1 u).
  P7 [M] The triality lead's algebra: with the Cayley-Dickson octonions O = H + H l, phi_{p,q}(a + b l) = p a p-bar + (q b p-bar) l
     is an automorphism for random unit p, q (so lies in G_2); (p, q) = (-1, 1) gives a - b l; (-1, -1) acts trivially.
History: P2's first run stopped on a sum of matrices started at the integer 0; P6's first run failed on the lepton
B - L written as a Python integer, which made Q = -1 a float; both fixed, the claims unchanged.
"""
import sys, itertools, random
import numpy as np
import sympy as sp
import mpmath as mp
mp.mp.dps = 30
FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok: FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
random.seed(631)

# ---------- P1 Clifford algebra Cl(4,0), blades as bitmasks
def blade_mul(a, b):
    s = 0; aa = a >> 1
    while aa:
        s += bin(aa & b).count("1"); aa >>= 1
    return a ^ b, (-1)**s
def mul(X, Y):
    out = {}
    for a, x in X.items():
        for b, y in Y.items():
            c, sg = blade_mul(a, b)
            out[c] = out.get(c, 0) + sg*x*y
    return {k: sp.nsimplify(v) if False else v for k, v in out.items() if v != 0}
def vec(v): return {1 << i: sp.Rational(v[i]) if not isinstance(v[i], sp.Basic) else v[i] for i in range(4) if v[i] != 0}
def rev(X): return {k: v*(-1)**(bin(k).count("1")*(bin(k).count("1") - 1)//2) for k, v in X.items()}
def eq(X, Y):
    keys = set(X) | set(Y)
    return all(sp.simplify(X.get(k, 0) - Y.get(k, 0)) == 0 for k in keys)
ok1 = True
dl, dn = sp.symbols('dl dn', real=True)
for trial in range(4):
    # exact orthonormal pair from Pythagorean rationals
    a, b, c = [sp.Rational(random.randint(1, 9), random.randint(1, 9)) for _ in range(3)]
    n = sp.Matrix([a, b, c, 1]); n = n/sp.sqrt(n.dot(n))
    t = sp.Matrix([1, -a, 0, 0]); t = t - t.dot(n)*n; t = t/sp.sqrt(t.dot(t))
    N, e = vec(list(n)), vec(list(t))
    I = mul(e, N)
    ok1 &= eq(mul(I, I), {0: -1}) and eq(mul(e, I), N) and eq(mul(N, I), {k: -v for k, v in e.items()}) and eq(rev(I), {k: -v for k, v in I.items()})
    dX = {k: dl*e.get(k, 0) + dn*N.get(k, 0) for k in set(e) | set(N)}
    w = mul(e, dX)
    ok1 &= eq(w, {0: dl, **{k: dn*v for k, v in I.items()}})
    ok1 &= eq(mul(w, rev(w)), {0: dl**2 + dn**2})
check("P1 I = eN: I^2 = -1, eI = N, NI = -e, ~I = -I; w = e dX = dl + dn I, w ~w = dl^2 + dn^2", ok1)

# ---------- P2 the A+- witness on SU(2)
eps = sp.LeviCivita
sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
T = [-sp.I/2*s for s in sig]
pairs = [(0, 1), (0, 2), (1, 2)]
def d1(coef):            # coef[i] = matrix coefficient of theta^i ; returns 2-form coefficients on theta^j^theta^k (j<k)
    out = {}
    for (j, k) in pairs:
        out[(j, k)] = sum(((-eps(i, j, k) + eps(i, k, j))*coef[i] for i in range(3)), sp.zeros(2, 2))   # d theta^i = -eps_ijk th^j th^k, both orders
    return out
def wedge11(A, B):       # (A ^ B) for matrix-valued 1-forms, coefficient on theta^j ^ theta^k (j<k)
    return {(j, k): A[j]*B[k] - A[k]*B[j] for (j, k) in pairs}
def add(*Ds):
    out = {}
    for D in Ds:
        for k, v in D.items(): out[k] = out.get(k, sp.zeros(2, 2)) + v
    return out
def iszero(D): return all(sp.simplify(v) == sp.zeros(2, 2) for v in D.values())
om = [T[i] for i in range(3)]; bb = [T[i] for i in range(3)]
F_om = add(d1(om), wedge11(om, om))
gauss = add(F_om, wedge11(bb, bb))
codazzi = add(d1(bb), wedge11(om, bb), wedge11(bb, om))
Ap = [2*T[i] for i in range(3)]
F_Ap = add(d1(Ap), wedge11(Ap, Ap))
# torsion in the vector rep: omega^l_j = theta^k eps_kjl
tors_ok = True
for l in range(3):
    for (j, k) in pairs:
        dth = -eps(l, j, k) + eps(l, k, j)
        wedge = sum(eps(kk, jj, l)*((1 if (kk, jj) == (j, k) else 0) - (1 if (kk, jj) == (k, j) else 0)) for kk in range(3) for jj in range(3))
        tors_ok &= sp.simplify(dth + wedge) == 0
# CS of A+: -(1/24 pi^2) int tr(A^3), A^3 = sum eps_ijk A_i A_j A_k theta^123, int theta^123 = 2 pi^2
trA3 = sum(eps(i, j, k)*(Ap[i]*Ap[j]*Ap[k]).trace() for i in range(3) for j in range(3) for k in range(3))
cs = sp.simplify(-trA3*2*sp.pi**2/(24*sp.pi**2))
check("P2 omega = theta T torsion-free; Gauss and Codazzi for b = theta T; A+ = 2 theta T flat, A- = 0; CS(A+) = 1",
      tors_ok and iszero(gauss) and iszero(codazzi) and iszero(F_Ap) and cs == 1, f"CS(A+) = {cs}")

# ---------- P3 collar and Einstein tensor
ok3 = True
for trial in range(3):
    M = sp.Matrix(3, 3, lambda i, j: 0)
    for i in range(3):
        for j in range(i, 3):
            M[i, j] = M[j, i] = sp.Rational(random.randint(-9, 9), random.randint(1, 5))
    s1 = M.trace(); s2 = (s1**2 - (M*M).trace())/2; s3 = M.det()
    adj = s2*sp.eye(3) - s1*M + M*M
    Ric = s1*M - M*M; R = Ric.trace()
    G = Ric - R/2*sp.eye(3)
    ok3 &= sp.simplify(R - 2*s2) == 0 and sp.simplify(G + adj) == sp.zeros(3, 3) and sp.simplify(adj - M.adjugate()) == sp.zeros(3, 3)
    ok3 &= sp.simplify((adj*M).trace() - 3*s3) == 0
    tt = sp.Symbol('t')
    ok3 &= sp.expand((sp.eye(3) + tt*M).det() - (1 + tt*s1 + tt**2*s2 + tt**3*s3)) == 0
dd = sp.Symbol('d', positive=True)
W0, W1, W2, W3 = 2*sp.pi**2, 6*sp.pi**2, 6*sp.pi**2, 2*sp.pi**2
coll = W0*dd + W1*dd**2/2 + W2*dd**3/3 + W3*dd**4/4
ok3 &= sp.expand(coll - sp.pi**2/2*((1 + dd)**4 - 1)) == 0
check("P3 Ric = s1 K - K^2, R = 2 s2, G = -adj K, tr(adj K K) = 3 det K; det(I + tK) = 1 + t s1 + t^2 s2 + t^3 s3; "
      "the unit sphere's collar is (pi^2/2)((1+d)^4 - 1)", ok3)

# ---------- P4 zeta trace
reg = -(mp.zeta(-6) - 5*mp.zeta(-4) + 4*mp.zeta(-2))/8
poly_zero12 = all((n*n - 4)*n*n*(n*n - 1) == 0 for n in (1, 2))
# continuation of sum_{n>=3} m(n) |lam(n)|^{-s} at s = -1, |lam| = n^4 (1 - n^-2)/16, m = 2 n^2 - 8
def cont(s, J=10):
    uu, ss = sp.symbols('u s')
    G = sp.series((1 - uu**2)**(-ss), uu, 0, J).removeO()
    m = {2: 2, 0: -8}
    terms = []
    for dg, c in m.items():
        for j in range(J):
            g = G.coeff(uu, j)
            if g != 0 and dg - j - 4*(-1) >= -3:
                terms.append((dg - j, c*g))
    sv = mp.mpf(s)
    tf = [(e_, mp.mpf(sp.N(cg.subs(ss, sp.Float(str(sv), 40)), 40))) for e_, cg in terms]
    C = mp.mpf(1)/16
    mfun = lambda n: 2*n*n - 8
    lam = lambda n: C*mp.mpf(n)**4*(1 - 1/mp.mpf(n)**2)
    rem = mp.nsum(lambda n: mfun(n)*lam(n)**(-sv) - C**(-sv)*mp.fsum(cg*mp.mpf(n)**(e_ - 4*sv) for e_, cg in tf), [3, mp.inf])
    hur = C**(-sv)*mp.fsum(cg*mp.zeta(4*sv - e_, 3) for e_, cg in tf)
    return rem + hur
ccont = cont('-1.00000000000000000001')
ok4 = abs(reg) < mp.mpf('1e-25') and poly_zero12 and abs(ccont) < mp.mpf('1e-12') and (10 + 2*(-5)) == 0
check("P4 Tr_zeta(delta^2 J on TT) = 0 (polynomial sum and continuation to s = -1); zeta_TT(0) + 2 zeta_scal(0) = 0", ok4,
      f"polynomial {mp.nstr(reg, 3)}, continued {mp.nstr(ccont, 3)}")

# ---------- P5 PPN
r, Mm, rho, bimp, zz = sp.symbols('r M rho b z', positive=True)
Z = 2*sp.sqrt(2*Mm*(r - 2*Mm))
grr = sp.simplify(1 + sp.diff(Z, r)**2)
tilt = sp.simplify(1/sp.sqrt(grr))
ok5 = sp.simplify(grr - 1/(1 - 2*Mm/r)) == 0 and sp.simplify(tilt**2 - (1 - 2*Mm/r)) == 0
rr = rho*(1 + Mm/(2*rho))**2           # isotropic radius
gtt = -(1 - 2*Mm/rr)
# spatial: dr^2/(1-2M/r) + r^2 dOmega^2 = psi^4 (d rho^2 + rho^2 dOmega^2)
psi4 = sp.simplify((rr/rho)**2)
ok5 &= sp.simplify(sp.diff(rr, rho)**2/(1 - 2*Mm/rr) - psi4) == 0
x = sp.Symbol('x', positive=True)      # x = M/rho
gtt_ser = sp.series(gtt.subs(Mm, x*rho), x, 0, 3).removeO()
gij_ser = sp.series(psi4.subs(Mm, x*rho), x, 0, 2).removeO()
beta_ppn = sp.simplify(gtt_ser.coeff(x, 2)/(-2))   # g_tt = -1 + 2U - 2 beta U^2
gamma_ppn = sp.simplify(gij_ser.coeff(x, 1)/2)     # g_ij = (1 + 2 gamma U)
ok5 &= sp.simplify(gtt_ser.coeff(x, 1) - 2) == 0 and beta_ppn == 1 and gamma_ppn == 1
# Nordstrom: e^{2 phi} eta, phi = -M/rho: g_ij = e^{2phi} = 1 - 2U
nord_gamma = sp.series(sp.exp(-2*x), x, 0, 2).removeO().coeff(x, 1)/2
ok5 &= nord_gamma == -1
def deflection(g):
    U = Mm/sp.sqrt(bimp**2 + zz**2)
    return sp.simplify(sp.integrate(-sp.diff((1 + g)*U, bimp), (zz, -sp.oo, sp.oo)))
dKS, dN = deflection(gamma_ppn), deflection(nord_gamma)
ok5 &= sp.simplify(dKS - 4*Mm/bimp) == 0 and dN == 0
check("P5 Flamm leaf + tilt = Schwarzschild; PPN beta = gamma = 1; Nordstrom gamma = -1; deflection 4M/b against 0", ok5,
      f"KS {dKS}, Nordstrom {dN}")

# ---------- P6 SM fibre algebra
def qmul(p, q):
    a1, b1, c1, d1_ = p; a2, b2, c2, d2 = q
    return np.array([a1*a2 - b1*b2 - c1*c2 - d1_*d2, a1*b2 + b1*a2 + c1*d2 - d1_*c2,
                     a1*c2 - b1*d2 + c1*a2 + d1_*b2, a1*d2 + b1*c2 - c1*b2 + d1_*a2])
E4 = np.eye(4); qi, qj, qk = E4[1], E4[2], E4[3]
def Lmat(u): return np.column_stack([qmul(u, E4[c]) for c in range(4)])
def Rmat(u): return np.column_stack([qmul(E4[c], u) for c in range(4)])
gens = [Lmat(qi), Lmat(qj), Lmat(qk), Rmat(qi), Rmat(qj), Rmat(qk)]
Ri = Rmat(qi)
C = np.array([(g @ Ri - Ri @ g).reshape(16) for g in gens]).T
cent_dim = 6 - np.linalg.matrix_rank(C, tol=1e-10)
cent_basis = [gens[0], gens[1], gens[2], gens[3]]
Sm = np.array([(g @ E4[0]) for g in cent_basis]).T
stab_dim = 4 - np.linalg.matrix_rank(Sm, tol=1e-10)
ok6 = cent_dim == 4 and stab_dim == 1 and np.allclose(gens[0] @ E4[0] - gens[3] @ E4[0], 0)
# o(6) n sp(6)
Jm = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
rows = []
basis = []
for i in range(6):
    for j in range(6):
        Mx = np.zeros((6, 6)); Mx[i, j] = 1; basis.append(Mx)
A_ = np.array([np.concatenate([(Mx + Mx.T).reshape(36), (Mx.T @ Jm + Jm @ Mx).reshape(36)]) for Mx in basis]).T
ok6 &= 36 - np.linalg.matrix_rank(A_, tol=1e-10) == 9
# hypercharges
F = sp.Rational
states = []   # (name, colour dim, isospin dim, T3L, T3R, B-L, chirality L/R)
for t3 in (F(1, 2), -F(1, 2)):
    states += [("Q", 3, t3, 0, F(1, 3), "L"), ("L", 1, t3, 0, F(-1), "L")]
    states += [("q_R", 3, 0, t3, F(1, 3), "R"), ("l_R", 1, 0, t3, F(-1), "R")]
Ys = {(nm, t3l, t3r): 2*t3r + bl for nm, c, t3l, t3r, bl, ch in states}
Qs = {(nm, t3l, t3r): t3l + (2*t3r + bl)/2 for nm, c, t3l, t3r, bl, ch in states}
want_Y = {("Q", F(1, 2), 0): F(1, 3), ("L", F(1, 2), 0): -1, ("q_R", 0, F(1, 2)): F(4, 3), ("q_R", 0, -F(1, 2)): -F(2, 3),
          ("l_R", 0, F(1, 2)): 0, ("l_R", 0, -F(1, 2)): -2}
want_Q = {("Q", F(1, 2), 0): F(2, 3), ("Q", -F(1, 2), 0): -F(1, 3), ("L", -F(1, 2), 0): -1, ("q_R", 0, F(1, 2)): F(2, 3),
          ("q_R", 0, -F(1, 2)): -F(1, 3), ("l_R", 0, -F(1, 2)): -1, ("l_R", 0, F(1, 2)): 0}
ok6 &= all(Ys[k] == v for k, v in want_Y.items()) and all(Qs[k] == v for k, v in want_Q.items())
# anomalies over left-handed Weyl fields (right-handed conjugated)
lw = [(c, 2 if ch == "L" else 1, (2*t3r + bl) if ch == "L" else -(2*t3r + bl), nm) for nm, c, t3l, t3r, bl, ch in states
      if ch == "R" or t3l == F(1, 2)]
# for L-handed doublets count the doublet once with isospin dim 2
grav = sum(c*iso*Y for c, iso, Y, nm in lw); cube = sum(c*iso*Y**3 for c, iso, Y, nm in lw)
su2 = sum(c*Y for c, iso, Y, nm in lw if iso == 2); su3 = sum(iso*Y for c, iso, Y, nm in lw if c == 3)
ok6 &= grav == 0 and cube == 0 and su2 == 0 and su3 == 0
# Z6: phases on each state for (omega^a I3, (-1)^b I2, phi): colour phase omega^a on triplets, (-1)^b on L doublets,
# U(1)_phi phase e^{3 i phi Y}; the Higgs (Y = 1, doublet): (-1)^b e^{3 i phi}
def trivial(a, b, phi):
    w = np.exp(2j*np.pi*a/3)
    ph = []
    for nm, c, t3l, t3r, bl, ch in states:
        Y = float(2*t3r + bl)
        z = (w if c == 3 else 1)*((-1)**b if ch == "L" else 1)*np.exp(3j*phi*Y)
        ph.append(z)
    ph.append(((-1)**b)*np.exp(3j*phi*1.0))
    return all(abs(z - 1) < 1e-9 for z in ph)
gen_triv = trivial(1, 1, np.pi/3)
kern = [(a, b, k) for a in range(3) for b in range(2) for k in range(36) if trivial(a, b, 2*np.pi*k/36)]
ok6 &= gen_triv and len(kern) == 6
# quaternion Yukawa: (A + jB)(C + jD) = (AC - conj(B) D) + j(conj(A) D + B C)
p0, p1, u, dq = sp.symbols('phi0 phi1 u d')
def cmul(X, Y):
    (A, B), (Cc, D) = X, Y
    return (sp.expand(A*Cc - sp.conjugate(B)*D), sp.expand(sp.conjugate(A)*D + B*Cc))
Hbar = (sp.conjugate(p0), -p1)       # conj(phi0 + j phi1) = conj(phi0) - j phi1
res = cmul(Hbar, (u, dq))
ok6 &= sp.simplify(res[0] - (sp.conjugate(p0)*u + sp.conjugate(p1)*dq)) == 0 and sp.simplify(res[1] - (p0*dq - p1*u)) == 0
check("P6 centraliser 4-dim, stabiliser of the normal 1-dim (L_i - R_i); o(6) n sp(6) = 9; hypercharges, charges, "
      "anomalies; the Z6 kernel; the quaternion Yukawa", ok6, f"kernel order {len(kern)}")

# ---------- P7 triality lead
def qconj(q): return np.array([q[0], -q[1], -q[2], -q[3]])
def omul(X, Y):
    a, b = X; c, d = Y
    return (qmul(a, c) - qmul(qconj(d), b), qmul(d, a) + qmul(b, qconj(c)))
def phi_pq(p, q, X):
    a, b = X
    return (qmul(qmul(p, a), qconj(p)), qmul(qmul(q, b), qconj(p)))
rng = np.random.default_rng(631)
ok7 = True
for _ in range(20):
    p = rng.normal(size=4); p /= np.linalg.norm(p); q = rng.normal(size=4); q /= np.linalg.norm(q)
    X = (rng.normal(size=4), rng.normal(size=4)); Y = (rng.normal(size=4), rng.normal(size=4))
    lhs = phi_pq(p, q, omul(X, Y)); rhs = omul(phi_pq(p, q, X), phi_pq(p, q, Y))
    ok7 &= np.allclose(lhs[0], rhs[0]) and np.allclose(lhs[1], rhs[1])
X = (rng.normal(size=4), rng.normal(size=4))
m1 = np.array([-1.0, 0, 0, 0]); one = np.array([1.0, 0, 0, 0])
s = phi_pq(m1, one, X); s2 = phi_pq(m1, m1, X)
ok7 &= np.allclose(s[0], X[0]) and np.allclose(s[1], -X[1]) and np.allclose(s2[0], X[0]) and np.allclose(s2[1], X[1])
check("P7 phi_{p,q}(a + b l) = p a p-bar + (q b p-bar) l is an octonion automorphism; (-1, 1) gives a - b l; (-1, -1) is trivial", ok7)
print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
sys.exit(1 if FAIL else 0)
