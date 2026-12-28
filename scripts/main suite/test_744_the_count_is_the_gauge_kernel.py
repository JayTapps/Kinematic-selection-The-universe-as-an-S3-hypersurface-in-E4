#!/usr/bin/env python3
"""test_744: M4 Theorem 5.2 on the whole strictly convex cone. The proof's algebraic steps, the trace identity
zeta_{S(g0)}(0) = TR(Pi) = dim ker G in a model where every term is explicit, and the round-sphere end where both sides
are computed independently. Written for Hexagon's note of 28 December 2026 on 2612.01111v3, which asked for the proof.

Notation (M4 Section 5): G(X, phi) = L_X g0 - 2 phi K, S(g0) = (im G)^perp = {div h = 0, <h, K> = 0},
W = {Z : tr Z = 0, (K Z)^anti = 0, div_1 Z = 0}, C*(Z) = -1/4 sym curl_2 Z. M = G*G has blocks M_XX (order 2),
M_Xphi, M_phiX (order 1) and M_phiphi = 4|K|^2 (order 0); S_M = M_XX - M_Xphi M_phiphi^-1 M_phiX is its Schur complement.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  the Schur complement is elliptic exactly when rank K = 3: its symbol a^T (I - P_K) a (a : X -> xi (x) X + X (x) xi,
      P_K the projection onto R K) equals the block Schur complement of sigma(M), and its least eigenvalue over
      |xi| = 1 is positive for 4000 random K, definite and indefinite (rank xi (.) X <= 2 < 3 = rank K).
  P2  C* maps W into S(g0), exactly (sympy, generic K, X, Z = K^-1 Sigma with Sigma symmetric): the curvature part of
      curl(L_X g) contracted with Z vanishes for the Gauss curvature R_ijab = s (K_ia K_jb - K_ib K_ja), either sign s,
      so <C* Z, L_X g> = 0 after the divergence term is integrated by parts against div_1 Z = 0; and curl(phi K)
      contracted with Z vanishes (Codazzi and K Z symmetric), so <C* Z, K> = 0 pointwise.
  P3  the Gauss-map transform's adjugate identity, (1/2) eps_dpq eps_rsm L_pr L_qs = adj(L)_dm = det(L) (L^-1)_dm for
      symmetric L, exactly.
  P4  the heat trace of -Laplacian + 1 on the flat torus T^n is e^-t theta(t)^n = (pi/t)^(n/2) e^-t to 1e-12 for
      0.02 <= t <= 0.25 (n = 2..5), so zeta_{T^n}(0) = lim pi^(n/2) Gamma(s - n/2)/Gamma(s): 0 for odd n,
      (-pi)^(n/2)/(n/2)! for even n.
  P5  the trace identity in a model where every term is explicit (flat T^n, constant K > 0, G_k(X, phi) =
      xi (.) X - 2 phi K per Fourier mode): ranks computed mode by mode give zeta_S(0) = (r_Sym - r_V) zeta_{T^n}(0)
      + dim ker G, which is dim ker G for n = 3 and n = 5 and three choices of gauge space V (n, n, 0).
  P6  the round-sphere end: Hurwitz zeta_TT(0) from the SO(n+1) Weyl dimensions is 10, 21, 36, 55, 78 for
      n = 3, 5, 7, 9, 11, and dim ker G_gamma computed numerically on S^3 and S^5 (degree <= 2 ambient polynomial
      fields, which contain every conformal Killing pair) is 10 and 21: the two sides of zeta = dim ker G agree.
  C1  rank-2 indefinite K = diag(1, -1, 0): the Schur symbol is singular at xi = e1 + e2 (xi (.) X = K for
      X = e1 - e2), so ellipticity needs rank 3.
  C2  even dimension n = 4: the model gives zeta_S(0) = 5 pi^2/2 + 4, not dim ker G = 4; the odd dimension is what
      removes the local term.
  C3  drop (K Z)^anti = 0: the curvature contraction of P2 is then nonzero, so that hypothesis is used.
"""
import itertools
import math
import random

import numpy as np
import sympy as sp
from mpmath import mp, gamma, mpf, pi as mpi

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


# ---------- Sym^2(R^n) with the Frobenius inner product, orthonormal coordinates ----------
def sym_basis(n):
    B = []
    for i in range(n):
        E = np.zeros((n, n)); E[i, i] = 1.0; B.append(E)
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n)); E[i, j] = E[j, i] = 1 / math.sqrt(2); B.append(E)
    return B


def vec(h, B):
    return np.array([np.sum(h * E) for E in B])


def schur_symbol(K, xi):
    n = len(xi)
    B = sym_basis(n)
    a = np.column_stack([vec(np.outer(xi, e) + np.outer(e, xi), B) for e in np.eye(n)])   # Sym2 x n
    b = vec(-2 * K, B)[:, None]                                                              # Sym2 x 1
    Mxx, Mxp, Mpp = a.T @ a, a.T @ b, b.T @ b
    S_block = Mxx - Mxp @ np.linalg.inv(Mpp) @ Mxp.T
    PK = b @ b.T / float((b.T @ b)[0, 0])
    S_proj = a.T @ (np.eye(len(B)) - PK) @ a
    return S_block, S_proj


# ---------- P1 / C1 ----------
rng = np.random.default_rng(744)
worst, agree = np.inf, 0.0
for trial in range(4000):
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    ev = rng.uniform(0.2, 3.0, size=3) * (rng.choice([-1, 1], size=3) if trial % 2 else 1)
    K = Q @ np.diag(ev) @ Q.T
    xi = rng.normal(size=3); xi /= np.linalg.norm(xi)
    Sb, Sp = schur_symbol(K, xi)
    agree = max(agree, np.max(np.abs(Sb - Sp)))
    worst = min(worst, np.linalg.eigvalsh(Sp)[0])
check("P1 Schur complement of M = G*G: symbol a^T(I - P_K)a, positive for every rank-3 K (definite and indefinite)",
      worst > 0 and agree < 1e-10, "least eigenvalue over 4000 samples %.3e; block vs projection formula %.1e" % (worst, agree))

K2 = np.diag([1.0, -1.0, 0.0])
xi2 = np.array([1.0, 1.0, 0.0]) / math.sqrt(2)
_, Sp2 = schur_symbol(K2, xi2)
lam2 = np.linalg.eigvalsh(Sp2)[0]
check("C1 rank-2 indefinite K: the Schur symbol is singular at xi = e1 + e2", abs(lam2) < 1e-12,
      "least eigenvalue %.1e" % lam2)

# ---------- P2 / C3 ----------
def eps(i, j, k):
    return sp.LeviCivita(i, j, k)


k_ = sp.symbols('k0:6'); s_ = sp.symbols('s0:6'); X = sp.Matrix(sp.symbols('x0:3'))
Ks = sp.Matrix([[k_[0], k_[3], k_[4]], [k_[3], k_[1], k_[5]], [k_[4], k_[5], k_[2]]])
Sig = sp.Matrix([[s_[0], s_[3], s_[4]], [s_[3], s_[1], s_[5]], [s_[4], s_[5], s_[2]]])
Zs = Ks.adjugate() * Sig          # = det(K) K^-1 Sigma: K Z = det(K) Sigma is symmetric (the det factor is harmless)


def curvature_contraction(Z, sgn):
    R = lambda i, j, a, b: sgn * (Ks[i, a] * Ks[j, b] - Ks[i, b] * Ks[j, a])
    comm = lambda i, j, a: -sum(R(i, j, a, b) * X[b] for b in range(3))   # [nabla_i, nabla_j] X_a
    tot = 0
    for k in range(3):
        for a in range(3):
            T1 = sp.Rational(1, 2) * sum(eps(k, i, j) * comm(i, j, a) for i in range(3) for j in range(3))
            T2 = sum(eps(k, i, j) * comm(i, a, j) for i in range(3) for j in range(3))
            tot += (T1 + T2) * Z[a, k]
    return sp.expand(tot)


c_plus, c_minus = curvature_contraction(Zs, 1), curvature_contraction(Zs, -1)
p_ = sp.Matrix(sp.symbols('p0:3'))                                 # grad phi
cod = sp.MutableDenseNDimArray.zeros(3, 3, 3)
cs = iter(sp.symbols('c0:27'))
for i in range(3):
    for j in range(i, 3):
        for a in range(3):
            v = next(cs); cod[i, j, a] = v; cod[j, i, a] = v             # nabla_i K_ja symmetric in (i, j): Codazzi
phiK = sp.expand(sum(eps(k, i, j) * (p_[i] * Ks[j, a] + cod[i, j, a]) * Zs[a, k]
                     for k in range(3) for a in range(3) for i in range(3) for j in range(3)))
check("P2 C* maps W into S(g0): curvature part of curl(L_X g) . Z = 0 (both signs) and curl(phi K) . Z = 0",
      c_plus == 0 and c_minus == 0 and phiK == 0, "contractions %s, %s, %s" % (c_plus, c_minus, phiK))

Zg = sp.Matrix(3, 3, sp.symbols('z0:9'))
c_bad = curvature_contraction(Zg, 1)
check("C3 without (K Z)^anti = 0 the curvature contraction is nonzero", c_bad != 0,
      "%d terms" % len(sp.Add.make_args(c_bad)))

# ---------- P3 ----------
l_ = sp.symbols('l0:6')
L = sp.Matrix([[l_[0], l_[3], l_[4]], [l_[3], l_[1], l_[5]], [l_[4], l_[5], l_[2]]])
lhs = sp.Matrix(3, 3, lambda d, m: sp.Rational(1, 2) * sum(eps(d, p, q) * eps(r, s, m) * L[p, r] * L[q, s]
                                                           for p in range(3) for q in range(3)
                                                           for r in range(3) for s in range(3)))
P3a = sp.simplify(lhs - L.adjugate()) == sp.zeros(3, 3)
P3b = sp.simplify(L.adjugate() - L.det() * L.inv()) == sp.zeros(3, 3)
check("P3 (1/2) eps eps L L = adj L = det(L) L^-1 for symmetric L", P3a and P3b)

# ---------- P4 ----------
mp.dps = 90    # s - n/2 sits 1e-30 from a pole of Gamma at even n: the working precision must exceed 30 digits by a margin


def theta(t, kmax=80):
    return 1 + 2 * sum(math.exp(-t * k * k) for k in range(1, kmax))


dev = 0.0
for n in (2, 3, 4, 5):
    for t in np.linspace(0.02, 0.25, 24):
        h = math.exp(-t) * theta(t) ** n
        main = (math.pi / t) ** (n / 2) * math.exp(-t)
        dev = max(dev, abs(h / main - 1))
zeta_T = {}
for n in (2, 3, 4, 5):
    s = mpf('1e-30')
    zeta_T[n] = mpi ** (mpf(n) / 2) * gamma(s - mpf(n) / 2) / gamma(s)
expect = {2: -mpi, 3: 0, 4: mpi ** 2 / 2, 5: 0}
errT = max(abs(zeta_T[n] - expect[n]) for n in zeta_T)
check("P4 torus heat trace is (pi/t)^(n/2) e^-t up to e^(-pi^2/t); zeta_{T^n}(0) = 0 (odd n), (-pi)^(n/2)/(n/2)! (even n)",
      dev < 1e-12 and errT < 1e-25, "largest relative deviation %.1e; zeta values %s" %
      (dev, {n: mp.nstr(zeta_T[n], 8) for n in zeta_T}))


# ---------- P5 / C2 ----------
def model_count(n, gauge, Kc):
    B = sym_basis(n)
    r_sym = len(B)

    def Gk(k):
        cols = []
        if gauge in ('Xphi', 'X'):
            cols += [vec(np.outer(k, e) + np.outer(e, k), B) for e in np.eye(n)]
        if gauge in ('Xphi', 'phi'):
            cols += [vec(-2 * Kc, B)]
        return np.column_stack(cols)

    r_V = Gk(np.zeros(n)).shape[1]
    ranks = set()
    for k in itertools.product(range(-2, 3), repeat=n):
        if any(k):
            ranks.add(np.linalg.matrix_rank(Gk(np.array(k, float)), tol=1e-9))
    rank0 = np.linalg.matrix_rank(Gk(np.zeros(n)), tol=1e-9)
    kerG = r_V - rank0
    assert ranks == {r_V}, (n, gauge, ranks)
    z = (r_sym - r_V) * zeta_T.get(n, 0) + kerG          # sum_k dim S_k (|k|^2 + 1)^-s at s = 0
    return z, kerG


results, good = [], True
for n in (3, 5):
    Q, _ = np.linalg.qr(rng.normal(size=(n, n)))
    Kc = Q @ np.diag(rng.uniform(0.5, 2.0, size=n)) @ Q.T
    for gauge in ('Xphi', 'X', 'phi'):
        z, kerG = model_count(n, gauge, Kc)
        results.append("n=%d %s: zeta_S(0)=%s, dim ker G=%d" % (n, gauge, mp.nstr(z, 6), kerG))
        good = good and abs(z - kerG) < 1e-25
check("P5 model trace identity: zeta_S(0) = dim ker G in odd dimension", good, "; ".join(results))

Q4, _ = np.linalg.qr(rng.normal(size=(4, 4)))
z4, ker4 = model_count(4, 'Xphi', Q4 @ np.diag(rng.uniform(0.5, 2.0, size=4)) @ Q4.T)
check("C2 even dimension n = 4: zeta_S(0) = 5 pi^2/2 + 4, not dim ker G = 4", abs(z4 - (5 * mpi ** 2 / 2 + 4)) < 1e-25
      and abs(z4 - ker4) > 1, "zeta_S(0) = %s" % mp.nstr(z4, 12))


# ---------- P6 ----------
def weyl_dim_D(lam):
    r = len(lam)
    rho = [r - 1 - i for i in range(r)]
    l = [lam[i] + rho[i] for i in range(r)]
    num = den = sp.Integer(1)
    for i in range(r):
        for j in range(i + 1, r):
            num *= (l[i] ** 2 - l[j] ** 2)
            den *= (rho[i] ** 2 - rho[j] ** 2)
    return num / den


Nsym, lsym = sp.symbols('N ell')
zvals = {}
for n in (3, 5, 7, 9, 11):
    r = (n + 1) // 2
    lam = [lsym, 2] + [0] * (r - 2)
    d = weyl_dim_D(lam)
    if r == 2:
        d = 2 * d                                   # (ell, 2) and (ell, -2) on SO(4)
    shift = sp.Rational(n - 1, 2)
    D = sp.Poly(sp.expand(d.subs(lsym, Nsym - shift)), Nsym)
    N0 = 2 + shift
    z = sum(c * (-sp.bernoulli(j + 1, N0) / (j + 1)) for (j,), c in D.terms())
    zvals[n] = sp.nsimplify(z)
hurwitz_ok = all(zvals[n] == sp.binomial(n + 2, 2) for n in zvals)


def kernel_dim_round(n, npts):
    xs = sp.symbols('y0:%d' % (n + 1))
    monos = [sp.Integer(1)] + list(xs) + [xs[i] * xs[j] for i in range(n + 1) for j in range(i, n + 1)]
    fields = []
    for m in monos:
        for c in range(n + 1):
            V = [sp.Integer(0)] * (n + 1); V[c] = m
            fields.append(('X', V))
    for m in monos:
        fields.append(('phi', m))
    jac = []
    for kind, f in fields:
        if kind == 'X':
            Vm = sp.Matrix(f)
            xv = sp.Matrix(xs)
            Xf = Vm - (Vm.dot(xv)) * xv                  # tangential projection, extended by the same formula
            jac.append((kind, sp.lambdify(xs, Xf, 'numpy'), sp.lambdify(xs, Xf.jacobian(xv), 'numpy')))
        else:
            jac.append((kind, sp.lambdify(xs, f, 'numpy'), None))
    rr = random.Random(7440 + n)
    Grows, Erows = [], []
    for _ in range(npts):
        x = np.array([rr.gauss(0, 1) for _ in range(n + 1)]); x /= np.linalg.norm(x)
        U, _s, _v = np.linalg.svd(np.eye(n + 1) - np.outer(x, x))
        E = U[:, :n]                                    # orthonormal tangent frame
        iu = np.triu_indices(n)
        Gcols, Ecols = [], []
        for kind, fval, fjac in jac:
            if kind == 'X':
                DX = np.array(fjac(*x), float)
                B = E.T @ DX @ E
                Gm = B + B.T
                Gcols.append(Gm[iu])
                Ecols.append(np.concatenate([E.T @ np.array(fval(*x), float).ravel(), [0.0]]))
            else:
                ph = float(fval(*x))
                Gcols.append((-2 * ph * np.eye(n))[iu])
                Ecols.append(np.concatenate([np.zeros(n), [ph]]))
        Grows.append(np.column_stack(Gcols)); Erows.append(np.column_stack(Ecols))
    Gmat, Emat = np.vstack(Grows), np.vstack(Erows)
    rank = lambda A: int(np.sum(np.linalg.svd(A, compute_uv=False) > 1e-9 * np.linalg.svd(A, compute_uv=False)[0]))
    return rank(Emat) - rank(Gmat)


k3, k5 = kernel_dim_round(3, 90), kernel_dim_round(5, 260)
check("P6 round sphere: Hurwitz zeta_TT(0) = binom(n+2, 2) for n = 3..11, and dim ker G_gamma = 10, 21 on S^3, S^5",
      hurwitz_ok and k3 == 10 and k5 == 21, "zeta_TT(0) = %s; dim ker G = %d, %d" % (zvals, k3, k5))

print("\n%d of %d checks pass" % (sum(ok), len(ok)))
raise SystemExit(0 if all(ok) else 1)
