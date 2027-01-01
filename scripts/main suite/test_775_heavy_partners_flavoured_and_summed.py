#!/usr/bin/env python3
"""test_775: the heavy partners' CP asymmetry, summed and flavour by flavour, under the positive measure
(P5 Theorem 3 and Section 5, ledger row 211; Hexagon's note of 29 December 2026 on P5).

With W and Z off the weight of the neutral leptons depends on the couplings only through H = Y^+Y (P5 Section 5). For two
heavy partners write H = [[a, z], [z*, b]]. The CP-odd part of the weight is odd under H -> H* and, since rephasing the
second partner by -1 leaves M real and positive, even under z -> -z; so it vanishes wherever z^2 is real, and z^2 is real
exactly when Y = V R d (V unitary, R real, d diagonal with entries 1 or i). Outside that class symmetry does not force it
to vanish; whether it does is the five-Higgs computation of P5.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  [exact] the note's example: Y = A diag(sqrt M1, sqrt M2), A = [[1+2i, -1+2i], [1-2i, -1-2i]]. A^+A = [[10, 6], [6, 10]]
      and A A^T = [[-6, 10], [10, -6]] are real, so H is real and the light mass matrix Y M^-1 Y^T = A A^T is real; and
      Im(Y_a1* Y_a2 H_12) = +24 M1 M2 and -24 M1 M2 for the two flavours, summing to zero.
  P2  [numeric] that example on the Hurwitz lattice (the overlap of test 700, 32 sites, M0 = 0.5, as in P5's p5_checks P6):
      the exact Pfaffian is real and positive, relative to a constant profile, in 20 random Higgs profiles (Theorem 3(1)).
  P3  [numeric] the flavoured asymmetries of the lightest partner (Covi, Roulet and Vissani's formula, as in p5_checks P7) for
      the example: equal and opposite, total zero to 1e-15. A real rotation of the rows by 0.3 rad keeps H and A A^T real,
      keeps the total zero, and makes the two flavours' washout parameters |Y_a1|^2 unequal, so flavoured leptogenesis is
      not cancelled by symmetry.
  P4  [exact + numeric] two partners: Im(z^2) = 0 exactly when Y = V R d. For 200 random Y with z real or imaginary the
      construction R = S^(1/2), V = Y d^-1 R^-1 gives V unitary to 1e-12; for 200 random Y with z^2 not real, no
      d in {1, i}^2 makes d^+ H d real (the smallest imaginary part over the four choices exceeds 1e-6).
  P5  [numeric] the five-Higgs amplitude (P5's continuum computation, p5_checks P5) along Y = R diag(1, e^(i phi)):
      zero at phi = 0 and pi/2 (the class V R d), non-zero at phi = pi/8, pi/4 and 3 pi/8, and odd under phi -> -phi.
  P6  [numeric] the same amplitude at 30 random couplings outside the class: non-zero in every one (above 1e-6 of the sum
      of the orderings' sizes, where the class gives below 1e-16), and at the smallest case the value is converged (8 and 12
      nodes agree to 5 per cent), so the computed function that multiplies Im(z^2) did not vanish at any coupling tried.
  C1  control: at the class V R d with random V and R, and with equal heavy masses, the amplitude is zero (below 1e-9 of
      the complex case).

First run (29 December). P6 asked for more than 1e-3 of the orderings' sizes, the threshold of p5_checks P5; the smallest
of the 30 was 8.1e-4. That is cancellation among the 24 orderings, not a zero: the class itself gives below 1e-16. It now
asks for 1e-6, and for the smallest case to be converged in the number of nodes.
"""
from itertools import permutations, product
import numpy as np
import sympy as sp

ok = []


def check(n, c, s=""):
    ok.append(bool(c))
    print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)


# P1
I = sp.I
A = sp.Matrix([[1 + 2*I, -1 + 2*I], [1 - 2*I, -1 - 2*I]])
M1, M2 = sp.symbols('M1 M2', positive=True)
Y = A*sp.diag(sp.sqrt(M1), sp.sqrt(M2))
H = sp.simplify(Y.H*Y)
AA = sp.simplify(A.H*A); AT = sp.simplify(A*A.T)
eps = [sp.simplify(sp.im(sp.expand(sp.conjugate(Y[a, 0])*Y[a, 1]*H[0, 1]))) for a in range(2)]
check("P1 the note's example: H and A A^T real, flavoured sources +-24 M1 M2, total zero",
      AA == sp.Matrix([[10, 6], [6, 10]]) and AT == sp.Matrix([[-6, 10], [10, -6]]) and all(sp.im(x) == 0 for x in H)
      and sp.simplify(eps[0] - 24*M1*M2) == 0 and sp.simplify(eps[1] + 24*M1*M2) == 0,
      f"A^+A = {AA.tolist()}, A A^T = {AT.tolist()}, Im(Y_a1* Y_a2 H_12) = {eps}")

# P2: the Hurwitz-lattice Pfaffian of p5_checks P6
s_ = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
z2, i2 = np.zeros((2, 2)), np.eye(2)
GA = [np.block([[z2, -1j*q], [1j*q, z2]]) for q in s_] + [np.block([[z2, i2], [i2, z2]])]
g5 = GA[0] @ GA[1] @ GA[2] @ GA[3]; Cc = GA[1] @ GA[3]
units = [tuple(2*q if k == i else 0 for k in range(4)) for i in range(4) for q in (-1, 1)] + list(product((-1, 1), repeat=4))
st = [q for q in product(range(4), repeat=4) if len({c % 2 for c in q}) == 1]; ix = {q: i for i, q in enumerate(st)}; n = len(st)
M0 = .5; D = np.kron(np.eye(n), (4 - M0)*np.eye(4)).astype(complex)
for i, q in enumerate(st):
    for u in units:
        j = ix[tuple((q[k] + u[k]) % 4 for k in range(4))]
        D[4*i:4*i+4, 4*j:4*j+4] += (-np.eye(4) + sum(u[k]/2*GA[k] for k in range(4)))/6
G5 = np.kron(np.eye(n), g5); ev, vec = np.linalg.eigh(G5 @ D); Vv = G5 @ (vec*np.sign(ev)) @ vec.conj().T
w_, B = np.linalg.eigh((np.eye(4*n) - (Vv + Vv.conj().T)/2)/2); B = B[:, w_ > 1e-9]
Vc = B.conj().T @ Vv @ B; one = np.eye(len(Vc)); K_ = 2*M0*(one + Vc) @ np.linalg.inv(one - Vc)
NC = np.kron(np.eye(n), Cc); CK = B.T @ NC @ B @ K_; Pp, Pm = (np.eye(4*n) + G5)/2, (np.eye(4*n) - G5)/2


def neutral(Y, M, v=1.):
    O = 0*Y; Gm = np.block([[O, Y], [Y.T, O]]).astype(complex)
    return v*Gm + np.block([[O, O], [O, np.diag(M)]]), Gm


def pfphase(A):
    A = A.copy(); N_ = len(A); ph = 1
    for k in range(0, N_ - 1, 2):
        q = k + 1 + np.argmax(abs(A[k+1:, k]))
        if q != k + 1:
            A[[k+1, q]] = A[[q, k+1]]; A[:, [k+1, q]] = A[:, [q, k+1]]; ph = -ph
        x = A[k, k+1]; ph *= x/abs(x); t_ = A[k, k+2:]/x; vv = A[k+2:, k+1].copy(); A[k+2:, k+2:] += np.outer(t_, vv) - np.outer(vv, t_)
    return ph


def weight(Y, M, h):
    Fm = 2*len(M); q = B.shape[1]; Mx = np.array([neutral(Y, M, x)[0] for x in h]); A = np.zeros((Fm*q, Fm*q), complex)
    for a in range(Fm):
        for b in range(Fm):
            mm = np.repeat(Mx[:, a, b], 4)
            A[a*q:a*q+q, b*q:b*q+q] = (CK if a == b else 0) + B.T @ NC @ ((mm[:, None]*Pp + mm.conj()[:, None]*Pm) @ B)
    return pfphase((A - A.T)/2)


Mex = np.array([.7, 1.6]); Aex = np.array([[1 + 2j, -1 + 2j], [1 - 2j, -1 - 2j]]); Yex = Aex @ np.diag(np.sqrt(Mex))/3
rg = np.random.default_rng(775); worst = 0.0
for _ in range(20):
    h = .8*np.exp(rg.normal(0, 1.3, n)); fl = np.full(n, h.mean())
    worst = max(worst, abs(weight(Yex, Mex, h)/weight(Yex, Mex, fl) - 1))
check("P2 the note's example on the Hurwitz lattice: weight real and positive in 20 of 20 profiles", worst < 1e-10,
      f"largest |phase - 1| = {worst:.0e}")

# P3: flavoured asymmetries and washouts
Mh = np.array([1., 3.]); x_ = (Mh[1]/Mh[0])**2
f_ = lambda x: np.sqrt(x)*(1/(1 - x) + 1 - (1 + x)*np.log((1 + x)/x))


def asymm(Y):
    H_ = Y.conj().T @ Y
    return np.array([(np.imag(Y[a, 0].conj()*Y[a, 1]*H_[0, 1])*f_(x_) + np.imag(Y[a, 0].conj()*Y[a, 1]*H_[1, 0])/(1 - x_))
                     /(8*np.pi*H_[0, 0].real) for a in range(2)])


Y3 = Aex @ np.diag(np.sqrt(Mh))/10
t = .3; Ot = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]); Y3r = Ot @ Y3
e0, er = asymm(Y3), asymm(Y3r)
Hr = Y3r.conj().T @ Y3r; mr = Y3r @ np.diag(1/Mh) @ Y3r.T; K0, Kr = abs(Y3[:, 0])**2, abs(Y3r[:, 0])**2
check("P3 flavoured asymmetries equal and opposite, total zero; a real row rotation makes the washouts unequal",
      abs(e0.sum()) < 1e-15 and abs(e0[0]) > 1e-4 and abs(er.sum()) < 1e-15 and abs(er[0]) > 1e-4
      and abs(Hr.imag).max() < 1e-15 and abs(mr.imag).max() < 1e-15 and abs(K0[0] - K0[1]) < 1e-15 and abs(Kr[0] - Kr[1]) > 1e-3,
      f"flavours {e0[0]:+.4f}, {e0[1]:+.4f}; rotated {er[0]:+.4f}, {er[1]:+.4f}; washouts |Y_a1|^2 {K0.round(4)} -> {Kr.round(4)}")

# P4: Im(z^2) = 0 exactly for Y = V R d
rp = np.random.default_rng(4)
maxu, minim = 0.0, np.inf
for trial in range(400):
    Yr = rp.normal(size=(2, 2)) + 1j*rp.normal(size=(2, 2)); Hm = Yr.conj().T @ Yr
    if trial < 200:                                    # force z real or imaginary by rephasing the second partner
        ph = np.angle(Hm[0, 1]); kind = trial % 2
        Yr = Yr @ np.diag([1, np.exp(-1j*ph)*(1j if kind else 1)]); Hm = Yr.conj().T @ Yr
        d = np.diag([1, 1j if kind else 1]); S = (d @ Hm @ d.conj().T).real
        assert abs(d @ Hm @ d.conj().T - S).max() < 1e-12
        w, Q = np.linalg.eigh(S); R = Q @ np.diag(np.sqrt(w)) @ Q.T; V = Yr @ np.linalg.inv(d) @ np.linalg.inv(R)
        maxu = max(maxu, abs(V.conj().T @ V - np.eye(2)).max(), abs(V @ R @ d - Yr).max())
    else:
        best = min(abs((dd.conj().T @ Hm @ dd).imag).max() for dd in (np.diag([1, 1]), np.diag([1, 1j]), np.diag([1j, 1]), np.diag([1j, 1j])))
        minim = min(minim, best if abs((Hm[0, 1]**2).imag) > 1e-3 else np.inf)
check("P4 two partners: Im(z^2) = 0 exactly when Y = V R d", maxu < 1e-12 and minim > 1e-6,
      f"z real or imaginary: V unitary and V R d = Y to {maxu:.0e}; z^2 not real: best d leaves Im {minim:.2e}")


# P5, P6, C1: the five-Higgs amplitude of P5 (p5_checks P5)
def takagi(A):
    u, s, vh = np.linalg.svd(A); W = u @ np.diag(np.sqrt(np.diag(u.conj().T @ vh.T)))
    assert abs(W @ np.diag(s) @ W.T - A).max() < 1e-8
    return s, W


def simplex(nn):
    x, w = np.polynomial.legendre.leggauss(nn); x, w = (x + 1)/2, w/2
    X = np.array(list(product(x, repeat=4))); W = np.array(list(product(w, repeat=4))).prod(1); a, b, c, d = X.T
    P = np.stack([a, (1-a)*b, (1-a)*(1-b)*c, (1-a)*(1-b)*(1-c)*d, (1-a)*(1-b)*(1-c)*(1-d)], 1)
    return P, W*(1-a)**3*(1-b)**2*(1-c)


def five(ks, A, Gm, nn):
    m, W = takagi(A); Gm = W.conj().T @ Gm @ W.conj(); F = len(m); x, w = simplex(nn); ks = np.array(ks)
    idx = np.array(list(product(range(F), repeat=5))); fl = []
    for a in range(5):
        q = [(a + j) % 5 for j in range(5)]; g_ = [Gm[idx[:, q[j]], idx[:, q[(j+1) % 5]]] for j in range(5)]
        fl.append((g_[0]*g_[1].conj()*g_[2]*g_[3].conj()*g_[4]).imag*m[idx[:, a]])
    S = m[idx]**2; num = (x @ np.array(fl))*w[:, None]; mass = x @ S.T; out = []
    for pr_ in permutations((1, 2, 3, 4)):
        K = np.concatenate([np.zeros((1, 4)), np.cumsum(ks[[0] + list(pr_)][:4], 0)]); d2 = ((K[:, None] - K[None])**2).sum(-1)
        Dn = mass + (np.einsum('ni,nj,ij->n', x, x, d2)/2)[:, None]; out.append(np.linalg.det(K[1:])*(num/(Dn*Dn*Dn)).sum())
    return sum(out), sum(map(abs, out))


rk = np.random.default_rng(11); ks = [1.5*q for q in rk.normal(size=(4, 4))]; ks.append(-sum(ks))
M = np.array([.7, 1.6]); R0 = np.array([[.9, .5], [.4, 1.1]])
amp = {ph: five(ks, *neutral(R0 @ np.diag([1, np.exp(1j*ph)]), M), 8) for ph in (0, np.pi/2, np.pi/8, np.pi/4, 3*np.pi/8, -np.pi/4)}
scale = amp[np.pi/4][1]
check("P5 the five-Higgs amplitude along Y = R diag(1, e^(i phi)): zero on the class, non-zero off it, odd in phi",
      abs(amp[0][0]) < 1e-9*scale and abs(amp[np.pi/2][0]) < 1e-9*scale
      and all(abs(amp[p][0]) > 1e-3*amp[p][1] for p in (np.pi/8, np.pi/4, 3*np.pi/8)) and abs(amp[-np.pi/4][0] + amp[np.pi/4][0]) < 1e-9*scale,
      "phi = 0, pi/2: " + ", ".join(f"{amp[p][0]/scale:+.0e}" for p in (0, np.pi/2)) + "; pi/8, pi/4, 3pi/8: "
      + ", ".join(f"{amp[p][0]/scale:+.2e}" for p in (np.pi/8, np.pi/4, 3*np.pi/8)) + f"; -pi/4: {amp[-np.pi/4][0]/scale:+.2e}")

rr = np.random.default_rng(31); rel = []
for _ in range(30):
    Yr = rr.normal(size=(2, 2))*np.exp(1j*rr.uniform(-np.pi, np.pi, (2, 2))); Mr = np.sort(rr.uniform(.3, 2.5, 2))
    Hm = Yr.conj().T @ Yr
    if abs((Hm[0, 1]**2).imag) < 1e-3*abs(Hm[0, 1])**2:
        continue
    v, a = five(ks, *neutral(Yr, Mr), 8); rel.append((abs(v)/a, v, Yr, Mr))
low = min(rel, key=lambda r: r[0]); v12 = five(ks, *neutral(low[2], low[3]), 12)[0]
check("P6 30 random couplings outside the class: the amplitude is non-zero at every one", len(rel) >= 28 and low[0] > 1e-6
      and abs(v12/low[1] - 1) < .05,
      f"{len(rel)} couplings; smallest |amplitude| / sum of orderings {low[0]:.2e}; there 8 and 12 nodes give {low[1]:.4e}, {v12:.4e}")

Uq = np.linalg.qr(np.array([[1, 2j], [.3, 1 - 1j]]))[0]
c = [five(ks, *neutral(Uq @ R0 @ np.diag([1, 1j]), M), 8)[0], five(ks, *neutral(Uq @ R0, M), 8)[0],
     five(ks, *neutral(R0 @ np.diag([1, np.exp(.7j)]), np.array([1.1, 1.1])), 8)[0]]
check("C1 control: Y = V R d and equal heavy masses give zero", max(map(abs, c)) < 1e-9*scale,
      ", ".join(f"{abs(q)/scale:.0e}" for q in c))

print(f"\n{sum(ok)}/{len(ok)} checks pass")
raise SystemExit(0 if all(ok) else 1)
