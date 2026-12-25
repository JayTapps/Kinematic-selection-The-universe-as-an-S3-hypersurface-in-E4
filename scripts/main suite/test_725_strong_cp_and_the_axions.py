#!/usr/bin/env python3
"""test_725 -- filed from P4's p4_checks, whose result numbers it uses.

Checks for P4 that no numbered test makes. (Draft bundle, 24 December 2026.)

P1  (2.1): with CS(A) = (1/8 pi^2) int Tr(A dA + (2/3) A^3), whose differential is Tr F^2/8 pi^2, the identity map S^3 -> SU(2) has
    CS = -+1. The first draft's formula, -(1/24 pi^2) int Tr(A^3 + (3/2) A dA), gives half of that (control C1).
P2  Theorem 1: for overlap quarks at finite cutoff, with any gauge field and any complex mass matrix M, the determinant is a positive
    number times exp(i arg det M (n_+ - n_-)), n_+- the zero modes of each chirality. The overlap needs only a unitary V with
    g5 V g5 = V^+, so random matrices of every index test it: 200 cases, two flavours, index -2 to 2.
P3  Theorem 1: with the weak sector quiet the weight depends on M_u, M_d only through their singular values and arg det(M_u M_d);
    a mixing matrix V of unit determinant, CKM phase included, drops out.
P4  Section 4: with one Higgs doublet det of the 6x6 up-and-down mass matrix is |phi|^6 det Y_u det Y_d (up to a fixed sign) for every
    constant value of the doublet, so no constant Higgs value adds a phase.
P5  Theorem 3: an elementary scalar a with the coupling i g a q. The joint weight of (a, gauge field) has a phase; after a is
    integrated out it is exp(-(g^2/2) q G q), positive.
P7  Theorem 1 on the Hurwitz lattice itself (the 24-unit operator of test 700, M0 = 0.45 and 0.58, inside the reflection-positive range):
    U(1) backgrounds of winding q1 q2 = 1, -1 and 0 on a torus of side 4 (512 sites), smooth and with random links on top, have
    n_- - n_+ = q1 q2; the weight is positive at a real mass and turns by exp(i phi (n_+ - n_-)) at mass phase phi.
P8  Theorem 1(b): with any real Higgs profile 0 < y h(x) < 2 M0 the weight stays positive (20 random profiles, rough links).
P6  Numbers: |theta-bar| < 1.2e-10 from |d_n| < 1.8e-26 e cm and d_n = -1.48e-16 theta-bar e cm; theta-bar = 1e-16 gives 1.5e-32;
    the action of one instanton at the wall, 8 pi^2 x 4.344 = 343; the floor 2.48 to 3.54 cutoff lengths.
C1  Control for P1, above.
C2  Control for P4: with two doublets of different phase (DFSZ), or a singlet giving mass to a heavy quark (KSVZ), a constant
    scalar value does add a phase.
C3  Control for P8: the neutral pseudoscalar of a second doublet, coupled to up and down with opposite signs: a constant value adds no
    phase, a varying one does (equal masses: none, since the two determinants are conjugate).
C4  Control for P7: at side 3 the same winding is too rough for M0 = 0.45, and the lattice counts no zero mode.

First run of P7 (24 December): the hopping term was entered at half its size (1/12 for 1/6), and every index came out 0 with a gap of
1.7; corrected before the count was used. First run of C3: the phase was asked to exceed 1e-3; on 32 sites it is 1e-6 to 2e-4 (six rough
fields, two amplitudes) against 1e-15 for the two controls. It is now asked to exceed 1e-6 and a million times the controls.
"""
from itertools import product
import numpy as np, sympy as sp
from math import pi
ok = []
def check(n, c, s=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)

# P1, C1
x, th, ph = sp.symbols('chi theta phi', real=True); I = sp.I; s = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
n = (sp.cos(th), sp.sin(th)*sp.cos(ph), sp.sin(th)*sp.sin(ph)); U = sp.cos(x)*sp.eye(2) + I*sp.sin(x)*sum((n[i]*s[i] for i in range(3)), sp.zeros(2)); X = (x, th, ph)
A = [sp.simplify(U.H*U.diff(v)) for v in X]
eps = [(sp.LeviCivita(i, j, k), i, j, k) for i in range(3) for j in range(3) for k in range(3) if sp.LeviCivita(i, j, k) != 0]
A3 = sp.simplify(sum(e*(A[i]*A[j]*A[k]).trace() for e, i, j, k in eps)); AdA = sp.simplify(sum(e*(A[i]*A[k].diff(X[j])).trace() for e, i, j, k in eps))
integ = lambda f: sp.integrate(sp.integrate(sp.integrate(sp.simplify(f), (ph, 0, 2*sp.pi)), (th, 0, sp.pi)), (x, 0, sp.pi))
good, old = sp.simplify(integ(AdA + sp.Rational(2, 3)*A3)/(8*sp.pi**2)), sp.simplify(-integ(A3 + sp.Rational(3, 2)*AdA)/(24*sp.pi**2))
check("P1 CS of the identity map is one unit", abs(good) == 1, f"CS = {good}")
check("C1 the first draft's formula gives half a unit", abs(old) == sp.Rational(1, 2), f"{old}")

# P2, P3
rng = np.random.default_rng(4)
def overlap(N, index, M0=.45):
    """Random V = g5 sgn(H), H hermitian, with n_- - n_+ fixed by the signature of H."""
    g5 = np.diag([1.]*N + [-1.]*N); Z = rng.normal(size=(2*N, 2*N)) + 1j*rng.normal(size=(2*N, 2*N)); Q, _ = np.linalg.qr(Z)
    sg = Q @ np.diag([1.]*(N + index) + [-1.]*(N - index)) @ Q.conj().T; return g5, M0*(np.eye(2*N) + g5 @ sg), M0
def weight(g5, D, M0, M):
    """det of the overlap with mass term psibar (P+ hatP+ M + P- hatP- M^+) psi."""
    n = len(g5); h5 = g5 @ (np.eye(n) - D/M0); Pp, Pm = (np.eye(n) + g5)/2, (np.eye(n) - g5)/2; Hp, Hm = (np.eye(n) + h5)/2, (np.eye(n) - h5)/2
    return np.linalg.slogdet(np.kron(D, np.eye(len(M))) + np.kron(Pp @ Hp, M) + np.kron(Pm @ Hm, M.conj().T))
worst = 0; seen = set()
for _ in range(200):
    ind = int(rng.integers(-2, 3)); g5, D, M0 = overlap(5, ind); w, v = np.linalg.eig(D); zero = [v[:, i] for i in range(10) if abs(w[i]) < 1e-7]
    nu = round(float(sum((z.conj() @ g5 @ z).real for z in np.linalg.qr(np.array(zero).T)[0].T))) if zero else 0
    M = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); sign, _ = weight(g5, D, M0, M)
    worst = max(worst, abs(sign - np.exp(1j*np.angle(np.linalg.det(M))*nu))); seen.add(nu)
check("P2 weight = positive x exp(i arg det M x index), at finite cutoff", worst < 1e-9 and seen == {-2, -1, 0, 1, 2}, f"200 cases, indices {sorted(seen)}, largest error {worst:.0e}")
def unitary(n, det1=False):
    q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))); q = q @ np.diag(np.diag(r)/abs(np.diag(r))); return q/np.linalg.det(q)**(1/n) if det1 else q
err = 0
for _ in range(50):
    g5, D, M0 = overlap(4, int(rng.integers(-2, 3))); Mu, Md = [rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)) for _ in range(2)]; V = unitary(3, True)
    W = lambda m: weight(g5, D, M0, m); a, b, c = W(Mu), W(Md), W(V @ Md @ unitary(3, True)); err = max(err, abs(b[0] - c[0]), abs(b[1] - c[1]))
check("P3 with the weak sector quiet a mixing matrix drops out of the weight", err < 1e-9, f"largest change {err:.0e}")

# P4, C2
def six(pu, pd, Yu, Yd): til = np.array([np.conj(pu[1]), -np.conj(pu[0])]); return np.hstack([np.kron(til[:, None], Yu), np.kron(pd[:, None], Yd)])
r4 = r5 = 0; two = []
for _ in range(200):
    p, p2 = [rng.normal(size=2) + 1j*rng.normal(size=2) for _ in range(2)]; Yu, Yd = [rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)) for _ in range(2)]
    base = np.linalg.det(Yu)*np.linalg.det(Yd); q = np.linalg.det(six(p, p, Yu, Yd))/(base*np.vdot(p, p).real**3); r4 = max(r4, abs(abs(q) - 1), abs(q.imag)); r5 = q.real
    al = rng.uniform(.3, 1); two.append(np.angle(np.linalg.det(six(p, np.exp(1j*al)*p, Yu, Yd))/(base*r5)) - np.angle(np.exp(3j*al)))
check("P4 one doublet: every constant Higgs value leaves the phase of det(M_u M_d) alone", r4 < 1e-9, f"ratio {r5:+.0f}, error {r4:.0e}")
check("C2 two doublets: a relative phase alpha adds 3 alpha; a singlet's phase alpha adds alpha", max(abs((t + pi) % (2*pi) - pi) for t in two) < 1e-9
      and abs(np.angle(weight(*overlap(4, 1), np.array([[np.exp(.7j)]]))[0])) - .7 < 1e-9)

# P5
N = 6; B = rng.normal(size=(N, N)); K = B @ B.T + np.eye(N); q = rng.normal(size=N); a0 = rng.normal(size=N); g = .8
joint = np.exp(-a0 @ K @ a0/2 + 1j*g*a0 @ q); marg = np.exp(-g*g/2*q @ np.linalg.solve(K, q))
L = np.linalg.cholesky(np.linalg.inv(K)); mc = np.exp(1j*g*(rng.normal(size=(400000, N)) @ L.T) @ q).mean()
check("P5 an elementary scalar: joint weight complex, gauge weight positive once it is integrated out", abs(joint.imag) > 1e-6*abs(joint) and marg > 0 and abs(mc - marg) < 5e-3, f"exact {marg:.4f}, sampled {mc.real:.4f}{mc.imag:+.4f}i")

# P7, P8, C3, C4: the 24-unit overlap of test 700 in position space
s_ = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]; z2, i2 = np.zeros((2, 2)), np.eye(2)
G = [np.block([[z2, -1j*t], [1j*t, z2]]) for t in s_] + [np.block([[z2, i2], [i2, z2]])]; g5 = G[0] @ G[1] @ G[2] @ G[3]
units = [tuple(2*e if k == i else 0 for k in range(4)) for i in range(4) for e in (-1, 1)] + list(product((-1, 1), repeat=4))      # in halves
def lattice(L, q1, q2, rough, seed):
    """gamma_5 D_W at M0 = 0: links exp(i A.u) of a constant field of winding q1 q2, times random phases of width `rough`."""
    st = [v for v in product(range(2*L), repeat=4) if len({c % 2 for c in v}) == 1]; ix = {v: i for i, v in enumerate(st)}; n = len(st)
    r = np.random.default_rng(seed); f1, f2 = 2*pi*q1/L**2, 2*pi*q2/L**2; D = np.kron(np.eye(n), 4*np.eye(4)).astype(complex); link = {}
    for i, v in enumerate(st):
        for u in units:
            y = tuple(v[k] + u[k] for k in range(4)); j = ix[tuple(c % (2*L) for c in y)]
            a = f1*(v[0] + u[0]/2)*u[1]/4 + f2*(v[2] + u[2]/2)*u[3]/4 - f1*L*(y[0]//(2*L))*y[1]/2 - f2*L*(y[2]//(2*L))*y[3]/2
            key = (i, u); rev = (j, tuple(-c for c in u)); e = -link[rev] if rev in link else link.setdefault(key, rough*r.normal())
            D[4*i:4*i+4, 4*j:4*j+4] += np.exp(1j*(a + e))/6*(-np.eye(4) + sum(u[k]/2*G[k] for k in range(4)))
    return np.kron(np.eye(n), g5) @ D, np.kron(np.eye(n), g5), n
def dirac(H0, G5, M0):
    ev, v = np.linalg.eigh(H0 - M0*G5); S = (v*np.sign(ev)) @ v.conj().T; return M0*(np.eye(len(S)) + G5 @ S), round(-.5*np.sign(ev).sum()), S
def phase(D, S, G5, M0, m):
    """phase of det(D + P+ m hatP+ + P- m* hatP-), m a number or one value per site; hat gamma_5 = -S."""
    n = len(S); m = np.repeat(np.broadcast_to(m, n//4), 4)
    Pp, Pm = (np.eye(n) + G5)/2, (np.eye(n) - G5)/2; return np.linalg.slogdet(D + (Pp*m) @ (np.eye(n) - S)/2 + (Pm*m.conj()) @ (np.eye(n) + S)/2)[0]
good, rows = True, []
for q, rough, M0 in (((1, 1), 0, .45), ((1, -1), 0, .58), ((1, 0), 0, .45), ((1, 1), .15, .58)):
    H0, G5, n = lattice(4, *q, rough, 1); herm = abs(H0 - H0.conj().T).max(); D, ind, S = dirac(H0, G5, M0)
    a, b = phase(D, S, G5, M0, .1), phase(D, S, G5, M0, .1*np.exp(.9j)); rows.append(f"{q[0]*q[1]:+d}:{-ind:+d}")
    good &= herm < 1e-12 and -ind == q[0]*q[1] and abs(a - 1) < 1e-8 and abs(b - np.exp(.9j*ind)) < 1e-8
check("P7 Hurwitz lattice: winding counted by the quarks' zero modes, weight positive at a real mass", good, "winding:count " + ", ".join(rows))
check("C4 side 3 is too coarse for the same winding at M0 = 0.45", dirac(*lattice(3, 1, 1, 0, 1)[:2], .45)[1] == 0)
H0, G5, n = lattice(2, 0, 0, 1.0, 3); M0 = .5; D, ind, S = dirac(H0, G5, M0)
w8 = max(abs(phase(D, S, G5, M0, rng.uniform(.02, .98, n)) - 1) for _ in range(20)); check("P8 any real Higgs profile: positive", w8 < 1e-9, f"largest error {w8:.0e}")
a = rng.uniform(-2.5, 2.5, n); pair = lambda mu, md, a: np.angle(phase(D, S, G5, M0, mu*np.exp(1j*a))*phase(D, S, G5, M0, md*np.exp(-1j*a)))
v, c1, c2 = abs(pair(.8, .1, a)), abs(pair(.8, .1, .6)), abs(pair(.4, .4, a))
check("C3 a second doublet's pseudoscalar: phase from a varying value, none from a constant one or at equal masses",
      v > 1e-6 and v > 1e6*max(c1, c2, 1e-16), f"phase {v:.1e}, controls {c1:.0e} and {c2:.0e}")

# P6
check("P6 numbers", abs(1.8e-26/1.48e-16 - 1.2e-10) < 3e-12 and abs(8*pi**2*4.344 - 343) < .1 and abs((12*pi)**.25 - 2.478) < 1e-3 and abs(2*pi**.5 - 3.545) < 1e-3,
      f"theta-bar < {1.8e-26/1.48e-16:.2e}; 1e-16 gives {1.48e-32:.1e} e cm; action {8*pi**2*4.344:.0f}; floor {(12*pi)**.25:.2f} to {2*pi**.5:.2f}")
print(f"\np4_checks: {sum(ok)}/{len(ok)} pass"); raise SystemExit(0 if all(ok) else 1)
