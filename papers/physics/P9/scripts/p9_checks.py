#!/usr/bin/env python3
"""
p9_checks -- the checks written for P9: CPT and spin-statistics from the turns of one square in a plane of the advance.

Setting. The leaf's normal is axis 4 (the advance), theta reflects it. r is the quarter turn in the plane (1, 4). A field
multiplet carries lifts of theta (Theta: antilinear, reverses products, squares to 1) and of r. <.> is the measure's
expectation, positive on <Theta(F) F> for F built at x_4 > 0.
  Theorem 1: if the measure is invariant under a half turn rho that reverses the advance, K = Theta rho is antiunitary
             on the reconstructed space, commutes with the step along the advance, keeps momentum, reverses charge.
  Theorem 2: if it is invariant under r, a multiplet with r^4 = (-1)^(2s) has exchange sign eps = (-1)^(2s).

  A1 [exact]   r = exp(pi/4 g1 g4): r g_mu r^-1 turns the advance into the leaf; r^2 = g1 g4; r^4 = -1;
               r^2 times the leaf's half turn is g5, which lifts -I4.
  A2 [exact]   Theta psi = -psibar M: M = g4 and M = g4 g5 give Theta r Theta = r^-1; M = 1 and M = g5 do not (they
               commute with r). In every admissible case Theta r^2 Theta = r^-2 = -r^2.
  A3 [exact]   the symmetry group of the 24 Hurwitz units has 1152 elements; it contains -I4 and the quarter turn from
               the advance into each of the leaf's three axes; the leaf-frame wall |k| <= Lambda keeps -I4 and no
               quarter turn of the advance.
  B1 [numeric] an interacting Grassmann measure on two layers (Dirac field, 16 generators, about 5000 random complex
               2-, 4- and 6-field couplings, invariant and reflection positive): the 256 x 256 reflected form is
               positive, and (KF, KG) = (G, F) for all F, G, to 1e-12, for rho = the half turn in (1, 4) and rho = -I4;
               K^2 = 1 for the first and (-1)^F for the second.
  B2 [control] the same couplings without the half turn: still reflection positive, and (KF, KG) = (G, F) fails.
  C1 [numeric] a Z_N clock model with C, P, T and CP all broken and the half turn kept, transfer matrix diagonalised in
               every sector of charge and momentum: spectrum(Q, p) = spectrum(-Q, p) to 1e-12, spectrum(Q, p) differs from
               spectrum(Q, -p) and from spectrum(-Q, -p).
  C2 [control] a term odd under the half turn (the lattice form of a background vector) splits Q from -Q.
  D1 [numeric] the overlap Dirac fermion on the Hurwitz lattice, advance along a unit, M0 = 0.45, m = 0.2, free, twenty
               leaf momenta: with eps = -1 the reflected forms of particle and antiparticle are both positive; with
               eps = +1 one is positive and the other negative; the half turn exchanges them.
  D2 [exact]   integer spins the other way: the scalar and the massive vector are positive with eps = +1.
  D3 [control] half turns alone do not decide: a four-component field with S = 1 G(x) and eps = +1 is reflection positive
               and invariant under a half turn that squares to -1; it has no quarter turn that Theta reverses.
  E1 [numeric] gauge fields on the Hurwitz torus (random SU(3); U(1) with constant flux and noise, index -1 and +1 at M0 = 1.6):
               g5 D_U(-x, -y) g5 = D_U'(x, y) with U' the half-turned links, for the 24-unit Wilson operator and for the
               overlap; the determinants and the topological index agree, and the reflection theta reverses the index.
  E2 [numeric] a light fermion bound to a static source, averaged over {U, U'} with complex weights that depend on the
               index: the correlators of the state and of its antiparticle agree at every separation, for the overlap
               and for the 24-unit Wilson action (which is not reflection positive); on one configuration alone they
               differ.
  F1 [exact]   on the round S^4 of the closed leaf the half turn about a point of the leaf is diag(+1,-1,-1,-1,-1) in
               SO(5); it reverses the advance; -I4 about the centre of the concentric leaves does not: it is the leaf's
               antipodal map.
  F2 [numeric] the massive Euclidean function on S^4 (M^2 l^2 = 0.7, 2, 6): reflected form positive on random points of the
               outer hemisphere, and (KF, KG) = (G, F).
  F3 [exact]   the lattice of P2 on a closed leaf (the surface of a subdivided four-cube, vertices and cube centres) is carried to
               itself by the reversal of the three leaf directions about the centre of each of the eight cubical faces.
  F4 [exact]   the closed-leaf lattice stacked along the advance (vertices on integer layers, cube centres on half-integer
               ones; edges, incidence and the steps along the advance): diag(+1,-1,-1,-1) with the advance reflected in a
               layer carries every site and bond to a site and bond; at the fixed face centre it is -1 on all four
               directions of the history (a half turn, Proposition 1's rotation); the cube map alone keeps the advance.
  H1 [control] Corollary 2 without the lift (Hexagon's example): Wilson's free fermion, r = 1, at zero leaf momentum, open
               ends in the advance: P+ psi has correlator (1 + m)^(-t-1) for t >= 0 and exactly 0 for t < 0, so the same
               component taken both ways round disagrees.
  H2 [exact]   with the lift: S(-x) = g5 S(x) g5, so P+ running forward equals P- running backward at every separation,
               (4a) with S = g5; with the hops reweighted equally both ways (-I4 kept) it still holds, and with unequal
               forward and backward weights (-I4 broken) it fails. E2 covers an action that is not reflection positive.
  G1 [exact]   the number of invariant tensors of odd rank is zero (ranks 1 to 9); the invariant polynomials of W(F4)
               first go beyond powers of k^2 at degree 6.
  G2 [numeric] (E/Lambda)^4 at 10^20 eV, Lambda = 5.30e19 GeV.

First runs. C1 first used one set of couplings for both models; the mod 5 transfer matrix then had negative eigenvalues, so its
couplings were changed to make it positive (Q against -Q agreed in both cases). E1 first drew random SU(3) links only, which gave
index 0 every time, so it did not test the index; two U(1) fields with constant flux were added.
F4, H1 and H2 were added on 30 December after Hexagon's notes on Corollary 2 and on the closed leaf's half turn.

Runs under python3 -I with numpy, scipy, sympy and mpmath, in about two minutes.
"""
import sys, itertools
from functools import reduce
import numpy as np, sympy as sp
import mpmath
from scipy.special import gamma as Gam
R = []
def check(tag, ok, msg):
    R.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {msg}", flush=True)

# ------------------------------------------------------------------ A: the turns
sg = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
z2, e2 = sp.zeros(2), sp.eye(2)
gs = [sp.Matrix(sp.BlockMatrix([[z2, -sp.I*q], [sp.I*q, z2]])) for q in sg] + [sp.Matrix(sp.BlockMatrix([[z2, e2], [e2, z2]]))]
g5s = gs[0]*gs[1]*gs[2]*gs[3]; one = sp.eye(4)
r = (one + gs[0]*gs[3])/sp.sqrt(2); ri = (one - gs[0]*gs[3])/sp.sqrt(2)
turn = [sp.simplify(r*g*ri) for g in gs]
R23 = gs[1]*gs[2]
check("A1", sp.simplify(r*ri) == one and turn[3] == gs[0] and turn[0] == -gs[3] and turn[1] == gs[1] and turn[2] == gs[2]
      and sp.simplify(r**2) == gs[0]*gs[3] and sp.simplify(r**4) == -one and sp.simplify(r**2*R23) == g5s
      and all(sp.simplify(g5s*g*g5s + g) == sp.zeros(4) for g in gs),
      "r turns the advance into the leaf; r^2 = g1 g4; r^4 = -1; r^2 with the leaf's half turn is g5, the lift of -I4")
# Theta psi = -psibar M (column form: Theta psi_a = -M_ba psibar_b, coefficients conjugated), r psi = r psi, r psibar = psibar r^-1.
# Theta r Theta acts on psi as (M r M^-1)^dagger-inverse...: worked out as matrices on psi:
def conj_by_theta(M, U):
    # psi -> Theta -> r -> Theta: psi_a -> -M_ba psibar_b -> -M_ba psibar_c (U^-1)_cb -> with Theta psibar = -M^-1 psi (Theta^2 = 1)
    # and antilinear coefficients: result psi_a -> conj(...) = [M^dag U^-dag M^-dag ... ] ; do it on components
    Mi = M.inv(); Ui = U.inv()
    A = (Ui*M).applyfunc(sp.conjugate)            # coefficients of psibar_c in (Theta then r)(psi_a), conjugated by Theta
    # Theta psibar_c = -(M^-1)*_... chosen so that Theta^2 = 1: psibar_c -> -(N psi)_c with N fixed by conj(M)^T N = 1
    N = (M.applyfunc(sp.conjugate).T).inv()
    return sp.simplify(A.T*N)                     # acts on psi from the left
Ms = {"g4": gs[3], "g4g5": gs[3]*g5s, "1": one, "g5": g5s}
res = {k: conj_by_theta(M, r) for k, M in Ms.items()}; res2 = {k: conj_by_theta(M, r*r) for k, M in Ms.items()}
good = all(sp.simplify(res[k] - ri) == sp.zeros(4) and sp.simplify(res2[k] + r**2) == sp.zeros(4) for k in ("g4", "g4g5"))
bad = all(sp.simplify(res[k] - r) == sp.zeros(4) and sp.simplify(res[k] - ri) != sp.zeros(4) and sp.simplify(res[k] + ri) != sp.zeros(4) for k in ("1", "g5"))
check("A2", good and bad, "Theta r Theta = r^-1 and Theta r^2 Theta = -r^2 for M = g4, g4g5; M = 1, g5 leave r unturned, so they are not lifts of theta")

U24 = [tuple(2*s if k == i else 0 for k in range(4)) for i in range(4) for s in (-1, 1)] + list(itertools.product((-1, 1), repeat=4))
S24 = set(U24); arr = np.array(U24)                      # doubled coordinates
dots = arr @ arr.T
grp = []
for a in range(24):
    for b in np.nonzero(dots[a] == 0)[0]:
        for c in np.nonzero((dots[a] == 0) & (dots[b] == 0))[0]:
            for d in np.nonzero((dots[a] == 0) & (dots[b] == 0) & (dots[c] == 0))[0]:
                M = arr[[a, b, c, d]].T                  # 2 x (matrix taking e_i to units)
                im = arr @ M.T                           # 4 x image
                if (im % 2 == 0).all() and set(map(tuple, (im//2))) == S24: grp.append(M)
grp = np.array(grp)/2
keys = set(tuple((2*g).astype(int).ravel()) for g in grp)
def quarter(j):
    Q = np.eye(4); Q[:, 3] = 0; Q[:, j] = 0; Q[j, 3] = 1; Q[3, j] = -1; return Q
has = [tuple((2*quarter(j)).astype(int).ravel()) in keys for j in range(3)]
hasm = tuple((-2*np.eye(4)).astype(int).ravel()) in keys
rg = np.random.default_rng(9); k = rg.normal(size=(20000, 4)); k *= 1.3
wall = lambda q: (np.linalg.norm(q[:, :3], axis=1) <= 1)
check("A3", len(grp) == 1152 and all(has) and hasm and (wall(k) == wall(-k)).all() and (wall(k) != wall(k @ quarter(0).T)).mean() > 0.1,
      f"{len(grp)} symmetries; -I4 in: {hasm}; quarter turns of the advance into the leaf in: {has}; the leaf-frame wall keeps -I4, "
      f"and a quarter turn moves {100*(wall(k) != wall(k @ quarter(0).T)).mean():.0f}% of sampled momenta across it")

# ------------------------------------------------------------------ B: an interacting Grassmann measure
s = [np.array(q.tolist(), complex) for q in sg]; g = [np.array(q.tolist(), complex) for q in gs]; g5 = np.array(g5s.tolist(), complex)
N = 16; D = 1 << N; idx = np.arange(D); ix = lambda kk, l, a: l*8 + kk*4 + a   # kk: 0 psi, 1 psibar; layer l: 0 below, 1 above
pop = np.array([bin(i).count('1') for i in range(D)])
def msign(A, B):
    A = np.asarray(A); B = np.asarray(B); c = np.zeros(np.broadcast(A, B).shape, int); t = A >> 1
    while np.any(t): c += pop[t & B]; t = t >> 1
    return 1 - 2*(c & 1)
def mul(X, W):
    out = np.zeros(D, complex)
    for m, c in X.items(): sel = idx[(idx & m) == 0]; out[sel | m] += c*msign(np.full(len(sel), m), sel)*W[sel]
    return out
def smul(X, Y):
    o = {}
    for a, c in X.items():
        for b, d in Y.items():
            if a & b == 0: o[a | b] = o.get(a | b, 0) + c*d*int(msign(a, b))
    return {kk: v for kk, v in o.items() if abs(v) > 1e-15}
add = lambda *Xs: {kk: sum(X.get(kk, 0) for X in Xs) for kk in set().union(*Xs)}
clean = lambda X: {kk: v for kk, v in X.items() if abs(v) > 1e-14}
bits = lambda m: [i for i in range(N) if m >> i & 1]
def Tg(i):
    l, kk, a = i//8, (i//4) % 2, i % 4
    return {1 << ix(1 - kk, 1 - l, b): (-g[3][b, a] if kk == 0 else -g[3][a, b]) for b in range(4) if abs(g[3][a, b]) > 0}
def Rgn(i, U):
    l, kk, a = i//8, (i//4) % 2, i % 4; V = U if kk == 0 else np.linalg.inv(U).T
    return {1 << ix(kk, 1 - l, b): V[a, b] for b in range(4) if abs(V[a, b]) > 1e-12}
def mono(m, f, rev):
    b = bits(m); b = b[::-1] if rev else b; return reduce(smul, [f(i) for i in b], {0: 1.0 + 0j})
Th = lambda X: add({0: 0}, *[{kk: np.conj(c)*v for kk, v in mono(m, Tg, True).items()} for m, c in X.items()])
Rh = lambda X, U: add({0: 0}, *[{kk: c*v for kk, v in mono(m, lambda i: Rgn(i, U), False).items()} for m, c in X.items()])
up = [1 << i for i in range(8, 16)]; ev = lambda q: [sum(c) for c in itertools.combinations(up, q)]
def run(U, keep, seed):
    rr = np.random.default_rng(seed); rnd = lambda ms: {m: rr.normal() + 1j*rr.normal() for m in ms}
    K = lambda X: clean(Th(Rh(X, U)))
    B = {q: .25*v for q, v in rnd(ev(2) + ev(4)).items()}
    if keep: B = add(B, K(B))
    S = add(B, Th(B))
    for q in range(6):
        C = rnd(up + ev(3)) if q < 4 else rnd(ev(2)); C = {m: .35*v for m, v in C.items()}
        for c in ((C, K(C)) if keep else (C,)): S = add(S, smul(Th(c), c))
    S = clean(S); W = np.zeros(D, complex); W[0] = 1; T = W.copy()
    for n in range(1, 9): T = mul(S, T)/n; W += T
    F = [m << 8 for m in range(256)]; ThF = [Th({m: 1. + 0j}) for m in F]; KF = [K({m: 1. + 0j}) for m in F]; full = D - 1
    def ip(tA, b):
        t = 0
        for a, c in tA.items(): m = a | b; t += c*msign(a, b)*msign(m, full ^ m)*W[full ^ m]
        return t
    G = np.array([[ip(ThF[i], F[j]) for j in range(256)] for i in range(256)]); G /= G[0, 0]
    Km = np.zeros((256, 256), complex)
    for i in range(256):
        for m, c in KF[i].items(): Km[m >> 8, i] = c
    e = np.linalg.eigvalsh((G + G.conj().T)/2)
    return len(S), abs(G - G.conj().T).max(), e[0], abs(Km.conj().T @ G @ Km - G.T).max(), Km @ Km.conj()
fer = np.diag([(-1.0)**pop[m] for m in range(256)])
a = run(g[0] @ g[3], True, 1); b = run(g5, True, 2)
check("B1", all(q[1] < 1e-12 and q[2] > -1e-12 and q[3] < 1e-12 for q in (a, b)) and abs(a[4] - np.eye(256)).max() < 1e-12 and abs(b[4] - fer).max() < 1e-12,
      f"{a[0]} and {b[0]} couplings; smallest eigenvalue {a[2]:.1e}, {b[2]:.1e}; |(KF,KG) - (G,F)| <= {a[3]:.0e}, {b[3]:.0e}; K^2 = 1 and (-1)^F")
c = run(g5, False, 3)
check("B2", c[2] > -1e-12 and c[3] > 1e-2, f"without the half turn: smallest eigenvalue {c[2]:.1e}, |(KF,KG) - (G,F)| up to {c[3]:.2f}")

# ------------------------------------------------------------------ C: C, P, T, CP broken, half turn kept
def clock(NN, L, beta, kd, eta, lam, brk):
    th = 2*np.pi/NN; S = np.array(list(itertools.product(range(NN), repeat=L)))
    aa = (np.roll(S, -1, 1) - S)*th; bb = (S - np.roll(S, 1, 1))*th
    V = (0.6*np.cos(aa) + lam*(np.sin(2*aa - bb) + np.sin(aa - 2*bb)) + brk*np.sin(aa)).sum(1); lt = np.zeros((len(S),)*2, complex)
    for x in range(L):
        f = lambda y, h: np.cos(h*th*(S[:, None, y] - S[None, :, x]))
        lt += beta*f(x, 1) + kd*(f((x + 1) % L, 1) + 1j*eta*f((x + 1) % L, 2)) + kd*(f((x - 1) % L, 1) - 1j*eta*f((x - 1) % L, 2))
    T = np.exp(V/2)[:, None]*np.exp(lt)*np.exp(V/2)[None, :]; return S, T/abs(T).max()
def sectors(S, T, NN, L):
    w = NN**np.arange(L)[::-1]; GG = [(q, j) for q in range(NN) for j in range(L)]
    im = np.array([((np.roll(S, j, 1) + q) % NN) @ w for q, j in GG]); reps = np.unique(im.min(0)); out = {}
    for Q in range(NN):
        for p in range(L):
            ph = np.array([np.exp(-2j*np.pi*(Q*q/NN + p*j/L)) for q, j in GG]); B = np.zeros((len(S), len(reps)), complex)
            for cc, rp in enumerate(reps): np.add.at(B[:, cc], im[:, rp], ph)
            n = np.sqrt((abs(B)**2).sum(0)); B = B[:, n > 1e-9]/n[n > 1e-9]; H = B.conj().T @ T @ B
            out[Q, p] = np.sort(np.linalg.eigvalsh((H + H.conj().T)/2))[::-1]
    return out
msg, msg2 = [], []; ok1 = ok2 = True
for NN, L, par in ((3, 6, (1.1, .22, .7, .45)), (5, 4, (2.2, .12, .5, .45))):
    for brk in (0.0, 0.3):
        S, T = clock(NN, L, *par, brk); herm = abs(T - T.conj().T).max(); E = sectors(S, T, NN, L)
        low = min(v[-1] for v in E.values())/max(v[0] for v in E.values())
        d = lambda f: max(abs(E[Q, p] - E[f(Q, p)]).max()/E[Q, p][0] for Q in range(1, NN) for p in range(L))
        cpt, P, CP = d(lambda Q, p: ((-Q) % NN, p)), d(lambda Q, p: (Q, (-p) % L)), d(lambda Q, p: ((-Q) % NN, (-p) % L))
        mm = lambda Q, p: -np.log(E[Q % NN, p % L][0]/E[0, 0][0])
        if brk == 0:
            ok1 &= herm < 1e-14 and low > 0 and cpt < 1e-12 and P > .05 and CP > .05
            msg.append(f"Z_{NN}, {L} sites: smallest/largest eigenvalue {low:.0e}, Q against -Q {cpt:.0e}, p against -p {P:.2f}, CP {CP:.2f}; "
                       f"energies at p = 1: Q = 1 {mm(1,1):.10f}, Q = -1 {mm(-1,1):.10f}, at p = -1: {mm(1,-1):.10f}")
        else: ok2 &= herm < 1e-14 and cpt > 1e-3; msg2.append(f"Z_{NN}: energies at p = 1 split, {mm(1,1):.6f} against {mm(-1,1):.6f}")
check("C1", ok1, "; ".join(msg)); check("C2", ok2, "; ".join(msg2))

# ------------------------------------------------------------------ D: spin and statistics on the Hurwitz lattice
UN = arr/2.0; M0, m = 0.45, 0.2; nq = 2048; ks = (np.arange(nq) + .5)*4*np.pi/nq
def Gp(p, ts):
    kk = np.concatenate([np.broadcast_to(p, (nq, 3)), ks[:, None]], 1); d = kk @ UN.T
    W = -M0 + (1/6)*np.sum(1 - np.cos(d), 1); sv = (np.sin(d) @ UN)/6; rho = np.sqrt(W**2 + (sv**2).sum(1)); cc = M0 - m/2
    aa = cc*(1 + W/rho) + m; bb = cc*sv/rho[:, None]; den = aa**2 + (bb**2).sum(1)
    Dinv = (aa[:, None, None]*np.eye(4) - 1j*np.einsum('nm,mab->nab', bb, np.array(g)))/den[:, None, None]
    return {t: np.einsum('n,nab->ab', np.exp(1j*ks*t), Dinv)/nq for t in ts}
ts = [.5*i for i in range(1, 7)]; allt = sorted(set([x + y for x in ts for y in ts] + [-x - y for x in ts for y in ts]))
wP = wA = 1; wAb = -1; ex = 0
for _ in range(20):
    p = rg.uniform(-np.pi, np.pi, 3); A = Gp(p, allt); B = Gp(-p, allt)
    HP = np.block([[A[x + y] @ g[3] for y in ts] for x in ts]); HA = np.block([[-g[3] @ A[-x - y] for y in ts] for x in ts])
    eP, eA = np.linalg.eigvalsh((HP + HP.conj().T)/2), np.linalg.eigvalsh((HA + HA.conj().T)/2)
    wP = min(wP, eP[0]/eP[-1]); wA = min(wA, eA[0]/eA[-1]); ex = max(ex, max(abs(A[-t] - g5 @ B[t] @ g5).max() for t in allt), abs(np.sort(eP) - np.sort(eA)).max())
check("D1", wP > -1e-12 and wA > -1e-12 and ex < 1e-12,
      f"eps = -1: smallest/largest eigenvalue {wP:.0e} (particle), {wA:.0e} (antiparticle), both positive; S(-x) = g5 S(x) g5 to {ex:.0e}; "
      "with eps = +1 one of the two forms changes sign, so no choice of Theta's phase makes both positive")
q1, q2, q3, mm_ = sp.symbols('p1 p2 p3 m', positive=True); om = sp.sqrt(q1**2 + q2**2 + q3**2 + mm_**2); P4 = sp.Matrix([q1, q2, q3, sp.I*om])
V = sp.diag(1, 1, 1, -1)*(sp.eye(4) + P4*P4.T/mm_**2); lam = sp.symbols('lam')
cp = sp.factor(sp.simplify(V.charpoly(lam).as_expr())); expct = lam*(lam - 1)**2*(lam - 1 - 2*(q1**2 + q2**2 + q3**2)/mm_**2)
check("D2", sp.simplify(V.H - V) == sp.zeros(4) and sp.simplify(sp.expand(cp - expct)) == 0,
      "massive vector on shell: eigenvalues 0, 1, 1, 1 + 2 p^2/m^2; scalar 1/2w: positive with eps = +1")
# spinor-labelled boson: S = 1 * G; rho = g1 g4 (squares to -1); Theta phi = phibar (M = 1), eps = +1
xs = rg.normal(size=(12, 4)); xs[:, 3] = abs(xs[:, 3]) + .3; th4 = np.array([1, 1, 1, -1.]); Gf = lambda x: 1/(np.sum(x**2, -1))
H = Gf((xs*th4)[:, None] - xs[None]); rho = g[0] @ g[3]
check("D3", np.linalg.eigvalsh(H)[0] > 0 and np.allclose(rho @ np.eye(4) @ np.linalg.inv(rho), np.eye(4)) and np.allclose(rho @ rho, -np.eye(4)) and bad,
      f"positive (smallest eigenvalue {np.linalg.eigvalsh(H)[0]:.1e}), half-turn invariant with the half turn squaring to -1, eps = +1; its Theta leaves the quarter turn unturned (A2)")

# ------------------------------------------------------------------ E: gauge fields on the Hurwitz torus
uid = {u: i for i, u in enumerate(U24)}; neg = [uid[tuple(-q for q in u)] for u in U24]; e4 = uid[(0, 0, 0, 2)]
class Torus:
    def __init__(self, L):
        self.L = np.array(L); self.s = [tuple(2*np.array(n) + h) for h in (0, 1) for n in itertools.product(*[range(q) for q in L])]
        self.id = {t: i for i, t in enumerate(self.s)}; self.V = len(self.s)
    def at(self, x): return self.id[tuple(int(q) for q in np.mod(x, 2*self.L))]
    def links(self, rr, size, nc, flux=(0, 0)):            # random links, on top of constant U(1) fluxes in the planes (1,2), (3,4)
        U = np.zeros((self.V, 24, nc, nc), complex); L = self.L; F1 = 2*np.pi*flux[0]/(L[0]*L[1]); F2 = 2*np.pi*flux[1]/(L[2]*L[3])
        for i, x in enumerate(self.s):
            for j, u in enumerate(U24):
                if j > neg[j]: continue
                A = rr.normal(size=(nc, nc)) + 1j*rr.normal(size=(nc, nc)); A = A + A.conj().T
                if nc > 1: A -= np.trace(A)/nc*np.eye(nc)
                w, v = np.linalg.eigh(size*A); q = (v*np.exp(1j*w)) @ v.conj().T
                X_, u_ = np.array(x)/2, np.array(u)/2; y = X_ + u_; kk = np.floor(y/L)
                ph = u_[1]*F1*(X_[0] + u_[0]/2) + u_[3]*F2*(X_[2] + u_[2]/2) + F1*L[0]*kk[0]*y[1] + F2*L[2]*kk[2]*y[3]
                q = q*np.exp(1j*ph); U[i, j] = q; U[self.at(np.add(x, u)), neg[j]] = q.conj().T
        return U
    def mapped(self, U, f):                                # U'_u(x) = U_{f u}(f x)
        fu = [uid[tuple(int(q) for q in f(np.array(u)))] for u in U24]
        return np.array([U[self.at(f(np.array(x)))][fu] for x in self.s])
    def wilson(self, U, mass):
        nc = U.shape[-1]; DD = np.zeros((self.V, 4, nc, self.V, 4, nc), complex)
        for i, x in enumerate(self.s):
            DD[i, :, :, i] += (mass + 4)*np.einsum('ab,cd->acbd', np.eye(4), np.eye(nc))
            for j, u in enumerate(U24):
                DD[i, :, :, self.at(np.add(x, u))] += np.einsum('ab,cd->acbd', (sum(u[q]/2*g[q] for q in range(4)) - np.eye(4))/6, U[i, j])
        return DD.reshape(self.V*4*nc, -1)
    def spin(self, A, nc): return np.kron(np.kron(np.eye(self.V), A), np.eye(nc))
    def perm(self, f, nc):
        q = np.zeros((self.V, self.V)); q[range(self.V), [self.at(f(np.array(x))) for x in self.s]] = 1; return np.kron(q, np.eye(4*nc))
    def over(self, U, M=1.6, mass=0.2):
        nc = U.shape[-1]; G5 = self.spin(g5, nc); HH = G5 @ self.wilson(U, -M); w, v = np.linalg.eigh((HH + HH.conj().T)/2)
        O = M*(np.eye(len(w)) + G5 @ (v*np.sign(w)) @ v.conj().T); return O*(1 - mass/2/M) + mass*np.eye(len(w)), int(round(-np.sum(np.sign(w))/2))
    def corr(self, U, inv):                                # static line from x to x + t along the advance, closed by the light propagator
        nc = U.shape[-1]; Sx = inv.reshape(self.V, 4, nc, self.V, 4, nc); Pp, Pm = (np.eye(4) + g[3])/2, (np.eye(4) - g[3])/2
        T = self.L[3]; Cp, Ca = np.zeros(T, complex), np.zeros(T, complex)
        for i, x in enumerate(self.s):
            line = np.eye(nc, dtype=complex); y = i
            for t in range(1, T):
                line = line @ U[y, e4]; y = self.at(np.add(self.s[y], (0, 0, 0, 2)))
                Cp[t] += np.einsum('ab,bcad,dc->', Pp, Sx[y, :, :, i], line)/self.V                # the light fermion runs forward
                Ca[t] += np.einsum('ab,bcad,dc->', Pm, Sx[i, :, :, y], line.conj().T)/self.V       # the light antifermion runs forward
        return Cp[1:], Ca[1:]
half = lambda x: -x; refl = lambda x: x*np.array([1, 1, 1, -1])
defW = defO = defdet = 0; idxs = []; keepU = None
for L, nc, flux, size, seed in (((2, 2, 2, 4), 3, (0, 0), .55, 100), ((3, 3, 3, 3), 1, (2, 2), .08, 101), ((3, 3, 3, 3), 1, (2, -2), .08, 102)):
    To = Torus(L); U = To.links(np.random.default_rng(seed), size, nc, flux); O, nu = To.over(U); G5, Ph = To.spin(g5, nc), To.perm(half, nc)
    Uh = To.mapped(U, half); Oh, nh = To.over(Uh); nr = To.over(To.mapped(U, refl))[1]
    defW = max(defW, abs(G5 @ Ph @ To.wilson(U, .2) @ Ph.T @ G5 - To.wilson(Uh, .2)).max()); defO = max(defO, abs(G5 @ Ph @ O @ Ph.T @ G5 - Oh).max())
    defdet = max(defdet, abs(np.linalg.slogdet(O)[1] - np.linalg.slogdet(Oh)[1]), abs(np.linalg.slogdet(O)[0] - np.linalg.slogdet(Oh)[0])); idxs.append((nu, nh, nr))
    if nc == 1 and nu and keepU is None: keepU = (To, U, Uh, nu)
check("E1", defW < 1e-12 and defO < 1e-9 and defdet < 1e-8 and all(x == y and x == -zz for x, y, zz in idxs) and len(set(x for x, _, _ in idxs)) == 3,
      f"Wilson to {defW:.0e}, overlap to {defO:.0e}, determinant to {defdet:.0e}; index (U, half-turned, reflected): {idxs}")
out = []; To, U, Uh, nu = keepU; w = np.exp(0.7j*nu)       # a complex weight that depends on the index: the same for U and U'
for name, op in (("overlap", lambda q: To.over(q)[0]), ("24-unit Wilson", lambda q: To.wilson(q, .2))):
    cU, cH = To.corr(U, np.linalg.inv(op(U))), To.corr(Uh, np.linalg.inv(op(Uh)))
    P1, A1 = w*(cU[0] + cH[0])/2, w*(cU[1] + cH[1])/2; out.append((name, abs(P1 - A1).max()/abs(P1).max(), abs(cU[0] - cU[1]).max()/abs(cU[0]).max()))
check("E2", all(x[1] < 1e-9 and x[2] > 1e-3 for x in out), f"index {nu}; " + "; ".join(f"{n}: averaged over U and its half turn, state against antiparticle {d:.0e}, on U alone {e:.2f}" for n, d, e in out))

# ------------------------------------------------------------------ F: the closed leaf
X = sp.symbols('X0:4', real=True); l = sp.symbols('l', positive=True); r2 = sum(x**2 for x in X)
Y = lambda x: sp.Matrix([2*l**2*q/(l**2 + sum(w**2 for w in x)) for q in x] + [l*(sum(w**2 for w in x) - l**2)/(l**2 + sum(w**2 for w in x))])
Xp = [l**2/r2*X[0]] + [-l**2/r2*q for q in X[1:]]
dg = sp.diag(1, -1, -1, -1, -1); okF = sp.simplify(Y(Xp) - dg*Y(X)) == sp.zeros(5, 1) and dg.det() == 1
ant = sp.simplify(Y([-q for q in X]) - sp.diag(-1, -1, -1, -1, 1)*Y(X)) == sp.zeros(5, 1)
check("F1", okF and ant, "half turn about a point of the reflection leaf = diag(+1,-1,-1,-1,-1), determinant 1, Y4 -> -Y4 (the advance reversed); "
      "-I4 about the centre = diag(-1,-1,-1,-1,+1): every leaf kept, the advance kept")
pts = rg.normal(size=(14, 5)); pts /= np.linalg.norm(pts, axis=1)[:, None]; pts[:, 4] = abs(pts[:, 4]); pts = pts[pts[:, 4] > .15]
thS = np.array([1, 1, 1, 1, -1.]); hs = np.array([1, -1, -1, -1, -1.]); lowF = 1; dF = 0
for M2 in (0.7, 2.0, 6.0):
    nu = np.sqrt(2.25 - M2 + 0j); hp, hm = 1.5 + nu, 1.5 - nu
    GE = lambda Z: np.vectorize(lambda zz: complex(mpmath.hyp2f1(hp, hm, 2, (1 + zz)/2)).real)(Z)*(Gam(hp)*Gam(hm)).real/(16*np.pi**2)
    H = GE((pts*thS) @ pts.T); e = np.linalg.eigvalsh(H); lowF = min(lowF, e[0]/e[-1])
    Kp = pts*thS*hs; HK = GE((Kp*thS) @ Kp.T); dF = max(dF, abs(HK - H.T).max()/abs(H).max()); up_ok = (Kp[:, 4] > 0).all()
check("F2", lowF > -1e-13 and dF < 1e-12 and up_ok, f"M^2 l^2 = 0.7, 2, 6 on {len(pts)} points: smallest/largest eigenvalue {lowF:.0e}; (KF,KG) = (G,F) to {dF:.0e}; K keeps the outer hemisphere")

okc = []
for n in (2, 3, 4):                                        # doubled coordinates in [-n, n]^4, surface; vertices, and centres of the unit 3-cubes
    vert = {v for v in itertools.product(range(-n, n + 1, 2), repeat=4) if max(map(abs, v)) == n}
    cent = {v for v in itertools.product(range(-n, n + 1), repeat=4) if sum(abs(c) == n for c in v) == 1 and all(abs(c) == n or (c - n) % 2 == 1 for c in v)}
    for ax in range(4):
        fl = lambda v: tuple(c if i == ax else -c for i, c in enumerate(v))
        okc.append({fl(v) for v in vert} == vert and {fl(v) for v in cent} == cent and len(cent) == 8*n**3)
check("F3", all(okc), "vertices and cube centres map to themselves for 2, 3 and 4 divisions of the edge, for all four axes (eight fixed centres)")

for n in (2, 3):                                           # F4: the stacked lattice and its bonds
    vert = {v for v in itertools.product(range(-n, n + 1, 2), repeat=4) if max(map(abs, v)) == n}
    cent = {v for v in itertools.product(range(-n, n + 1), repeat=4) if sum(abs(c) == n for c in v) == 1 and all(abs(c) == n or (c - n) % 2 == 1 for c in v)}
    onsurf = lambda w: max(abs(c) for c in w) == n
    edges = {frozenset((a, b)) for a in vert for b in vert if sum(abs(x - y) for x, y in zip(a, b)) == 2 and onsurf(tuple((x + y)/2 for x, y in zip(a, b)))}
    inc = {(v, c) for v in vert for c in cent if all(abs(x - y) == (0 if abs(y) == n else 1) for x, y in zip(v, c))}
    T = 3; sites = {(v, t) for v in vert for t in range(-T, T + 1)} | {(c, t + .5) for c in cent for t in range(-T, T)}
    bonds = {frozenset(((a, t), (b, t))) for e in edges for a, b in [tuple(e)] for t in range(-T, T + 1)}
    bonds |= {frozenset(((v, t), (c, t + d))) for v, c in inc for t in range(-T, T + 1) for d in (.5, -.5) if (c, t + d) in sites}
    bonds |= {frozenset(((v, t), (v, t + 1))) for v in vert for t in range(-T, T)} | {frozenset(((c, t + .5), (c, t + 1.5))) for c in cent for t in range(-T, T - 1)}
    for ax in range(4):
        fl = lambda v: tuple(c if i == ax else -c for i, c in enumerate(v)); g_ = lambda st: (fl(st[0]), -st[1])
        okc.append({g_(q) for q in sites} == sites and {frozenset(g_(q) for q in b) for b in bonds} == bonds)
    sizes = (len(edges), len(inc), len(bonds))
fl0 = lambda v: tuple(c if i == 0 else -c for i, c in enumerate(v))
face = [tuple(int(i == j) for i in range(4)) for j in (1, 2, 3)]   # the three directions along the face x1 = n, at its centre
lin = np.diag([fl0(e)[j] for e, j in zip(face, (1, 2, 3))] + [-1.])     # with the advance reflected in a layer
alone = np.diag([fl0(e)[j] for e, j in zip(face, (1, 2, 3))] + [1.])    # the cube map alone
check("F4", all(okc[-8:]) and min(sizes) > 0 and np.allclose(lin, -np.eye(4)) and abs(np.linalg.det(lin) - 1) < 1e-15 and alone[3, 3] == 1 and fl0((n, 0, 0, 0)) == (n, 0, 0, 0),
      f"sites and bonds (edges, incidence, steps along the advance; {sizes[0]}, {sizes[1]} and {sizes[2]} at 3 divisions) carried to themselves for 2 and 3 divisions, all four axes; at the fixed centre -1 on all four directions of the history, determinant 1: a half turn; the cube map alone keeps the advance")

gm = [np.array(q.tolist(), complex) for q in gs]; G4, G5n = gm[3], gm[0] @ gm[1] @ gm[2] @ gm[3]; I4 = np.eye(4)
Pp, Pm = (I4 + G4)/2, (I4 - G4)/2; Nt, m = 41, 0.3; t0 = Nt//2
def wilson_t(fw, bw):                                      # free Wilson operator at zero leaf momentum, open ends, hops weighted fw, bw
    D = np.zeros((4*Nt, 4*Nt), complex)
    for t in range(Nt):
        D[4*t:4*t+4, 4*t:4*t+4] += (m + 1)*I4
        if t + 1 < Nt: D[4*t:4*t+4, 4*t+4:4*t+8] += -fw*(I4 - G4)/2
        if t > 0: D[4*t:4*t+4, 4*t-4:4*t] += -bw*(I4 + G4)/2
    return np.linalg.inv(D)
S_ = wilson_t(1, 1); blk = lambda S, t: S[4*(t0 + t):4*(t0 + t) + 4, 4*t0:4*t0 + 4]
cP = [np.trace(Pp @ blk(S_, t)).real/2 for t in range(-6, 7)]
exact = all(abs(cP[6 + t] - (1 + m)**(-t - 1)) < 1e-12 for t in range(7)) and all(abs(cP[6 + t]) < 1e-15 for t in range(-6, 0))
check("H1", exact and abs(cP[9] - cP[3]) > .1, f"P+ correlator (1+m)^(-t-1) for t >= 0 to 1e-12 and exactly 0 for t < 0; at t = +3 and -3: {cP[9]:.6f} and {cP[3]:.1e}")
d1 = max(abs(blk(S_, -t) - G5n @ blk(S_, t) @ G5n).max() for t in range(7))
d2 = max(abs(np.trace(Pm @ blk(S_, -t)) - np.trace(Pp @ blk(S_, t))) for t in range(7))
S2 = wilson_t(1.3, 1.3)                                    # hops reweighted equally both ways: -I4 kept
d3 = max(abs(blk(S2, -t) - G5n @ blk(S2, t) @ G5n).max() for t in range(7))
S3 = wilson_t(1.3, 0.7)                                    # forward and backward unequal: -I4 itself broken, (4a) fails
d4 = max(abs(blk(S3, -t) - G5n @ blk(S3, t) @ G5n).max() for t in range(7))
check("H2", d1 < 1e-14 and d2 < 1e-14 and d3 < 1e-12 and d4 > 1e-3,
      f"S(-x) = g5 S(x) g5 to {d1:.0e}; P- one way equals P+ the other to {d2:.0e}; with -I4 kept and the hops reweighted to {d3:.0e}; with -I4 broken it fails by {d4:.2f}")

# ------------------------------------------------------------------ G: the wall's tensors
tr = np.array([np.trace(q) for q in grp]); odd = [float((tr**n).sum())/1152 for n in (1, 3, 5, 7, 9)]
t = sp.symbols('t'); from collections import Counter
chars = Counter(tuple(int(round(v)) for v in np.round(np.poly(q)*2)) for q in grp)   # doubled coefficients of det(x - g)
ser = sum(cnt*sp.series(1/sum(sp.Rational(cf, 2)*t**i for i, cf in enumerate(ch)), t, 0, 13).removeO() for ch, cnt in chars.items())/1152
ser = sp.expand(ser); mol = sp.series(1/((1 - t**2)*(1 - t**6)*(1 - t**8)*(1 - t**12)), t, 0, 13).removeO()
co = [ser.coeff(t, n) for n in range(0, 13, 2)]
check("G1", all(abs(q) < 1e-12 for q in odd) and sp.expand(ser - mol) == 0, f"odd ranks 1 to 9: {[int(q) for q in odd]}; invariant polynomials by degree 0, 2, ..., 12: {co}, so k^2 alone until degree 6")
val = (1e11/5.30e19)**4
check("G2", abs(val/1.27e-35 - 1) < .01, f"(E/Lambda)^4 = {val:.2e} at 10^20 eV")
print(f"\n{sum(R)}/{len(R)} checks pass"); sys.exit(0 if all(R) else 1)
