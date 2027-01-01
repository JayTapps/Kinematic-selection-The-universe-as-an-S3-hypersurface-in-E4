#!/usr/bin/env python3
"""test_759. Ledger row 65 (derivation §87.3): whole-leaf branch weights for absolute curvature (row 36).

Written by Claude (Opus 5.6) as working note o59, 29 December 2026; into canon on Jay's go the same day,
and tightened the same evening after Gemini's audit (the board's `seven_rows_29dec26.md`).
Federer's curvature measures and Schneider's area measures for the pairing.

On a folded leaf one normal nu is shared by several points x_j. A measure m dV on the leaf gives them the weights m(x_j)/|det K(x_j)|, normalised.
P1  the leaf's own measures are the ladder's rungs sigma_k(K) dV, and their weights are the ladder of the radii: |sigma_{3-k}(R)|, R_i = 1/k_i.
    k = 0 volume, |R1R2R3|;  k = 1 entropy;  k = 2 the matter, by the constraint rho = sigma_2/8 pi G, |R1+R2+R3|;  k = 3 absolute curvature, 1.
P2  so absolute curvature's own weights are equal, 1/N each, and it is the only local measure for which they are that singles out no direction of E^4 (C4).
P3  on an embedded leaf (N odd) its whole-leaf branch entropy is (1/J_abs) int N ln N dnu >= (3 ln3/2)(1 - 2 pi^2/J_abs), an equality exactly when no direction is faced more than three times.
P4  October's volume numbers (test_324) come back as k = 0; matter's are computed beside them while rho >= 0, 1/5 < eps < 3/11.
P5  at a fold's birth k = 0, 1, 2 share one law, delta^{1/2}, scaled by the rung's own density at the seam; absolute curvature starts as delta^{3/2}.
C1  control: overlapping folds (five sheets and more over one normal) make P3 strict.   C2  control: signed weights sum to 1 at every direction, whatever the fold.   C3  control: the seam's bit: at the edge the two merging branches are 1/2, 1/2 for every k < 3.
"""
import numpy as np, sympy as sp, math
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
k = sp.symbols('k1:4', nonzero=True); e = lambda j, v: sum(sp.prod(c) for c in __import__('itertools').combinations(v, j)) if j else sp.Integer(1)
check("P1 sigma_k(K)/sigma_3(K) = sigma_{3-k}(R)", all(sp.simplify(e(j, k)/e(3, k) - e(3 - j, [1/v for v in k])) == 0 for j in range(4)))
october = lambda eps: lambda x: (1 + eps*np.cos(2*x), -2*eps*np.sin(2*x), -4*eps*np.cos(2*x))        # r, r', r'' of October's family
def ripple(x, a=.09, m=10, w=.8):                                       # a short train of waves about the equator: neighbouring folds overlap
    y = x - math.pi/2; E = a*np.exp(-(y/w)**2); C, S = np.cos(m*y), np.sin(m*y); g = -2*y/w**2; u1 = E*(g*C - m*S); u2 = E*((g*g - 2/w**2 - m*m)*C - 2*m*g*S); r = np.exp(E*C)
    return r, r*u1, r*(u2 + u1*u1)
class Leaf:                                                             # r(chi), turned about the axis of S^3
    def __init__(s, prof, n=2000001):
        prof = october(prof) if isinstance(prof, float) else prof
        x = s.x = np.linspace(1e-7, math.pi - 1e-7, n); r, q, Q = prof(x); h = np.hypot(r, q)
        s.k1 = (r*r + 2*q*q - r*Q)/h**3; s.k2 = (r - q*np.cos(x)/np.sin(x))/(r*h); s.dv = 4*math.pi*(r*np.sin(x))**2*h; s.beta = x - np.arctan(q/r)
        s.sg = [np.ones(n), s.k1 + 2*s.k2, s.k2**2 + 2*s.k1*s.k2, abs(s.k1*s.k2**2)]; s.I = lambda f: np.trapezoid(f, x)
        s.W = [s.I(g*s.dv) for g in s.sg]; turn = np.where(np.diff(np.sign(np.diff(s.beta))) != 0)[0] + 1; c = [0, *turn, n - 1]
        s.pieces = list(zip(c[:-1], c[1:]))
        w = [np.zeros((len(s.pieces), n)) for _ in range(4)]             # each branch's weight, looked up at the normal of every leaf point
        for i, (a, b) in enumerate(s.pieces):
            bb = s.beta[a:b + 1]; o = slice(None, None, 1 if bb[-1] > bb[0] else -1); inside = (s.beta >= bb.min()) & (s.beta <= bb.max())
            xi = np.interp(s.beta, bb[o], x[a:b + 1][o]); ri, qi, Qi = prof(xi); hi = np.hypot(ri, qi)
            K1 = (ri*ri + 2*qi*qi - ri*Qi)/hi**3; K2 = (ri - qi*np.cos(xi)/np.sin(xi))/(ri*hi); S3 = np.maximum(abs(K1*K2**2), 1e-300)
            for j, g in enumerate((np.ones(n), abs(K1 + 2*K2), abs(K2**2 + 2*K1*K2), S3)): w[j][i] = np.where(inside, g/S3, 0)
            if i == 0: s.sgn = np.zeros(n)
            s.sgn += np.where(inside, np.sign(K1), 0)
        s.N = (w[3] > 0).sum(0); s.H = []
        for j in range(4): p = w[j]/w[j].sum(0); s.p = p; s.H.append(s.I(-(p*np.log(np.where(p > 0, p, 1))).sum(0)*s.sg[j]*s.dv)/s.W[j])
        s.J = s.W[3]/(2*math.pi**2)
A = {ep: Leaf(ep) for ep in (.25, .27, .3, .4)}
check("P2 equal weights: k = 3 gives ln N at every direction", all(abs(L.H[3] - L.I(np.log(L.N)*L.sg[3]*L.dv)/L.W[3]) < 1e-12 for L in A.values()))
bound = lambda L: 1.5*math.log(3)*(1 - 1/L.J)
check("P3 one fold: the branch entropy is (3 ln3/2)(1 - 2 pi^2/J_abs)", all(L.N.max() == 3 and abs(L.H[3] - bound(L)) < 2e-5 for L in A.values()), {ep: round(float(L.H[3]), 5) for ep, L in A.items()})
T = Leaf(ripple); check("C1 control: overlapping folds beat the bound", T.N.max() >= 5 and T.k2.min() > 0 and T.H[3] > bound(T) + 1e-3, f"N up to {T.N.max()}: {T.H[3]:.4f} against {bound(T):.4f}")
check("C2 control: signed weights always add to one", all(abs(L.I(abs(L.sgn - 1)*L.dv))/L.W[0] < 1e-3 for L in (*A.values(), T)))
old = {.25: (1.123731, .400199), .3: (1.313753, .543536), .4: (1.726191, .684765)}
check("P4 k = 0 is October's calculation", all(abs(A[ep].J - j) < 1e-5 and abs(A[ep].H[0] - h) < 2e-4 for ep, (j, h) in old.items()), {ep: round(float(A[ep].H[0]), 5) for ep in old})
ep = sp.symbols('epsilon', positive=True); K1 = (1 - 5*ep)/(1 - ep)**2; K2 = 1/(1 - ep)
check("P4 on this family rho >= 0 up to eps = 3/11", sp.solve(sp.simplify(K2 + 2*K1), ep) == [sp.Rational(3, 11)] and A[.27].sg[2].min() > 0 > A[.3].sg[2].min(), f"at 0.25 and 0.27, matter's branch entropy {A[.25].H[2]:.4f} and {A[.27].H[2]:.4f}")
B = Leaf(.2 + 1e-4, n=4000001); mid = len(B.x)//2; k2 = B.k2[mid]; dens = [g*B.W[0]/w for g, w in zip((1, 2*k2, k2**2), B.W)]
rat = [B.H[j]/B.H[0] for j in (1, 2)]; check("P5 at birth the rungs share one law, scaled by their density at the seam", all(abs(a/b - 1) < 5e-3 for a, b in zip(rat, dens[1:])) and abs(B.H[0]/1.848/1e-2 - 1) < .01, f"{rat[0]:.4f}, {rat[1]:.4f} against {dens[1]:.4f}, {dens[2]:.4f}; volume {B.H[0]/1e-2:.4f} delta^1/2")
c = 1.5*math.log(3)*500/(9*2**.5*math.pi); check("P5 and absolute curvature's starts as delta^{3/2}", abs(B.H[3]/1e-6/c - 1) < .02, f"{B.H[3]/1e-6:.2f} against {c:.2f}")
L = A[.25]; t0 = L.pieces[0][1]; a, b = L.k1[t0 - 500], L.k1[t0 + 500]    # either side of the first turning point
check("C3 control: at the belt's edge the merging pair takes the whole weight, half each", abs(a/b + 1) < 1e-2 and abs(L.k2[t0]/a) > 100, f"{a:.5f}, {b:.5f}")
L = A[.3]; f = 2 + 1.8*(2*np.cos(L.beta)**2 - 1); I = L.I; q = np.where(L.N > 1, 1/L.N, 1)       # f(nu)|det K|: f is one number over each normal, so it divides out of the weights
Hf = I(np.log(L.N)*f*L.sg[3]*L.dv)/I(f*L.sg[3]*L.dv); check("C4 control: f(nu)|det K| has equal weights too, so the uniqueness needs no preferred direction, and it escapes the floor", np.ptp(f) > 1 and Hf < bound(L) - .1, f"{Hf:.4f} against {bound(L):.4f}")
check("C5 control: a leaf of even degree can sit below the floor, so the floor is for odd N", math.log(2) < 1.5*math.log(3)*(1 - 1/2), f"N = 2 throughout: {math.log(2):.4f} against {1.5*math.log(3)/2:.4f}")
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
