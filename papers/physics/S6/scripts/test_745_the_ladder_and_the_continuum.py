#!/usr/bin/env python3
"""test_745 (o48): cells 8.10 and 27.10, row 55 (derivation §114.1, §114.2): carrying the ladder of ignitions to the continuum.

The ignitions sit at Lambda a = 1, 2, 3, ... (row 8). The continuum is Lebesgue measure on the line. The optimal
(monotone) map between them moves each rung over one unit cell, so the displacement is uniform, U on [0, 1].

P1  continuum - ignitions = d/dt ln E[e^{tU}], exactly. So the cumulants of U are kappa_{k+1} = -zeta(-k) = B_{k+1}/(k+1).
P2  the transport cost: W2^2 = 1/12 a rung, and no other plan is cheaper (assignment problem on a fine grid).
P3  the leaf's Casimir energy is one cell: 31/240 = (E[U^3] - kappa_4)/2, both parts of Remark 34j.9.
P4  the tip of a cone of angle beta: the turn's harmonics about a horizon, m (2 pi/beta), summed exactly, give
    (1/12)(a - 1/a), a = 2 pi/beta, which is c(a) - c(1/a) with c(a) = a/12 the ladder's transport cost per unit frequency.
P5  so the corrugation's entropy is 1/6 nat for each horizon mode under the wall, S = -2 zeta(-1) (r_h Lambda)^2, equal to
    A/4G with G Lambda^2 = 6 pi, and M/T = -zeta(-1) (Lambda/kappa)^2 for every hole: 1/12 at kappa = Lambda (row 55).
P6  a ladder shifted by theta: -zeta(-1, theta) = [(theta - 1/2)^2 - 1/12]/2, offset minus cost. Half-integer rungs keep the cost alone.
P7  the wall's own lattice (row 163): the 24-cell costs 13/60 a site, less than the cubic lattice at the same density.
C1  control: rungs thrown at random (Poisson) have no finite cost a rung: it grows with the length.
C2  control: a wrong cell (triangular displacement) does not give zeta.
C3  control: a smooth tip, beta = 2 pi, has no tip term, and a = 1 is the only zero.
"""
import numpy as np, sympy as sp, mpmath as mp
from scipy.optimize import linear_sum_assignment
from scipy.spatial import ConvexHull
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
t, x, eta, a = sp.symbols('t x eta a', positive=True)

# P1
M = (sp.exp(t) - 1)/t
lhs = sp.simplify(sp.diff(sp.log(M), t) - (sp.exp(t)/(sp.exp(t) - 1) - 1/t))      # for t < 0: exp(t)/(exp(t)-1) = -sum_{n>=1} e^{nt}, -1/t = int_0^oo e^{xt}dx
tt = mp.mpf('-0.37')
num = mp.diff(lambda s: mp.log((mp.e**s - 1)/s), tt) - (mp.quad(lambda y: mp.e**(tt*y), [0, 5, 20, mp.inf]) - mp.nsum(lambda n: mp.e**(n*tt), [1, mp.inf]))
K = sp.series(sp.log(M), t, 0, 14).removeO()
kap = {k: sp.nsimplify(K.coeff(t, k)*sp.factorial(k)) for k in range(1, 13)}
check("P1a continuum - ignitions is d/dt ln E e^{tU}", lhs == 0 and abs(num) < 1e-12, mp.nstr(num, 3))
check("P1b kappa_{k+1} = -zeta(-k), k = 1..11", all(kap[k+1] == -sp.zeta(-k) for k in range(1, 12)), [str(kap[k]) for k in range(1, 9)])
check("P1c the mean is the step's half, kappa_1 = 1/2 = -zeta(0)", kap[1] == sp.Rational(1, 2) == -sp.zeta(0))

# P2: N rungs, each split in g equal parts, against N g cell midpoints
N, g = 8, 40
src = np.repeat(np.arange(1, N + 1) - .5, g); dst = (np.arange(N*g) + .5)/g
C = (src[:, None] - dst[None, :])**2; i, j = linear_sum_assignment(C); best = C[i, j].sum()/(N*g)
check("P2a the cheapest of all plans costs 1/12 a rung", abs(best - (1 - 1/g**2)/12) < 1e-12, f"{best:.6f}, grid value {(1-1/g**2)/12:.6f}")
check("P2b with Brenier's cost |x-y|^2/2 that is 1/24, the hole's last entropy", sp.Rational(1, 2)*kap[2] == sp.Rational(1, 24))

# P3
EU3 = sp.integrate(x**3, (x, 0, 1))
check("P3 the leaf's 31/240 is half the cell's third moment minus its fourth cumulant", (EU3 - kap[4])/2 == sp.Rational(31, 240), f"E[U^3] = {EU3}, kappa_4 = {kap[4]}")

# P4: heat trace on a cone of angle beta, per unit transverse area factor. With z = r^2/2s the angular sum is
#     (1/2) sum_m int_0^oo e^{-pz} I_{a|m|}(z) dz = (1/2) sum_m e^{-a|m| eta}/sinh(eta),  p = cosh(eta) -> 1
S = sp.coth(a*eta/2)/(2*sp.sinh(eta))
area = 1/(2*a*(sp.cosh(eta) - 1))                    # the bulk term, beta/2pi times the plane's 1/2(p-1)
tip = sp.expand(sp.series((S - area).rewrite(sp.exp), eta, 0, 2).removeO()).subs(eta, 0)
check("P4a the tip term is (1/12)(a - 1/a)", sp.simplify(tip - (a - 1/a)/12) == 0, sp.factor(tip))
mp.mp.dps = 40
direct = lambda A, e: mp.nsum(lambda m: mp.e**(-A*m*e), [1, mp.inf])/mp.sinh(e) + 1/(2*mp.sinh(e)) - 1/(2*A*(mp.cosh(e) - 1))
vals = [(A, direct(mp.mpf(A), mp.mpf('1e-3')), (mp.mpf(A) - 1/mp.mpf(A))/12) for A in ('0.5', '1.5', '3')]
check("P4b the sum over harmonics itself, three angles", all(abs(u - v) < 1e-5 for _, u, v in vals), [(A, mp.nstr(u, 7)) for A, u, _ in vals])
c = lambda s: s/12
check("P4c it is cost(a) - cost(1/a), with cost(a) = a/12 a unit of frequency", sp.simplify((a - 1/a)/12 - (c(a) - c(1/a))) == 0 and sp.simplify(kap[2]*a**2/a - c(a)) == 0)

# P5
s_mode = sp.simplify((c(a) - c(1/a)) + a*sp.diff(c(a) - c(1/a), a)).subs(a, 1)     # (1 - beta d/dbeta) at beta = 2pi, beta d/dbeta = -a d/da
L, r, G, Mh = sp.symbols('Lambda r_h G M', positive=True)
Sh = s_mode*(r*L)**2
check("P5a 1/6 nat for each horizon mode", s_mode == sp.Rational(1, 6) == -2*sp.zeta(-1))
check("P5b that is A/4G at G Lambda^2 = 6 pi", sp.simplify(Sh - (4*sp.pi*r**2/(4*G)).subs(G, 6*sp.pi/L**2)) == 0)
kq = 1/(4*G*Mh); ratio = sp.simplify((Mh/(kq/(2*sp.pi))).subs(G, 6*sp.pi/L**2)/((L/kq)**2).subs(G, 6*sp.pi/L**2))
check("P5c M/T = -zeta(-1)(Lambda/kappa)^2 for every hole", ratio == -sp.zeta(-1), ratio)
check("P5d the horizon modes: sum_{l<n}(2l+1) = n^2", all(sum(2*l + 1 for l in range(n)) == n*n for n in range(1, 30)))
check("P5e at the end (r_h Lambda)^2 = 1/4: S = 1/24", s_mode/4 == sp.Rational(1, 24))

# P6
th = sp.symbols('theta')
check("P6 -zeta(-1, theta) = [(theta - 1/2)^2 - 1/12]/2", sp.expand(sp.bernoulli(2, th)/2 - ((th - sp.Rational(1, 2))**2 - sp.Rational(1, 12))/2) == 0
      and all(abs(-mp.zeta(-1, q) - ((q - .5)**2 - mp.mpf(1)/12)/2) < 1e-14 for q in (.25, .5, .8, 1)), "theta = 1: 1/8 - 1/24 = 1/12; theta = 1/2: -1/24")

# P7: Voronoi cell of the Hurwitz integers: the 24-cell |x.u| <= 1/2 for the 24 units u, covolume 1/2
U = [s*np.eye(4)[k] for k in range(4) for s in (1, -1)] + [np.array(v)/2 for v in np.ndindex(2, 2, 2, 2)]
U = np.array([u if k < 8 else 2*u - .5 for k, u in enumerate(U)])
V = []
import itertools
for q in itertools.combinations(range(24), 4):
    A = U[list(q)]
    if abs(np.linalg.det(A)) > 1e-9:
        v = np.linalg.solve(A, np.full(4, .5))
        if (U@v <= .5 + 1e-9).all(): V.append(np.round(v, 10))
V = np.unique(np.array(V), axis=0); H = ConvexHull(V); vol = mom = 0.
for f in H.simplices:
    P = V[f]; w = abs(np.linalg.det(P))/24; vol += w; mom += w*((P.sum(0)**2).sum() + (P**2).sum())/30
cub = 4/12*np.sqrt(.5)
check("P7 the Hurwitz lattice costs 13/60 a site, the cubic one more", len(V) == 24 and abs(vol - .5) < 1e-12 and abs(mom/vol - 13/60) < 1e-12 and mom/vol < cub, f"{mom/vol:.6f} against {cub:.6f} at the same density")

# controls
rng = np.random.default_rng(7)
def poisson(n, reps=400): return np.mean([((np.sort(rng.uniform(0, n, n)) - (np.arange(n) + .5))**2).mean() + 1/12 for _ in range(reps)])
p1, p2 = poisson(50), poisson(400)
check("C1 control: random rungs, the cost a rung grows with the length", p2 > 5*p1 > 5, f"{p1:.1f} at 50, {p2:.1f} at 400")
Kt = sp.series(2*sp.log(2*sp.sinh(t/4)/(t/2)), t, 0, 6).removeO()                      # triangular on [0,1], about its mean
check("C2 control: a triangular cell gives 1/24 and -1/960, not zeta's", sp.nsimplify(Kt.coeff(t, 2)*2) == sp.Rational(1, 24) and sp.nsimplify(Kt.coeff(t, 4)*24) == -sp.Rational(1, 960))
check("C3 control: no tip term on the smooth plane, and only there", sp.solve((a - 1/a)/12, a) == [1])
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
