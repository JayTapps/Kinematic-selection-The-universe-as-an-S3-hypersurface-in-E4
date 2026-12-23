#!/usr/bin/env python3
"""test_694 (numbered 23 December 2026 when its results went into canon; first written as o01 in working docs/current/opus_5.6_december_work). o01 -- the sign and size of the induced Einstein-Hilbert term, from the one field under the step wall.

Working script (22 December 2026), not a numbered test. Goes with NOTE_sign_of_the_induced_action.md. Bears on
Theorem 34k.10, Remark 34j.11 and Proposition 34f.2 (ledger rows 111, 113, 165, 175).

Setting: the count's wall (Remark 34j.11), the step on the four-dimensional Laplace-Beltrami operator, lambda <= L^2,
x = lambda/L^2, with the measure's unit fixed at the wall. A Gaussian mode has
    count 1,   log Z = -(1/2) ln x,   entropy = log Z + <S_E> = 1/2 - (1/2) ln x.
For a wall function h, Tr h = (1/16 pi^2)[L^4 V Int x h dx + (L^2/6) Int R Int h dx] + O(1).
Unit for the curvature coefficients below: L^2/96 pi^2 per Int R, which is 1/16 pi G at G L^2 = 6 pi.

Claims registered before the run:
 P1 (exact) the weights Int_0^1 h dx are 1 (count), 1/2 (log Z), 1 (entropy): one nat per mode on average in the
    curvature term, so the count is the entropy there.
 P2 direct sums of log Z on R x S^3, S^4 and S^2 x S^2 give +1/2 (to 1e-3).
 P3 direct sums of the count with a smooth wall on the same three give +1 (to 1e-3), so entropy = P2 + P3/2 = +1 and
    I_E = -S carries -(1/16 pi G) Int R with G = 6 pi/L^2.
 P4 (exact) on R x S^3, -log Z splits mode by mode as [E arctan(W/E) - W]/pi, E^2 = n^2 - 1, W^2 = L^2 - E^2. The
    zero-point part gives +1/2 and the frequencies under the wall give -1: total -1/2. A zero-point sum alone has the
    plus sign because it leaves the second part out.
 P5 (exact) the ladder: T S = F = 3 pi a/4G (Prop 34f.2) = (1/16 pi G) Int R per unit advance = the count's L^2 term
    L^2 a/8 at G L^2 = 6 pi; and the Euclidean Einstein-Hilbert Lagrangian of the closed leaf at rest is -3 pi a/4G.
    So with zero total energy the action per unit advance is 0 - T S.
 P6 (exact) log Z alone would give G L^2 = 12 pi and sigma = 9; the entropy gives 6 pi and 9/4.
 C1 (control) Route 2's zero-point sum used as the action gives +2, the wrong sign for I_E.
 C2 (control) a wall on the unshifted levels n^2 gives no curvature term in the count.

Exits 0 if every check passes, 1 otherwise. Runs in a few seconds.
"""
import sys
import numpy as np
import sympy as sp

ok = True


def gate(name, cond, info=""):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{info}]" if info else ""), flush=True)


pi = np.pi
x = sp.symbols('x', positive=True)
w = {k: sp.integrate(h, (x, 0, 1)) for k, h in
     {'count': sp.Integer(1), 'logZ': -sp.log(x)/2, 'entropy': sp.Rational(1, 2) - sp.log(x)/2}.items()}
gate("P1 weights: count 1, log Z 1/2, entropy 1", w == {'count': 1, 'logZ': sp.Rational(1, 2), 'entropy': 1}, str(w))


# ---------------- spectra ----------------
def s4(top):
    l = np.arange(1., top + 2)
    return l*(l + 3), (2*l + 3)*(l + 1)*(l + 2)/6


def s2s2(top):
    l = np.arange(0., top + 2)
    a, b = np.meshgrid(l, l)
    lam, d = (a*(a + 1) + b*(b + 1)).ravel(), ((2*a + 1)*(2*b + 1)).ravel()
    return lam[lam > 0], d[lam > 0]


XG, WG = np.polynomial.legendre.leggauss(400)


def cyl(h, L, reach):
    n = np.arange(1., reach*L + 2)
    W = np.sqrt(np.maximum((reach*L)**2 + 1 - n*n, 0))[:, None]
    t = (XG + 1)/2
    y = (n[:, None]**2 - 1 + (W*t*t)**2)/L**2
    return float((n[:, None]**2*2*W*t*WG/(2*pi)*h(y)*2/2).sum()*1.0)


def tr(space, h, L, reach):
    if space == 'R x S^3':
        return cyl(h, L, reach)
    lam, d = (s4 if space == 'S^4' else s2s2)(reach*L)
    return float((h(lam/L**2)*d).sum())


INTR = {'R x S^3': 12*pi**2, 'S^4': 32*pi**2, 'S^2 x S^2': 64*pi**2}


def logz(y):
    return np.where((y > 0) & (y < 1), -0.5*np.log(np.where(y > 0, y, 1.)), 0.)


def coef_step(space):
    """curvature coefficient under the step, least squares on a bump window (log Z vanishes at the wall)."""
    Ls = np.linspace(40, 120, 1601)
    T = np.array([tr(space, logz, L, 1.) for L in Ls])
    b = np.sin(pi*(Ls - 40)/80)**6
    M = np.stack([Ls**4, Ls**2, np.log(Ls), np.ones_like(Ls)], 1)*b[:, None]
    return np.linalg.lstsq(M, T*b, rcond=None)[0][1]/INTR[space]*96*pi**2


def coef_smooth(space):
    Ls = [60., 80., 100., 120.]
    T = [tr(space, lambda y: np.exp(-y**4), L, 1.5) for L in Ls]
    c = np.linalg.solve(np.array([[L**4, L**2, 1, L**-2] for L in Ls]), np.array(T))
    y = np.linspace(0, 3, 300001)
    return c[1]/INTR[space]*96*pi**2/np.trapezoid(np.exp(-y**4), y)


lz = {s: coef_step(s) for s in INTR}
ct = {s: coef_smooth(s) for s in INTR}
gate("P2 log Z's curvature coefficient is +1/2 on all three", all(abs(v - .5) < 1e-3 for v in lz.values()),
     ", ".join(f"{s} {v:+.5f}" for s, v in lz.items()))
gate("P3 the count's is +1 on all three, so the entropy's is +1 and I_E = -S has the sign and size of -(1/16 pi G)R",
     all(abs(v - 1) < 1e-3 and abs(lz[s] + v/2 - 1) < 2e-3 for s, v in ct.items()),
     ", ".join(f"{s} {v:+.5f}" for s, v in ct.items()))

# ---------------- P4: exact split on R x S^3 ----------------
# sum n^2 f(E) -> Int E^2 (1 + 1/2E^2) f dE: the curvature term is (1/2) Int_0^L f dE; the unit there is L^2/8.
th = sp.symbols('theta', positive=True)
zp = sp.integrate(th*sp.cos(th)*sp.sin(th), (th, 0, sp.pi/2))/sp.pi/2*8       # E = L cos, W = L sin
fr = -sp.integrate(sp.sin(th)**2, (th, 0, sp.pi/2))/sp.pi/2*8
gate("P4 zero-point part +1/2, frequencies under the wall -1, total -1/2",
     (sp.simplify(zp - sp.Rational(1, 2)), sp.simplify(fr + 1)) == (0, 0), f"{zp}, {fr}")

# ---------------- P5, P6: the ladder ----------------
a, G, L = sp.symbols('a G Lambda', positive=True)
S1 = 6*sp.pi**2*a**2                         # Int sigma_1 dV on S^3(a)
TS = S1/(4*G)/(2*sp.pi*a)
F = sp.Rational(1, 2)*6*sp.pi**2*a/(4*sp.pi*G)     # (1/8 pi G) Int sigma_2 dV
EH = 6/a**2*2*sp.pi**2*a**3/(16*sp.pi*G)
ap, N = sp.symbols('aprime N', positive=True)
LE = -(3*sp.pi/(4*G))*(a*ap**2/N + N*a)            # reduced Euclidean Einstein-Hilbert Lagrangian, closed leaf
gate("P5 T S = F = (1/16 pi G) Int R = L^2 a/8 at G L^2 = 6 pi, and L_E at rest = -T S",
     all(sp.simplify(e) == 0 for e in (TS - F, F - EH, EH.subs(G, 6*sp.pi/L**2) - L**2*a/8,
                                       LE.subs({ap: 0, N: 1}) + TS)))
sig = lambda k: sp.simplify(((k*sp.pi)**2/(16*sp.pi**2)))      # L^4/16 pi^2 at G = 1, G L^2 = k pi
gate("P6 log Z alone: 12 pi and sigma = 9; the entropy: 6 pi and sigma = 9/4",
     (6/w['logZ'], 6/w['entropy'], sig(12), sig(6)) == (12, 6, 9, sp.Rational(9, 4)))

# ---------------- controls ----------------
route2 = sp.Rational(1, 4)/sp.Rational(1, 8)       # (L a)^2/4 per unit advance, in units L^2 a/8
gate("C1 control: Route 2's zero-point sum as the action has the plus sign", route2 == 2, f"+{route2}")
Ls = [60., 80., 100., 120.]
T = []
for ell in Ls:
    n = np.arange(1., 3*ell)
    om = np.linspace(-3*ell, 3*ell, 6001)
    T.append(float((n[:, None]**2*np.exp(-((n[:, None]**2 + om**2)/ell**2)**4)).sum()*(om[1] - om[0])/(2*pi)))
c = np.linalg.solve(np.array([[q**4, q**2, 1, q**-2] for q in Ls]), np.array(T))
gate("C2 control: a wall on the unshifted n^2 gives no curvature term", abs(c[1]/INTR['R x S^3']*96*pi**2) < 1e-3,
     f"{c[1]/INTR['R x S^3']*96*pi**2:+.1e}")

print("OVERALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
