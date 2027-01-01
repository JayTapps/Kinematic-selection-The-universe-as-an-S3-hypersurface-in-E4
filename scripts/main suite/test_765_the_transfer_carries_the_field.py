#!/usr/bin/env python3
"""test_765. Ledger row 64 (derivation §78.3): does the advance's angular transfer T_u = e^{-u(B-1)}, the four-ball's Poisson kernel, carry material density?

Written by Claude (Opus 5.6) as working note o58, 29 December 2026; into canon on Jay's go the same day,
and tightened the same evening after Gemini's audit (the board's `seven_rows_29dec26.md`).
Kakutani (1944) for the kernel as the law of first meeting.

No, and nothing else could: a transfer that is linear in the density, the same everywhere on the leaf, and keeps a node a node is the identity.
P1  a rotation-symmetric image of a node at x is fixed by every rotation about x, so it is x or its antipode; T_u gives a density that is positive everywhere.
P2  how badly it fails: in each short step the share of a node's weight thrown further than light could go is 1/2 + 1/pi = 82%.
P3  matter at rest: the measure's own density starts with zero rate of change, the transfer's does not, and it only loses information.
P4  written as a flow, p v = -grad (B + 1)^{-1} p: the speed at a point depends on the density elsewhere.
P5  what it does carry: the field. E[f on the inner leaf | f on the outer] = T_u f, and outwards e^{-u(B+1)}.
P6  and a random walk of E^4: where a path from the inner leaf first meets the outer. Such a path goes back and forth in the advance; matter does not.
P7  with steps that compose, keeping the light cone is enough (Hunt: a rotation-invariant semigroup is diffusion plus jumps, and both leave the cone); without composition it is not: the mean over a sphere of radius u.
C1  control: the leaf's own free amplitude, turned, keeps to the light cone (canon's cell 26.2), so the spread is the field's, before the turn.
C2  control: the sky. Carried this way from last scattering, the lowest shape mode would be down by 10^6, the acoustic ring by thousands of powers of ten.
"""
import numpy as np, sympy as sp, math
from scipy.integrate import quad
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
rng = np.random.default_rng(58)
P = lambda r, c: (1 - r*r)/(1 - 2*r*np.cos(c) + r*r)**2                 # against the normalised measure of S^3
# P1: the rotations about x form SO(3) on x's perp; a common fixed unit vector is +-x
Q = [np.linalg.qr(rng.normal(size=(3, 3)))[0] for _ in range(4)]; M = np.vstack([np.block([[np.eye(1), np.zeros((1, 3))], [np.zeros((3, 1)), q*np.sign(np.linalg.det(q))]]) - np.eye(4) for q in Q])
s = np.linalg.svd(M)[1]; low = [P(math.exp(-u), math.pi) for u in (.01, .1, 1.)]
check("P1 the only directions fixed by every rotation about x are +-x, while T_u reaches even the antipode", s[3] < 1e-12 < 1e-2 < s[2] and min(low) > 0, [f"{v:.1e}" for v in low])
X = sp.symbols('x', positive=True); lim = sp.integrate(4*X**2/(sp.pi*(1 + X**2)**2), (X, 1, sp.oo))
out = lambda u: quad(lambda c: 2/math.pi*math.sin(c)**2*P(math.exp(-u), c), u, math.pi, points=[min(3*u, 3.)], limit=400)[0]
check("P2 share beyond the light cone: 1/2 + 1/pi in the limit of short steps", sp.simplify(lim - sp.Rational(1, 2) - 1/sp.pi) == 0 and abs(out(1e-3) - float(lim)) < 2e-3, f"{float(lim):.4f}; u = 0.001: {out(1e-3):.4f}, u = 0.5: {out(.5):.4f}")
# P3: p = psi^2, psi real, on zonal modes; the measure's rate is -div(p grad S/m) = 0 at S = 0
c = np.linspace(1e-4, math.pi - 1e-4, 200001); w = 2/math.pi*np.sin(c)**2; Y = lambda n: np.sin(n*c)/np.sin(c); I = lambda f: np.trapezoid(f*w, c)
p = 1 + .3*Y(3) + .2*Y(4) - .1*Y(5); p = p/I(p); a = {n: I(p*Y(n)) for n in range(1, 8)}; dp = -sum((n - 1)*a[n]*Y(n) for n in a)
dH = -I(dp*np.log(p)); check("P3 a density at rest changes at once under T_u, and its entropy only rises", p.min() > 0 and np.sqrt(I(dp**2)) > .1 and dH > 0, f"rate {np.sqrt(I(dp**2)):.3f} against 0; dH/du = {dH:.3f}")
# P4: B - 1 = (B^2 - 1)/(B + 1) = -Lap (B + 1)^{-1}. Two densities equal on a cap, different speeds inside it
def speed(p):                                                            # radial flux through the sphere at angle c, from the mass it carries
    a = [I(p*Y(n)) for n in range(1, 400)]; d = sum(-(n - 1)*a[n - 1]*Y(n) for n in range(1, 400)); cum = np.cumsum(d*w)*(c[1] - c[0]); return -cum/(w*p)
bump = np.where(c > 1.5, np.sin((c - 1.5)/(math.pi - 1.5)*math.pi)**4, 0.); q1 = np.ones_like(c); q2 = 1 + 4*bump; v1, v2 = speed(q1), speed(q2); i = np.searchsorted(c, .8)
check("P4 same density out to 1.5, different flow at 0.8: the flow is not the matter's own", abs(v1[i]) < 1e-3 and abs(v2[i]) > 1e-2, f"{v1[i]:.4f} and {v2[i]:.4f}")
n, u, a_, sg = sp.symbols('n u a sigma', positive=True); cov = lambda ra, rb, d: sp.exp(-n*d)/(2*sg*n*ra*rb); b_ = a_*sp.exp(u)            # Route 2, f = (cylinder field)/r
check("P5 the inner leaf's mean given the outer is e^{-u(n-1)} f, and the outer's given the inner e^{-u(n+1)} f", sp.simplify(cov(a_, b_, u)/cov(b_, b_, 0) - sp.exp(-u*(n - 1))) == 0 and sp.simplify(cov(a_, b_, u)/cov(a_, a_, 0) - sp.exp(-u*(n + 1))) == 0)
r = .6; N = 200000; z = np.zeros((N, 4)); z[:, 0] = r                    # walk on spheres to the unit S^3
for _ in range(400):
    d = 1 - np.linalg.norm(z, axis=1); live = d > 1e-5
    if not live.any(): break
    g = rng.normal(size=(live.sum(), 4)); z[live] += g/np.linalg.norm(g, axis=1)[:, None]*d[live][:, None]
cs = z[:, 0]/np.linalg.norm(z, axis=1); ang = np.arccos(cs); m = [(np.sin(k*ang)/np.sin(ang)).mean() for k in (2, 3, 4)]; e = [(np.sin(k*ang)/np.sin(ang)).std()/N**.5 for k in (2, 3, 4)]
check("P6 where E^4's random walk first meets the outer leaf is T_u of a node", all(abs(mm - k*r**(k - 1)) < 4*ee for mm, ee, k in zip(m, e, (2, 3, 4))), [round(float(v), 4) for v in m])
# C1: on S^3 the turned kernel of cos(uB) acts on zonal g as (g(c+u) sin(c+u) + g(c-u) sin(c-u))/2 sin c: a shell at c = u, nothing inside or outside
g = lambda c: np.exp(-(c/.05)**2); uu = .9; modes = np.arange(1, 400); an = np.array([I(g(c)*Y(k)) for k in modes]); at = lambda c0: sum(ak*math.cos(k*uu)*math.sin(k*c0)/math.sin(c0) for ak, k in zip(an, modes))
edge = .9 + .05/2**.5                                                    # the shell changes sign at its centre and peaks half a width out
check("C1 control: turned, a flash at 0 is a shell about 0.9 and nothing else", abs(at(edge)) > 1e-2 and max(abs(at(.6)), abs(at(1.3))) < 1e-4*abs(at(edge)), f"{at(edge):.4f}; {at(.6):.1e}, {at(1.3):.1e}")
z_ls, D_c, r_d = 1090, 13900., 147.; a0 = 3e3/.7/math.sqrt(.0023); nring = 2*math.pi*a0/r_d       # Mpc; |Omega_k| < 0.0023 (row 31), so the leaf is at least this big
lamb = lambda n_, u_: math.sin(n_*u_)/(n_*math.sin(u_)); check("P7 the mean over a sphere of radius u keeps the light cone, is not the identity, and does not compose", abs(lamb(2, .4) - 1) > .05 and abs(lamb(2, .4)**2 - lamb(2, .8)) > .05, f"{lamb(2, .4)**2:.4f} against {lamb(2, .8):.4f}")
check("C2 control: the lowest shape mode down by a million, the acoustic ring by far more, and both are seen", (z_ls + 1)**2 > 1e6 and nring > 1e3, f"n >= {nring:.0f}: 10^-{(nring - 1)*math.log10(z_ls + 1):.0f}")
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
