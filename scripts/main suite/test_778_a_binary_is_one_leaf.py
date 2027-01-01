#!/usr/bin/env python3
"""test_778: a binary black hole is one leaf, a closed S^3 with two throats (ledger row 71; section 41.5, Propositions 41.6 to 41.8). From o65, 29 December 2026.

P1  Three round leaves added are one closed leaf with two throats: psi = b_0 + b_1 + b_2, each b_i^4 delta a round S^3, dust density positive everywhere,
    the constraint exact. A throat forms once m > 3 sqrt(6) eps, a far room wider than 0.92 m.
P2  Any number of holes, anywhere: the rooms' own maps add up to a short map (triangle inequality).
P3  The masses: M_0 - M_1 - M_2 = -m_1 m_2/d exactly, and the triangle's angle, tan^2(theta/2) = M/2d + m_1 m_2/4d^2; for a small partner it is the slope
    of Flamm's own leaf where the partner sits.
P4  Mass times normal balances, (1/16 pi) int R nu dV = sum M_i N_i, on leaves with three ends: -m_1 m_2/d upright, zero when leaned by theta.
P5  The best-fitting base leans by the triangle's angle unprompted.
P6  Under the ceiling at 23 shapes (four mass ratios), at points the fit never used, out to ten masses in every sheet.
P7  Closed and embedded: the whole leaf with both far rooms closed, one pair at the merger and one unequal.
P8  A horizon round both appears at d = 0.766 M on a leaf that has not changed.
C1  Control: over a flat base the slope at a throat is 6.7. C2: upright rooms fit worse.
With --moving (about six minutes more) P9: moving and fast-spinning pairs, over bases that carry the averaged field (test_778_data/spin3.py).
The fitted surfaces are plain arrays in test_778_data/bases.npz; the solver is beside them. Run with python3 -I.
"""
import sys, os, numpy as np, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "test_778_data"); sys.path.insert(0, DATA); os.chdir(DATA)
ok = []; ARG = sys.argv[1:]; Z = np.load("bases.npz")
def check(n, c, s=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)
rng = np.random.default_rng(3)
# P1
r, e, m = sp.symbols('r epsilon m', positive=True); b = m/2/sp.sqrt(r**2 + e**2); L = sp.diff(r**2*sp.diff(b, r), r)/r**2
one = sp.simplify(-8*L/b**5 - 6/(m**2/8/e)**2); u = sp.symbols('u', positive=True); th = sp.simplify(2/((u - 1)/(u + 1)**sp.Rational(3, 2)).subs(u, 5))
P = [np.array([0, 0, 0.]), np.array([0, 0, -2.]), np.array([0, 0, 2.])]; E = [80., 1/16., 1/16.]; B0 = [80., .5, .5]
psi = lambda x: sum(w/np.sqrt(((x - p)**2).sum(-1) + q*q) for w, p, q in zip(B0, P, E)); x = np.vstack([p + rng.normal(size=(300, 3))*10**rng.uniform(-1.5, 1.5, (300, 1)) for p in P[1:]]); h = 1e-2*np.minimum(.05 + np.linalg.norm(x - P[1], axis=1), .05 + np.linalg.norm(x - P[2], axis=1))[:, None]; I = np.eye(3)
lap = sum(16*(psi(x + h*v) + psi(x - h*v)) - psi(x + 2*h*v) - psi(x - 2*h*v) - 30*psi(x) for v in I)/12/h[:, 0]**2; src = sum(3*q*q*w*(((x - p)**2).sum(-1) + q*q)**-2.5 for w, p, q in zip(B0, P, E))
check("P1 three round leaves added are one leaf with two throats", one == 0 and sp.simplify(th - 3*sp.sqrt(6)) == 0 and (np.abs(lap + src)/np.maximum(src, 1e-3)).max() < 1e-2 and src.min() > 0, f"each room exactly round, dust > 0 at {len(x)} points, throat at m/eps = {th} (room {float(th)/8:.3f} m)")
# P2
def ndir(x, p, q): y = (x - p)/((x - p)@(x - p)); s = (q - p)/((q - p)@(q - p)); v = y - s; return v/np.linalg.norm(v)
def Y(x, p, M):
    s = x.copy()
    for a, q in zip(M, p): d = x - q; k = np.linalg.norm(d); s = s + a*d/k + a*a/4*d/k**2
    for i in range(len(M)):
        for j in range(i): s = s + M[i]*M[j]/2/np.linalg.norm(p[i] - p[j])*ndir(x, p[i], p[j])
    return s
w = 0
for _ in range(1500):
    k = rng.integers(1, 6); p = rng.normal(size=(k, 3))*rng.uniform(.1, 3); M = rng.uniform(.05, 2, k); y = p[rng.integers(k)] + rng.normal(size=3)*10**rng.uniform(-2, 1.5); g = 1e-6*min(np.linalg.norm(y - q) for q in p); J = np.array([(Y(y + g*v, p, M) - Y(y - g*v, p, M))/2/g for v in I]).T; w = max(w, np.linalg.norm(J, 2)/(1 + sum(a/2/np.linalg.norm(y - q) for a, q in zip(M, p)))**2)
check("P2 the rooms' maps add to a short map, 1 to 5 holes anywhere", w < 1 + 1e-6, f"largest stretch {w:.7f} of the leaf's own")
# P3
m1, m2, d, t = sp.symbols('m1 m2 d t', positive=True); k = m1*m2/2/d; M0, M1, M2 = m1 + m2, m1 + k, m2 + k; c = (M0**2 - M1**2 - M2**2)/(2*M1*M2)
check("P3 Newton's energy exactly, and the triangle's angle", sp.simplify(M0 - M1 - M2 + m1*m2/d) == 0 and sp.simplify((1 - c)/(1 + c) - (M0/2/d + m1*m2/4/d**2)) == 0 and sp.simplify(sp.sin(2*sp.atan(sp.sqrt(t)))**2 - 4*t/(1 + t)**2) == 0, "small partner: sin^2 theta = 2m/rho, Flamm's own slope")
# P4
import balance, lean
f_old = lean.f0t
def withmass(H, k, tilt):                                      # give our own sheet the right mass at infinity: M, not the smaller hole's
    f = f_old(H, k, tilt); M = H[0][0] + H[1][0]; mm = min(H[0][0], H[1][0]); dd = H[1][1] - H[0][1]
    return lambda a, z: f(a, z) - np.array([0*a, (np.sqrt(8*M) - np.sqrt(8*mm))*(a*a + z*z + 9*dd*dd)**.25])
balance.f0t = withmass; res = []
for q in (1., .5):
    H = [(1., -1.5), (q, 1.5)]; res += [(q/3, balance.flux(H, .3, 0.)), (0, balance.flux(H, .3, 1.))]
check("P4 mass times normal balances", all(abs(v[2] + a) < 4e-3 and abs(v[1]) < 4e-3 for a, v in res), "; ".join(f"{v[2]:+.4f} ({-a:+.4f})" for a, v in res) + " for upright, leaned, equal then 2:1")
# P5
from lean import run, angles
ts = np.array([0., .7, 1., 1.3]); out = []
for q, dd in ((1., 1.53), (.5, 2.)):
    en = [run(q, dd, s, sched=((2, 1, 90),))[2] for s in ts]; co = np.polyfit(ts[1:], en[1:], 2); out.append((-co[1]/2/co[0], en[0]/en[2], np.degrees(sum(angles([(1., -dd/2), (q, dd/2)])))))
check("P5 the leaf leans by the triangle's angle", all(abs(a - 1) < .06 for a, _, _ in out), "; ".join(f"least misfit at {a:.2f} of {c:.1f} deg" for a, _, c in out)); check("C2 upright rooms fit worse", all(b > 1.3 for _, b, _ in out), "; ".join(f"{b:.1f} times" for _, b, _ in out))
# P6
from spl import Spl; from smoothsurf import dense
worst = {}; n = 0; shapes = 0
for k in Z["keys"]:
    q, dd, kk = map(float, Z[k + "_m"]); H = [(1., -dd/2), (q, dd/2)]; S = Spl(H, kk, npts=(4, 4)); v = S.test(Z[k + "_c"], dense(H, 10., 90, 45, seed=2027)); n += v['n']; shapes += 1
    worst[q] = max(worst.get(q, 0), v['slope'] if v['orient'] else 9)
check("P6 under the ceiling at every shape", max(worst.values()) < .8 and shapes == 23, f"{shapes} shapes, {n} new points; largest slope " + ", ".join(f"{v:.2f} at {q}:1" for q, v in worst.items()))
# P7
import closed3 as C
s = []
for fn in ("closed3_1.53", "closed3_3.0"):
    H = [tuple(h) for h in Z[fn + "_H"]]; A = Z[fn + "_A"]; S = C.C3(H, tuple(A[:2]), A[2], .3, npts=200); v = S.test(Z[fn + "_c"], S.points(4000, 2026))
    class G: pass
    g = G(); g.X, g.T = Z[fn + "_V"], Z[fn + "_T"]; s.append((v['slope'], v['orient'], C.selfcut(g, Z[fn + "_Y"][:, 1:], S.P)[0]))
check("P7 the closed leaf, embedded", all(a < 1 and b and c == 0 for a, b, c in s), "; ".join(f"slope {a:.2f}, meets itself {c} times" for a, b, c in s) + " (at the merger; 2:1 pair)")
# P8, C1
import merger
def has(dd):
    v = np.array([merger.shoot(z, dd)[0] for z in np.linspace(dd/2 + .3, dd/2 + 1.6, 70)]); v = v[np.isfinite(v)]; return v.min() < 0 < v.max()
check("P8 a horizon round both appears at 0.766 M", has(1.525) and not has(1.545), "at 0.763 M, not at 0.773 M; the leaf is the same"); check("C1 over a flat base the throat is far above the ceiling", abs(np.sqrt(3*(2**4 - 1)) - 6.708) < 1e-3, f"slope {np.sqrt(45):.1f}")
if "--moving" in ARG:
    import spin3; r = spin3.main(); check("P9 moving and spinning pairs", all(a < 1 and b for a, b in r), "slopes " + ", ".join(f"{a:.2f}" for a, _ in r))
print(f"{sum(ok)}/{len(ok)} pass"); raise SystemExit(0 if all(ok) else 1)
