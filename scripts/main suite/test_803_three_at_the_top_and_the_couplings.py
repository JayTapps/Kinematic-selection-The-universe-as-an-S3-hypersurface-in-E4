"""test_803_three_at_the_top_and_the_couplings: Opus 5.6's `o72a_three_at_the_top_and_the_couplings.py` for note `o72` (working docs/current/opus_5.6_december_work/), promoted unchanged as the test canon cites.

o72a: AI Studio's two threads (30 December), checked, and one step further on each.

P1  The naive Hurwitz Dirac operator has 72 zeros in five orbits, 1 + 12 + 32 + 24 + 3, with Wilson masses 0, 4, 4.5, 4.667, 5.333 and chirality sum 0.
P2  Flip the Wilson term's sign and put M0 between 4.667 and 5.333: exactly the three at the top are light, one handedness, equal speed. So counting alone does not
    exclude them.
P3  Positivity does. Through a leaf across a Hurwitz unit, the ordinary fermion's reflected form is positive. For the top three, the one near p = 0 and the two near
    p = (pi, pi, pi) need opposite signs on the half layers, so no reflection serves all three, at any M0 in the window.
P4  The triangle action is twice F^2/4, so beta = N/g^2.
P5  Matter loops cannot make the couplings: one charged Dirac field gives 1/e^2 = 0.0231 at the wall, with the continuum's log slope. Three generations give
    1/alpha_3 = 0.87 where 54.6 is needed.
P6  A charge's field with every mode under the wall peaks at 0.191 e Lambda^2/2 pi^2, so u < sigma holds for alpha below about 10.8. alpha < 1/2 pi reads the uncut field.
P7  Cell 10.3: 3(B - L) = 3 - 2p = -2(p - 3/2) for p filled leaf directions, odd because the leaf has three. A full turn of all three together is exp(2 pi i 3/2) = -1.
"""
import sys, itertools
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
F = []
def check(n, ok, i=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {n} :: {i}", flush=True)
    if not ok: F.append(n)
U = [s*np.eye(4)[i] for i in range(4) for s in (1, -1)] + [np.array(s)/2 for s in itertools.product((1, -1), repeat=4)]; U = np.array(U)
D = np.linalg.inv(np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [.5, .5, .5, .5]])).T
P = lambda k: (U*np.sin(U@k)[:, None]).sum(0); J = lambda k: (U.T*np.cos(U@k))@U; W = lambda k: np.sum(1 - np.cos(U@k))/6
def red(k):
    c = np.linalg.solve(D.T, k/(2*np.pi)); c = c - np.floor(c + 1e-7); c[c > 1 - 1e-6] = 0; return tuple(np.round(c, 5) + 0.0)
rng = np.random.default_rng(1); Z = {}
for _ in range(30000):
    k = 2*np.pi*(D.T@rng.random(4)); ok = False
    for _ in range(40):
        p = P(k)
        if np.abs(p).max() < 1e-12: ok = True; break
        try: k = k - np.linalg.solve(J(k), p)
        except np.linalg.LinAlgError: break
    if ok and abs(np.linalg.det(J(k))) > 1e-6: Z.setdefault(red(k), k)
orb = {}
for k in Z.values(): orb.setdefault((round(W(k), 4), int(np.sign(np.linalg.det(J(k))))), []).append(k)
got = sorted((w, len(v), ch) for (w, ch), v in orb.items())
check("P1 72 zeros in five orbits", got == [(0.0, 1, 1), (4.0, 12, -1), (4.5, 32, 1), (4.6667, 24, -1), (5.3333, 3, 1)], str(got) + f"; chirality sum {sum(n*c for _, n, c in got)}")
top = [v for (w, c), v in orb.items() if abs(w - 5.3333) < 1e-3][0]; sp = [np.linalg.eigvalsh(J(k)/6) for k in top]
check("P2 with the sign flipped exactly the top three are light", sum(n for w, n, c in got if w > 5) == 3 and all(np.allclose(s, -1/3) for s in sp), "speeds all -1/3 in every direction, chirality +1 each")
# gamma matrices, axis 0 the advance
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)]
G = np.array([np.kron(s[0], np.eye(2))] + [np.kron(s[1], a) for a in s])
def form(p, M0, topw, twist, sign, n=16384, Ls=(1, 2, 3, 4)):
    k0 = 4*np.pi*(np.arange(n) + .5)/n; k = np.column_stack([k0, np.tile(p, (n, 1))]); a = np.einsum('ua,nu->na', U, np.sin(k@U.T))/6; w = np.sum(1 - np.cos(k@U.T), 1)/6
    m = (M0 - w) if topw else (w - M0); E = np.sqrt((a**2).sum(1) + m*m); pr = 0.5*np.eye(4)[None] - 0.5j*np.einsum('na,aij->nij', a, G)/(E + m)[:, None, None]
    T = {t: np.einsum('n,nij->ij', np.exp(1j*k0*t/2), pr)/n for t in range(2, 2*max(Ls) + 1)}
    R = np.block([[sign*((-1)**t if twist else 1)*T[t + u]@G[0] for u in Ls] for t in Ls]); e = np.linalg.eigvalsh((R + R.conj().T)/2); return int((e < -1e-6*abs(e).max()).sum())
near0 = [(.3, .2, .1), (.05, .03, .02)]; nearpi = [(np.pi + .3, np.pi + .2, np.pi + .1), (np.pi + .05, np.pi + .03, np.pi + .02)]
okc = all(form(p, m, False, False, 1) == 0 for m in (.2, .5) for p in near0 + nearpi + [(1., .6, .2)])
res = {}
for M0 in (4.70, 4.85, 5.0, 5.15, 5.25, 5.32):
    res[M0] = [(sum(form(p, M0, True, t, g) for p in near0), sum(form(p, M0, True, t, g) for p in nearpi)) for t in (False, True) for g in (1, -1)]
none = all(all(a + b > 0 for a, b in v) for v in res.values()); split = any(a == 0 for a, b in res[5.32]) and any(b == 0 for a, b in res[5.32])
check("P3 the ordinary fermion is positive, and no reflection serves all three at the top", okc and none and split, "at M0 = 5.32, negative directions (near 0, near pi) over the four sign choices: " + str(res[5.32]))
tri = {tuple(sorted([tuple(a), tuple(b)])) for a in U for b in U if abs(a@b - .5) < 1e-9}; A = rng.normal(size=(4, 4)); A = A - A.T
r = sum(0.5*(0.5*np.array(a)@A@np.array(b))**2 for a, b in tri)/3/0.5/((A**2).sum()/4)
check("P4 the triangle action is twice F^2/4", len(tri) == 96 and abs(r - 2) < 1e-12, f"96 at a vertex, 32 per site, ratio {r:.12f}")
def induced(p, N=20):
    x = (np.arange(N) + .5)/N; ks = 2*np.pi*np.array(np.meshgrid(x, x, x, x, indexing='ij')).reshape(4, -1).T@D
    pv = np.array([0, p, 0, 0.]); h = np.array([(np.einsum('a,aij->ij', u, G) - np.eye(4))/6 for u in U]); sc = np.sinc(U@pv/2/np.pi)*U[:, 2]; tot = 0
    inv = lambda k: np.linalg.inv(np.einsum('nu,uij->nij', np.exp(1j*k@U.T), h) + 4*np.eye(4))
    for b in np.array_split(ks, max(1, len(ks)//40000)):
        g1, g2 = inv(b), inv(b + pv); ph = np.exp(1j*(b + pv/2)@U.T); V = np.einsum('nu,uij->nij', ph*(1j*sc), h); V2 = np.einsum('nu,uij->nij', np.exp(1j*b@U.T)*(-sc**2), h)
        tot += (np.einsum('nij,njk,nkl,nli->', g2, V, g1, V, optimize=True) - np.einsum('nij,nji->', g1, V2)).real
    return tot/len(ks)/p**2/0.5
v = [induced(p) for p in (1.0, 2.0)]; slope = (v[0] - v[1])/np.log(2); a3 = 4*np.pi*3*v[0]
check("P5 matter loops cannot make the couplings", abs(slope/(1/(6*np.pi**2)) - 1) < 0.05 and a3 < 1, f"1/e^2 at the wall {v[0]:.4f}, slope {slope:.4f} against {1/(6*np.pi**2):.4f}; 1/alpha_3 = {a3:.2f} against 54.6")
j1 = lambda z: np.sin(z)/z**2 - np.cos(z)/z if z > 1e-4 else z/3
m = minimize_scalar(lambda x: -quad(lambda t: t*j1(t*x), 0, 1, limit=200)[0], bounds=(.5, 6), method='bounded')
check("P6 a walled charge stays under the ceiling up to a coupling of about ten", 10 < np.pi/(8*m.fun**2) < 11.5, f"peak {-m.fun:.4f} at Lambda r = {m.x:.2f}, alpha < {np.pi/(8*m.fun**2):.2f}; the uncut field at 1/Lambda would say {1/(2*np.pi):.3f}")
B = [3 - 2*p for p in range(4)]; turn = [np.exp(2j*np.pi*(p - 1.5)) for p in range(4)]
check("P7 three leaf directions make 3(B-L) odd and a full turn minus one", all(b % 2 for b in B) and np.allclose(turn, -1) and not any((2 - 2*p) % 2 for p in range(3)), f"3(B-L) = {B}; with two leaf directions it would be {[2 - 2*p for p in range(3)]}")
print("ALL PASS" if not F else F); sys.exit(bool(F))
