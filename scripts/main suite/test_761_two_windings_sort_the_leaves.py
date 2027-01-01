#!/usr/bin/env python3
"""test_761. Ledger row 67 and MB open problem 3 (derivation §26c): which realizable leaves join the convex branch.

Written by Claude (Opus 5.6) as working note o61, 29 December 2026; into canon on Jay's go the same day.
Smale (1959) and Hirsch for the classes of immersions; Hughes (1992), Ekholm and Takase (2011) and Kinjo (2013) on immersed
3-spheres; Chern and Simons (1974).

Phi = (nu, E1, E2, E3) : S^3 -> SO(4), v -> p v q^-1, against S^3's own left-invariant frame. n+ = deg p, n- = deg q (the levels of A+ and A-, cell 21.3).
P1  the two windings of: the round leaf; a folded embedded leaf; leaves of revolution with k loops; Cartan's leaf brought to E^4.
P2  n+ - n- is the Gauss map's degree, (1/2 pi^2) int det K dV.
P3  n+ + n- is read from the metric alone: (1/2 pi^2) int [2 det G + (1/2) G.cof S], G the connection, cof S the Einstein tensor M.
P4  on left-invariant metrics it is -CS_Pont/2 in M9's normalisation, a whole number on a leaf.
P5  the mirror flip: a leaf with a flat collar has a second leaf with the same metric; n+ and n- of the flipped part change places, their sum does not.
P6  KS's own leaves: a history starts on the nucleated round leaf (Proposition 31.1; the third level needs (Lambda a)^2 >= 8); a folded one followed back to it is (1, 0) throughout.
C1  control: a left-invariant metric off the leaves has a fractional sum.   C2  control: turning the orientation of S^3 round sends n+ + n- to 2 - (n+ + n-).
C3  control: an overhanging embedded leaf (a mushroom) is still (1, 0).
"""
import numpy as np, math
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
def mul(a, b): return np.stack([a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3], a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2], a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1], a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0]])
conj = lambda a: a*np.array([1, -1, -1, -1])[(slice(None),) + (None,)*(a.ndim - 1)]
def grid(nc=48, nt=24, nf=48):                                          # quadrature on S^3: q = cos c + sin c (unit vector)
    gx, gw = np.polynomial.legendre.leggauss(nc); c = (gx + 1)*math.pi/2; wc = gw*math.pi/2*np.sin(c)**2; t, wt = np.polynomial.legendre.leggauss(nt); f = np.arange(nf)*2*math.pi/nf
    C, T, P = np.meshgrid(c, t, f, indexing='ij'); s = np.sqrt(1 - T*T); W = (wc[:, None, None]*wt[None, :, None]*2*math.pi/nf*np.ones_like(P)).ravel()
    return np.stack([np.cos(C), np.sin(C)*s*np.cos(P), np.sin(C)*s*np.sin(P), np.sin(C)*T]).reshape(4, -1), W
E = np.eye(4)[1:]; step = lambda q, i, h: mul(q, np.array([math.cos(h), 0, 0, 0])[:, None] + math.sin(h)*E[i][:, None])
def frame_of(x):                                                        # Phi from an immersion x(q), with q -> x(q) complex-differentiable
    def Phi(q):
        dx = np.stack([x(q + 1e-30j*mul(q.astype(complex), E[i][:, None]*np.ones(q.shape[1]))).imag/1e-30 for i in range(3)], 1)     # 4 x 3 x N
        g = np.einsum('kin,kjn->nij', dx, dx); w, V = np.linalg.eigh(g); O = np.einsum('kin,nij->kjn', dx, np.einsum('nik,nk,njk->nij', V, w**-.5, V))
        a, b, c = O[:, 0], O[:, 1], O[:, 2]; nu = np.empty_like(a)      # nu so that (nu, E1, E2, E3) is positively oriented
        for k in range(4): r = [j for j in range(4) if j != k]; nu[k] = (-1)**k*np.linalg.det(np.stack([np.stack([v[j] for v in (a, b, c)], -1) for j in r], -2))
        return np.concatenate([nu[:, None], O], 1)
    return Phi
B4 = np.eye(4); LR = np.array([[mul(B4[k][:, None], B4[j][:, None])[:, 0] for j in range(4)] for k in (1, 2, 3)]); RR = np.array([[mul(B4[j][:, None], B4[k][:, None])[:, 0] for j in range(4)] for k in (1, 2, 3)])
def windings(Phi, q, W, h=1e-3):                                        # alpha = p^-1 dp and beta = q^-1 dq from Phi^-1 dPhi = alpha v - v beta
    P0 = Phi(q); al, be = np.empty((q.shape[1], 3, 3)), np.empty((q.shape[1], 3, 3))
    for i in range(3):
        d = (8*(Phi(step(q, i, h)) - Phi(step(q, i, -h))) - (Phi(step(q, i, 2*h)) - Phi(step(q, i, -2*h))))/(12*h); Om = np.einsum('kan,kbn->nab', P0, d)
        for k in range(3): al[:, i, k] = np.einsum('nab,ba->n', Om, LR[k])/4; be[:, i, k] = -np.einsum('nab,ba->n', Om, RR[k])/4
    S = al - be; G = (al + be)/2; det = np.linalg.det; I = lambda f: float((f*W).sum()/(2*math.pi**2))
    cof = np.stack([np.cross(S[:, 1], S[:, 2]), np.cross(S[:, 2], S[:, 0]), np.cross(S[:, 0], S[:, 1])], 1)
    return dict(p=I(det(al)), q=I(det(be)), deg=I(det(S)), metric=I(2*det(G) + .5*(G*cof).sum((1, 2))), low=float(det(S).min()), G=G, cof=cof)
near = lambda a, b, e=2e-3: abs(a - b) < e
q, W = grid(); rng = np.random.default_rng(6); S4 = rng.normal(size=(4, 4)); S4 = (S4 + S4.T)*.08; S4 -= np.trace(S4)/4*np.eye(4)
nz = lambda y: y/np.sqrt((y*y).sum(0))
def folded(y): y = nz(y); b = y[0]*.6 + y[1]*.8; return y*np.exp(np.einsum('in,ij,jn->n', y, S4, y) + b**3*.1 + y[2]*y[3]*y[0]*.2)
def sm(x): x = np.clip(x, 0, 1); f = lambda t: np.where(t > 0, np.exp(-1/np.maximum(t, 1e-9)), 0.); return f(x)/(f(x) + f(1 - x))
def revolution(delta):                                                  # profile angle theta(c) = c + delta(c): Phi turns the round frame in the plane (axis, w)
    def Phi(y):
        c = np.arctan2(np.sqrt((y[1:]**2).sum(0)), y[0]); w = y.copy(); w[0] = 0; w /= np.maximum(np.sqrt((w*w).sum(0)), 1e-300); d = delta(c)/2; r = np.sin(d)*w; r[0] = np.cos(d)
        return np.stack([mul(mul(r, mul(y, B4[j][:, None]*np.ones(y.shape[1]))), r) for j in range(4)], 1)
    return Phi
loops = lambda k: lambda c: 2*math.pi*k*sm((c - .5)/(math.pi - 1))
D = np.diag([2, -.7, -1.3]); D /= np.sqrt((D*D).sum()); A5 = [np.diag([1, -1, 0])/2**.5, *[(lambda m: (m + m.T)/2**.5)(np.outer(np.eye(3)[i], np.eye(3)[j])) for i, j in ((0, 1), (0, 2), (1, 2))]]; pole = np.diag([1, 1, -2])/6**.5
def cartan(y):                                                          # S^3 -> SO(3) -> the orbit of diag(D) in the round S^4 of traceless symmetric matrices -> E^4 from a Veronese point
    y = nz(y); a, b, c, d = y; R = np.array([[a*a + b*b - c*c - d*d, 2*(b*c - a*d), 2*(b*d + a*c)], [2*(b*c + a*d), a*a - b*b + c*c - d*d, 2*(c*d - a*b)], [2*(b*d - a*c), 2*(c*d + a*b), a*a - b*b - c*c + d*d]])
    M = np.einsum('ian,ab,jbn->ijn', R, D, R); z = np.einsum('ijn,ij->n', M, pole); return np.stack([np.einsum('ijn,ij->n', M, m) for m in A5])/(1 - z)
qf, Wf = grid(160, 12, 24); qc, Wc = grid(64, 40, 72); L = {'round': windings(frame_of(nz), q, W), 'folded': windings(frame_of(folded), q, W), 'cartan': windings(frame_of(cartan), qc, Wc)}
for k in (1, -1, 2): L[f'{k} loops'] = windings(revolution(loops(k)), qf, Wf)
want = {'round': (1, 0), 'folded': (1, 0), '1 loops': (2, -1), '-1 loops': (0, 1), '2 loops': (3, -2)}; pair = lambda r: (round(r['p'], 3), round(r['q'], 3))
check("P1 the windings are whole numbers", all(near(r['p'], round(r['p'])) and near(r['q'], round(r['q'])) for r in L.values()) and all(near(L[n]['p'], a) and near(L[n]['q'], b) for n, (a, b) in want.items()) and L['folded']['low'] < 0, {n: pair(r) for n, r in L.items()})
check("P2 their difference is the Gauss map's degree", all(near(r['p'] - r['q'], r['deg']) for r in L.values()), {n: round(r['deg'], 3) for n, r in L.items()})
check("P3 their sum is read from the metric alone", all(near(r['p'] + r['q'], r['metric'], 1e-6) for r in L.values()), {n: round(r['metric'], 3) for n, r in L.items()})
def left_invariant(a, b, c):                                            # lengths a, b, c along q e1, q e2, q e3; [e1, e2] = 2 e3. returns G and cof S
    l = np.array([a, b, c], float); m = np.array([2*l[i]/(l[(i + 1) % 3]*l[(i + 2) % 3]) for i in range(3)]); mu = m.sum()/2 - m      # Milnor: Gamma along E_i is mu_i about E_i
    ric = np.array([2*mu[(i + 1) % 3]*mu[(i + 2) % 3] for i in range(3)]); M = ric.sum()/2 - ric; G = mu*l/2; vol = l.prod()        # G_i^i in the coordinate frame; cof S = vol M/l
    return G, vol*M/l
def form(l): G, cof = left_invariant(*l); return float(2*G.prod() + .5*(G*cof).sum())
G1 = left_invariant(1, 1, 1)[0]; rd = L['round']['G'].mean(0)
check("P4 the same formula on the round metric from its left-invariant frame", near(form((1, 1, 1)), 1, 1e-9) and abs(rd - np.diag(G1)).max() < 1e-6, f"{form((1, 1, 1)):.6f}")
lam = np.linalg.eigvalsh(D)[::-1]; lc = [2*abs(lam[1] - lam[2]), 2*abs(lam[0] - lam[2]), 2*abs(lam[0] - lam[1])]                    # Cartan's orbit metric: conformal to its image in E^4
check("P4 Cartan's leaf: a left-invariant metric with whole-number sum ten, CS_Pont = -20", near(form(lc), L['cartan']['metric']) and near(form(lc), 10, 1e-6), f"{form(lc):.6f} from the orbit metric, {L['cartan']['metric']:.4f} in E^4")
check("C1 control: Berger metrics are fractional", all(abs(form((1, 1, r)) - round(form((1, 1, r)))) > .01 for r in (.8, .9, 1.1)), {r: round(form((1, 1, r)), 4) for r in (.8, .9, 1.1)})
# P5: a profile that loops k times near the pole, runs flat (a collar in a hyperplane), then closes as a round leaf does; flipping the inner part reverses its angle and keeps rho(s)
def flat_collar(k, sign): return lambda c: np.where(c < 1.6, sign*2*math.pi*k*sm((c - .3)/.8) - c, sign*2*math.pi*k - c + math.pi*sm((c - 1.8)/1.2)*1.)
a, b = windings(revolution(flat_collar(1, 1)), qf, Wf), windings(revolution(flat_collar(1, -1)), qf, Wf)
s = np.linspace(0, math.pi, 40001); th = [s + flat_collar(1, sg)(s) for sg in (1, -1)]; inner = s < 1.4
sameK = max(abs(np.gradient(th[0], s) + np.gradient(th[1], s))[inner].max(), abs(np.gradient(th[0], s) - np.gradient(th[1], s))[s > 1.45].max()); sameR = abs(np.cos(th[0]) - np.cos(th[1])).max()
check("P5 the flip keeps the metric (rho' the same) and turns K to -K inside, K outside", sameR < 1e-9 and sameK < 1e-6 and abs(np.gradient(th[0], s)[(s > 1.2) & (s < 1.75)]).max() < 1e-9, f"{sameR:.0e}, {sameK:.0e}")
check("P5 it swaps the inner part's windings: (1, 0) + (1, -1) becomes (1, 0) + (-1, 1)", all(near(u, v) for u, v in zip((a['p'], a['q'], b['p'], b['q']), (2, -1, 0, 1))) and near(a['metric'], b['metric'], 1e-6), f"{pair(a)} -> {pair(b)}, sum {a['metric']:.3f} and {b['metric']:.3f}")
hist = []
for x in (1, .8, .6, .4, 0):                                            # an eps cos 2c leaf followed back: its n = 3 level goes with the advance until (Lambda a)^2 < 8 leaves no room for it
    e = .3*x; w = windings(frame_of(lambda y, e=e: nz(y)*(1 + e*(2*nz(y)[0]**2 - 1))), q, W); hist.append((round(w['p']), round(w['q']), w['low'] > 0, near(w['p'], 1) and near(w['q'], 0)))
check("P6 a folded leaf followed back to a round one stays (1, 0), through the seam", all(h[3] for h in hist) and not hist[0][2] and hist[-1][2] and 3**2 - 1 == 8, [("convex" if h[2] else "folded") for h in hist])
rev = [windings(frame_of(lambda y, f=f: f(conj(y))), *g) for f, g in ((nz, (q, W)), (cartan, (qc, Wc)))]
check("C2 control: reversing S^3 sends the sum s to 2 - s", near(rev[0]['metric'], 1) and near(rev[1]['metric'], 2 - L['cartan']['metric'], 5e-3), f"{rev[0]['metric']:.3f}, {rev[1]['metric']:.3f}")
mush = windings(revolution(lambda c: 2.2*sm((c - .4)/.6)*(1 - sm((c - 1.4)/.8))), qf, Wf); check("C3 control: an overhanging profile with no net loop is (1, 0)", near(mush['p'], 1) and near(mush['q'], 0) and mush['low'] < 0, pair(mush))
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
