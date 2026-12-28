"""test_679: the two Kerr leaves at a fast horizon (ledger row 80). Claude, 16 December 2026.

Kerr = Schwarzschild + spin, read in E^4 with Schwarzschild's smooth leaf as the base (Jay, 15 December). Two leaves:
  the infalling leaf, Doran's proper-time slice (derivation §32), whose Schwarzschild base is the flat
    Painleve-Gullstrand leaf;
  the bridge, the Boyer-Lindquist slice (the rest spaces of the observers who do not rotate relative to infinity),
    whose Schwarzschild base is Flamm's leaf (W7's Einstein-Rosen bridge), with Smarr's horizon as its throat.
Through the throat r = r_+ + rho^2 (r_- = a^2/r_+, 2 M r_+ = r_+^2 + a^2) the bridge is
  h = 4 Sig/(rho^2 + r_+ - r_-) drho^2 + Sig dtheta^2 + A sin^2 theta/Sig dphi^2,  A = (r^2+a^2)^2 - a^2 Delta sin^2 theta.

P1 [exact] Doran's leaf restricted to r = r_+ is Smarr's horizon metric, Sig_+ dtheta^2 + (r_+^2+a^2)^2 sin^2/Sig_+ dphi^2,
   at every spin (as every cross-section of the horizon is).
P2 [numeric] Doran's leaf at its horizon: R and det M from its own Christoffel symbols match Theorems 32.3 and 32.4a
   (15 digits) for a/M = 1/2, sqrt3/2, 0.9, 0.998, 1, and det M < 0 at every one: the infalling leaf is outside the Gauss
   gate at every spin, and nothing in it changes at (sqrt3/2) M.
P3 [exact] The bridge's throat is totally geodesic (II = 0 at rho = 0), and the sectional curvature of its plane is
   Smarr's Gauss curvature K_S = (r_+^2 + a^2)(r_+^2 - 3a^2 cos^2 theta)/(r_+^2 + a^2 cos^2 theta)^3.
P4 [exact] At the throat M is diagonal: M_rhorho = K_S, M_phiphi = -K_S/2, tr M = R/2; so det M = (K_S^2/4)(K_S - R).
   R vanishes on the axis, so at the throat's poles det M = K_S^3/4 = (r_+^2 - 3a^2)^3/(4(r_+^2 + a^2)^6): the Gauss gate
   det M >= 0 holds there iff a <= (sqrt3/2) M. On the throat's equator R < K_S for every a < M, with R = K_S at a = M.
P5 [numeric] det M over the bridge (rho in (0, 6], 0 <= x < 1, 120000 points, r up to 38M): positive everywhere for
   a/M = 0.3, 0.6, 0.8, 0.85, 0.86, 0.866; negative only in a polar cap about the throat above (sqrt3/2) M (a/M = 0.8665,
   0.87, 0.9, 0.95, 0.99), the cap reaching lower latitudes as a grows; R >= 0 everywhere (the slice is maximal, R = |K|^2).
P6 [exact] The O(a^2) split about Flamm's embedding X = ((2M + rho^2) omega, sqrt(8M) rho): the l = 0 part is taken by the
   lift and a relabelling; in l = 2 the relabelling W2 = -(4M + rho^2)/(6 r^3), Z2 = -rho(5M + rho^2)/(6 r^3) and the lift
   U2 = -sqrt(2M)(4M + rho^2)/(2 r^(5/2)) along Flamm's normal (r = 2M + rho^2) take three of the four components, all
   regular through the throat; one function is left for the corrugation, a^2 c P2 drho^2 with
   c/g_rhorho = M(8M - 3r)/r^4: a^2/8M^2 at the throat, -3 M a^2/r^3 far out.
C1 [control, must vanish] A target made of a lift and a relabelling (random l = 2 profiles) leaves no content.
C2 [control, must not vanish] Adding a pure angular trace-free l = 2 piece to that target leaves content.
C3 [control, must differ] Over a flat base (K = 0) the lift drops out at first order, so the same split cannot absorb
   the l = 2 trace: the relabelling alone fails on the target where Flamm's lift succeeds.

[Re-posed after the first run, 16 December 2026. C1 failed as first written: sympy's simplify had written the control's
 target with cos 2theta, which the Legendre projection's substitution cos theta -> x missed, so the trace was projected
 wrongly. The projection now expands the trig functions first and asserts no theta is left. P6's target is polynomial in
 cos theta, and its content is unchanged. The claims are unchanged.]
"""
import sympy as sp, mpmath as mp, numpy as np
mp.mp.dps = 30
ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

rho, x, ph, th = sp.symbols('rho x phi theta', real=True)
r_, a, rp, M_ = sp.symbols('r a r_p M', positive=True)

def curvature(h, X, diagonal=False):
    hinv = sp.diag(*[1/h[i, i] for i in range(3)]) if diagonal else sp.simplify(h.inv())
    tidy = (lambda e: e) if diagonal else sp.simplify
    Gam = [[[tidy(sum(hinv[i, l]*(sp.diff(h[l, j], X[k]) + sp.diff(h[l, k], X[j]) - sp.diff(h[j, k], X[l])) for l in range(3))/2)
             for k in range(3)] for j in range(3)] for i in range(3)]
    def Riem(i, j, k, l):
        return (sp.diff(Gam[i][j][l], X[k]) - sp.diff(Gam[i][j][k], X[l])
                + sum(Gam[i][k][m]*Gam[m][j][l] - Gam[i][l][m]*Gam[m][j][k] for m in range(3)))
    Rc = sp.Matrix(3, 3, lambda j, l: sum(Riem(i, j, i, l) for i in range(3)))
    Rs = sum(hinv[i, j]*Rc[i, j] for i in range(3) for j in range(3))
    return Riem, Rs, -(hinv*(Rc - Rs*h/2))

# ---------------- P1 and P2: the infalling (Doran) leaf ----------------
def doran(Mv, av, rr=r_):
    Sig = rr**2 + av**2*x**2
    al = sp.sqrt(2*Mv*rr*(rr**2 + av**2))
    Aa = Sig/(rr**2 + av**2); B = -av*(1 - x**2)*al/Sig
    h = sp.zeros(3)
    h[0, 0] = Aa; h[0, 2] = h[2, 0] = Aa*B; h[2, 2] = Aa*B**2 + (rr**2 + av**2)*(1 - x**2); h[1, 1] = Sig/(1 - x**2)
    return h
Mof = (rp**2 + a**2)/(2*rp)
hd = doran(Mof, a)
Sigp = rp**2 + a**2*x**2
p1 = (sp.simplify(hd[2, 2].subs(r_, rp) - (rp**2 + a**2)**2*(1 - x**2)/Sigp) == 0
      and sp.simplify(hd[1, 1].subs(r_, rp) - Sigp/(1 - x**2)) == 0)
check("P1  the infalling leaf's section r = r_+ is Smarr's horizon metric at every spin", p1)

worst, alldet = 0, True
for av in (sp.Rational(1, 2), sp.sqrt(3)/2, sp.Rational(9, 10), sp.Rational(499, 500), sp.Integer(1)):
    rpv = 1 + sp.sqrt(1 - av**2)
    Riem, Rs, Mm = curvature(doran(sp.Integer(1), av), [r_, x, ph])
    for xv in (sp.Integer(0), sp.Rational(9, 10)):
        pt = {r_: rpv, x: xv}
        Sg = rpv**2 + av**2*xv**2
        Rn = mp.mpf(str(sp.N(Rs.subs(pt), 40)))
        Rth = mp.mpf(str(sp.N(2*av**2*rpv*(1 - 3*xv**2)/Sg**3, 40)))
        dM = mp.det(mp.matrix([[mp.mpf(str(sp.N(Mm[i, j].subs(pt), 40))) for j in range(3)] for i in range(3)]))
        dth = mp.mpf(str(sp.N(-av**6*rpv*(1 + xv**2)/(Sg**9*(rpv**2 + av**2))*(3*rpv**2*(rpv**2 + av**2)*(3 + xv**2)
                     + (4*rpv**4 + 9*rpv**2*av**2 + 9*av**4)*xv**2*(1 - xv**2)), 40)))
        worst = max(worst, abs(Rn - Rth)/abs(Rth), abs(dM - dth)/abs(dth))
        alldet &= dM < 0
check("P2  the infalling leaf at r_+: R, det M match Theorems 32.3, 32.4a, and det M < 0 at every spin",
      worst < 1e-15 and alldet, f"worst relative difference {mp.nstr(worst, 2)}")

# ---------------- P3 and P4: the bridge's throat ----------------
def bridge(a2, rpv):
    rm = a2/rpv; rr = rpv + rho**2
    Sig = rr**2 + a2*x**2
    A = (rr**2 + a2)**2 - a2*rho**2*(rho**2 + rpv - rm)*(1 - x**2)
    return sp.diag(4*Sig/(rho**2 + rpv - rm), Sig/(1 - x**2), A*(1 - x**2)/Sig)
a2 = sp.Symbol('a2', positive=True)
hb = bridge(a2, rp)
Riem, Rs, Mm = curvature(hb, [rho, x, ph], diagonal=True)
KS = (rp**2 + a2)*(rp**2 - 3*a2*x**2)/(rp**2 + a2*x**2)**3
sec0 = sp.simplify((Riem(1, 2, 1, 2)/hb[2, 2]).subs(rho, 0))
II = [sp.simplify((sp.diff(hb[i, i], rho)/(2*sp.sqrt(hb[0, 0]))).subs(rho, 0)) for i in (1, 2)]
check("P3  the bridge's throat is totally geodesic, and its plane's sectional curvature is Smarr's K_S",
      II == [0, 0] and sp.simplify(sec0 - KS) == 0, f"K_S = {sp.factor(KS)}")
M0 = [sp.simplify(Mm[i, i].subs(rho, 0)) for i in range(3)]
off0 = [sp.simplify(Mm[i, j].subs(rho, 0)) for i in range(3) for j in range(3) if i != j]
R0 = sp.simplify(Rs.subs(rho, 0))
det0 = sp.simplify(M0[0]*M0[1]*M0[2] - (KS**2/4)*(KS - R0))
pole = sp.factor(sp.simplify((M0[0]*M0[1]*M0[2]).subs(x, 1)))
eq_gap = sp.factor(sp.simplify((KS - R0).subs(x, 0)))          # K_S - R on the equator
ext = sp.simplify(eq_gap.subs({a2: 1, rp: 1}))
sub_ok = all(float(eq_gap.subs({a2: 1 - s**2, rp: 1 + s})) > 0 for s in (0.05, 0.3, 0.6, 0.9))
check("P4  at the throat M = diag(K_S, R/2 - K_S/2, -K_S/2), det M = (K_S^2/4)(K_S - R), det M(pole) = K_S^3/4",
      all(o == 0 for o in off0) and sp.simplify(M0[0] - KS) == 0 and sp.simplify(M0[2] + KS/2) == 0
      and sp.simplify(sum(M0) - R0/2) == 0 and det0 == 0 and sp.simplify(R0.subs(x, 1)) == 0
      and sp.simplify(pole + (3*a2 - rp**2)**3/(4*(a2 + rp**2)**6)) == 0 and ext == 0 and sub_ok,
      f"det M(pole) = {pole}; equator: K_S - R > 0 for a < M, = {ext} at a = M")

# ---------------- P5: the Gauss gate over the whole bridge ----------------
f = sp.lambdify((rho, x, a2, rp), [Mm[0, 0], Mm[1, 1], Mm[2, 2], Mm[0, 1], Mm[1, 0], Rs], 'numpy')
rhos = np.concatenate([np.linspace(1e-6, 1, 200), np.linspace(1, 6, 200)])
xs = np.linspace(0, 0.999999, 300)
P, Xg = np.meshgrid(rhos, xs, indexing='ij')
inside, outside, Rmin = [], [], 1.0
for av in (0.3, 0.6, 0.8, 0.85, 0.86, 0.866, 0.8665, 0.87, 0.9, 0.95, 0.99):
    A2 = av*av; RP = 1 + np.sqrt(1 - A2)
    m00, m11, m22, m01, m10, R = [np.broadcast_to(np.asarray(v, float), P.shape) for v in f(P, Xg, A2, RP)]
    det = (m00*m11 - m01*m10)*m22
    Rmin = min(Rmin, R.min())
    neg = det < 0
    if av < np.sqrt(3)/2:
        inside.append(not neg.any())
    else:
        outside.append((av, neg.any() and P[neg].min() < 1e-3 and Xg[neg].max() > 0.9999, Xg[neg].min()))
check("P5  the bridge is inside the Gauss gate everywhere for a <= (sqrt3/2)M; above, a polar cap of the throat leaves it",
      all(inside) and all(o[1] for o in outside) and all(o1[2] > o2[2] for o1, o2 in zip(outside, outside[1:])) and Rmin > -1e-10,
      "cap reaches |x| down to " + ", ".join(f"{o[2]:.3f} (a={o[0]})" for o in outside) + f"; min R = {Rmin:.1e}")

# ---------------- P6 and C1-C3: Kerr = Flamm + spin at O(a^2) ----------------
cth, sth = sp.cos(th), sp.sin(th)
rpK = M_ + sp.sqrt(M_**2 - a**2); rmK = M_ - sp.sqrt(M_**2 - a**2)
rK = rpK + rho**2
SigK = rK**2 + a**2*cth**2
AK = (rK**2 + a**2)**2 - a**2*rho**2*(rho**2 + rpK - rmK)*sth**2
hK = sp.diag(4*SigK/(rho**2 + rpK - rmK), SigK, AK*sth**2/SigK)
h0 = hK.subs(a, 0).applyfunc(sp.simplify)
h2 = hK.applyfunc(lambda e: sp.simplify(sp.diff(e, a, 2).subs(a, 0)/2))
om = sp.Matrix([sth*sp.cos(ph), sth*sp.sin(ph), cth])
r0 = 2*M_ + rho**2
crd = [rho, th, ph]
P2 = (3*cth**2 - 1)/2
U2, Z2, W2 = [sp.Function(n)(rho) for n in ('U2', 'Z2', 'W2')]
def deformation(Xb, normal):
    dX = [Xb.diff(v) for v in crd]
    dXp = (U2*P2)*normal + (Z2*P2)*dX[0] + (W2*sp.diff(P2, th))*dX[1]
    return sp.Matrix(3, 3, lambda i, j: sp.simplify(dX[i].dot(dXp.diff(crd[j])) + dX[j].dot(dXp.diff(crd[i])))), dX
Xf = sp.Matrix([*(r0*om), sp.sqrt(8*M_)*rho])
nuf = sp.Matrix([*(sp.sqrt(8*M_)*om), -2*rho])/sp.sqrt(8*M_ + 4*rho**2)
dg, dXf = deformation(Xf, nuf)
assert sp.simplify(sp.Matrix(3, 3, lambda i, j: dXf[i].dot(dXf[j])) - h0) == sp.zeros(3)
xx = sp.Symbol('xx')
def l2(e, kind):
    e = sp.simplify(e)
    if kind == 'scalar':
        ff = sp.simplify(sp.expand_trig(e).subs(cth, xx).subs(sth, sp.sqrt(1 - xx**2)))   # expand cos 2theta etc first
        assert not ff.has(th), ff
        return sp.simplify(sp.integrate(ff*sp.legendre(2, xx), (xx, -1, 1))*sp.Rational(5, 2))
    return sp.simplify(e/sth**2) if kind == 'D' else sp.simplify(e/sp.diff(P2, th))
def comps(m):
    return {'rr': (m[0, 0], 'scalar'), 'rt': (m[0, 1], 'rt'), 'T': ((m[1, 1] + m[2, 2]/sth**2)/2, 'scalar'),
            'D': ((m[1, 1] - m[2, 2]/sth**2)/2, 'D')}
def split(target, dgm, with_lift=True):
    T, Dg = comps(target), comps(dgm)
    t = {k: l2(*T[k]) for k in T}; d = {k: l2(*Dg[k]) for k in Dg}
    if not with_lift:
        d = {k: v.subs(U2, 0) for k, v in d.items()}
    W = sp.solve(sp.Eq(d['D'], t['D']), W2)[0]
    Z = sp.solve(sp.Eq(d['rt'].subs(W2, W).doit(), t['rt']), Z2)[0]
    if with_lift:
        U = sp.solve(sp.Eq(d['T'].subs({W2: W, Z2: Z}).doit(), t['T']), U2)[0]
        fit = d['rr'].subs(U2, U).subs(Z2, Z).subs(W2, W).doit()
        return sp.factor(sp.simplify(t['rr'] - fit)), (W, Z, U), None
    resid_T = sp.simplify(t['T'] - d['T'].subs({W2: W, Z2: Z}).doit())
    return None, (W, Z), resid_T
content, (W, Z, U), _ = split(h2, dg)
rel = sp.factor(sp.simplify(content/h0[0, 0]))
rel_r = sp.factor(sp.simplify(rel.subs(rho, sp.sqrt(r_ - 2*M_))))
check("P6  Kerr = Flamm + spin at O(a^2): relabelling and lift take three l = 2 components; one function is left",
      sp.simplify(rel_r - M_*(8*M_ - 3*r_)/r_**4) == 0
      and sp.simplify(W - (-(4*M_ + rho**2)/(6*r0**3))) == 0
      and sp.simplify(Z.doit() - (-rho*(5*M_ + rho**2)/(6*r0**3))) == 0
      and sp.simplify(U.doit() + sp.sqrt(2*M_)*(4*M_ + rho**2)/(2*r0**sp.Rational(5, 2))) == 0,
      f"content/g_rhorho = {rel_r}: {sp.simplify(rel_r.subs(r_, 2*M_))} at the throat, "
      f"{sp.limit(rel_r*r_**3, r_, sp.oo)}/r^3 far out")
# C1: a lift-plus-relabelling target leaves nothing; C2: adding a trace-free l = 2 piece leaves something
prof = {U2: sp.exp(-rho**2)*rho**2, Z2: rho/(1 + rho**2), W2: 1/(3 + rho**2)}
fake = dg.subs(prof).doit().applyfunc(sp.simplify)
c1, _, _ = split(fake, dg)
tf = sp.zeros(3); tf[1, 1] = sth**2/(1 + rho**2); tf[2, 2] = -sth**4/(1 + rho**2)     # angular trace-free, l = 2
c2, _, _ = split(fake + tf, dg)
check("C1  [control] a target made of a lift and a relabelling leaves no content", sp.simplify(c1) == 0)
check("C2  [control] adding an angular trace-free l = 2 piece leaves content", sp.simplify(c2) != 0, f"content {sp.factor(c2)}")
# C3: without the lift (a flat base has K = 0) the relabelling alone cannot take the l = 2 trace
_, _, residT = split(h2, dg, with_lift=False)
check("C3  [control] without the lift the l = 2 trace is not absorbed (a flat base cannot do what Flamm's does)",
      sp.simplify(residT) != 0, f"trace left over: {sp.factor(residT)}")

print("OVERALL:", "PASS" if ok_all else "FAIL")
raise SystemExit(0 if ok_all else 1)
