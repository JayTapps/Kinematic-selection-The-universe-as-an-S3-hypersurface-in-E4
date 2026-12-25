#!/usr/bin/env python3
"""test_709 -- filed from P8's p8_checks, whose result numbers it uses.

Checks for P8 that no numbered test makes. (Draft bundle, 24 December 2026.) Units G = 1 unless said.

Leaves of revolution in E^4: profile (R(s), Z(s)), R sin/cos on two-spheres. kappa_m, kappa_s the meridional and spherical curvatures,
sigma_1 = kappa_m + 2 kappa_s, sigma_2 = kappa_s^2 + 2 kappa_m kappa_s, sigma_3 = kappa_m kappa_s^2, W_k = int sigma_k dV, S = W1/4, E = W2/4 pi.

P1  Theorem 1(1): on a leaf at rest (R = 16 pi rho, so sigma_2 = 8 pi rho) S = 2 pi int h rho dV and E = 2 int rho dV, h = X.nu. On a convex leaf, a
    dented non-convex one (sigma_2 of both signs) and with the origin moved off the axis's centre: S does not depend on the origin.
P2  Theorem 1(2): moving the leaf by phi along its normal changes S by 4 pi int phi rho dV (finite difference, random phi, non-convex leaf).
P3  Theorem 2: E - 2TS = -2 int zeta rho dV exactly at finite amplitude (zeta = h/hbar - 1 on the Gauss sphere); int zeta delta_rho dV equals it to
    leading order in the amplitude (the ratio tends to 1 linearly).
P4  Theorem 3: the entropy change from round, at fixed W2, W0 and V4, is -1, +1 and +2 times E_G/T, E_G = (E - 2TS)/2, to leading order (the error
    halves with the amplitude), for a shape that is no single harmonic; at fixed W2 it is exact.
P5  Theorem 4: for stars at rest, dE/dS = 1/(2 pi a_in), by finite differences of the three-piece leaf's rungs; the start R_s = R_0 is the round leaf.
P6  Theorem 4: E rises by twice the binding energy: E - E_round = 2 (M_proper - M) - the same for the dust removed from the round leaf - and in the
    Newtonian limit (6/5) M^2/R_s. The entropy gained by R_s = 2M tends to (6/5)(a/2M)^(1/3) times 4 pi M^2.
P7  Proposition 5: dust in free fall from rest: closed formulas for W1 and W2 of its own proper-time leaf, against direct quadrature; W3 fixed,
    W2 rises, W1 falls, and both changes are far smaller than between stars at rest.
P8  Corollary 1 and Proposition 5 (second pass), exact in the Steiner variables u = hbar and q: at fixed E, S, W0, V4 the change of E is 0, 1, 2, 3 times
    E_G and dE = T dS + E_G; along the advance E_G/T = (2/3)(E^2 - 3S/2) does not change; and on the convex leaf of P1 moved outward by 0.5 by its own points.
C1  Control for P1: with sigma_1 or sigma_3 in place of sigma_2 the first moment is another rung, not S (leaf of mean radius 2).
C2  Control for P3: with the point's distance from the centre in place of its support distance the exact form fails at finite amplitude.
C3  Control for P5: a cap of the wrong radius (seam not smooth) breaks dE/dS = T.

First run. C1 used a leaf of mean radius 1, on which the three moments nearly coincide; C2 replaced delta_rho by rho, which changes nothing because
zeta has zero mean; P4 asked for 0.02 where the linear error is 0.021. All three were re-posed as above. P1 to P3 and P5 to P7 are unchanged.
"""
import numpy as np, mpmath as mp
from scipy.optimize import brentq
pi = np.pi; ok = []
def check(n, c, s=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)
xg, wg = np.polynomial.legendre.leggauss(400); th = (xg + 1)*pi/2; wt = wg*pi/2; c, s = np.cos(th), np.sin(th)

# radial graphs r(theta): X = r(cos, sin n)
def geo(r, r1, r2):
    q = np.sqrt(r*r + r1*r1); km = (r*r + 2*r1*r1 - r*r2)/q**3; R = r*s; ks = (r*s - r1*c)/(q*R)          # outward normal nu = (r c + r1 s, r s - r1 c)/q
    return dict(dV=4*pi*R*R*q*wt, s1=km + 2*ks, s2=ks*ks + 2*km*ks, s3=km*ks*ks, h=r*r/q, nz=(r*c + r1*s)/q, R=R)
def cosr(co): k = np.arange(len(co))[:, None]; co = np.array(co)[:, None]; return (co*np.cos(k*th)).sum(0), (-co*k*np.sin(k*th)).sum(0), (-co*k*k*np.cos(k*th)).sum(0)
W = lambda g: [g['dV'].sum()] + [(g[f's{k}']*g['dV']).sum() for k in (1, 2, 3)]
shapes = {'convex': [1, .03, .05, -.02, .01], 'dented': [1, .1, .25, -.1, .12]}; e1 = []; C1 = []; neg = None
for nm, co in shapes.items():
    g = geo(*cosr(2*np.array(co))); w = W(g); rho = g['s2']/(8*pi)
    for z0 in (0, .7): e1.append(abs(2*pi*((g['h'] - z0*g['nz'])*rho*g['dV']).sum()/(w[1]/4) - 1))
    e1.append(abs(2*(rho*g['dV']).sum()/(w[2]/(4*pi)) - 1)); e1.append(abs(w[3]/(2*pi*pi) - 1)); neg = g['s2'].min()
    C1.append(min(abs((g['h']*g[k]*g['dV']).sum()/w[1] - 1) for k in ('s1', 's3')))
check("P1 S = 2 pi int h rho dV and E = 2M, whatever the shape and the origin", max(e1) < 1e-10 and neg < -.5, f"largest error {max(e1):.0e}; the dented leaf has sigma_2 down to {neg:.2f}")
check("C1 other rungs do not give S", min(C1) > .05)

# P2
co = shapes['dented']; r, r1, r2 = cosr(co); g = geo(r, r1, r2); f = cosr([.3, -.4, .2, .5, .1]); d = 1e-5       # radial shift f: phi = f r/q
Sp, Sm = (W(geo(r + e*f[0], r1 + e*f[1], r2 + e*f[2]))[1]/4 for e in (d, -d)); phi = f[0]*r/np.sqrt(r*r + r1*r1); a_ = 4*pi*(phi*g['s2']/(8*pi)*g['dV']).sum()
check("P2 dS = 4 pi int phi rho dV", abs((Sp - Sm)/(2*d)/a_ - 1) < 1e-7, f"{(Sp - Sm)/(2*d):.8f} against {a_:.8f}")

# P3, P4: zonal support functions, tr L etc. on the Gauss sphere
dn = 4*pi*s*s*wt
def sup(co):
    h, h1, h2 = cosr(co); A, B_ = h2 + h, h1*c/s + h; dV = A*B_*B_*dn                          # principal radii A (meridional), B (twice)
    return h, A, B_, dV, [dV.sum(), ((1/A + 2/B_)*dV).sum(), ((1/B_**2 + 2/(A*B_))*dV).sum(), dn.sum()], (h*dV).sum()/4
def deficit(co):
    h, A, B_, dV, w, V = sup(co); hb = (h*dn).sum()/(2*pi*pi); z = h/hb - 1; rho = (1/B_**2 + 2/(A*B_))/(8*pi); dist = np.sqrt(h*h + cosr(co)[1]**2)/hb - 1; E, S, T = w[2]/(4*pi), w[1]/4, 1/(2*pi*hb)
    return E - 2*T*S, -2*(z*rho*dV).sum(), (z*(rho - 3/(8*pi*hb*hb))*hb**3*dn).sum(), -2*(dist*rho*dV).sum(), min(A.min(), B_.min())
big = deficit([1, .1, .08, .02, -.015]); rat = [deficit([1, 0, e, e/3, -e/5]) for e in (.02, .01, .005)]; rr = [q[2]/q[0] - 1 for q in rat]
check("P3 E - 2TS = -2 int zeta rho dV, exact; = int zeta delta_rho dV to leading order", abs(big[1]/big[0] - 1) < 1e-10 and big[4] > 0 and abs(rr[2]) < .03 and abs(rr[1]/rr[2] - 2) < .2, f"finite amplitude {big[0]:.6f}, {big[1]:.6f}; leading-order ratio - 1: " + ", ".join(f"{q:+.4f}" for q in rr))
check("C2 the distance from the centre in place of the support distance fails", abs(big[3]/big[0] - 1) > .05, f"{big[3]:.6f}")
def ens(e):
    out = []; co0 = np.array([0, 0, 1, .5, -.3])*e
    for q in ('W2', 'W0', 'V4'):
        val = lambda a: {'W2': sup(np.r_[a, co0[1:]])[4][2]/(6*pi*pi), 'W0': sup(np.r_[a, co0[1:]])[4][0]/(2*pi*pi), 'V4': sup(np.r_[a, co0[1:]])[5]/(pi*pi/2)}[q] - 1
        a = brentq(val, .8, 1.2, xtol=1e-14); out.append(sup(np.r_[a, co0[1:]])[4][1]/(6*pi*pi) - 1)
    d2 = sup(np.r_[brentq(lambda a: sup(np.r_[a, co0[1:]])[4][2]/(6*pi*pi) - 1, .8, 1.2, xtol=1e-14), co0[1:]])[4]; EG = deficit(np.r_[brentq(lambda a: sup(np.r_[a, co0[1:]])[4][2]/(6*pi*pi) - 1, .8, 1.2, xtol=1e-14), co0[1:]])[0]/2; return np.array(out)*6*pi*pi/4/(2*pi*EG), out[0] + (d2[2]**2 - 3*d2[1]*d2[3])/(36*pi**4)
v = [ens(e) for e in (.02, .01, .005)]
er = [abs(q[0] - [-1, 1, 2]).max() for q in v]
check("P4 entropy change at fixed W2, W0, V4 = -1, +1, +2 times E_G/T", er[2] < .025 and abs(er[1]/er[2] - 2) < .1 and abs(v[0][0][0] + 1) < 1e-10 and abs(v[0][1]) < 1e-12, "; ".join(np.array2string(q[0], precision=4) for q in v))

# P5, P6
mp.mp.dps = 30
def star(M, a, Rs, ain=None):
    R0 = (2*M*a*a)**(mp.mpf(1)/3); cap = lambda al, A: (lambda v: [A**3*v, 3*A*A*v, 3*A*v, v])(2*mp.pi*(al - mp.sin(al)*mp.cos(al))); x = lambda R: mp.asin(mp.sqrt(2*M/R))
    out = [2*mp.pi**2*a**3*1 - q if k == 0 else {1: 6*mp.pi**2*a*a, 2: 6*mp.pi**2*a, 3: 2*mp.pi**2}[k] - q for k, q in enumerate(cap(mp.asin(R0/a), a))]
    f = lambda t: [2*M/mp.sin(t)**2, mp.tan(t)]                                                   # Flamm: sin^2 t = 2M/R, dl = dR/cos t, kappa_s = sin t/R, kappa_m dl = dt
    dR = lambda t: 4*M*mp.cos(t)/mp.sin(t)**3
    col = [mp.quad(lambda t: 4*mp.pi*g_(t), [x(R0), x(Rs)]) for g_ in (lambda t: f(t)[0]**2*dR(t)/mp.cos(t), lambda t: 2*mp.sin(t)*f(t)[0]*dR(t)/mp.cos(t) - f(t)[0]**2, lambda t: mp.mpf(0), lambda t: -mp.sin(t)**2)]
    al = x(Rs); inn = cap(al, ain or Rs/mp.sin(al)); return [p + q + r_ for p, q, r_ in zip(out, col, inn)]
M, a = mp.mpf(1), mp.mpf(400); R0 = (2*M*a*a)**(mp.mpf(1)/3); round_ = [2*mp.pi**2*a**3, 6*mp.pi**2*a*a, 6*mp.pi**2*a, 2*mp.pi**2]; e5 = []
start = star(M, a, R0*(1 - mp.mpf(10)**-25)); e5.append(max(abs(p/q - 1) for p, q in zip(start, round_)))
for Rs in (40, 9, 3, 2.2):
    Rs = mp.mpf(Rs); d = Rs*mp.mpf(10)**-8; p, q = star(M, a, Rs + d), star(M, a, Rs - d); ain = mp.sqrt(Rs**3/(2*M)); e5.append(abs((q[2] - p[2])/mp.pi/(q[1] - p[1])*2*mp.pi*ain - 1)); e5.append(abs(p[3]/round_[3] - 1)); assert all(q[k] > p[k] for k in (0, 1, 2))
check("P5 dE/dS = 1/(2 pi a_in) between stars at rest; W3 fixed, every other rung rising", max(e5) < 1e-10, f"largest error {float(max(e5)):.0e}")
bad = lambda R: star(M, a, R, mp.sqrt(R**3/2)*mp.mpf('1.05')); d = mp.mpf(10)**-8; p, q = bad(9 + d), bad(9 - d); check("C3 an unsmooth seam breaks it", abs((q[2] - p[2])/mp.pi/(q[1] - p[1])*2*mp.pi*mp.sqrt(mp.mpf(729)/2) - 1) > .02)
Mp = lambda Rs: 3/(8*mp.pi)*2*M/Rs**3*2*mp.pi*(mp.asin(mp.sqrt(2*M/Rs)) - mp.sqrt(2*M/Rs*(1 - 2*M/Rs)))*(Rs**3/(2*M))**(mp.mpf(3)/2)
b = [star(M, a, mp.mpf(R))[2]/(4*mp.pi) - round_[2]/(4*mp.pi) - 2*(Mp(mp.mpf(R)) - Mp(R0)) for R in (30, 3)]; N_ = (Mp(mp.mpf(10)**5) - M)*2/(mp.mpf(6)/5/10**5)
gain = [(star(M, A, mp.mpf(2)*(1 + mp.mpf(10)**-20))[1] - 6*mp.pi**2*A*A)/4/(4*mp.pi*M*M) for A in (mp.mpf(400), mp.mpf(10)**9, mp.mpf(10)**15)]; pre = [mp.mpf(6)/5*(A/2)**(mp.mpf(1)/3) for A in (mp.mpf(400), mp.mpf(10)**9, mp.mpf(10)**15)]
check("P6 E rises by twice the binding energy; the entropy gained by 2M", max(map(abs, b)) < 1e-18 and abs(N_ - 1) < 1e-4 and gain[0] > 1 and abs(gain[2]/pre[2] - 1) < 1e-3, "gain over 4 pi M^2: " + ", ".join(f"{float(q):.5g} (leading {float(w_):.5g})" for q, w_ in zip(gain, pre)))

# P7
def eta(x): return brentq(lambda e: e + np.sin(e) - x, 0, pi) if x < pi else pi
def fall(tau, Ri, N=1200):
    t, w = np.polynomial.legendre.leggauss(N); ts = np.arcsin(np.sqrt(2/Ri)); t = ts*(t + 1)/2; w = w*ts/2; lab = 2/np.sin(t)**2; x = tau/np.sqrt(lab**3/8); R = np.array([.5*L*(1 + np.cos(eta(q))) for L, q in zip(lab, x)]); Rs = .5*Ri*(1 + np.cos(eta(tau/np.sqrt(Ri**3/8))))
    S_, C_ = np.sin(ts), np.cos(ts); v = 6*pi*(ts - S_*C_)
    # differences from tau = 0, so the far end drops out
    return Rs, (v/S_**2 - 4*pi*S_/C_)*(Rs**2 - Ri**2) + 4*pi*((R**2 - lab**2)*np.tan(t)**2*w).sum(), (v/S_ - 4*pi*S_**2/C_)*(Rs - Ri) + 4*pi*((R - lab)*np.sin(t)**3/np.cos(t)**2*w).sum()
def direct(tau, Ri, N=400001):
    q = np.linspace(np.log(Ri), np.log(1e7), N); L = np.exp(q); x = tau/np.sqrt(L**3/8); e = np.minimum(x/2, pi)
    for _ in range(80): e = np.clip(e - (e + np.sin(e) - x)/np.maximum(1 + np.cos(e), 1e-9), 0, pi)
    R = .5*L*(1 + np.cos(e)); t = np.arcsin(np.sqrt(2/L)); dl = np.gradient(R, q, edge_order=2)/np.cos(t); dt = -.5*np.tan(t); I = lambda f_: np.trapezoid(f_, q); ts = t[0]; ak = R[0]/np.sin(ts); v = 2*pi*(ts - np.sin(ts)*np.cos(ts))
    return 4*pi*I(2*np.sin(t)*R*dl + R*R*dt) + 3*ak*ak*v, 4*pi*I(np.sin(t)**2*dl + 2*R*np.sin(t)*dt) + 3*ak*v
rows, err = [], []
for Ri in (10., 100., 1000.):
    T_ = np.sqrt(Ri**3/8)*pi; tau = brentq(lambda t: fall(t, Ri, 8)[0] - 2, .5*T_, T_*(1 - 1e-12)); Rs, d1, d2 = fall(tau, Ri)
    if Ri < 50: A_, B0 = direct(tau, Ri), direct(0, Ri); err += [abs((A_[0] - B0[0])/d1 - 1), abs((A_[1] - B0[1])/d2 - 1)]
    rest = [float(p - q) for p, q in zip(star(M, mp.mpf(10)**6, mp.mpf(2)*(1 + mp.mpf(10)**-15)), star(M, mp.mpf(10)**6, mp.mpf(Ri)))]
    rows.append((Ri, d1/4, d2/(4*pi), rest[1]/4, rest[2]/(4*pi)))
check("P7 the freely falling dust's own leaf: E rises, S falls, both by little", max(err) < 2e-3 and all(q[1] < 0 < q[2] and abs(q[1]) < .1*q[3] and q[2] < .1*q[4] for q in rows), "from R_i to 2M, (dS, dE) in fall and at rest: " + "; ".join(f"{q[0]:.0f}: ({q[1]:.3g}, {q[2]:.3g}), ({q[3]:.4g}, {q[4]:.4g})" for q in rows) + f"; formula against quadrature {max(err):.0e}")
import sympy as sp
U, Q_, e_ = sp.symbols("u q e", positive=True)
Es, Ss = lambda u_, q_: 3*sp.pi*u_/2, lambda u_, q_: 3*sp.pi**2*(u_**2 - q_)/2
EGs, Ts = 3*sp.pi*Q_/(4*U), 1/(2*sp.pi*U); got = []
for cons in (lambda a, b: a, lambda a, b: a**2 - b, lambda a, b: a**3 - 3*b*a, lambda a, b: a**4 - 6*b*a**2):
    d1 = sp.Symbol("d1"); eq = sp.series(cons(U + e_*d1, e_*Q_) - cons(U, 0), e_, 0, 2).removeO().coeff(e_, 1); du = sp.solve(eq, d1)[0]
    dE = sp.diff(Es(U + e_*du, 0), e_).subs(e_, 0); dS = sp.diff(Ss(U + e_*du, e_*Q_), e_).subs(e_, 0)
    got.append((sp.simplify(dE/EGs), sp.simplify(Ts*dS/EGs), sp.simplify(dE - Ts*dS - EGs)))
adv = [sp.simplify((Es(U, Q_) - 2*Ts*Ss(U, Q_))/2/Ts - sp.Rational(2, 3)*(Es(U, Q_)**2 - sp.Rational(3, 2)*Ss(U, Q_))), sp.diff(sp.simplify((Es(U, Q_) - 2*Ts*Ss(U, Q_))/2/Ts), U)]
g0 = geo(*cosr(np.array([1, .03, .05, -.02, .01]))); w0 = W(g0); st = .5
w1 = [w0[0] + w0[1]*st + w0[2]*st**2 + w0[3]*st**3, w0[1] + 2*w0[2]*st + 3*w0[3]*st**2, w0[2] + 3*w0[3]*st, w0[3]]
dV1 = (g0['dV']*(1 + g0['s1']*st + g0['s2']*st**2 + g0['s3']*st**3)).sum(); ratio = [(x_[2]**2 - 3*x_[1]*x_[3])/(8*pi*x_[2])*(2*pi*x_[2]/(3*x_[3])) for x_ in (w0, w1)]
check("P8 dE = T dS + E_G whatever is held fixed, and E_G/T does not change along the advance", [x_[:2] for x_ in got] == [(0, -1), (1, 0), (2, 1), (3, 2)] and all(x_[2] == 0 for x_ in got) and adv == [0, 0] and abs(dV1/w1[0] - 1) < 1e-12 and abs(ratio[1]/ratio[0] - 1) < 1e-10,
      f"(dE, T dS)/E_G = {[tuple(map(int, x_[:2])) for x_ in got]}; E_G/T {ratio[0]:.6f}, after the step {ratio[1]:.6f}")
print(f"\np8_checks: {sum(ok)}/{len(ok)} pass"); raise SystemExit(0 if all(ok) else 1)
