#!/usr/bin/env python3
"""test_728 -- filed from P5's p5_checks, whose result numbers it uses.

Checks for P5 that no numbered test makes. (Draft bundle, 24 December 2026.)

P1  Theorem 1: the massive E^4 kernel m K1(m s)/(4 pi^2 s), s^2 = w^2 + L^2, transformed over the advance is exp(-kappa L)/(4 pi L) with
    kappa^2 = omega^2 + m^2 (numerical integral, three cases); the turn omega = -iE gives exp(ipL), p^2 = E^2 - m^2; and p L = -m tau + E t.
P2  Theorem 2: the phase is (1/2) dm^2 times the light ray's affine length. (a) static star: d lambda = F dr/E_inf, F = N sqrt(g_rr), from the
    radial momentum; (b) uniform star, 2GM/R = 0.4: int F dr/R = (3/2) cos(chi_R) l/R - 1/2 = 0.7579, l the proper radius; (c) the universe:
    int a^2 d eta = int dz/((1+z)^2 H), finite as z -> infinity, 0.527 in units c/H0 (Omega_m = 0.315), and the exact mode phase
    int sqrt(k^2 + m^2 a^2) d eta agrees with it at large k.
P3  Matter: along the ray H = (1/2) M^2 + E_loc V, so in a static star the resonance is at V = dm^2 cos(2 theta) N/(2 E_inf).
    At 10^14 g/cm^3 and 10 MeV the matter term is some 10^10 times the mass term.
P4  The wall in numbers: 1/Lambda, 1/Lambda^2, 1/Lambda^4 in GeV against IceCube's dimension-5, -6 and -8 limits, and the energy at which
    an order-one flavour-dependent dimension-8 term would equal the mass term.
P5  Theorem 3(2): the five-Higgs amplitude of the neutral leptons with two heavy partners, in the continuum, by Feynman parameters. It converges
    (n = 8, 12, 16 nodes a side), is not zero, and changes sign under a mirror and under complex conjugation of the couplings.
P6  Theorem 3(1), on the Hurwitz lattice (the overlap of test 700, 32 sites, M0 = 0.5): the exact Pfaffian of the neutral leptons in 40 random
    Higgs profiles: Y^+Y real gives a real positive weight; complex Y gives a phase. With partners of opposite CP parity, Y = R diag(1, i), the weight is
    real, and positive in all 40 too (observed, not proved).
P7  With Y^+Y real the heavy partners' CP asymmetry summed over flavours vanishes, and the asymmetries flavour by flavour do not.
P8  The mass sum: chi^2 of DESI DR2 BAO with Planck 2018's distance priors on a grid of (Omega_k, sum m), same formulae as tests 322 and 3027.
    It reproduces test 322 at 0.06 eV; bounds are 95% of the posterior with a flat prior on sum m >= 0.
P9  The oscillation minima of the mass sum, from NuFIT 6.0.
P10 Three heavy partners: the amplitude of P5 is zero for Y = U R diag(1, i, 1) and not for complex Y, nor for a Y^+Y whose off-diagonal entries are
    all imaginary (no choice of parities makes that one real).
P11 Closed Friedmann is a conformal factor times Minkowski, and a length fixed on the leaf subtends 1/sin(chi) in both charts: light does not show
    the curvature, matter's lengths do. At Omega_k = -0.0023 the distance to last scattering is 0.4% short.
C1  Control for P1: the proper-time term alone gives twice the phase.
C2  Controls for P5: Y = U x real, Y = U x real x diag(1, i), equal heavy masses, and no Majorana mass: each gives zero.
C3  Control for P5: four momenta at right angles give zero for any couplings, so that choice cannot decide.
C4  Control for P8: the open side relaxes the bound.

First runs. P5 was first computed at right-angled momenta, where it vanishes (now C3), and on a momentum grid that had not converged. P6 was first
computed from the determinant with Luescher's chirality placed on one side, whose matrix is not antisymmetric when the mass varies; the exact form is
K + mass with K = D (1 - D/2 M0)^-1, and the determinant is its Pfaffian squared times a constant.
"""
from itertools import permutations, product
import numpy as np, sympy as sp, mpmath as mp
from scipy.optimize import least_squares
from scipy.interpolate import RectBivariateSpline
ok = []
def check(n, c, s=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)

# P1, C1
worst = 0
for m, L, om in ((1, 1.3, .7), (.4, 2.0, 1.1), (2, .8, 0)):
    I = 2*mp.quad(lambda w: mp.cos(om*w)*m*mp.besselk(1, m*mp.sqrt(w*w + L*L))/(4*mp.pi**2*mp.sqrt(w*w + L*L)), [0, 2, 6, 20, 60]); k = mp.sqrt(om**2 + m**2)
    worst = max(worst, abs(I*4*mp.pi*L*mp.exp(k*L) - 1))
E, m, L = sp.symbols('E m L', positive=True); p = sp.sqrt(E**2 - m**2); t, tau = L*E/p, L*m/p
check("P1 the E^4 kernel at fixed energy is exp(-kappa L)/(4 pi L); turned, its phase is pL = -m tau + E t", worst < 1e-8 and sp.simplify(-m*tau + E*t - p*L) == 0, f"largest error {float(worst):.0e}")
check("C1 the proper-time term alone gives twice the leading phase", sp.limit((-m*tau)/(-m**2*L/(2*E)), m, 0) == 2)

# P2
N, g, r = sp.symbols('N g r', positive=True); pr = sp.sqrt(g)/N*sp.sqrt(E**2 - m**2*N**2); a_ = sp.simplify(sp.series(pr, m, 0, 3).removeO().coeff(m, 2) + N*sp.sqrt(g)/(2*E)) == 0
C = mp.mpf('.4'); c = mp.sqrt(1 - C); F = lambda x: (3*c - mp.sqrt(1 - C*x*x))/2/mp.sqrt(1 - C*x*x); I = mp.quad(F, [0, 1]); chi = mp.asin(mp.sqrt(C)); cl = 1.5*mp.cos(chi)*chi/mp.sqrt(C) - .5
H = lambda z, om=.315, k=0: mp.sqrt(om*(1 + z)**3 + k*(1 + z)**2 + 1 - om - k)
lam = mp.quad(lambda z: 1/((1 + z)**2*H(z)), [0, 1, 10, 1e3, mp.inf]); k0 = 1e4; ex = mp.quad(lambda z: (mp.sqrt(k0**2 + 1/(1 + z)**2) - k0)/H(z), [0, 1, 10, 1e3]); lam3 = mp.quad(lambda z: 1/((1 + z)**2*H(z)), [0, 1, 10, 1e3])
check("P2 one affine length: star, uniform star, universe", a_ and abs(I - cl) < 1e-12 and abs(I - .7579) < 1e-4 and abs(ex*2*k0/lam3 - 1) < 1e-6 and abs(lam - .5273) < 1e-4,
      f"star {float(I):.4f} of R, centre F = {float(F(0)):.3f}; universe {float(lam):.4f} c/H0, closed at Omega_k = -0.002: {float(mp.quad(lambda z: 1/((1 + z)**2*H(z, .315, -.002)), [0, 1, 10, 1e3, mp.inf])):.4f}")

# P3
ratio = 7.63e-14*.3*1e14/(2.51e-3/2e7); V, e = sp.symbols('V e', positive=True); ploc = sp.sqrt((e/N - V)**2 - m**2); lin = sp.series(ploc.subs({V: sp.Symbol('s')*V, m: sp.sqrt(sp.Symbol('s'))*m}), sp.Symbol('s'), 0, 2).removeO().coeff(sp.Symbol('s'), 1)
check("P3 matter along the ray: -V dl - (m^2/2) d lambda, so the lapse multiplies the resonant potential", sp.simplify(lin*sp.sqrt(g) + V*sp.sqrt(g) + m**2*N*sp.sqrt(g)/(2*e)) == 0 and 1e10 < ratio < 1e11, f"in a proto-neutron star V/(dm^2/2E) = {ratio:.1e}")

# P4
Lam = float(mp.sqrt(6*mp.pi))*1.22089e19
E8 = (2.51e-21*Lam**4/2)**(1/6); ph = 1e30/Lam**4*3.0857e25/1.97327e-16
check("P4 the wall against IceCube", 2e-35 < 1e-14/Lam and 4e18 < E8*1e9 < 6e18 and 4e-41 < Lam**-2 < 3e-36 and Lam**-4 < 1e-60, f"1/Lambda {1/Lam:.2e} GeV^-1, 1/Lambda^2 {Lam**-2:.2e} GeV^-2, 1/Lambda^4 {Lam**-4:.1e} GeV^-4; at 1 PeV over 1 Gpc E^5/Lambda^4 gives {ph:.0e} rad; equals the mass term at {E8*1e9:.1e} eV")

# P5, C2, C3
def takagi(A):
    u, s, vh = np.linalg.svd(A); W = u @ np.diag(np.sqrt(np.diag(u.conj().T @ vh.T))); assert abs(W @ np.diag(s) @ W.T - A).max() < 1e-8; return s, W
def simplex(n):
    x, w = np.polynomial.legendre.leggauss(n); x, w = (x + 1)/2, w/2; X = np.array(list(product(x, repeat=4))); W = np.array(list(product(w, repeat=4))).prod(1); a, b, c, d = X.T
    P = np.stack([a, (1-a)*b, (1-a)*(1-b)*c, (1-a)*(1-b)*(1-c)*d, (1-a)*(1-b)*(1-c)*(1-d)], 1); return P, W*(1-a)**3*(1-b)**2*(1-c)
def neutral(Y, M, v=1.): O = 0*Y; G = np.block([[O, Y], [Y.T, O]]).astype(complex); return v*G + np.block([[O, O], [O, np.diag(M)]]), G
def five(ks, A, G, n):
    """sum over orderings of eps(K) int dx sum_a x_a m_a Im(G G* G G* G)_a / Delta^3; overall constant left out. Returns (sum, sum of absolute values)."""
    m, W = takagi(A); G = W.conj().T @ G @ W.conj(); F = len(m); x, w = simplex(n); ks = np.array(ks); idx = np.array(list(product(range(F), repeat=5))); fl = []
    for a in range(5):
        q = [(a + j) % 5 for j in range(5)]; g_ = [G[idx[:, q[j]], idx[:, q[(j+1) % 5]]] for j in range(5)]; fl.append((g_[0]*g_[1].conj()*g_[2]*g_[3].conj()*g_[4]).imag*m[idx[:, a]])
    S = m[idx]**2; num = (x @ np.array(fl))*w[:, None]; mass = x @ S.T; out = []
    for pr_ in permutations((1, 2, 3, 4)):
        K = np.concatenate([np.zeros((1, 4)), np.cumsum(ks[[0] + list(pr_)][:4], 0)]); d2 = ((K[:, None] - K[None])**2).sum(-1)
        D = mass + (np.einsum('ni,nj,ij->n', x, x, d2)/2)[:, None]; out.append(np.linalg.det(K[1:])*(num/(D*D*D)).sum())
    return sum(out), sum(map(abs, out))
rng = np.random.default_rng(11); ks = [1.5*q for q in rng.normal(size=(4, 4))]; ks.append(-sum(ks)); mir = [q*np.array([1, 1, 1, -1]) for q in ks]
Y = np.array([[.9, .5*np.exp(.7j)], [.4*np.exp(-1.1j), 1.1]]); M = np.array([.7, 1.6]); A5 = lambda Y, M, k=ks, n=12: five(k, *neutral(Y, M), n)[0]
s8, s12, (s16, tot) = A5(Y, M, n=8), A5(Y, M), five(ks, *neutral(Y, M), 16)
check("P5 two heavy partners: the five-Higgs amplitude is odd under a mirror and not zero", abs(s16/s12 - 1) < .02 and abs(s16) > 1e-3*tot and abs(A5(Y, M, mir) + s12) < 1e-9*abs(s12) + 1e-15 and abs(A5(Y.conj(), M) + s12) < 1e-9*abs(s12) + 1e-15,
      f"n = 8, 12, 16: {s8:.3e}, {s12:.3e}, {s16:.3e}; sum of |orderings| {tot:.1e}")
U = np.linalg.qr(np.array([[1, 2j], [.3, 1 - 1j]]))[0]; R = abs(Y); z = [A5(U @ R, M, n=8), A5(U @ R @ np.diag([1, 1j]), M, n=8), A5(Y, np.array([1.1, 1.1]), n=8), A5(Y, np.array([1e-4, 2.3e-4]), n=8)]
check("C2 no heavy CP phase, equal masses, or no Majorana mass: zero", max(map(abs, z)) < 1e-9*abs(s12), "ratios " + ", ".join(f"{abs(q/s12):.0e}" for q in z))
box = np.diag([1., .83, .71, .62]); sq = list(box) + [-box.sum(0)]; v, a = five(sq, *neutral(Y, M), 16); check("C3 right-angled momenta give zero and cannot decide", abs(v) < 1e-7*a, f"{abs(v/a):.0e} of the orderings' size")

r3 = np.random.default_rng(4); M3 = np.array([.6, 1.1, 1.9]); R3 = r3.normal(size=(3, 3)); U3 = np.linalg.qr(r3.normal(size=(3, 3)) + 1j*r3.normal(size=(3, 3)))[0]
LI = np.linalg.cholesky(np.array([[1, .4j, .3j], [-.4j, 1.2, .35j], [-.3j, -.35j, .9]])).conj().T; z3 = [five(ks, *neutral(q, M3), 5) for q in (U3 @ R3 @ np.diag([1, 1j, 1]), R3*np.exp(1j*r3.uniform(-3, 3, (3, 3))), LI)]
check("P10 three heavy partners", abs(z3[0][0]) < 1e-9*abs(z3[1][0]) and abs(z3[1][0]) > 1e-3*z3[1][1] and abs(z3[2][0]) > 1e-3*z3[2][1], f"parities (1, i, 1): {z3[0][0]:.0e}; complex {z3[1][0]:.2e}; H_ij all imaginary {z3[2][0]:.2e}")

# P6
s_ = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]; z2, i2 = np.zeros((2, 2)), np.eye(2)
GA = [np.block([[z2, -1j*q], [1j*q, z2]]) for q in s_] + [np.block([[z2, i2], [i2, z2]])]; g5 = GA[0] @ GA[1] @ GA[2] @ GA[3]; Cc = GA[1] @ GA[3]
units = [tuple(2*q if k == i else 0 for k in range(4)) for i in range(4) for q in (-1, 1)] + list(product((-1, 1), repeat=4))
st = [q for q in product(range(4), repeat=4) if len({c % 2 for c in q}) == 1]; ix = {q: i for i, q in enumerate(st)}; n = len(st); M0 = .5; D = np.kron(np.eye(n), (4 - M0)*np.eye(4)).astype(complex)
for i, q in enumerate(st):
    for u in units: j = ix[tuple((q[k] + u[k]) % 4 for k in range(4))]; D[4*i:4*i+4, 4*j:4*j+4] += (-np.eye(4) + sum(u[k]/2*GA[k] for k in range(4)))/6
G5 = np.kron(np.eye(n), g5); ev, vec = np.linalg.eigh(G5 @ D); Vv = G5 @ (vec*np.sign(ev)) @ vec.conj().T; w_, B = np.linalg.eigh((np.eye(4*n) - (Vv + Vv.conj().T)/2)/2); B = B[:, w_ > 1e-9]      # V = 1 modes decouple
Vc = B.conj().T @ Vv @ B; one = np.eye(len(Vc)); K_ = 2*M0*(one + Vc) @ np.linalg.inv(one - Vc); NC = np.kron(np.eye(n), Cc); CK = B.T @ NC @ B @ K_; Pp, Pm = (np.eye(4*n) + G5)/2, (np.eye(4*n) - G5)/2
def pfphase(A):
    A = A.copy(); N_ = len(A); ph = 1
    for k in range(0, N_ - 1, 2):
        q = k + 1 + np.argmax(abs(A[k+1:, k]))
        if q != k + 1: A[[k+1, q]] = A[[q, k+1]]; A[:, [k+1, q]] = A[:, [q, k+1]]; ph = -ph
        x = A[k, k+1]; ph *= x/abs(x); t_ = A[k, k+2:]/x; vv = A[k+2:, k+1].copy(); A[k+2:, k+2:] += np.outer(t_, vv) - np.outer(vv, t_)
    return ph
asym = 0
def weight(Y, M, h):
    global asym
    Fm = 2*len(M); q = B.shape[1]; Mx = np.array([neutral(Y, M, x)[0] for x in h]); A = np.zeros((Fm*q, Fm*q), complex)
    for a in range(Fm):
        for b in range(Fm): mm = np.repeat(Mx[:, a, b], 4); A[a*q:a*q+q, b*q:b*q+q] = (CK if a == b else 0) + B.T @ NC @ ((mm[:, None]*Pp + mm.conj()[:, None]*Pm) @ B)
    asym = max(asym, abs(A + A.T).max()); return pfphase((A - A.T)/2)
rg = np.random.default_rng(8); re_, cx, op = [], [], []
for _ in range(40):
    h = .8*np.exp(rg.normal(0, 1.3, n)); fl_ = np.full(n, h.mean()); Mr = rg.uniform(.2, 3, 2); Uq = np.linalg.qr(rg.normal(size=(2, 2)) + 1j*rg.normal(size=(2, 2)))[0]; Rr = 1.2*rg.normal(size=(2, 2))
    Yr = Uq @ Rr; re_.append(weight(Yr, Mr, h)/weight(Yr, Mr, fl_)); Yc = Rr*np.exp(1j*rg.uniform(-3, 3, (2, 2))); cx.append(weight(Yc, Mr, h)/weight(Yc, Mr, fl_)); Yo = Rr*np.array([1, 1j]); op.append(weight(Yo, Mr, h)/weight(Yo, Mr, fl_))
re_, cx, op = np.array(re_), np.array(cx), np.array(op)
check("P6 on the Hurwitz lattice: Y^+Y real, weight real and positive in 40 of 40; Y complex, a phase", asym < 1e-12 and abs(re_ - 1).max() < 1e-11 and abs(op - 1).max() < 1e-11 and abs(cx.imag).max() > 1e-7, f"real case: largest |weight/|weight| - 1| = {abs(re_ - 1).max():.0e}; complex case: phases up to {abs(cx.imag).max():.0e}")

# P7
Mh = np.array([1., 3.]); f_ = lambda x: np.sqrt(x)*(1/(1-x) + 1 - (1+x)*np.log((1+x)/x)); x = (Mh[1]/Mh[0])**2
def asymm(Y): H_ = Y.conj().T @ Y; return np.array([(np.imag(Y[a, 0].conj()*Y[a, 1]*H_[0, 1])*f_(x) + np.imag(Y[a, 0].conj()*Y[a, 1]*H_[1, 0])/(1-x))/(8*np.pi*H_[0, 0].real) for a in range(2)])
e1, e2 = asymm(U @ R), asymm(Y); check("P7 heavy partners' asymmetry: zero in total for real Y^+Y, not zero flavour by flavour", abs(e1.sum()) < 1e-15 and abs(e1).max() > 1e-4 and abs(e2.sum()) > 1e-4, f"flavours {e1[0]:+.4f}, {e1[1]:+.4f}; complex Y total {e2.sum():+.4f}")

# P8, C4
cl_, OG = 299792.458, 2.4728e-5; CAS = 180*1.2020569031595942/(7*np.pi**4); ONR = .2271073*3.044*OG; YS = 1/(93.14*CAS*ONR); REF = .06/93.14
bz = np.array([.295, .51, .51, .706, .706, .934, .934, 1.321, 1.321, 1.484, 1.484, 2.33, 2.33]); bk = "VMHMHMHMHMHHM"
bv = np.array([7.94167639, 13.58758434, 21.86294686, 17.35069094, 19.45534918, 21.57563956, 17.64149464, 27.60085612, 14.17602155, 30.51190063, 12.81699964, 8.631545674846294, 38.988973961958784]); cov = np.zeros((13, 13))
for i, j, q in [(0, 0, .00578998687), (1, 1, .0283473742), (1, 2, -.0326062007), (2, 2, .18392804), (3, 3, .0323752442), (3, 4, -.0237445646), (4, 4, .111469198), (5, 5, .0261732816), (5, 6, -.0112938006), (6, 6, .0404183878), (7, 7, .105336516),
                (7, 8, -.0290308418), (8, 8, .0504233092), (9, 9, .583020277), (9, 10, -.195215562), (10, 10, .268336193), (11, 11, .0102136194), (11, 12, -.0231395216), (12, 12, .282685779)]: cov[i, j] = cov[j, i] = q
LB = np.linalg.cholesky(np.linalg.inv(cov)).T; PRI = {'flat': ([1.7502, 301.471, .02236], [.0046, .0895, .00015], [[1, .46, -.66], [.46, 1, -.33], [-.66, -.33, 1]]), 'free': ([1.7429, 301.409, .02260], [.0051, .091, .00017], [[1, .54, -.75], [.54, 1, -.42], [-.75, -.42, 1]])}
LP = {k: np.linalg.cholesky(np.linalg.inv(np.array(c_)*np.outer(q, q))).T for k, (_, q, c_) in PRI.items()}; G24, G48 = np.polynomial.legendre.leggauss(24), np.polynomial.legendre.leggauss(48)
onu = lambda z, m: ONR*(1+z)**4*((1 + (CAS*YS*m/(1+z))**1.83)**(1/1.83) if m > 0 else 1)
def Hz(z, ob, oc, h, k, m): return np.sqrt((OG*(1+z)**4 + onu(z, m) + oc*(1+z)**3)/h**2 + k*(1+z)**2 + 1 - (oc + onu(0., m) + OG)/h**2 - k)
def DM(zm, *q):
    u = np.log1p(zm); x, w = G48 if zm > 10 else G24; t = np.exp(u*(x+1)/2); d = u/2*(w*t/Hz(t-1, *q)).sum(); k = q[3]; s = np.sqrt(abs(k)); return cl_/(100*q[2])*(d if s < 1e-6 else (np.sinh if k > 0 else np.sin)(s*d)/s)
def res(q, k, m, pr):
    ob, oc, h = q; q = (ob, oc, h, k, m); rd = 55.154*np.exp(-72.3*(m/93.14 + .0006)**2)/(oc**.25351*ob**.12807); dm = {z: DM(z, *q) for z in set(bz)}; dh = {z: cl_/(100*h*Hz(z, *q)) for z in dm}
    th = np.array([{'M': dm[z], 'H': dh[z], 'V': (z*dm[z]**2*dh[z])**(1/3)}[kd]/rd for z, kd in zip(bz, bk)]); oe = oc + REF; g1 = .0783*ob**-.238/(1 + 39.5*ob**.763); g2 = .560/(1 + 21.1*ob**1.81); zs = 1048*(1 + .00124*ob**-.738)*(1 + g1*oe**g2)
    d = DM(zs, *q); T = 1/np.sqrt(1 + zs); x, w = G48; t = T*(x+1)/2; a = t*t; rs = cl_/(100*h)*T/2*(w*2*t/(a*a*Hz(1/a - 1, *q)*np.sqrt(3*(1 + 3*ob*a/(4*OG))))).sum()
    return np.concatenate([LB @ (th - bv), LP[pr] @ (np.array([np.sqrt(oe)*100*d/cl_, np.pi*d/rs, ob]) - PRI[pr][0])])
prof = lambda k, m, pr: 2*least_squares(res, (.0225, .142, .685), args=(k, m, pr), x_scale=(1e-4, 1e-3, 1e-2), xtol=1e-11, ftol=1e-11).cost
c0, c2 = prof(0, .06, 'free'), prof(-.002, .06, 'free'); kk, mm = np.linspace(-.006, .008, 29), np.linspace(0, .5, 26); KK, MM = np.linspace(-.006, .008, 1401), np.linspace(0, .5, 2501)
W = {}
for pr in ('free', 'flat'): ch = RectBivariateSpline(kk, mm, np.array([[prof(k, m, pr) for m in mm] for k in kk]))(KK, MM); W[pr] = np.exp(-(ch - ch.min())/2)
def b95(w): c_ = np.cumsum(w); return MM[np.searchsorted(c_/c_[-1], .95)]
at = lambda k, pr='free': b95(W[pr][abs(KK - k).argmin()]); closed = b95(W['free'][KK < 1e-9].sum(0)); both = b95(W['free'].sum(0)); wc = W['free'][KK < 1e-9].sum(0); io = np.interp(.0994, MM, wc)/np.interp(.059, MM, wc)
check("P8 the mass sum tightens on the closed side", abs(c0 - 10.42) < .02 and abs(c2 - c0 - 3.25) < .02 and at(0) > at(-.001) > at(-.002) and closed < at(0),
      f"test 322's chi2 {c0:.2f}, {c2 - c0:.2f}; 95% (free-curvature priors): Omega_k = 0 {at(0):.3f}, -0.0010 {at(-.001):.3f}, -0.0015 {at(-.0015):.3f}, -0.0020 {at(-.002):.3f}, closed side {closed:.3f}, both signs {both:.3f} eV; flat-model priors at 0: {at(0, 'flat'):.3f}; inverted/normal weight {io:.2f}")
check("C4 the open side relaxes it", at(.002) > at(.001) > at(0), f"+0.0010 {at(.001):.3f}, +0.0020 {at(.002):.3f} eV")
dm21, dm31, dm32 = 7.49e-5, 2.534e-3, 2.510e-3; no, io_ = dm21**.5 + dm31**.5, dm32**.5 + (dm32 - dm21)**.5; check("P9 the oscillation minima", abs(no - .059) < 5e-4 and abs(io_ - .099) < 6e-4, f"normal {no:.4f}, inverted {io_:.4f} eV")
e_, x_ = sp.symbols('eta chi'); T_, R_ = sp.tan((e_ + x_)/2) + sp.tan((e_ - x_)/2), sp.tan((e_ + x_)/2) - sp.tan((e_ - x_)/2); J_ = sp.Matrix([[sp.diff(q, v) for v in (e_, x_)] for q in (T_, R_)]); pb = J_.T*sp.diag(-1, 1)*J_; c2_ = sp.simplify(pb[1, 1])
s_k = mp.sqrt(mp.mpf('.0023')); X_ = mp.quad(lambda z: 1/mp.sqrt(H(z, .305, -.0023)**2 + 9.1e-5*(1 + z)**4), [0, 1, 10, 1090]); short = 1 - mp.sin(s_k*X_)/(s_k*X_)
check("P11 closed Friedmann is conformally flat; a fixed length on the leaf subtends 1/sin(chi)", sp.simplify(pb[0, 0] + c2_) == 0 and sp.simplify(pb[0, 1]) == 0 and sp.simplify(c2_/R_**2 - 1/sp.sin(x_)**2) == 0 and .003 < short < .005, f"at Omega_k = -0.0023 the distance to last scattering is {float(short):.1%} short")
print(f"\np5_checks: {sum(ok)}/{len(ok)} pass"); raise SystemExit(0 if all(ok) else 1)
