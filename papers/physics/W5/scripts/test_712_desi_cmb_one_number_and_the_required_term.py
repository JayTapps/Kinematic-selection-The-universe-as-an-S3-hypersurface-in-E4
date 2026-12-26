"""test_712 -- filed from P12's p12_checks, whose result numbers it uses.

P12 checks: DESI DR2 and the CMB against a closed universe with w = -1 fixed.

Data, embedded: DESI DR2 BAO (13 numbers, arXiv:2503.14738) and DESI's own compression of the CMB into
(theta_*, omega_b, omega_bc) with every late-time effect marginalised (the same paper, Appendix A). omega_bc is baryons
plus cold dark matter. The compression needs no assumption about curvature, dark energy or neutrino mass, so one prior
serves every model here. z_*, r_* and r_d are fits to CAMB 1.6 (35 cosmologies, largest error 2e-6). Neutrinos: a Fermi-Dirac
gas, one massive state; a negative mass reverses the mass's effect on their density (Elbers et al. 2025).

"The shift s": the CMB's omega_bc is lowered by s of its own standard deviations (0.00122), and theta_* and omega_b move
with it along their correlation.

Checks
 P1 distances agree with CAMB to 2e-5; the refit gives DESI's published gain for evolving dark energy with this CMB prior
    (8.0) within 0.2, and DESI+CMB's published curvature 0.0023 +- 0.0011 within half its error
 P2 Proposition 2: with the neutrino mass free the best chi^2 does not depend on s (spread below 0.04 for s = 0..4, where at
    fixed mass it changes by 4.9), and after profiling, the neutrino's response is the shift's (cosine above 0.998)
 P3 formula (4): omega_nu = Omega_m h^2 - omega_bc, with Omega_m and h r_d from BAO and theta_* and the CMB's omega_b and
    omega_bc, gives the fitted neutrino mass within 0.02 eV; formula (5) gives its change with s within 10%
 P4 the three hints vanish together: curvature at s = 2.7 +- 0.1, neutrino mass 0.06 eV at s = 2.6 +- 0.1, and there the
    evolving-w gain is below 2.6 for two parameters
 P5 one number is enough: the best shift gains 4.9 (2.2 sigma) and leaves chi^2 within 0.05 of BAO's alone
 P6 the best fits move along one line, Omega_k = 0.0134 (0.06 - mnu/eV), within 2e-4
 P7 no field with w >= -1 gains anything on DESI + CMB: neither (w0, wa) with w >= -1 throughout nor a rolling
    scalar with an exponential potential
 P8 the closed side: Delta chi^2 = 4 at |Omega_k| = 0.00095, and 0.0023 with the offset removed; a_0 in Planck lengths;
    the edge -0.0045 excluded by more than 25
 P9 neutrino mass, 95%: 0.098 eV flat, 0.080 at -0.001, 0.068 at -0.002; 0.196 flat with the offset removed
 P10 leave one tracer out: the shift needed stays between 2.1 and 3.0; the z = 0.706 galaxies matter most
 P11 the optical depth: raising the CMB's H0 by the published 0.80 km/s/Mpc (tau = 0.09) is s = 1.4, where the evolving-w
    preference is 1.5 sigma, as published
 P12 Proposition 1: the well's energy, mode by mode, is n/(8 pi^2 l^4), whose sum under the wall is 3/(8 pi G l^2)
 P13 second-order tensors: P_T/P_zeta on CMB scales, and the radiation-era constant 0.8222
 P14 first-order tensors: with the propagator's 32 pi G, scalar and tensor modes integrated through Starobinsky's inflation give
    r = 16 eps within 3% and n_t = -2 eps within 3%, so n_t < 0; for a constant eps the tilt is -2 eps/(1 - eps), positive only
    for eps < 0, which is w < -1
 P15 Corollary 1: with matter only, or radiation only, a closed leaf stops; with the term, da/dt^2 is least at a^3 = G M l^2 and is
    positive there exactly for l < 3 sqrt3 G M, the same as Omega_L > 4 |Omega_k|^3/27 Omega_m^2 and as a mass M having no horizon;
    integrated on both sides of the bound the leaf grows for ever or turns back; radiation helps; the measured leaf passes by more
    than 5000 (added 24 December)
Controls
 C1 the opposite shift strengthens all three hints
 C2 shifting omega_b alone does not remove them
 C3 a phantom field allowed: (w0, wa) free gains 8
 C4 a negative term, however small, turns a closed leaf back
"""
import sys
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import chi2 as c2, norm
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp

C = 299792.458
OG, NE, TC = 2.4728e-5, 3.044, 2.7255
BZ = np.array([0.295, 0.51, 0.51, 0.706, 0.706, 0.934, 0.934, 1.321, 1.321, 1.484, 1.484, 2.33, 2.33])
BK = "VMHMHMHMHMHHM"
BV = np.array([7.94167639, 13.58758434, 21.86294686, 17.35069094, 19.45534918, 21.57563956, 17.64149464, 27.60085612,
               14.17602155, 30.51190063, 12.81699964, 8.631545674846294, 38.988973961958784])
BC = np.zeros((13, 13))
for i, j, v in [(0, 0, .00578998687), (1, 1, .0283473742), (1, 2, -.0326062007), (2, 2, .18392804), (3, 3, .0323752442),
                (3, 4, -.0237445646), (4, 4, .111469198), (5, 5, .0261732816), (5, 6, -.0112938006), (6, 6, .0404183878),
                (7, 7, .105336516), (7, 8, -.0290308418), (8, 8, .0504233092), (9, 9, .583020277), (9, 10, -.195215562),
                (10, 10, .268336193), (11, 11, .0102136194), (11, 12, -.0231395216), (12, 12, .282685779)]:
    BC[i, j] = BC[j, i] = v
BI = np.linalg.inv(BC)
MU = np.array([.01041, .02223, .14208])
CC = 1e-9 * np.array([[.006621, .12444, -1.1929], [.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]])
CI = np.linalg.inv(CC)
S0 = np.sqrt(CC[2, 2])
DIR = CC[:, 2] / CC[2, 2]
CAL = {'zs': [6.99399777, -0.0277270543, 0.0114262129, 0.0116666283, -0.00901731613, 0.00292344569],
       'rs': [4.97389309, -0.0776571206, -0.25401367, -0.0435775437, 0.00993795423, -0.0471472715],
       'rd': [4.99245994, -0.128508168, -0.25527112, -0.0349522603, 0.0137859505, -0.0468577096]}


def cal(n, ob, obc):
    x, y = np.log(ob / .02223), np.log(obc / .14208)
    return np.exp(np.dot(CAL[n], [1, x, y, x * x, x * y, y * y]))


gx, gw = np.polynomial.laguerre.laggauss(60)
YY = np.concatenate([[0], np.geomspace(1e-3, 3e3, 400)])
FF = np.array([np.sum(gw * np.exp(gx) * gx**2 * np.sqrt(gx**2 + y * y) / (np.exp(gx) + 1)) for y in YY]) / (7 * np.pi**4 / 120)
KT = 8.617333e-5 * TC * (4 / 11)**(1 / 3) * (NE / 3)**.25
ONE = (NE / 3) * (7 / 8) * (4 / 11)**(4 / 3) * OG
XG = np.linspace(0, np.log(1150.), 2400 + 1)
ZG, DX = np.expm1(XG), XG[1] - XG[0]


def nu(m, a):
    return ONE * a**-4 * (3 + np.sign(m) * (np.interp(abs(m) * a / KT, YY, FF) - 1))


_tab = {}


def scalar_table(lam, Om):
    """A canonical field with V = V0 exp(-lam phi), frozen early: density relative to today against ln a."""
    def rhs(N, v):
        x, y = v
        w = x * x - y * y
        return [-3 * x + np.sqrt(1.5) * lam * y * y + 1.5 * x * (1 + w), -np.sqrt(1.5) * lam * x * y + 1.5 * y * (1 + w)]

    def run(q):
        return solve_ivp(rhs, (-5, 0), [0, np.exp(q)], rtol=1e-8, atol=1e-12, dense_output=True)
    q = brentq(lambda q: np.sum(run(q).y[:, -1]**2) - (1 - Om), -12, -4)
    N = np.linspace(-5, 0, 400)
    x, y = run(q).sol(N)
    w = (x * x - y * y) / (x * x + y * y)
    I = np.concatenate([[0], np.cumsum(1 + (w[1:] + w[:-1]) / 2) * (N[1] - N[0])])
    return N, np.exp(3 * (I[-1] - I)), w[-1]


def E2h2(z, p):
    a = 1 / (1 + z)
    h2, Ok, m = p['h']**2, p.get('Ok', 0.), p.get('mnu', .06)
    n0 = float(nu(m, np.array(1.)))
    ode = h2 * (1 - Ok) - p['obc'] - OG - n0
    if 'lam' in p:
        k = (round(p['lam'], 3), round((p['obc'] + n0) / h2, 3))
        if k not in _tab:
            _tab[k] = scalar_table(*k)
        N, f, _ = _tab[k]
        de = np.where(np.log(a) < -5, f[0], np.interp(np.log(a), N, f))
    else:
        w0, wa = p.get('w0', -1.), p.get('wa', 0.)
        de = a**(-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))
    return OG * a**-4 + nu(m, a) + p['obc'] * a**-3 + Ok * h2 * a**-2 + ode * de


class Dist:
    def __init__(self, p):
        e = E2h2(ZG, p)
        self.bad = bool(np.any(e <= 0))
        self.p = p
        if self.bad:
            return
        g = C / 100 / np.sqrt(e) * (1 + ZG)
        dc = np.concatenate([[0], np.cumsum((g[:-2:2] + 4 * g[1::2] + g[2::2]) * DX / 3)])
        self.cs = CubicSpline(XG[::2], dc)
        self.Ok, self.dh = p.get('Ok', 0.), C / 100 / p['h']

    def DM(self, z):
        d = self.cs(np.log1p(z))
        if abs(self.Ok) < 1e-12:
            return d
        q = np.sqrt(abs(self.Ok))
        return self.dh / q * (np.sinh(q * d / self.dh) if self.Ok > 0 else np.sin(q * d / self.dh))

    def DH(self, z):
        return C / 100 / np.sqrt(E2h2(z, self.p))


def bao(d, rd):
    M, H = d.DM(BZ), d.DH(BZ)
    return np.array([m if k == 'M' else hh if k == 'H' else (z * m * m * hh)**(1 / 3) for z, k, m, hh in zip(BZ, BK, M, H)]) / rd


def cmb(d, ob, obc):
    return np.array([cal('rs', ob, obc) / float(d.DM(cal('zs', ob, obc))), ob, obc])


def chi2(p, sn=None, mu=MU, use_cmb=True, bi=None):
    if p.get('w0', -1) + p.get('wa', 0) >= 0 or not (.018 < p['ob'] < .027 and .11 < p['obc'] < .18 and .4 < p['h'] < 1):
        return 1e10
    if 'lam' in p and not 0 < p['lam'] < 1.6:
        return 1e10
    d = Dist(p)
    if d.bad:
        return 1e10
    r = bao(d, cal('rd', p['ob'], p['obc'])) - BV
    c = r @ (BI if bi is None else bi) @ r
    if use_cmb:
        q = cmb(d, p['ob'], p['obc']) - mu
        c += q @ CI @ q
    if sn is not None:
        c += sn.chi2(d)
    return float(c)


def nm(f, x):
    for tol in (1e-5, 1e-6):
        r = minimize(f, x, method='Nelder-Mead', options=dict(xatol=tol, fatol=tol / 10, maxiter=8000, maxfev=8000))
        x = r.x
    return r


SC = {'Ok': 1e-3, 'w0': .1, 'wa': .4, 'mnu': .05, 'lam': .2}


def fit(ex=(), x0=(), fixed={}, sn=None, mu=MU, bi=None):
    names = ['ob', 'obc', 'h'] + list(ex)
    sc = np.array([1.5e-4, 1.2e-3, 4e-3] + [SC[e] for e in ex])
    b = np.array([.0223, .1412, .682] + list(x0))
    r = nm(lambda y: chi2({**dict(zip(names, b + y * sc)), **fixed}, sn, mu, bi=bi), np.zeros(len(b)))
    return dict(zip(names, b + r.x * sc)), r.fun


def fit_nophantom(sn=None, mu=MU):
    """(w0, wa) with w >= -1 at every redshift: w0 = -1 + a^2, w0 + wa = -1 + b^2."""
    out = []
    for x in ((.3, .0), (.4, .4), (.05, .05)):
        r = nm(lambda y: chi2(dict(ob=.0223 + y[0] * 1.5e-4, obc=.1412 + y[1] * 1.2e-3, h=.68 + y[2] * 4e-3,
                                   w0=-1 + y[3]**2, wa=y[4]**2 - y[3]**2), sn, mu), [0, 0, 0, *x])
        out.append((r.fun, -1 + r.x[3]**2, -1 + r.x[4]**2))
    return min(out)


def shifted(s):
    return MU - s * S0 * DIR


def sig(d, k):
    return float(norm.isf(c2.sf(max(d, 0), k) / 2))


FAILS = []


def check(name, ok, text):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {text}", flush=True)
    if not ok:
        FAILS.append(name)


def main():
    # P1
    d = Dist(dict(ob=.0223, obc=.141, h=.6817, Ok=-.001))
    camb = {.5: 1936.347088133728, 2.33: 5748.2400129214075, 1089.: 13873.988851171942}
    err = max(abs(float(d.DM(np.array(z))) / v - 1) for z, v in camb.items())
    F = fit()
    O = fit(('Ok',), (.002,))
    M = fit(('mnu',), (0.,))
    W = min((fit(('w0', 'wa'), x) for x in ((-.5, -1.5), (-.7, -.8))), key=lambda t: t[1])
    check('P1', err < 2e-5 and abs(F[1] - W[1] - 8.0) < .2 and abs(O[0]['Ok'] - .0023) < .00055,
          f"distances against CAMB {err:.1e}; evolving w gains {F[1]-W[1]:.2f} (published 8.0), {sig(F[1]-W[1],2):.2f} sigma, at "
          f"({W[0]['w0']:.2f}, {W[0]['wa']:.2f}); Omega_k = {O[0]['Ok']:.5f}, gain {F[1]-O[1]:.2f}; mnu = {M[0]['mnu']:.3f} eV, gain {F[1]-M[1]:.2f}")
    # shifts
    rows = {}
    for s in (0, 1, 2, 3, 4):
        m = shifted(s)
        rows[s] = [fit(mu=m)[1], fit(('Ok',), (.001,), mu=m), fit(('mnu',), (0.,), mu=m)]
    free = [rows[s][2][1] for s in rows]
    p0 = {**F[0], 'Ok': 0., 'mnu': .06, 'w0': -1., 'wa': 0.}
    Lb, Lc = np.linalg.cholesky(BI).T, np.linalg.cholesky(CI).T

    def vec(p):
        d = Dist(p)
        return np.r_[Lb @ bao(d, cal('rd', p['ob'], p['obc'])), Lc @ cmb(d, p['ob'], p['obc'])]
    st = dict(ob=1e-5, obc=1e-4, h=1e-3, Ok=1e-3, mnu=.02, w0=.02, wa=.05)
    J = {k: (vec({**p0, k: p0[k] + e}) - vec({**p0, k: p0[k] - e})) / (2 * e) for k, e in st.items()}
    Q, _ = np.linalg.qr(np.c_[J['ob'], J['obc'], J['h']])
    V = {k: J[k] - Q @ (Q.T @ J[k]) for k in ('Ok', 'mnu', 'w0', 'wa')}
    sh = np.r_[np.zeros(13), Lc @ (-S0 * DIR)]
    sh = sh - Q @ (Q.T @ sh)
    cos = {k: float(v @ sh / np.linalg.norm(v) / np.linalg.norm(sh)) for k, v in V.items()}
    check('P2', max(free) - min(free) < .04 and cos['mnu'] > .998,
          f"best chi^2 with the mass free, s = 0..4: {np.round(free, 3)}; at fixed mass {np.round([rows[s][0] for s in rows], 2)}; "
          f"cosines with the shift { {k: round(v, 4) for k, v in cos.items()} }")
    # P3: BAO alone, then BAO with theta_*, at the CMB's own omega_b and omega_bc
    r = nm(lambda y: chi2(dict(ob=.02223, obc=y[0] * y[1]**2 - .06 / 93.14, h=y[1]), use_cmb=False), [.298, .685])
    OmB, bchi = r.x[0], r.fun

    def geo(y):
        d = Dist(dict(ob=MU[1], obc=MU[2], h=y[1], mnu=93.14 * (y[0] * y[1]**2 - MU[2])))
        if d.bad:
            return 1e10
        q = bao(d, cal('rd', MU[1], MU[2])) - BV
        return float(q @ BI @ q + (cmb(d, MU[1], MU[2])[0] - MU[0])**2 * CI[0, 0])
    r = nm(geo, [.298, .685])
    Om, h = r.x
    pred = 93.14 * (Om * h**2 - MU[2])
    slope = 93.14 * S0 * ((1 - 2 * .2553) + 2 * .1285 * -DIR[1] * MU[2] / MU[1])
    got = (rows[4][2][0]['mnu'] - rows[0][2][0]['mnu']) / 4
    check('P3', abs(pred - M[0]['mnu']) < .02 and abs(slope / got - 1) < .1,
          f"BAO alone: Omega_m = {OmB:.4f}, chi^2 = {bchi:.2f}. BAO and theta_*: Omega_m = {Om:.4f}, h r_d = {h*cal('rd', MU[1], MU[2]):.2f} Mpc, h = {h:.4f}; "
          f"omega_m = {Om*h**2:.5f} against omega_bc = {MU[2]:.5f}, so mnu = {pred:.3f} eV (fit {M[0]['mnu']:.3f}); per unit s, +{slope:.3f} eV by (4), fit +{got:.3f}")
    # P4
    sO = brentq(lambda s: fit(('Ok',), (.0,), mu=shifted(s))[0]['Ok'], 2.4, 3.0, xtol=1e-3)
    sM = brentq(lambda s: fit(('mnu',), (.05,), mu=shifted(s))[0]['mnu'] - .06, 2.3, 2.9, xtol=1e-3)
    m = shifted(2.6)
    a, w = fit(mu=m)[1], min(fit(('w0', 'wa'), x, mu=m)[1] for x in ((-.7, -.8), (-.9, -.2)))
    check('P4', abs(sO - 2.7) < .1 and abs(sM - 2.6) < .1 and a - w < 2.6,
          f"curvature vanishes at s = {sO:.2f}, the mass is 0.06 eV at s = {sM:.2f}; at s = 2.6 evolving w gains {a-w:.2f} ({sig(a-w,2):.2f} sigma)")
    # P5
    r = minimize(lambda q: fit(mu=shifted(q[0]))[1], [2.6], method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-5))
    ss, g = r.x[0], F[1] - r.fun
    check('P5', abs(g - 4.9) < .1 and abs(r.fun - bchi) < .05,
          f"best shift {ss:.2f} (omega_bc = {MU[2]-ss*S0:.4f} for {MU[2]:.4f}), gain {g:.2f} = {np.sqrt(g):.2f} sigma; chi^2 left {r.fun:.2f}, BAO alone {bchi:.2f}")
    # P6
    dev = max(abs(rows[s][1][0]['Ok'] - .0134 * (.06 - rows[s][2][0]['mnu'])) for s in rows)
    check('P6', dev < 2e-4, "(mnu, Omega_k) for s = 0..4: " + ", ".join(f"({rows[s][2][0]['mnu']:.3f}, {rows[s][1][0]['Ok']:.5f})" for s in rows)
          + f"; largest distance from the line {dev:.1e}")
    # P7
    n = fit_nophantom()
    lam = [round(fit(fixed=dict(lam=l))[1] - F[1], 2) for l in (.3, .7, 1.1)]
    check('P7', F[1] - n[0] < .01 and min(lam) > -.01, f"gain with w >= -1: {F[1]-n[0]:.4f}; exponential potential, chi^2 cost at lambda = 0.3, 0.7, 1.1: {lam}")
    # P8
    out = []
    for s in (0, 2.6):
        f0 = fit(fixed=dict(Ok=-1e-9), mu=shifted(s))
        e = brentq(lambda x: fit(fixed=dict(Ok=x), mu=shifted(s))[1] - f0[1] - 4, -.006, -1e-5, xtol=1e-6)
        a0 = C / 100 / f0[0]['h'] / np.sqrt(-e) * 3.0856776e22 / 1.616255e-35
        out.append((e, a0))
    ed = fit(fixed=dict(Ok=-.0045))[1] - F[1]
    check('P8', abs(out[0][0] + .00095) < 3e-5 and abs(out[1][0] + .0023) < 1e-4 and ed > 25,
          f"|Omega_k| < {-out[0][0]:.5f} (a_0 > {out[0][1]:.2e} Planck lengths); offset removed {-out[1][0]:.5f} ({out[1][1]:.2e}); at -0.0045 Delta chi^2 = {ed:.1f}")
    # P9
    def n95(Ok, mu=MU):
        g = np.linspace(0, .5, 26)
        c = np.array([fit(fixed=dict(Ok=Ok, mnu=x), mu=mu)[1] for x in g])
        f = np.linspace(0, .5, 2001)
        L = np.exp(-(CubicSpline(g, c)(f) - c.min()) / 2)
        return float(f[np.searchsorted(np.cumsum(L) / L.sum(), .95)])
    v = [n95(0), n95(-.001), n95(-.002), n95(0, shifted(2.6))]
    check('P9', np.allclose(v, [.098, .080, .068, .196], atol=.002), f"95% bounds {np.round(v, 4)} eV")
    # P10
    txt, vals = [], []
    for name, ix in {'0.295': [0], '0.51': [1, 2], '0.706': [3, 4], '0.934': [5, 6], '1.32': [7, 8], '1.48': [9, 10], '2.33': [11, 12]}.items():
        k = [i for i in range(13) if i not in ix]
        X = np.zeros((13, 13))
        X[np.ix_(k, k)] = np.linalg.inv(BC[np.ix_(k, k)])
        r = minimize(lambda q: fit(mu=shifted(q[0]), bi=X)[1], [2.6], method='Nelder-Mead', options=dict(xatol=1e-2, fatol=1e-4))
        g = fit(bi=X)[1] - r.fun
        vals.append((r.x[0], g))
        txt.append(f"{name}: {r.x[0]:.2f} (gain {g:.1f})")
    check('P10', all(2.05 < q[0] < 3.05 for q in vals) and min(vals, key=lambda q: q[1]) == vals[2], "shift needed without z = " + ", ".join(txt))
    # P11
    def h_cmb(s):
        m = shifted(s)
        return brentq(lambda h: cmb(Dist(dict(ob=m[1], obc=m[2], h=h)), m[1], m[2])[0] - m[0], .6, .75)
    st = brentq(lambda s: h_cmb(s) - h_cmb(0) - .0080, 0, 5)
    m = shifted(st)
    g = fit(mu=m)[1] - fit(('w0', 'wa'), (-.6, -1.), mu=m)[1]
    o = fit(('Ok',), (.001,), mu=m)[0]['Ok']
    check('P11', abs(st - 1.44) < .05 and abs(sig(g, 2) - 1.5) < .1, f"CMB alone h = {h_cmb(0):.4f}; +0.0080 is s = {st:.2f}, evolving w {sig(g,2):.2f} sigma, Omega_k = {o:.5f}")
    # P12
    import sympy as sp
    n, l, si, La = sp.symbols('n l sigma Lambda', positive=True)
    mode = sp.simplify(si / 2 * n**2 * (n**2 - 1) / l**2 * l / (2 * si * n * (n**2 - 1)) / (2 * sp.pi**2 * l**3))
    lead = sp.limit(sp.summation(n, (n, 2, sp.Symbol('N', positive=True))) / sp.Symbol('N', positive=True)**2, sp.Symbol('N', positive=True), sp.oo)
    rho = lead * (La * l)**2 / (8 * sp.pi**2 * l**4)
    G = 6 * sp.pi / La**2
    check('P12', sp.simplify(mode - n / (8 * sp.pi**2 * l**4)) == 0 and sp.simplify(rho - 3 / (8 * sp.pi * G * l**2)) == 0,
          f"per mode {mode}; summed to n = Lambda l: {sp.simplify(rho)} = 3/(8 pi G l^2)")
    # P13
    def T(k):
        q = k / .1427
        x = 2.34 * q
        return np.log1p(x) / x * (1 + 3.89 * q + (16.1 * q)**2 + (5.46 * q)**3 + (6.71 * q)**4)**-.25
    As, ns = 2.1e-9, .9649
    rat = []
    for k in (1e-4, 2e-3, 1e-2, 5e-2):
        lv = np.linspace(np.log(1e-3), np.log(3e4), 4001)
        lv = (lv[1:] + lv[:-1]) / 2
        v = np.exp(lv)[:, None]
        x = (np.arange(300) + .5) / 300
        lo, hi = np.abs(1 - v), 1 + v
        u = lo + (hi - lo) * x
        q = ((4 * v * v - (1 + v * v - u * u)**2) / (4 * u * v))**2 * (T(k * u) * T(k * v))**2 * (u * v * (k / .05)**2)**(ns - 1)
        Jk = np.sum(q * v * (hi - lo) / 300) * (lv[1] - lv[0])
        rat.append(2 * 1.44 * As * Jk / (k / .05)**(ns - 1))
    t = np.sort(np.concatenate([np.sqrt(3) - 1 + np.sign(e) * np.abs(e)**3 for e in [np.linspace(-(np.sqrt(3) - 1)**(1 / 3), 0, 3000)]]
                               + [np.sqrt(3) - 1 + np.geomspace(1e-12, 1e4, 9000)]))
    tm, dt = (t[1:] + t[:-1]) / 2, np.diff(t)
    sx = (np.arange(400) + .5) / 200 - 1
    tt, s = tm[:, None], sx[None, :]
    u, v = (tt + s + 1) / 2, (tt - s + 1) / 2
    A = u * u + v * v - 3
    L = -4 * u * v + A * np.log(np.abs((3 - (u + v)**2) / (3 - (u - v)**2)))
    I2 = .5 * (3 * A / (4 * (u * v)**3))**2 * (L**2 + np.pi**2 * A**2 * (u + v > np.sqrt(3)))
    crd = 4 / 24 * np.sum(.5 * ((4 * v * v - (1 + v * v - u * u)**2) / (4 * u * v))**2 * I2 * dt[:, None]) / 200
    om = [.39 * 4.18e-5 * crd * (As * (2 * np.pi * f / 2.99792458e8 * 3.0856776e22 / .05)**(ns - 1))**2 for f in (1e-9, 1e-3, 1.)]
    lin = .39 * 4.18e-5 / 24 * .003 * As
    check('P13', abs(crd - .8222) < .002 and max(rat) < 1e-6 and max(om) < 1e-22 < lin,
          f"P_T/P_zeta at k = 1e-4, 2e-3, 1e-2, 5e-2 per Mpc: {', '.join(f'{x:.1e}' for x in rat)}; radiation-era constant {crd:.4f}; "
          f"Omega_GW h^2 at 1 nHz, 1 mHz, 1 Hz: {', '.join(f'{x:.1e}' for x in om)}; linear tensors at r = 0.003: {lin:.1e}")
    # P14, reduced Planck units: H^2 = V/(3 - p^2/2), p = dphi/dN, eps = p^2/2
    b = np.sqrt(2 / 3)
    V, dV = lambda f: (1 - np.exp(-b * f))**2, lambda f: 2 * b * np.exp(-b * f) * (1 - np.exp(-b * f))
    H2 = lambda f, p: V(f) / (3 - p * p / 2)
    dp = lambda f, p: -(3 - p * p / 2) * (p + dV(f) / V(f))
    end = lambda n, y: y[1]**2 / 2 - 1
    end.terminal = True
    bg = solve_ivp(lambda n, y: [y[1], dp(*y)], (0, 200), [5.75, -.02], events=end, rtol=1e-10, atol=1e-12, dense_output=True)
    Ne = bg.t[-1]

    def power(Nx):
        kk = np.exp(Nx) * np.sqrt(H2(*bg.sol(Nx)))
        N0 = brentq(lambda n: np.exp(n) * np.sqrt(H2(*bg.sol(n))) - kk / 100, Nx - 8, Nx)

        def rhs(n, y):
            f, p = bg.sol(n)
            e, q = p * p / 2, (kk / np.exp(n))**2 / H2(f, p)
            # h'' + (3 - eps) h' + (k/aH)^2 h = 0 for tensors; the same with 2 p'/p added for the curvature perturbation
            return [y[2], y[3], -(3 - e) * y[2] - q * y[0], -(3 - e) * y[3] - q * y[1],
                    y[6], y[7], -(3 - e + 2 * dp(f, p) / p) * y[6] - q * y[4], -(3 - e + 2 * dp(f, p) / p) * y[7] - q * y[5]]
        f, p = bg.sol(N0)
        a0, h0 = np.exp(N0), np.sqrt(H2(f, p))
        w = kk / (a0 * h0)
        s = dp(f, p) / p
        y0 = [1, 0, -1, -w, 1, 0, -(1 + s), -w]                  # in units of 1/(a0 sqrt(2k)), and of the same over |p| for the curvature
        y = solve_ivp(rhs, (N0, Nx + 6), y0, rtol=1e-9, atol=1e-11, method='DOP853').y[:, -1]
        pre = kk**2 / (2 * a0**2) / (2 * np.pi**2)
        return kk, 8 * pre * (y[0]**2 + y[1]**2), pre * (y[4]**2 + y[5]**2) / p**2, bg.sol(Nx)[1]**2 / 2
    rows = []
    for Nb in (60, 50):
        k1, T1, S1, e1 = power(Ne - Nb)
        k2, T2, S2, e2 = power(Ne - Nb + .2)
        rows.append((Nb, T1 / S1, 16 * e1, np.log(T2 / T1) / np.log(k2 / k1), -(e1 + e2)))
    ok = all(abs(q[1] / q[2] - 1) < .03 and abs(q[3] / q[4] - 1) < .03 and q[3] < 0 for q in rows)
    es = sp.symbols('es')
    tilt = sp.simplify(3 - 2 * (sp.Rational(3, 2) + es / (1 - es)))        # power-law inflation: nu = 3/2 + eps/(1 - eps)
    ok = ok and sp.simplify(tilt + 2 * es / (1 - es)) == 0 and tilt.subs(es, sp.Rational(-1, 10)) > 0
    check('P14', bool(ok), '; '.join(f"{q[0]} e-folds before the end r = {q[1]:.5f} (16 eps = {q[2]:.5f}), n_t = {q[3]:.6f} (-2 eps = {q[4]:.6f})" for q in rows))
    # P15
    GM, el, x = sp.symbols('GM ell x', positive=True)
    rhs2 = 2 * GM / x + x**2 / el**2 - 1
    xm = (GM * el**2)**sp.Rational(1, 3)
    ok = sp.solve(2 * GM / x - 1, x) == [2 * GM] and sp.simplify(sp.diff(rhs2, x).subs(x, xm)) == 0
    ok = ok and sp.simplify(rhs2.subs(x, xm) - (3 * (GM / el)**sp.Rational(2, 3) - 1)) == 0
    Om_, OL_, Ok_ = sp.symbols('Om OL Ok', positive=True)                    # GM = Om/2 Ok^{3/2}, l = 1/sqrt(OL), in units of c/H0
    ok = ok and sp.simplify(27 * (Om_ / 2 / Ok_**sp.Rational(3, 2))**2 * OL_ - sp.Rational(27, 4) * Om_**2 * OL_ / Ok_**3) == 0
    horizon = 1 - 2 * GM / x - x**2 / el**2                                  # a mass M with the term: no horizon when this is never positive
    ok = ok and sp.simplify(horizon + rhs2) == 0

    def grows(lam, rad=0., gm=1.):
        """a'' from a = 0.05 on the expanding branch, in units GM = 1; lam = 1/l^2 (either sign). True if a passes 50 without stopping."""
        a0 = .05
        v0 = np.sqrt(rad / a0**2 + 2 * gm / a0 + lam * a0**2 - 1)
        stop = lambda t, y: y[1]
        far = lambda t, y: y[0] - 50
        stop.terminal = far.terminal = True
        r = solve_ivp(lambda t, y: [y[1], -rad / y[0]**3 - gm / y[0]**2 + lam * y[0]], (0, 5e4), [a0, v0], events=(stop, far), rtol=1e-10, atol=1e-12)
        return len(r.t_events[1]) > 0
    edge = 1 / 27
    sides = [grows(edge * 1.01), grows(edge * .99), grows(edge * .99, rad=.5), grows(0.)]
    f8 = fit(fixed=dict(Ok=-.0023), mu=shifted(2.6))[0]
    om8 = (f8['obc'] + .06 / 93.14) / f8['h']**2
    ol8 = 1 + .0023 - om8 - OG * (1 + .2271 * NE) / f8['h']**2
    margin = np.sqrt(27 * om8**2 * ol8 / 4 / .0023**3)
    least = 4 * .0023**3 / 27 / om8**2
    check('P15', bool(ok) and sides == [True, False, True, False] and margin > 5000 and least < 2.2e-8,
          f"grows for ever at 1.01, 0.99, 0.99 with radiation, and without the term: {sides}; Omega_m = {om8:.3f}, 3 sqrt3 GM/l = {margin:.0f}, Omega_L > {least:.1e}")
    # controls
    m = shifted(-2)
    f0 = fit(mu=m)[1]
    g = [f0 - fit(('Ok',), (.004,), mu=m)[1], f0 - fit(('mnu',), (-.2,), mu=m)[1], f0 - fit(('w0', 'wa'), (-.3, -2.2), mu=m)[1]]
    check('C1', g[0] > 2 * (F[1] - O[1]) and g[1] > 2 * (F[1] - M[1]) and g[2] > 1.5 * (F[1] - W[1]), f"s = -2: gains {np.round(g, 1)} against {np.round([F[1]-O[1], F[1]-M[1], F[1]-W[1]], 1)}")
    m = MU - np.array([0, 2.6 * np.sqrt(CC[1, 1]), 0])
    o, q = fit(('Ok',), (.002,), mu=m)[0]['Ok'], fit(('mnu',), (0.,), mu=m)[0]['mnu']
    check('C2', o > .002 and q < -.08, f"omega_b lowered by 2.6 of its own errors: Omega_k = {o:.4f}, mnu = {q:.3f}")
    check('C3', F[1] - W[1] > 7, f"free (w0, wa) gains {F[1]-W[1]:.2f} and crosses -1 at z = {1/(1+(1+W[0]['w0'])/W[0]['wa'])-1:.2f}")
    check('C4', not grows(-1e-3) and not grows(-1e-3, rad=.5), "a negative term turns the leaf back, with radiation too")
    print("\nALL PASS" if not FAILS else f"\nFAILED: {FAILS}")
    return bool(FAILS)


if __name__ == '__main__':
    sys.exit(main())
