#!/usr/bin/env python3
"""
test_324 -- SEVEN BLANKS OF ROWS 31-37 FILLED FROM GPT'S ATLAS WORK: THE TEMPERATURE AS A SPECTRAL RESIDUE,
            THE SHELLS' QUANTUM POTENTIAL AND SPECTRA, A FOLDED FAMILY'S TEMPERATURE AND BRANCH ENTROPY,
            THE CRITICAL SPINOR, AND TWO STRUCTURAL ENTRIES

Write-up: KS_extensions_writeup_oct26.md, L40 (derivation §87). Source: GPT's worked connections of
25 October (working docs/current/intake_25oct26/gpt_atlas_worked_connections_25oct26.md), checked here
independently: every computation below is written fresh, and 32.8 is checked on an actually computed
non-round spectrum, which the source did not do. Canon used: §34f-§34g (E = int sigma_2/4 pi G,
T = 3 int sigma_3/(2 pi int sigma_2) off the round leaf), Definition 21.1 (the shell metric
a^2 dr^2 + Phi^2/E^2 (dp^2 + dq^2), a = H/sqrt(1-k), H = Phi' - Phi E'/E), 34.1 (E'/E = -W.n),
row 32 (g = r^2(gamma + dzeta dzeta)), 36.1 (J_abs), 37.1 and 37.4 (restricted parallel spinors:
D psi = (H/2) psi, uniform density, Q = 0), 31.2 (the round kernel holds every f gamma), the dent law
zeta_n = 4 pi G a^2 delta rho_n/(n^2 - 4) (§33/34).

PRE-REGISTERED:
  P1 [M] 32.8. For a smooth closed leaf the primed zeta function of the bare Laplacian -Delta_g has
         Res_{3/2} = V/4pi^2 and Res_{1/2} = int R dV/48pi^2; with Gauss's R = 2 sigma_2 the ladder's
         E = int sigma_2/4piG = (6pi/G) Res_{1/2} and, at degree one, T = 1/(8 pi Res_{1/2}).
         Checked on the non-round radial graph r = 1 + 0.1 cos 2chi: its Laplacian spectrum computed
         (Rayleigh-Ritz in each l sector), the heat trace fitted at small t: a_0 = V to 1e-6 and
         a_1 = int R/6 to 1e-3; R computed intrinsically equals 2 sigma_2 pointwise to 1e-10; the
         spectral 1/(8 pi Res_{1/2}) equals 3 int sigma_3/(2 pi int sigma_2) to 1e-3. Round unit S^3:
         residues 1/2 and 1/4, T = 1/2pi.
         (First run: |R - 2 sigma_2| was 4.9e-7 at the two quadrature nodes 3e-5 from the poles, where
         the intrinsic formula's two 1/B^2 terms cancel in double precision; at 40 digits the same nodes
         give 1e-32, and int R, a_0, a_1 and T held to 1e-10. Re-posed: the pointwise identity is
         evaluated in 40-digit arithmetic at all 400 nodes; the claim and the tolerance are unchanged.)
  P2 [M] 34.4. On the shell metric, a shellwise amplitude A(r) has
         Delta_g A = sqrt(1-k) E^2/(H Phi^2) d_r[Phi^2 sqrt(1-k) A'/(H E^2)] (symbolic, general Phi,
         k, P, Q, S); with Phi = r, k = 0, P = Q = 0, S = e^{wr}, A = r: Delta_g r = 2/r - 3wz + O(w^2)
         with E'/E = -wz, so Q = -hbar^2/(m r^2) + 3 hbar^2 w z/(2 m r) + O(w^2): angular.
  P3 [M] 34.8. Each shell's metric Phi^2/E^2 (dp^2 + dq^2) has Gaussian curvature 1/Phi^2 for every
         P, Q, S (symbolic); its primed heat trace sum (2l+1) e^{-t l(l+1)} - 1/t tends to -2/3, so
         Z_shell(0) = -2/3, Res_{s=1} Z_shell = Phi^2 and ln det' shifts by (4/3) ln Phi.
  P4 [M] 36.6. The fixed-volume family r = c(1 + eps cos 2chi), volume 2 pi^2: the meridian curvature at
         the equator is proportional to (1 - eps)(1 - 5 eps), so the first fold is at eps = 1/5;
         int sigma_3 = 2 pi^2 throughout; the source's table is reproduced to 1e-6 by an independent
         code that integrates on the leaf rather than over normals: T = 0.159155, 0.158333, 0.155378,
         0.153006, 0.150085, 0.142970; J_abs/2pi^2 = 1, 1, 1, 1.123731, 1.313753, 1.726191; branch
         entropy 0, 0, 0, 0.400199, 0.543536, 0.684765 nats at eps = 0, 0.1, 0.2, 0.25, 0.3, 0.4. The
         temperature moves before any fold (eps = 0.1).
  P5 [M] 36.6, the fold's birth. With delta = eps - 1/5 and x = chi - pi/2,
         beta - pi/2 = -(25/4) delta x + (3/2) x^3 + ... (symbolic); exactly,
         J_abs - 2 pi^2 = 8 pi [G(beta(a)) - G(beta(pi - a))], G(b) = b/2 - sin 2b/4, at the fold points
         a, and J_abs/2pi^2 - 1 = (500/(9 sqrt2 pi)) delta^{3/2} (1 + O(delta)): ratio within 20 delta
         of one at delta = 1e-3 and 1e-4. The branch entropy H = C_H delta^{1/2}: local exponent
         within 0.01 of 1/2, and C_H equals the cubic normal form's value
         [dV/dchi(pi/2)/V] (5/sqrt18) I_h with I_h = int_{-2}^{2} h(xi) d xi, h the entropy of weights
         1/|xi_j^2 - 1| over the roots of xi^3 - 3 xi = const, to 1e-2 (the source gives about 1.85).
  P6 [M] 37.5. phi(x) = 2(1 + |x|^2)^{-3/2}(1 + i sigma.x)(1, 0) satisfies -i sigma.grad phi =
         (3/2)|phi| phi with |phi| = 2/(1 + |x|^2) exactly (symbolic): the stereographic image of the
         round Killing spinor, D psi = (3/2) psi (37.1), solves the critical Dirac equation, and
         |phi|^3 is the Moebius family's density u^3, normalised (int u^3 dV/2pi^2 = 1 to 1e-12 at
         boost 0.7 and 1.5).
  P7 [M] 31.4. The radial graph's first variation is pure trace, h = 2 eps f gamma a^2, in the round
         kernel (31.2); on a level-n density mode, delta Q_n = hbar^2 (n^2 - 1) delta rho_n/(4 m rho_0 a^2)
         (symbolic, n = 3 and 4), with delta rho_n = (n^2 - 4) zeta_n/(4 pi G a^2) from the dent law.
  P8 [M] 36.4. A smooth density pushed through a fold y = x^2 has density f(0)/sqrt(y) + O(1);
         the flat-y quantum potential of its square root is -5 hbar^2/(32 m y^2), while on the branch
         metric dx^2 = dy^2/4y a uniform density has Q = 0 (symbolic).
"""
import sys
import numpy as np
import sympy as sp
from scipy.special import eval_gegenbauer, gammaln
from scipy.linalg import eigh
from scipy.integrate import quad, IntegrationWarning
import warnings
# quad reports roundoff at the fold's integrable endpoints; the values are cross-checked against the source's
# normal-space integration and the cubic normal form, so the warnings are silenced
warnings.filterwarnings("ignore", category=IntegrationWarning)
from scipy.optimize import brentq

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------- P1
print("P1  32.8: the temperature is the reciprocal of a spectral residue")


def graph_geom(chi, eps):
    """SO(3)-symmetric radial graph r = 1 + eps cos 2chi: warped-product data and principal curvatures."""
    r = 1 + eps * np.cos(2 * chi); rp = -2 * eps * np.sin(2 * chi); rpp = -4 * eps * np.cos(2 * chi)
    A = np.hypot(r, rp)                       # d sigma / d chi
    B = r * np.sin(chi)                       # radius of the orbit S^2
    km = (r * r + 2 * rp * rp - r * rpp) / A ** 3
    kp = (r * np.sin(chi) - rp * np.cos(chi)) / (A * B)
    return r, rp, rpp, A, B, km, kp


def intrinsic_R(chi, eps):
    """Scalar curvature of d sigma^2 + B^2 dOmega_2^2 from the intrinsic metric alone."""
    r, rp, rpp, A, B, km, kp = graph_geom(chi, eps)
    Bc = rp * np.sin(chi) + r * np.cos(chi)
    Bcc = rpp * np.sin(chi) + 2 * rp * np.cos(chi) - r * np.sin(chi)
    rppp = 8 * eps * np.sin(2 * chi)
    Ac = (r * rp + rp * rpp) / A
    Bs = Bc / A
    Bss = (Bcc * A - Bc * Ac) / A ** 3
    return 2 * (1 - Bs ** 2) / B ** 2 - 4 * Bss / B


def laplacian_spectrum(eps, nmax):
    xg, wg = np.polynomial.legendre.leggauss(2 * nmax + 80)
    chi = (xg + 1) * np.pi / 2; w = wg * np.pi / 2
    r, rp, rpp, A, B, km, kp = graph_geom(chi, eps)
    c, s = np.cos(chi), np.sin(chi)
    out = []
    for l in range(nmax):
        N = nmax - l; lam = l + 1.0; k = np.arange(N)
        logh = np.log(np.pi) + (1 - 2 * lam) * np.log(2) + gammaln(k + 2 * lam) - gammaln(k + 1) - np.log(k + lam) - 2 * gammaln(lam)
        nrm = np.exp(-0.5 * logh)
        C = np.array([eval_gegenbauer(kk, lam, c) for kk in k])
        dC = np.array([2 * lam * eval_gegenbauer(kk - 1, lam + 1, c) if kk > 0 else 0 * c for kk in k])
        phi = nrm[:, None] * (s ** l)[None, :] * C
        dphi = nrm[:, None] * ((l * s ** (l - 1) * c if l > 0 else 0 * c)[None, :] * C - (s ** (l + 1))[None, :] * dC)
        K = (dphi * (w * B ** 2 / A)) @ dphi.T + l * (l + 1) * (phi * (w * A)) @ phi.T
        M = (phi * (w * A * B ** 2)) @ phi.T
        out.append((l, eigh(K, M, eigvals_only=True)))
    return out


eps1 = 0.1
xg, wg = np.polynomial.legendre.leggauss(400)
chi = (xg + 1) * np.pi / 2; w = wg * np.pi / 2
r, rp, rpp, A, B, km, kp = graph_geom(chi, eps1)
dV = 4 * np.pi * B ** 2 * A
V = np.sum(w * dV)
s2 = 2 * km * kp + kp ** 2
s3 = km * kp ** 2
Rint = intrinsic_R(chi, eps1)
import mpmath as mp


def gauss_gap_mp(c, e):
    """R (intrinsic) - 2 sigma_2 (extrinsic) at one point, in 40-digit arithmetic (re-posed, see the docstring)."""
    with mp.workdps(40):
        c = mp.mpf(c); e = mp.mpf(e)
        r_ = 1 + e * mp.cos(2 * c); rp_ = -2 * e * mp.sin(2 * c); rpp_ = -4 * e * mp.cos(2 * c)
        A_ = mp.sqrt(r_ * r_ + rp_ * rp_); B_ = r_ * mp.sin(c)
        Bc = rp_ * mp.sin(c) + r_ * mp.cos(c); Bcc = rpp_ * mp.sin(c) + 2 * rp_ * mp.cos(c) - r_ * mp.sin(c)
        Ac = (r_ * rp_ + rp_ * rpp_) / A_
        R_ = 2 * (1 - (Bc / A_) ** 2) / B_ ** 2 - 4 * ((Bcc * A_ - Bc * Ac) / A_ ** 3) / B_
        km_ = (r_ * r_ + 2 * rp_ * rp_ - r_ * rpp_) / A_ ** 3; kp_ = (r_ * mp.sin(c) - rp_ * mp.cos(c)) / (A_ * B_)
        return float(abs(R_ - 2 * (2 * km_ * kp_ + kp_ ** 2)))


gauss_dev = max(gauss_gap_mp(c, eps1) for c in chi)
intR = np.sum(w * Rint * dV)
T_ladder = 3 * np.sum(w * s3 * dV) / (2 * np.pi * np.sum(w * s2 * dV))
spec = laplacian_spectrum(eps1, 180)
ts = np.geomspace(0.004, 0.04, 14)
y = np.array([(4 * np.pi * t) ** 1.5 * sum((2 * l + 1) * np.sum(np.exp(-ev * t)) for l, ev in spec) for t in ts])
coef = np.polynomial.polynomial.polyfit(ts, y, 5)
a0, a1 = coef[0], coef[1]
res32 = a0 / (4 * np.pi) ** 1.5 / (np.sqrt(np.pi) / 2)
res12 = a1 / (4 * np.pi) ** 1.5 / np.sqrt(np.pi)
T_spec = 1 / (8 * np.pi * res12)
ok = gauss_dev < 1e-10 and abs(a0 / V - 1) < 1e-6 and abs(a1 / (intR / 6) - 1) < 1e-3 and abs(T_spec / T_ladder - 1) < 1e-3
ok &= abs(res32 - V / (4 * np.pi ** 2)) < 1e-6 * V
# round unit S^3: eigenvalues n^2 - 1, multiplicity n^2
n = np.arange(1, 4000, dtype=float)
yr = np.array([(4 * np.pi * t) ** 1.5 * np.sum(n * n * np.exp(-(n * n - 1) * t)) for t in ts])
cr = np.polynomial.polynomial.polyfit(ts, yr, 5)
r32 = cr[0] / (4 * np.pi) ** 1.5 / (np.sqrt(np.pi) / 2); r12 = cr[1] / (4 * np.pi) ** 1.5 / np.sqrt(np.pi)
ok &= abs(r32 - 0.5) < 1e-8 and abs(r12 - 0.25) < 1e-6 and abs(1 / (8 * np.pi * r12) - 1 / (2 * np.pi)) < 1e-6
check("Res_{3/2} = V/4pi^2, Res_{1/2} = int R/48pi^2 on a computed non-round spectrum; R = 2 sigma_2; "
      "1/(8 pi Res_{1/2}) = the ladder's T", ok,
      f"eps = 0.1: a0/V - 1 = {a0 / V - 1:.1e}, a1/(int R/6) - 1 = {a1 / (intR / 6) - 1:.1e}, |R - 2 sigma_2| = {gauss_dev:.1e}, "
      f"T_spec = {T_spec:.7f}, T_ladder = {T_ladder:.7f}; round residues {r32:.8f}, {r12:.8f}")

# ---------------------------------------------------------------- P2
print("P2  34.4: a shellwise density has an angular quantum potential when the shells' centres drift")
rr, p, q = sp.symbols("r p q", real=True)
Phi, k, P, Qf, S, Af = (sp.Function(nm)(rr) for nm in ("Phi", "k", "P", "Q", "S", "A"))
E = ((p - P) ** 2 + (q - Qf) ** 2 + S ** 2) / (2 * S)
H = sp.diff(Phi, rr) - Phi * sp.diff(E, rr) / E
g_rr, g_pp = H ** 2 / (1 - k), Phi ** 2 / E ** 2
sqrtg = (H / sp.sqrt(1 - k)) * g_pp
lap = sp.diff(sqrtg / g_rr * sp.diff(Af, rr), rr) / sqrtg
claimed = sp.sqrt(1 - k) * E ** 2 / (H * Phi ** 2) * sp.diff(Phi ** 2 * sp.sqrt(1 - k) * sp.diff(Af, rr) / (H * E ** 2), rr)
ok = sp.simplify(lap - claimed) == 0
wv, rv, pv = sp.symbols("w r0 p0", positive=True)
sub = {Phi: rr, k: 0, P: 0, Qf: 0, S: sp.exp(wv * rr), Af: rr}
lap_ex = sp.simplify(lap.subs(sub).doit().subs({q: 0}))
EoverE = sp.simplify((sp.diff(E, rr) / E).subs(sub).doit().subs({q: 0}))
zexpr = sp.simplify(-sp.diff(EoverE, wv).subs(wv, 0))           # E'/E = -w z + O(w^2)
lin = sp.simplify(sp.diff(lap_ex, wv).subs(wv, 0))
ok &= sp.simplify(lap_ex.subs(wv, 0) - 2 / rr) == 0
ok &= sp.simplify(lin + 3 * zexpr) == 0
zval = float(zexpr.subs({rr: 1, p: sp.Rational(3, 4)}))
check("Delta_g A = sqrt(1-k) E^2/(H Phi^2) d_r[Phi^2 sqrt(1-k) A'/(H E^2)]; for S = e^{wr}: Delta r = 2/r - 3wz + O(w^2)", ok,
      f"z(p = 3/4, r = 1) = {zval:.4f}; Q's angular term 3 hbar^2 w z/(2 m r)")

# ---------------------------------------------------------------- P3
print("P3  34.8: every shell is intrinsically round")
pp, qq, Pp, Qp, Sp, Ph = sp.symbols("p q P Q S Phi", real=True)
Es = ((pp - Pp) ** 2 + (qq - Qp) ** 2 + Sp ** 2) / (2 * Sp)
lam_conf = sp.log(Ph / Es)          # metric e^{2 lam}(dp^2 + dq^2)
Kgauss = sp.simplify(-sp.exp(-2 * lam_conf) * (sp.diff(lam_conf, pp, 2) + sp.diff(lam_conf, qq, 2)))
ok = sp.simplify(Kgauss - 1 / Ph ** 2) == 0
l = np.arange(1, 20000, dtype=float)
consts = [np.sum((2 * l + 1) * np.exp(-t * l * (l + 1))) - 1 / t for t in (1e-3, 1e-4)]
# the full heat trace is 1/t + 1/3 + O(t); primed removes the zero mode: -2/3 + O(t)
ok &= abs(consts[-1] + 2 / 3) < 1e-4
check("shell metric Phi^2/E^2 (dp^2 + dq^2) has K = 1/Phi^2 for every P, Q, S; Z_shell(0) = -2/3, so ln det' shifts by (4/3) ln Phi",
      ok, f"primed heat constant at t = 1e-3, 1e-4: {consts[0]:.6f}, {consts[1]:.7f}")


# ---------------------------------------------------------------- P4
print("P4  36.6: a folded family's temperature, absolute curvature and branch entropy, computed together")


def fold_geom(x, e):
    r = 1 + e * np.cos(2 * x); rp = -2 * e * np.sin(2 * x); rpp = -4 * e * np.cos(2 * x)
    s = np.hypot(r, rp)
    km = (r * r + 2 * rp * rp - r * rpp) / s ** 3
    kp = (1 - e + 6 * e * np.cos(x) ** 2) / (r * s)
    dv = 4 * np.pi * r * r * np.sin(x) ** 2 * s
    beta = x - np.arctan(rp / r)
    return km, kp, dv, beta


def family(e):
    I = lambda f: quad(f, 0, np.pi, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
    vol = I(lambda x: fold_geom(x, e)[2])
    s2 = I(lambda x: (2 * fold_geom(x, e)[0] * fold_geom(x, e)[1] + fold_geom(x, e)[1] ** 2) * fold_geom(x, e)[2])
    s3 = I(lambda x: fold_geom(x, e)[0] * fold_geom(x, e)[1] ** 2 * fold_geom(x, e)[2])
    scale = (2 * np.pi ** 2 / vol) ** (1 / 3)
    T = 3 * s3 / (2 * np.pi * s2 * scale)
    if e <= 0.2:
        return dict(T=T, J=1.0, H=0.0, deg=s3 / (2 * np.pi ** 2))
    num = lambda x: (1 + e * np.cos(2 * x)) ** 2 + 8 * e * e * np.sin(2 * x) ** 2 + 4 * e * np.cos(2 * x) * (1 + e * np.cos(2 * x))
    a = brentq(num, 1e-9, np.pi / 2, xtol=1e-15)
    b_hi = fold_geom(a, e)[3]; b_lo = np.pi - b_hi
    G = lambda b: b / 2 - np.sin(2 * b) / 4
    J = (s3 + 2 * 4 * np.pi * (G(b_hi) - G(b_lo))) / (2 * np.pi ** 2)

    def h_of(beta0):
        roots = [brentq(lambda x: fold_geom(x, e)[3] - beta0, lo, hi, xtol=1e-15)
                 for lo, hi in ((0, a), (a, np.pi - a), (np.pi - a, np.pi))]
        wts = np.array([1 / abs(fold_geom(x, e)[0] * fold_geom(x, e)[1] ** 2) for x in roots])
        pj = wts / wts.sum()
        return float(-np.sum(pj * np.log(pj)))

    # leaf-side: H = (1/V) int h(beta(chi)) dV; h vanishes unless beta(chi) is in the belt (b_lo, b_hi)
    x1 = brentq(lambda x: fold_geom(x, e)[3] - b_lo, 0, a, xtol=1e-15)
    f = lambda x: h_of(min(max(fold_geom(x, e)[3], b_lo + 1e-15), b_hi - 1e-15)) * fold_geom(x, e)[2]
    half = quad(f, x1, a, epsabs=1e-12, epsrel=1e-11, limit=400)[0] + quad(f, a, np.pi / 2, epsabs=1e-12, epsrel=1e-11, limit=400)[0]
    return dict(T=T, J=J, H=2 * half / vol, deg=s3 / (2 * np.pi ** 2), a=a)


src = {0: (0.159155, 1.0, 0.0), 0.1: (0.158333, 1.0, 0.0), 0.2: (0.155378, 1.0, 0.0), 0.25: (0.153006, 1.123731, 0.400199),
       0.3: (0.150085, 1.313753, 0.543536), 0.4: (0.142970, 1.726191, 0.684765)}
ok = True; rows = []
for e, (T0, J0, H0) in src.items():
    rres = family(e)
    rows.append((e, rres["T"], rres["J"], rres["H"]))
    ok &= abs(rres["deg"] - 1) < 1e-10 and abs(rres["T"] - T0) < 1e-6 and abs(rres["J"] - J0) < 1e-6 and abs(rres["H"] - H0) < 1e-6
xs = sp.symbols("x"); es = sp.symbols("epsilon")
rS = 1 + es * sp.cos(2 * xs)
numS = rS ** 2 + 2 * sp.diff(rS, xs) ** 2 - rS * sp.diff(rS, xs, 2)
ok &= sp.factor(sp.simplify(numS.subs(xs, sp.pi / 2))) == sp.factor((1 - es) * (1 - 5 * es))
check("fold at eps = 1/5; degree one; the source's T, J_abs/2pi^2 and branch entropy reproduced to 1e-6 by leaf-side integration", ok,
      "; ".join(f"eps {e}: T {T:.6f}, J {J:.6f}, H {Hh:.6f}" for e, T, J, Hh in rows))

# ---------------------------------------------------------------- P5
print("P5  36.6: the fold's birth: absolute curvature as delta^{3/2}, branch entropy as delta^{1/2}")
dl, xx = sp.symbols("delta x")
rB = 1 + (sp.Rational(1, 5) + dl) * sp.cos(2 * (sp.pi / 2 + xx))
betaB = sp.pi / 2 + xx - sp.atan(sp.diff(rB, xx) / rB)
ser = sp.series(betaB - sp.pi / 2, xx, 0, 4).removeO()
c1 = sp.simplify(sp.diff(ser, xx).subs(xx, 0))
c3 = sp.simplify(sp.diff(ser, xx, 3).subs(xx, 0) / 6)
ok = sp.simplify(sp.series(c1, dl, 0, 2).removeO() - (-sp.Rational(25, 4) * dl)) == 0
ok &= sp.simplify(c3.subs(dl, 0) - sp.Rational(3, 2)) == 0
coefJ = 500 / (9 * np.sqrt(2) * np.pi)
ratios = []
for d in (1e-3, 1e-4):
    rres = family(0.2 + d)
    ratios.append(((rres["J"] - 1) / (coefJ * d ** 1.5), d))
ok &= all(abs(rt - 1) < 20 * d for rt, d in ratios)
Hs = [(d, family(0.2 + d)["H"]) for d in (1e-3, 5e-4, 2.5e-4)]
expo = np.log(Hs[2][1] / Hs[1][1]) / np.log(Hs[2][0] / Hs[1][0])
ok &= abs(expo - 0.5) < 0.01


def h_xi(xi):
    c = xi ** 3 - 3 * xi
    rts = np.roots([1, 0, -3, -c])
    rts = np.real(rts[np.abs(np.imag(rts)) < 1e-9])
    wts = 1 / np.abs(rts ** 2 - 1)
    pj = wts / wts.sum()
    return float(-np.sum(pj * np.log(pj)))


Ih = sum(quad(h_xi, lo, hi, epsabs=1e-11, limit=200)[0] for lo, hi in ((-2, -1), (-1, 0), (0, 1), (1, 2)))
r0 = 1 - 0.2   # r at the equator at eps = 1/5; s = r there
dVdchi = 4 * np.pi * r0 ** 3
V0 = quad(lambda x: fold_geom(x, 0.2)[2], 0, np.pi, epsabs=1e-13)[0]
CH_normal = dVdchi / V0 * (5 / np.sqrt(18)) * Ih
CH_num = Hs[2][1] / np.sqrt(Hs[2][0])
ok &= abs(CH_num / CH_normal - 1) < 1e-2
check("beta - pi/2 = -(25/4) delta x + (3/2) x^3; J_abs/2pi^2 - 1 ~ (500/9 sqrt2 pi) delta^{3/2}; H ~ C_H delta^{1/2} with C_H from the "
      "cubic normal form", ok,
      f"J ratios {[f'{rt:.5f}' for rt, d in ratios]}; H exponent {expo:.4f}; I_h = {Ih:.5f}, C_H normal form {CH_normal:.4f}, "
      f"numerical {CH_num:.4f}")

# ---------------------------------------------------------------- P6
print("P6  37.5: the conformal family's density is the critical spinor's")
x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
X = [x1, x2, x3]
sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
rsq = x1 ** 2 + x2 ** 2 + x3 ** 2
phi = 2 * (1 + rsq) ** sp.Rational(-3, 2) * (sp.eye(2) + sp.I * sum((xi * si for xi, si in zip(X, sig)), sp.zeros(2))) * sp.Matrix([1, 0])
Dphi = sum((-sp.I * si * sp.diff(phi, xi) for xi, si in zip(X, sig)), sp.zeros(2, 1))
norm2 = sp.simplify((phi.H * phi)[0])
ok = sp.simplify(norm2 - 4 / (1 + rsq) ** 2) == 0
ok &= all(sp.simplify(c) == 0 for c in (Dphi - sp.Rational(3, 2) * (2 / (1 + rsq)) * phi))
nrms = []
for bst in (0.7, 1.5):
    u = lambda c: 1 / (np.cosh(bst) - np.sinh(bst) * np.cos(c))
    nrms.append(quad(lambda c: 4 * np.pi * np.sin(c) ** 2 * u(c) ** 3, 0, np.pi, epsabs=1e-14, epsrel=1e-14)[0] / (2 * np.pi ** 2))
ok &= all(abs(v - 1) < 1e-12 for v in nrms)
check("-i sigma.grad phi = (3/2)|phi| phi with |phi| = 2/(1+|x|^2); the Moebius density u^3 is normalised", ok,
      f"int u^3 dV/2pi^2 = {[f'{v:.15f}' for v in nrms]}")

# ---------------------------------------------------------------- P7
print("P7  31.4: the scalar density and quantum-potential channel sits in the realizability kernel")
ep, fsym, a_, hb, m_, rho0, eta, ch = sp.symbols("epsilon f a hbar m rho0 eta chi", positive=True)
gfac = (a_ * sp.exp(ep * fsym)) ** 2                 # g = r^2 (gamma + eps^2 df df), r = a e^{eps f}
ok = sp.simplify(sp.diff(gfac, ep).subs(ep, 0) - 2 * fsym * a_ ** 2) == 0
for nn, Y in ((3, 4 * sp.cos(ch) ** 2 - 1), (4, 8 * sp.cos(ch) ** 3 - 4 * sp.cos(ch))):
    lapS3 = lambda F: sp.diff(sp.sin(ch) ** 2 * sp.diff(F, ch), ch) / (a_ ** 2 * sp.sin(ch) ** 2)
    ok &= sp.simplify(lapS3(Y) + (nn ** 2 - 1) * Y / a_ ** 2) == 0
    rho = rho0 * (1 + eta * Y)
    Qv = -hb ** 2 / (2 * m_) * lapS3(sp.sqrt(rho)) / sp.sqrt(rho)
    Q1 = sp.simplify(sp.diff(Qv, eta).subs(eta, 0))
    ok &= sp.simplify(Q1 - hb ** 2 * (nn ** 2 - 1) * (rho0 * Y) / (4 * m_ * rho0 * a_ ** 2)) == 0
check("first variation of the graph is 2 eps f gamma a^2 (in ker DF, 31.2); delta Q_n = hbar^2 (n^2-1) delta rho_n/(4 m rho0 a^2)", ok)

# ---------------------------------------------------------------- P8
print("P8  36.4: a fold of the Gauss observation is not a node of the leaf's state")
yv, xv, f0, f1 = sp.symbols("y x f0 f1", positive=True)
fsrc = lambda t: f0 + f1 * t                         # a smooth density near the fold, to first order
push = (fsrc(sp.sqrt(yv)) + fsrc(-sp.sqrt(yv))) / (2 * sp.sqrt(yv))
ok = sp.simplify(push - f0 / sp.sqrt(yv)) == 0
amp = yv ** sp.Rational(-1, 4)
Qflat = sp.simplify(-hb ** 2 / (2 * m_) * sp.diff(amp, yv, 2) / amp)
ok &= sp.simplify(Qflat + 5 * hb ** 2 / (32 * m_ * yv ** 2)) == 0
# branch metric dx^2 = dy^2/(4y): arc length is x = sqrt(y); a uniform density in arc length has Delta const = 0
gyy = 1 / (4 * yv)
lap_branch = sp.diff(sp.sqrt(gyy) / gyy * sp.diff(sp.Integer(1), yv), yv) / sp.sqrt(gyy)
ok &= sp.simplify(lap_branch) == 0 and sp.simplify(sp.integrate(sp.sqrt(gyy), yv) - sp.sqrt(yv)) == 0
check("pushed-forward density f(0)/sqrt(y); flat-y Q = -5 hbar^2/(32 m y^2); on the branch metric a uniform density has Q = 0", ok,
      f"flat Q = {Qflat}")

print()
print(f"test_324: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
