#!/usr/bin/env python3
"""
test_605 -- THE QUERMASSINTEGRALS OF A CLOSED CONVEX HYPERSURFACE IN R^4: LOVELOCK'S DENSITIES, STEINER'S CHAIN AS A
            FIRST LAW ALONG THE PARALLEL FLOW, THE LADDER TEMPERATURE AS THE INVERSE MEAN SUPPORT FUNCTION, AND
            SMARR'S RELATION AS THE ALEXANDROV-FENCHEL EQUALITY

For G1 (draft sections 2-6 and Appendix V).

Conventions. Sigma is a smooth closed strictly convex hypersurface in R^4 bounding a body Omega, outward unit normal nu,
principal curvatures k_i, sigma_k the elementary symmetric functions of the k_i, W_k = int_Sigma sigma_k dV (k = 0..3).
The parallel family is Sigma_delta = {x + delta nu(x)}. Thermodynamic assignments (the draft's Definitions 3.1):
S = W_1/4G, E = W_2/(4 pi G), T = (dE/d delta)/(dS/d delta) along the parallel family, F = E - T S. The support
function h(nu) of Omega is extended to R^4 as H(x) = |x| h(x/|x|); its Hessian D^2 H at x in S^3 has the principal
radii of curvature as its nonzero eigenvalues (one eigenvalue is 0, along x), so sigma_m(radii) = e_m(D^2 H), and
sigma_k(K) dV = sigma_{3-k}(radii) d nu. Exact symbolic arithmetic (sympy) for P1-P4; mpmath / numpy quadrature for
P5-P7.

PRE-REGISTERED:
  P1 [exact] Gauss and Myers densities in a flat ambient, in principal curvatures k1, k2, k3 with the intrinsic Ricci
     tensor given by Gauss's equation R_ii = k_i (sum_j k_j - k_i):
       (a) R = 2 sigma_2 (the induced Einstein-Hilbert density is twice the k = 2 rung's);
       (b) the Gibbons-Hawking-York density K = sigma_1;
       (c) Myers's Gauss-Bonnet boundary density J - 2 G^_ab K^ab, with J = (1/3)(3 K K_ab K^ab - 2 K_ab K^bc K_c^a - K^3)
           and G^_ab the intrinsic Einstein tensor, equals 4 sigma_3 identically.
  P2 [exact] Round leaf of radius a: W_k = binom(3,k) 2 pi^2 a^(3-k); with S = W_1/4G and T_kappa = 1/(2 pi a),
     E := int T_kappa dS (E(0) = 0) equals W_2/(4 pi G); F = E - T S = W_2/(8 pi G); E = 2 T S; and the ladder
     temperature 3 W_3/(2 pi W_2) equals T_kappa.
  P3 [exact] The profile-curvature identity on the Schwarzschild slice: the surface-of-revolution embedding with
     Z'(r)^2 = 1/f - 1, f = 1 - 2M/r, has r(Z) = 2M + Z^2/(8M) exactly, so the profile's curvature at its vertex is
     1/(4M) = f'(2M)/2, the surface gravity.
  P4 [exact] Ball of radius r plus a segment of half-length t (Minkowski sum), rungs from the Steiner polynomial
     Vol(delta) = (pi^2/2)(r+delta)^4 + (8 pi t/3)(r+delta)^3:
       (a) the chain dW_k/d delta = (k+1) W_{k+1} and W_3 = 2 pi^2;
       (b) the Alexandrov-Fenchel deficit W_2^2 - 3 W_1 W_3 = 64 pi^2 t^2;
       (c) the Smarr defect E - 2 T S = (W_2^2 - 3 W_1 W_3)/(4 pi G W_2), and F - W_2/(8 pi G) = (W_2^2 - 3 W_1 W_3)/(8 pi G W_2);
       (d) E T = 3/(4G) (the degree, times 3/4G);
       (e) S <= (2/3) G E^2 with equality iff t = 0;
       (f) 1/(2 pi T) = W_2/(3 W_3) equals the mean of the support function r + delta + t|nu_1| over S^3, with the mean of
           |nu_1| computed by direct integration (= 4/(3 pi)); and 1/T grows by exactly 2 pi delta along the flow.
  P5 [numeric] Ellipsoids in R^4 (semi-axes (1, 1.3, 0.7, 1.9) and the round control (1.2, 1.2, 1.2, 1.2)), support
     function H = sqrt(x^T A^2 x), Gauss-Legendre quadrature on S^3:
       (a) W_3 = 2 pi^2 to 1e-10 (degree one);
       (b) round control: W_k = binom(3,k) 2 pi^2 a^(3-k) to 1e-10;
       (c) the enclosed 4-volume (1/4) int H e_3(D^2 H) d nu = (pi^2/2) a1 a2 a3 a4 to 1e-10;
       (d) the parallel family: W_k(delta) at delta = 0.1, 0.25, 0.5 matches the chain polynomials
           W_2 + 3 W_3 delta, W_1 + 2 W_2 delta + 3 W_3 delta^2, W_0 + W_1 delta + W_2 delta^2 + W_3 delta^3 to 1e-9;
       (e) Minkowski: (1/2 pi^2) int H d nu = W_2/(3 W_3) to 1e-10 (so 1/(2 pi T) is the mean support function);
       (f) Alexandrov-Fenchel strict off the round control: W_2^2 > 3 W_1 W_3 and W_1^2 > 3 W_0 W_2, and both deficits
           vanish to 1e-9 (relative) on the control; so E > 2 T S and S < (2/3) G E^2 strictly off the round body.
  P6 [numeric] Spectral residues of the bare Laplacian on the round S^3 of radius a (a = 1 and 1.7), eigenvalues
     (n^2 - 1)/a^2 with multiplicity n^2, zero mode omitted: by analytic continuation of Z(s) = sum' lambda^(-s),
     Res_{3/2} Z = V/(4 pi^2) and Res_{1/2} Z = int R dV/(48 pi^2) = W_2/(24 pi^2) to 1e-25, so T = 1/(8 pi Res_{1/2} Z)
     equals 1/(2 pi a).
  P7 [exact] The conformally coupled operator -Delta + R/6 on the unit S^3 has eigenvalues n^2, multiplicity n^2
     (n >= 1); its zeta function is zeta(2s - 2), whose residue at s = 1/2 is zero.

  P8 [exact + numeric] (added after P1-P7 ran; registered before its own run) E^2 - 3S/(2G) =
     (W_2^2 - 3 W_1 W_3)/(16 pi^2 G^2) identically, and it is constant along the parallel flow: exactly for the ball plus
     segment (= 4 t^2/G^2), and to 1e-9 (relative) for the ellipsoid at delta = 0, 0.1, 0.25, 0.5.

  P9 [exact + numeric] (added 12 November 2026 after P1-P8 had run; registered before its own run) The second
     Alexandrov-Fenchel inequality W_1^2 >= 3 W_0 W_2 is S^2 >= (3 pi/4G) V E with V = W_0, since
     S^2 - (3 pi/4G) V E = (W_1^2 - 3 W_0 W_2)/16 G^2; with Corollary 4.2 it gives E^3/V >= 27 pi/(16 G^3). Equality
     exactly on the round sphere of radius a (symbolic); strict for the ball plus segment at t = 1/2, 1, 2 (exact) and
     for the ellipsoid of P5 (numeric), with the round control at equality to 1e-9.

Re-posed checks (first run, 2 November 2026): P5(c) failed at a 64 x 64 x 64 Gauss-Legendre grid, deviation 3.1e-10
against the registered 1e-10 (relative 3.6e-11). The integrand H e_3 is the least smooth of those integrated. The grid
was refined to 96 x 96 x 96 and the deviation fell to 6e-14, so the failure was quadrature error; the claim and the
tolerance are unchanged. All other checks passed in both runs.
"""
import sys
import time
import itertools
import numpy as np
import sympy as sp
import mpmath as mp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] Gauss, GHY and Myers densities in a flat ambient")
k = sp.symbols("k1 k2 k3", real=True)
p1, p2, p3 = (sum(x ** m for x in k) for m in (1, 2, 3))
e1 = p1
e2 = sp.expand((p1 ** 2 - p2) / 2)
e3 = k[0] * k[1] * k[2]
Ric = [k[i] * (p1 - k[i]) for i in range(3)]
Rs = sum(Ric)
Ghat = [Ric[i] - Rs / 2 for i in range(3)]
J = sp.Rational(1, 3) * (3 * p1 * p2 - 2 * p3 - p1 ** 3)
myers = J - 2 * sum(Ghat[i] * k[i] for i in range(3))
check("(a) R = 2 sigma_2", sp.expand(Rs - 2 * e2) == 0)
check("(b) K = sigma_1", sp.expand(p1 - e1) == 0)
check("(c) J - 2 G^_ab K^ab = 4 sigma_3", sp.expand(myers - 4 * e3) == 0, f"= {sp.factor(myers)}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] round leaf: first law, free energy, Smarr, ladder temperature")
a, G, ap = sp.symbols("a G a_p", positive=True)
Wr = [sp.binomial(3, j) * 2 * sp.pi ** 2 * a ** (3 - j) for j in range(4)]
S = Wr[1] / (4 * G)
Tk = 1 / (2 * sp.pi * a)
E = sp.integrate((Tk * sp.diff(S, a)).subs(a, ap), (ap, 0, a))
F = E - Tk * S
ok = (sp.simplify(E - Wr[2] / (4 * sp.pi * G)) == 0 and sp.simplify(F - Wr[2] / (8 * sp.pi * G)) == 0
      and sp.simplify(E - 2 * Tk * S) == 0 and sp.simplify(3 * Wr[3] / (2 * sp.pi * Wr[2]) - Tk) == 0)
check("E = W2/4piG, F = W2/8piG, E = 2TS, 3W3/(2pi W2) = 1/(2 pi a)", ok, f"E = {E}, F = {sp.simplify(F)}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] Schwarzschild profile: r(Z) = 2M + Z^2/8M; vertex curvature = f'(2M)/2")
r, M, Z = sp.symbols("r M Z", positive=True)
f = 1 - 2 * M / r
Zr = 2 * sp.sqrt(2 * M * (r - 2 * M))
ok_prof = sp.simplify(sp.diff(Zr, r) ** 2 - (1 / f - 1)) == 0
rZ = sp.solve(sp.Eq(Z, Zr), r)
ok_par = len(rZ) == 1 and sp.simplify(rZ[0] - (2 * M + Z ** 2 / (8 * M))) == 0
curv = sp.diff(rZ[0], Z, 2).subs(Z, 0) / (1 + sp.diff(rZ[0], Z).subs(Z, 0) ** 2) ** sp.Rational(3, 2)
ok_k = sp.simplify(curv - sp.diff(f, r).subs(r, 2 * M) / 2) == 0
check("Z'^2 = 1/f - 1; r(Z) = 2M + Z^2/8M; curvature at vertex = 1/4M = f'(2M)/2", ok_prof and ok_par and ok_k,
      f"curvature = {sp.simplify(curv)}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] ball + segment: chain, AF deficit, Smarr defect, E T, entropy bound, mean support function")
rr, t, d = sp.symbols("r t delta", nonnegative=True)
rho = rr + d
Vol = sp.pi ** 2 / 2 * rho ** 4 + 8 * sp.pi * t / 3 * rho ** 3
W0 = sp.diff(Vol, d)
W1 = sp.diff(W0, d)
W2 = sp.diff(W1, d) / 2
W3 = sp.diff(W2, d) / 3
Wb = [sp.expand(w) for w in (W0, W1, W2, W3)]
ok_chain = all(sp.expand(sp.diff(Wb[j], d) - (j + 1) * Wb[j + 1]) == 0 for j in range(3)) and sp.simplify(Wb[3] - 2 * sp.pi ** 2) == 0
check("(a) dW_k/d delta = (k+1) W_{k+1}; W_3 = 2 pi^2", ok_chain, f"W2 = {sp.factor(Wb[2])}")
AF = sp.expand(Wb[2] ** 2 - 3 * Wb[1] * Wb[3])
check("(b) W2^2 - 3 W1 W3 = 64 pi^2 t^2", sp.simplify(AF - 64 * sp.pi ** 2 * t ** 2) == 0, f"= {sp.factor(AF)}")
Sb = Wb[1] / (4 * G)
Eb = Wb[2] / (4 * sp.pi * G)
Tb = sp.simplify(sp.diff(Eb, d) / sp.diff(Sb, d))
Fb = Eb - Tb * Sb
ok_T = sp.simplify(Tb - 3 * Wb[3] / (2 * sp.pi * Wb[2])) == 0
ok_smarr = sp.simplify(Eb - 2 * Tb * Sb - AF / (4 * sp.pi * G * Wb[2])) == 0
ok_F = sp.simplify(Fb - Wb[2] / (8 * sp.pi * G) - AF / (8 * sp.pi * G * Wb[2])) == 0
check("(c) T = 3W3/2piW2; E - 2TS = AF/(4 pi G W2); F - W2/8piG = AF/(8 pi G W2)", ok_T and ok_smarr and ok_F)
check("(d) E T = 3/(4G)", sp.simplify(Eb * Tb - 3 / (4 * G)) == 0)
gap = sp.simplify(sp.Rational(2, 3) * G * Eb ** 2 - Sb)
check("(e) (2/3) G E^2 - S = 8 t^2/(3G) >= 0, zero iff t = 0", sp.simplify(gap - 8 * t ** 2 / (3 * G)) == 0, f"= {gap}")
chi, th, ph = sp.symbols("chi theta phi", real=True)
mean_abs = sp.integrate(sp.integrate(sp.Abs(sp.cos(chi)) * sp.sin(chi) ** 2, (chi, 0, sp.pi)) * sp.sin(th), (th, 0, sp.pi)) * 2 * sp.pi / (2 * sp.pi ** 2)
mean_abs = sp.simplify(mean_abs)
hbar = rho + t * mean_abs
ok_h = sp.simplify(mean_abs - 4 / (3 * sp.pi)) == 0 and sp.simplify(1 / (2 * sp.pi * Tb) - hbar) == 0
ok_beta = sp.simplify(sp.diff(1 / Tb, d) - 2 * sp.pi) == 0
check("(f) mean |nu_1| = 4/(3 pi); 1/(2 pi T) = mean support function; d(1/T)/d delta = 2 pi", ok_h and ok_beta,
      f"mean |nu_1| = {mean_abs}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [numeric] ellipsoids: degree, round control, volume, chain, Minkowski, Alexandrov-Fenchel")


def s3_grid(n=64, nphi=64):
    xc, wc = np.polynomial.legendre.leggauss(n)
    chi_ = (xc + 1) * np.pi / 2
    wchi = wc * np.pi / 2
    th_ = chi_.copy()
    wth = wchi.copy()
    ph_ = np.arange(nphi) * 2 * np.pi / nphi
    wph = np.full(nphi, 2 * np.pi / nphi)
    C, TH, PH = np.meshgrid(chi_, th_, ph_, indexing="ij")
    Wt = np.einsum("i,j,k->ijk", wchi, wth, wph) * np.sin(C) ** 2 * np.sin(TH)
    X = np.stack([np.cos(C), np.sin(C) * np.cos(TH), np.sin(C) * np.sin(TH) * np.cos(PH),
                  np.sin(C) * np.sin(TH) * np.sin(PH)], axis=-1).reshape(-1, 4)
    return X, Wt.reshape(-1)


X, WQ = s3_grid(96, 96)


def rungs(axes, delta=0.0):
    A2 = np.asarray(axes, dtype=float) ** 2
    H = np.sqrt(np.einsum("ni,i,ni->n", X, A2, X))
    A2x = X * A2
    D2 = (np.einsum("i,ij->ij", A2, np.eye(4))[None, :, :] / H[:, None, None]
          - np.einsum("ni,nj->nij", A2x, A2x) / H[:, None, None] ** 3)
    D2 = D2 + delta * (np.eye(4)[None, :, :] - np.einsum("ni,nj->nij", X, X))
    tr1 = np.einsum("nii->n", D2)
    M2 = np.einsum("nij,njk->nik", D2, D2)
    tr2 = np.einsum("nii->n", M2)
    tr3 = np.einsum("nij,nji->n", M2, D2)
    e = [np.ones_like(tr1), tr1, (tr1 ** 2 - tr2) / 2, (tr1 ** 3 - 3 * tr1 * tr2 + 2 * tr3) / 6]
    W = [float(np.sum(WQ * e[3 - j])) for j in range(4)]
    vol4 = float(np.sum(WQ * (H + delta) * e[3])) / 4
    hmean = float(np.sum(WQ * (H + delta))) / (2 * np.pi ** 2)
    return W, vol4, hmean


ax = (1.0, 1.3, 0.7, 1.9)
ctrl = (1.2, 1.2, 1.2, 1.2)
W, vol4, hm = rungs(ax)
Wc, volc, hmc = rungs(ctrl)
check("(a) W_3 = 2 pi^2 (ellipsoid)", abs(W[3] - 2 * np.pi ** 2) < 1e-10, f"|W3 - 2pi^2| = {abs(W[3] - 2 * np.pi ** 2):.2e}")
dev = max(abs(Wc[j] - float(sp.binomial(3, j)) * 2 * np.pi ** 2 * 1.2 ** (3 - j)) for j in range(4))
check("(b) round control: W_k = binom(3,k) 2 pi^2 a^(3-k)", dev < 1e-10, f"max dev = {dev:.2e}")
dv = abs(vol4 - np.pi ** 2 / 2 * np.prod(ax))
check("(c) (1/4) int H e3 d nu = (pi^2/2) a1 a2 a3 a4", dv < 1e-10, f"dev = {dv:.2e}")
devc = 0.0
for dl in (0.1, 0.25, 0.5):
    Wd, _, _ = rungs(ax, dl)
    pred = [W[0] + W[1] * dl + W[2] * dl ** 2 + W[3] * dl ** 3, W[1] + 2 * W[2] * dl + 3 * W[3] * dl ** 2,
            W[2] + 3 * W[3] * dl, W[3]]
    devc = max(devc, max(abs(Wd[j] - pred[j]) for j in range(4)))
check("(d) parallel family follows the chain polynomials", devc < 1e-9, f"max dev = {devc:.2e}")
dm = abs(hm - W[2] / (3 * W[3]))
check("(e) mean support function = W_2/(3 W_3)", dm < 1e-10, f"dev = {dm:.2e}, mean h = {hm:.10f}")
af1 = W[2] ** 2 - 3 * W[1] * W[3]
af2 = W[1] ** 2 - 3 * W[0] * W[2]
af1c = (Wc[2] ** 2 - 3 * Wc[1] * Wc[3]) / Wc[2] ** 2
af2c = (Wc[1] ** 2 - 3 * Wc[0] * Wc[2]) / Wc[1] ** 2
Gn = 1.0
Ee, Se, Te = W[2] / (4 * np.pi * Gn), W[1] / (4 * Gn), 3 * W[3] / (2 * np.pi * W[2])
ok_af = af1 > 1e-6 and af2 > 1e-6 and abs(af1c) < 1e-9 and abs(af2c) < 1e-9 and Ee > 2 * Te * Se and Se < 2 / 3 * Gn * Ee ** 2
check("(f) AF strict off round, equality on control; E > 2TS and S < (2/3) G E^2", ok_af,
      f"deficits {af1:.6f}, {af2:.6f}; control {af1c:.1e}, {af2c:.1e}; E - 2TS = {Ee - 2 * Te * Se:.6f}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [numeric] spectral residues of the bare Laplacian on the round S^3")
mp.mp.dps = 60


def zeta_round(s, a_):
    # Z(s) = a^{2s} sum_{n>=2} n^2 (n^2 - 1)^{-s} = a^{2s} sum_j (s)_j / j! [zeta(2s + 2j - 2) - 1]
    tot = mp.mpf(0)
    for j in range(0, 120):
        tot += mp.rf(s, j) / mp.factorial(j) * (mp.zeta(2 * s + 2 * j - 2) - 1)
    return a_ ** (2 * s) * tot


ok6 = True
details = []
for a_ in (mp.mpf(1), mp.mpf("1.7")):
    eps = mp.mpf("1e-30")
    r32 = eps * zeta_round(mp.mpf(3) / 2 + eps, a_)
    r12 = eps * zeta_round(mp.mpf(1) / 2 + eps, a_)
    V = 2 * mp.pi ** 2 * a_ ** 3
    W2n = 6 * mp.pi ** 2 * a_
    ok6 = ok6 and abs(r32 - V / (4 * mp.pi ** 2)) < mp.mpf("1e-25") and abs(r12 - W2n / (24 * mp.pi ** 2)) < mp.mpf("1e-25")
    Tspec = 1 / (8 * mp.pi * r12)
    ok6 = ok6 and abs(Tspec - 1 / (2 * mp.pi * a_)) < mp.mpf("1e-25")
    details.append(f"a={mp.nstr(a_, 3)}: Res1/2 = {mp.nstr(r12, 12)}, T = {mp.nstr(Tspec, 12)}")
check("Res_{3/2} = V/4pi^2, Res_{1/2} = W2/24pi^2, T = 1/(8 pi Res_{1/2}) = 1/(2 pi a)", ok6, "; ".join(details))

# ------------------------------------------------------------------------------------------------- P7
print("P7  [exact] the conformally coupled operator has no s = 1/2 pole")
s = sp.symbols("s")
n = sp.symbols("n", positive=True, integer=True)
term = sp.simplify(n ** 2 * (n ** 2) ** (-s))
Zc = sp.zeta(2 * s - 2)
ok7 = sp.simplify(term - n ** (2 - 2 * s)) == 0 and sp.limit((s - sp.Rational(1, 2)) * Zc, s, sp.Rational(1, 2)) == 0
check("eigenvalues n^2 with multiplicity n^2: Z = zeta(2s - 2), residue 0 at s = 1/2", ok7)

# ------------------------------------------------------------------------------------------------- P8
print("P8  [exact + numeric] E^2 - 3S/2G is the AF deficit over 16 pi^2 G^2, constant along the flow")
inv = sp.simplify(Eb ** 2 - 3 * Sb / (2 * G))
ok8a = sp.simplify(inv - AF / (16 * sp.pi ** 2 * G ** 2)) == 0 and sp.diff(inv, d) == 0 and sp.simplify(inv - 4 * t ** 2 / G ** 2) == 0
vals = []
for dl in (0.0, 0.1, 0.25, 0.5):
    Wd, _, _ = rungs(ax, dl)
    vals.append((Wd[2] / (4 * np.pi)) ** 2 - 3 * Wd[1] / 4 / 2)
ok8b = (max(vals) - min(vals)) / abs(vals[0]) < 1e-9 and vals[0] > 0
check("E^2 - 3S/2G = AF/(16 pi^2 G^2); = 4t^2/G^2 for ball + segment; constant along the ellipsoid's flow", ok8a and ok8b,
      f"ball+segment: {inv}; ellipsoid (G = 1): {vals[0]:.10f}, spread {max(vals) - min(vals):.1e}")

# ------------------------------------------------------------------------------------------------- P9
print("P9  [exact + numeric] the second Alexandrov-Fenchel inequality: S^2 >= (3 pi/4G) V E and E^3/V >= 27 pi/16G^3")
aa = sp.symbols("a", positive=True)
Wr = [sp.binomial(3, j) * 2 * sp.pi ** 2 * aa ** (3 - j) for j in range(4)]
Sr, Er, Vr = Wr[1] / (4 * G), Wr[2] / (4 * sp.pi * G), Wr[0]
ok9 = sp.simplify(Sr ** 2 - 3 * sp.pi / (4 * G) * Vr * Er) == 0 and sp.simplify(Er ** 3 / Vr - 27 * sp.pi / (16 * G ** 3)) == 0
ok9 &= sp.simplify(Sb ** 2 - 3 * sp.pi / (4 * G) * Wb[0] * Eb - (Wb[1] ** 2 - 3 * Wb[0] * Wb[2]) / (16 * G ** 2)) == 0
for tv in (sp.Rational(1, 2), 1, 2):
    sub = {t: tv, rr: 1, d: 0, G: 1}
    ok9 &= (Eb ** 3 / Wb[0] - 27 * sp.pi / 16).subs(sub) > 0 and (Sb ** 2 - 3 * sp.pi / 4 * Wb[0] * Eb).subs(sub) > 0
Ee_, Se_, Ve_ = W[2] / (4 * np.pi), W[1] / 4, W[0]
Ec_, Vc_ = Wc[2] / (4 * np.pi), Wc[0]
ok9 &= Ee_ ** 3 / Ve_ > 27 * np.pi / 16 and Se_ ** 2 > 3 * np.pi / 4 * Ve_ * Ee_ and abs(Ec_ ** 3 / Vc_ / (27 * np.pi / 16) - 1) < 1e-9
check("S^2 - (3pi/4G) V E = (W1^2 - 3 W0 W2)/16G^2; E^3/V >= 27 pi/16G^3, equality on round, strict off it", ok9,
      f"ellipsoid E^3/V = {Ee_ ** 3 / Ve_:.6f} against 27 pi/16 = {27 * np.pi / 16:.6f}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_605: FAILURES:", FAILURES)
    sys.exit(1)
print("test_605: ALL PASS")
