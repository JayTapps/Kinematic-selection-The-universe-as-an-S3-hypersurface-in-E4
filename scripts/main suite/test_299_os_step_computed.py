#!/usr/bin/env python3
"""
test_299 -- THE OS STEP AND THE LEAF SPECTRUM, COMPUTED RATHER THAN QUOTED (tightens test_297)

Write-up: KS_extensions_writeup_oct26.md, H5. test_297 stays as written (tests are not
overwritten); this script replaces three of its weak checks:
  - test_297 P2's reflection-leaf chord line compared two expressions written to be equal (a
    tautology). Dropped; the OS step is now computed from the S^4 Green function itself (P1-P2).
  - test_297 P2 took the 3D Fourier exponents from the textbook Gamma formula. The leaf spectrum is
    now computed directly on S^3 by quadrature (P3).
  - test_297 P7 used leading-order Starobinsky formulas. The slow-roll numbers now come from the
    potential (P4).

PRE-REGISTERED:
  P1 [E4] the S^4 Green function of -lap + mu, G(Z) = Gamma(D+)Gamma(D-)/(16 pi^2) 2F1(D+, D-; 2;
          (1+Z)/2), D(+-) = 3/2 +- sqrt(9/4 - mu): its integral over S^4 is 1/mu (the homogeneous
          mode, negative exactly when mu < 0), and near coincidence it is the flat 1/(4 pi^2 theta^2).
  P2 [OS] continued to the late slice (Z -> -infinity, -Z ~ x^2/2 eta^2), the same function falls as
          (-Z)^(-D-): the log-slope tends to -D- for mu = -0.053 (red) and +0.045 (blue). The
          equal-time correlator ~ (x/eta)^(-2 D-), so n_s - 1 = 2 D-: the Euclidean function carries
          its own tilt through the continuation, with its sign.
  P3 [E4] on the leaf, the S^3 harmonic coefficients of -chord^eps/eps, computed by quadrature, are
          positive for n >= 2, proportional to Gamma(n-1-eps/2)/Gamma(n+2+eps/2), and n^3 c_n has
          log-slope -> -eps (red); chord^-eps gives +eps (blue).
  P4 [M] Starobinsky from its potential V = (1 - exp(-sqrt(2/3) phi))^2: at N = 55, n_s ~ 0.964,
          r ~ 0.0035, the eta term carries > 95% of the tilt, M/M_pr ~ 1.3e-5 from A_s = 2.1e-9, and
          Lambda/M > 1e6 in G = 1 units.
"""
import sys
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


mp.mp.dps = 30


def dpm(mu):
    r = mp.sqrt(mp.mpf(9) / 4 - mu)
    return mp.mpf(3) / 2 + r, mp.mpf(3) / 2 - r


def G4(Z, mu):
    Dp, Dm = dpm(mu)
    return mp.gamma(Dp) * mp.gamma(Dm) / (16 * mp.pi**2) * mp.hyp2f1(Dp, Dm, 2, (1 + Z) / 2)


MUS = {'red (Planck tilt)': mp.mpf('-0.05296'), 'blue': mp.mpf('0.04477')}

# ---------------------------------------------------------------- P1
print("P1  the S^4 Green function: homogeneous mode and short distance")
for name, mu in MUS.items():
    # the integrand ~ theta/(4 pi^2) at coincidence; the piece below 1e-12 is ~1e-25, dropped
    I = 2 * mp.pi**2 * mp.quad(lambda t: G4(mp.cos(t), mu) * mp.sin(t)**3, [mp.mpf('1e-12'), mp.pi / 8, mp.pi / 2, mp.pi])
    check(f"{name}: integral over S^4 = 1/mu, sign of mu", mp.almosteq(I, 1 / mu, 1e-12), f"{mp.nstr(I,12)} vs {mp.nstr(1/mu,12)}")
    t0 = mp.mpf('1e-6')
    check(f"{name}: G -> 1/(4 pi^2 theta^2) at short distance", abs(G4(mp.cos(t0), mu) * 4 * mp.pi**2 * t0**2 - 1) < 1e-6)

# ---------------------------------------------------------------- P2
print("P2  the same function continued to the late slice")
for name, mu in MUS.items():
    Dp, Dm = dpm(mu)
    Z1, Z2 = mp.mpf('-1e8'), mp.mpf('-1e10')
    g1, g2 = G4(Z1, mu), G4(Z2, mu)
    slope = (mp.log(abs(g2)) - mp.log(abs(g1))) / (mp.log(-Z2) - mp.log(-Z1))
    tilt = 2 * Dm
    check(f"{name}: log-slope -> -D- = {mp.nstr(-Dm,6)}; n_s - 1 = 2D- = {mp.nstr(tilt,5)}",
          abs(slope + Dm) < 1e-4 and mp.sign(tilt) == mp.sign(mu), f"slope {mp.nstr(slope,8)}")

# ---------------------------------------------------------------- P3
print("P3  the leaf spectrum by quadrature on S^3")
eps = mp.mpf('0.035')


def coeff(f, n):  # Funk-Hecke on S^3: zonal level-n kernel sin(n chi)/(n sin chi)
    pts = [mp.pi * j / (2 * n) for j in range(2 * n + 1)]
    return 4 * mp.pi / n * mp.quad(lambda c: f(c) * mp.sin(n * c) * mp.sin(c), pts)


chord = lambda c: 2 * mp.sin(c / 2)
red = lambda c: -chord(c)**eps / eps
blue = lambda c: chord(c)**(-eps)
ns_ = [4, 8, 16, 32, 64]
cr = [coeff(red, n) for n in ns_]
cb = [coeff(blue, n) for n in ns_]
gam = [mp.gamma(n - 1 - eps / 2) / mp.gamma(n + 2 + eps / 2) for n in ns_]
ratios = [c / g for c, g in zip(cr, gam)]
check("-chord^eps/eps: coefficients positive for n >= 2", all(c > 0 for c in cr) and coeff(red, 2) > 0)
check("proportional to Gamma(n-1-eps/2)/Gamma(n+2+eps/2)", max(abs(r / ratios[0] - 1) for r in ratios) < 1e-10,
      f"ratio spread {mp.nstr(max(abs(r/ratios[0]-1) for r in ratios),3)}")
sr = (mp.log(ns_[-1]**3 * cr[-1]) - mp.log(ns_[-2]**3 * cr[-2])) / mp.log(2)
sb = (mp.log(ns_[-1]**3 * cb[-1]) - mp.log(ns_[-2]**3 * cb[-2])) / mp.log(2)
check("n^3 c_n log-slope: red -> -eps, blue -> +eps", abs(sr + eps) < 2e-3 and abs(sb - eps) < 2e-3 and cb[-1] > 0,
      f"red {mp.nstr(sr,6)}, blue {mp.nstr(sb,6)}")

# ---------------------------------------------------------------- P4
print("P4  Starobinsky from its potential")
k = mp.sqrt(mp.mpf(2) / 3)
V = lambda p: (1 - mp.e**(-k * p))**2
dV = lambda p: mp.diff(V, p)
d2V = lambda p: mp.diff(V, p, 2)
epsV = lambda p: (dV(p) / V(p))**2 / 2
etaV = lambda p: d2V(p) / V(p)
pend = mp.findroot(lambda p: epsV(p) - 1, 1.0)
Nof = lambda p: mp.quad(lambda q: V(q) / dV(q), [pend, p])
pst = mp.findroot(lambda p: Nof(p) - 55, 5.5)
e, h = epsV(pst), etaV(pst)
ns, r = 1 - 6 * e + 2 * h, 16 * e
share = 2 * h / (2 * h - 6 * e)
As = mp.mpf('2.1e-9')
V0 = 24 * mp.pi**2 * e * As / V(pst)          # A_s = V/(24 pi^2 eps) with M_pr = 1
M_over_Mpr = mp.sqrt(4 * V0 / 3)
M_G1 = M_over_Mpr / mp.sqrt(8 * mp.pi)
Lam = mp.sqrt(6 * mp.pi)
print(f"      phi_end={mp.nstr(pend,6)} phi_*={mp.nstr(pst,6)} eps={mp.nstr(e,4)} eta={mp.nstr(h,4)} "
      f"n_s={mp.nstr(ns,6)} r={mp.nstr(r,4)} share={mp.nstr(share,4)} M/M_pr={mp.nstr(M_over_Mpr,4)} Lambda/M={mp.nstr(Lam/M_G1,4)}")
check("n_s within 0.003 of 0.964 and r < 0.005 at N = 55", abs(ns - mp.mpf('0.964')) < 3e-3 and r < 5e-3)
check("the eta (well) term carries > 95% of the tilt", share > 0.95)
check("M/M_pr in [1.0e-5, 1.6e-5] and Lambda/M > 1e6 (G = 1)", 1.0e-5 < M_over_Mpr < 1.6e-5 and Lam / M_G1 > 1e6)

print()
print(f"test_299: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
