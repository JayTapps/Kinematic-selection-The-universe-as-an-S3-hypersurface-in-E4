#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
test_170 -- CORRUGATION MEASURE, STAGE 1
=========================================

Programme context (working notes Aug 2026): the propagating gravitational
sector lives in the C^{1,alpha} corrugation dressing of the leaf, subject to
Condition 18.1 (causal ceiling |nabla f| < 1) and Theorem 18.2 (zero
average). Stage-1 proposal: h_TT is the physical field, quantized by the
inherited GR route; wrinkle PROFILES are realizers (fiber gauge over h),
not independent degrees of freedom. This script verifies the stage-1 inputs
and constraints.

NOT verified here (queued, test_171): the gauge-volume factorization
Z_corr = N * Z_h * Theta(ceiling) -- the load-bearing conjecture.

Claim map:

  BLOCK A  Spectral input for the TT Gaussian measure (unit S^3)
    A1  TT tower mu_n = n(n+2)-2 reproduces the published delta^2J
        coefficients -(mu+2)(mu+3)/16 at mu in {6,13,22,33}
        (cross-check vs measured outputs of tests 123/124/126;
        mode construction itself = test_125)
    A2  DF multiplier (mu+2)/2 >= 4 across the tower (Thm 13.3 input)
    A3  heat kernel k(t) = sum_mu exp(-mu t) completely monotone,
        orders 0..4    [weights arbitrary positive -> weight-independent]
    A4  OS reflection positivity about the advance axis: kernel
        M_ij = sum_mu w_mu exp(-mu(u_i+u_j)) is PSD and factorizes,
        Q(F) = sum_mu w_mu (sum_i c_i exp(-mu u_i))^2 >= 0
        (Prop 4a.1 step-5 structure)

  BLOCK B  Spin-2 content of the quanta (local flat patch, Rosen gauge)
    B1  polarisations close under transverse rotations as helicity +-2:
        e+(th) = cos(2th) e+ + sin(2th) ex,
        ex(th) = -sin(2th) e+ + cos(2th) ex
    B2  transversality/tracelessness preserved (TT sector stable)

  BLOCK C  Exact realizer identities (Cor 17.4 stretch law)
    C1  flat-graph wrinkle X=(u,v,(a/k) sin ku):
        g_uu = 1 + a^2 cos^2(ku), averaged stretch = a^2/2 EXACTLY,
        slope amplitude a = sqrt(strain amplitude)            [sympy]
    C2a same-axis two-band: local cross-term 2 a1 a2 cos cos present,
        averaged stretch = (a1^2+a2^2)/2 exactly              [sympy]
    C2b cross-axis two-band: g_uv = a1 a2 cos(k1u) cos(k2v) NONZERO
        locally -- codim-1 polarisation mixing -- averaging to zero
        over the period torus                                 [sympy]
        NOTE: this O(a1a2) local mixing is why the physical carrying
        slice is Rosen/proper-time (test_62), where the polarisations
        enter the intrinsic metric directly. Stage-1 observation.
    C3  curved-base numeric: revolution leaf psi = s + A sin(2ks),
        <psi'^2> - 1 = s_w^2/2 with s_w = 2kA the wrinkle slope

  BLOCK D  Causal ceiling scan (Condition 18.1)
    D1  null-wall at TOTAL slope 1 for any band split; per-band strain
        at the wall lies in [1/N, 1] -> wall location O(1)-robust

  BLOCK E/F  Sign-flip threshold & frozen degree (findings doc 1.2;
             adapts the test_111 machinery)
    E1  unsigned J departs from signed iff 2kA > 1 (sharpness at
        0.99 / 1.01 of threshold)
    E2  below-threshold sweep: signed = unsigned = 2 pi^2 throughout
    F1  random sub-threshold ensemble: signed J = 2 pi^2 always
    E3  flip census under physical slope statistics, sigma = 3e-3
        (primordial scale) and 3e-11 (LIGO band): analytic erfc
        suppression vs Monte-Carlo count

Pass criteria explicit per line; aggregate exit code follows the
suite-wide recommendation (findings doc 9.3).
"""
import sys
from math import erfc, sqrt, log10
import numpy as np
import sympy as sp

TP = 2.0 * np.pi ** 2
FAILURES = []
rng = np.random.default_rng(170)


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}"
          + (f"   ({detail})" if detail else ""), flush=True)


# =====================================================================
print("=" * 72)
print("BLOCK A -- spectral input for the TT Gaussian measure")
print("=" * 72)


def mu_tt(n):
    return n * (n + 2) - 2


# A1 ------------------------------------------------------------------
published = {6: -sp.Rational(9, 2), 13: sp.Integer(-15),
             22: -sp.Rational(75, 2), 33: -sp.Rational(315, 4)}
ok = all(sp.simplify(-sp.Rational((m + 2) * (m + 3), 16)) == c
         for m, c in published.items())
check("A1 tower mu_n=n(n+2)-2 <-> published delta2J coefficients (4/4)", ok,
      ", ".join(f"mu={m}: {sp.simplify(-sp.Rational((m + 2) * (m + 3), 16))}"
                for m in published))

# A2 ------------------------------------------------------------------
ok = all(sp.Rational(mu_tt(n) + 2, 2) >= 4 for n in range(2, 64))
check("A2 DF multiplier (mu+2)/2 >= 4, n = 2..63", ok)

# A3/A4 ---------------------------------------------------------------
NMAX = 80
mus = np.array([float(mu_tt(n)) for n in range(2, NMAX + 1)])
w = np.ones_like(mus)      # positive weights; every claim below is
#                            independent of their values (stated scope)

orders = np.arange(5)
tgrid = np.array([0.01, 0.05, 0.2, 1.0, 3.0])
# full (order, t) grid via explicit broadcasting:
#   deriv[o, t] = sum_mu w_mu (-mu)^o e^{-mu t}
mu_c = mus[:, None, None]              # (nmus, 1, 1)
O_c = orders[None, :, None]            # (1, norders, 1)
T_c = tgrid[None, None, :]             # (1, 1, nt)
deriv = (w[:, None, None] * ((-mu_c) ** O_c)
         * np.exp(-mu_c * T_c)).sum(axis=0)                  # (norders, nt)
cm = ((-1.0) ** orders)[:, None] * deriv                      # CM form
check("A3 heat kernel completely monotone, orders 0..4",
      bool((cm > 0).all()), f"min over (order, t)-grid {cm.min():.3e}")


def rp_trial():
    m = int(rng.integers(3, 9))
    uu = np.sort(rng.uniform(0.02, 2.5, m))
    cc = rng.normal(size=m)
    E = np.exp(-np.outer(mus, uu))                    # (nmus, m)
    K = (E * w[:, None]).T @ E                        # M_ij
    Q = float(cc @ K @ cc)
    fac = float((w * (E @ cc) ** 2).sum())
    eigmin = float(np.linalg.eigvalsh(K).min())
    return eigmin > -1e-10, abs(Q - fac) <= 1e-10 * max(1.0, abs(Q))


trials = [rp_trial() for _ in range(200)]
check("A4 RP kernel PSD on trial supports", all(t[0] for t in trials),
      f"{sum(not t[0] for t in trials)}/200 violations")
check("A4 factorised identity Q = sum_mu w_mu (sum_i c_i e^-mu ui)^2",
      all(t[1] for t in trials))

# =====================================================================
print()
print("=" * 72)
print("BLOCK B -- spin-2 content of the quanta")
print("=" * 72)

ep = np.array([[1.0, 0.0], [0.0, -1.0]])
ex = np.array([[0.0, 1.0], [1.0, 0.0]])
okB1, okB2 = True, True
for th in np.linspace(0.05, 6.2, 41):
    c_, s_ = np.cos(th), np.sin(th)
    R = np.array([[c_, -s_], [s_, c_]])
    ep_r, ex_r = R @ ep @ R.T, R @ ex @ R.T
    if not (np.allclose(ep_r, np.cos(2 * th) * ep + np.sin(2 * th) * ex,
                        atol=1e-12)
            and np.allclose(ex_r, -np.sin(2 * th) * ep + np.cos(2 * th) * ex,
                            atol=1e-12)):
        okB1 = False
    if abs(np.trace(ep_r)) > 1e-12 or abs(np.trace(ex_r)) > 1e-12:
        okB2 = False
check("B1 helicity +-2 closure under transverse rotations", okB1,
      "41 angles, atol 1e-12")
check("B2 tracelessness preserved (TT stable)", okB2)

# =====================================================================
print()
print("=" * 72)
print("BLOCK C -- exact realizer identities (sympy)")
print("=" * 72)

u, v = sp.symbols('u v', real=True)
a, kk = sp.symbols('a kk', positive=True)

# C1 ------------------------------------------------------------------
z = (a / kk) * sp.sin(kk * u)
zu = sp.diff(z, u)
guu = sp.simplify(1 + zu ** 2)
period = 2 * sp.pi / kk
avg = sp.simplify(sp.integrate(guu - 1, (u, 0, period)) / period)
check("C1 averaged stretch = a^2/2 (exact)", sp.simplify(avg - a ** 2 / 2) == 0,
      f"g_uu = {guu}")
check("C1 dz/du = a cos(ku): slope amplitude = sqrt(strain amplitude)",
      sp.simplify(zu - a * sp.cos(kk * u)) == 0)

# C2a -----------------------------------------------------------------
a1, a2, k1, k2 = sp.symbols('a1 a2 k1 k2', positive=True)
zA = (a1 / k1) * sp.sin(k1 * u) + (a2 / (2 * k1)) * sp.sin(2 * k1 * u)
gA = sp.expand(1 + sp.diff(zA, u) ** 2)
cross_local = sp.simplify(
    gA - 1 - a1 ** 2 * sp.cos(k1 * u) ** 2 - a2 ** 2 * sp.cos(2 * k1 * u) ** 2)
TA = 2 * sp.pi / k1
avgA = sp.simplify(sp.integrate(gA - 1, (u, 0, TA)) / TA)
check("C2a same-axis local cross-term present", cross_local != 0,
      f"{cross_local}")
check("C2a averaged stretch = (a1^2+a2^2)/2 (exact)",
      sp.simplify(avgA - (a1 ** 2 + a2 ** 2) / 2) == 0)

# C2b -----------------------------------------------------------------
zB = (a1 / k1) * sp.sin(k1 * u) + (a2 / k2) * sp.sin(k2 * v)
Xu = sp.Matrix([1, 0, sp.diff(zB, u)])
Xv = sp.Matrix([0, 1, sp.diff(zB, v)])
g_uv = sp.simplify(Xu.dot(Xv))
check("C2b codim-1 polarisation mixing g_uv != 0 locally",
      sp.simplify(g_uv - a1 * a2 * sp.cos(k1 * u) * sp.cos(k2 * v)) == 0
      and g_uv != 0, f"g_uv = {g_uv}")
TB = 2 * sp.pi / k1
avgB = sp.simplify(sp.integrate(sp.integrate(g_uv.subs(k2, 2 * k1),
                                             (u, 0, TB)) / TB,
                                (v, 0, TB)) / TB)
check("C2b mixing averages to zero over period torus", avgB == 0)

# C3 (numeric, curved base) -------------------------------------------
okC3, worst = True, 0.0
for A, k in [(0.05, 1), (0.3, 4), (0.1, 40), (0.49, 20)]:
    N = 400_000
    s = np.linspace(0.0, np.pi, N)
    dpsi = 1 + 2 * k * A * np.cos(2 * k * s)
    lhs = np.trapezoid(dpsi ** 2, s) / np.pi - 1.0     # <psi'^2> - 1
    rhs = (2 * k * A) ** 2 / 2                          # s_w^2 / 2
    err = abs(lhs - rhs) / max(rhs, 1e-300)
    worst = max(worst, err)
    if err > 1e-9:
        okC3 = False
check("C3 revolution leaf: <psi'^2>-1 = s_w^2/2 (numeric, 4 configs)",
      okC3, f"worst rel err {worst:.2e}")

# =====================================================================
print()
print("=" * 72)
print("BLOCK D -- causal ceiling scan (Condition 18.1)")
print("=" * 72)

okD = True
for Nb in range(1, 9):
    for _ in range(200):
        x = np.abs(rng.normal(size=Nb))
        xa = x / x.sum()                # aligned wall: sum|a| = 1
        if not (1.0 / Nb - 1e-9 <= (xa ** 2).sum() <= 1.0 + 1e-9):
            okD = False
        xq = x / np.sqrt((x ** 2).sum())  # quadrature wall: (sum a^2)^1/2 = 1
        tot = np.abs(xq).sum()
        if not (1.0 - 1e-9 <= tot <= np.sqrt(Nb) + 1e-9):
            okD = False
check("D1 wall at total slope 1 for any split; per-band strain in [1/N, 1]",
      okD, "N = 1..8, 200 random splits each")


def leaf(A, k, N=400_000):
    """Corrugated revolution hypersurface in E^4 (test_111 machinery).
    psi(s) = s + A sin(2ks); detK dV = 4pi sin^2(psi) dpsi."""
    s = np.linspace(0.0, np.pi, N)
    psi = s + A * np.sin(2 * k * s)
    dpsi = 1 + 2 * k * A * np.cos(2 * k * s)          # kappa_mer
    wgt = np.sin(psi) ** 2
    signed = 4 * np.pi * np.trapezoid(wgt * dpsi, s)
    unsigned = 4 * np.pi * np.trapezoid(wgt * np.abs(dpsi), s)
    return signed, unsigned


# =====================================================================
print()
print("=" * 72)
print("BLOCK E/F -- sign-flip threshold & frozen degree (test_111 adapted)")
print("=" * 72)

# E1 ------------------------------------------------------------------
okE1, details = True, []
for k in (1, 5, 20):
    sg_lo, un_lo = leaf(0.99 / (2 * k), k)
    sg_hi, un_hi = leaf(1.01 / (2 * k), k)
    if abs(un_lo / TP - 1) > 1e-9 or abs(sg_lo / TP - 1) > 1e-9:
        okE1 = False
    if not (un_hi / TP > 1.0005):
        okE1 = False
    details.append(f"k={k}: below {un_lo / TP:.9f}, above {un_hi / TP:.8f}")
check("E1 unsigned departs from signed iff 2kA > 1", okE1, "; ".join(details))

# E2 ------------------------------------------------------------------
okE2, devmax = True, 0.0
for A in np.linspace(0.02, 0.247, 12):
    sg, un = leaf(A, 2)
    devmax = max(devmax, abs(sg / TP - 1), abs(un / TP - 1))
    if abs(sg / TP - 1) > 1e-9 or abs(un / TP - 1) > 1e-9:
        okE2 = False
sg_a, un_a = leaf(0.26, 2)   # above threshold: informational
print(f"      informational: A=0.26 (>thr): unsigned/TP={un_a / TP:.6f}, "
      f"signed/TP={sg_a / TP:.9f} (net winding preserved -> signed frozen)")
check("E2 below-threshold sweep: signed = unsigned = 2pi^2 throughout",
      okE2, f"max |dev| {devmax:.2e}")

# F1 ------------------------------------------------------------------
okF1 = True
for _ in range(40):
    kf = int(rng.integers(1, 41))
    Af = rng.uniform(0.05, 0.999) / (2 * kf)
    sg, un = leaf(Af, kf, N=300_000)
    if abs(sg / TP - 1) > 5e-9 or abs(un / TP - 1) > 5e-9:
        okF1 = False
check("F1 random sub-threshold ensemble (40 states): J frozen at 2pi^2", okF1)

# E3 ------------------------------------------------------------------
def flip_stats(sigma, ndraw=2_000_000, kmax=20):
    ks = np.arange(1, kmax + 1)
    panalytic = float(np.mean([erfc((1.0 / (2 * k)) / (sqrt(2) * sigma))
                               for k in ks]))
    kk = rng.integers(1, kmax + 1, ndraw)
    A = np.abs(rng.normal(size=ndraw)) * sigma
    return panalytic, int(np.sum(A > 1.0 / (2 * kk)))


for label, sig in [("primordial slope scale 3e-3", 3e-3),
                   ("LIGO-band slope scale 3e-11", 3e-11)]:
    pa, cnt = flip_stats(sig)
    if pa > 0:
        lg = log10(pa)
        print(f"      {label}: analytic flip probability per state = "
              f"{pa:.3e} (log10 = {lg:.1f}); MC flips in 2e6 draws = {cnt}")
    else:
        zmax = 1.0 / (2 * 20 * sig * sqrt(2))     # tightest threshold, k=kmax
        lgb = -(zmax ** 2) / np.log(10.0)         # erfc asymptotic bound
        print(f"      {label}: analytic flip probability underflows "
              f"(erfc argument {zmax:.2e}); log10 P < {lgb:.2e}; "
              f"MC flips in 2e6 draws = {cnt}")
        pa = np.nextafter(0.0, 1.0)               # passes the bound below
    ok = (cnt == 0) and (pa * 2e6 < 0.01)
    check(f"E3 sign-flip suppression [{label}]", ok)

# =====================================================================
print()
print("=" * 72)
print("SUMMARY")
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
print("""
Stage-1 status after this script:
  - TT tower spectral input verified against published delta2J law (A1).
  - Gaussian measure on the tower: CM + RP about the advance axis (A3/A4),
    weight-independent by construction.
  - Quanta carry helicity +-2, TT-stable (B).
  - Stretch law s^2/2 exact on flat-graph (symbolic) and curved revolution
    realizers (numeric); slope = sqrt(strain) throughout (C).
  - Codim-1 polarisation mixing is LOCAL and averages away (C2b) --
    recorded observation supporting the Rosen-slice carrying picture.
  - Ceiling robust at total strain O(1) for any band split (D).
  - Sign-flip threshold sharp; degree functional frozen across physical
    slope statistics by margins of >= 10^15 (E/F).
OPEN (conjecture, queued test_171): gauge-volume factorization
    Z_corr = N * Z_h * Theta(|nabla f| < 1), with N h-independent.
""")

sys.exit(1 if FAILURES else 0)
