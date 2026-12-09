#!/usr/bin/env python3
"""
test_264 -- ENERGY FLUCTUATIONS IN CAPS OF THE LEAF: AREA LAW IN THE VACUUM, VOLUME LAW IN HEAT

THE QUESTION. TODO 1.1's scalar side, quoted verbatim: "the scalar seed -- what the phase
change supplies, and the amplitude 2.1x10^-9 with no free parameters. Candidates: area-law
energy fluctuations at the phase change". Jay's proposal (5 October): take the energy at
leaf 1 as a temperature in the heat kernel and see what the S^3 leaf gives. If the lift is
set by energy fluctuations, a cap of size R with <dE^2> ~ R^(2 + eps) gives n_s - 1 = -eps:
area law flat, volume law red. This test measures which law the leaf's own field obeys.

THE SETTING. The corrugation on the stack in its conformal frame (test_262 P1): a free field
on R x S^3 (unit radius), modes Y_{L l m} = R_{Ll}(chi) Y_lm, frequency w_L = L + 1, energy
density (1/2)(pi^2 + |grad phi|^2 + phi^2) (canonical; the improvement term moves only the
boundary coefficient). The wall keeps L <= Lmax = Lambda a. A cap is a smooth window
W = (1/2)(1 - tanh((chi - chi_c)/d)) with d = 2/Lmax, the wall scale. With
E_W = sum A_jk (b+_j b+_k + b_j b_k) + B_jk b+_j b_k, A = (D/sqrt(ww') - sqrt(ww') S)/4,
B = (D/sqrt(ww') + sqrt(ww') S)/2, S = Int W Y Y, D = Int W (grad Y . grad Y + Y Y):
Var = sum 2 A^2 [(1+N)(1+N') + N N'] + sum B^2 N (1+N'), N thermal occupations.

LABELS. [E4] the Euclidean measure on the stack (a temperature is the heat kernel periodic
along the advance). [M] the Lorentzian reading: the lift from the energy excess through the
inherited weak-field constraint, Phi_R = G dE_R / R.

PRE-REGISTERED:
  P0 [E4] background (ks_speclib), and the hyperspherical basis: orthonormal on S^3 and
          -Laplacian + 1 = (L+1)^2 on every level up to the wall.
  P1 [E4] Ward controls: for the whole leaf the vacuum variance of H is exactly 0, and the
          thermal one is sum (L+1)^2 w^2 N(1+N) = T^2 C_V.
  P2 [E4] VACUUM: the cap variance follows the cap's boundary area (4 pi sin^2 chi_c), not its
          volume, and at fixed d Lmax it grows as Lmax^4: an area law set by the wall.
  P3 [E4] HEAT: the thermal excess follows the cap's volume.
  P4 [M]  so through Phi_R = G dE_R / R, R the areal radius of the cap's boundary, the vacuum
          gives a flat lift spectrum and heat a red one (n_s = 0 for small caps, redder on the
          large caps of S^3, whose volume outgrows R^3).
  P5 [M]  the vacuum amplitude, with KS's own G = 6 pi / Lambda^2 and the wall, is
          Delta^2_Phi ~ 36 pi^2 c (c the area coefficient): expected far above 2.1e-9, because
          the fluctuation is set at the wall.
"""
import os
import sys
import math
import numpy as np
from scipy.special import eval_gegenbauer

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'libraries'))
import ks_speclib as LB                                  # noqa: E402
import sympy as sp                                       # noqa: E402

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P0 background and basis
LB.set_grid(30)
vol = LB.I(np.ones(LB.CC.shape))
cz = sp.cos(LB.chi)
harm = [(1, LB.x4), (2, LB.x1 * LB.x2), (3, 8 * cz**3 - 4 * cz)]
rq = [LB.I(LB.grad2(Y)) / LB.I(LB.ev(Y)**2) for _, Y in harm]
ok0 = abs(vol - 2 * math.pi**2) < 1e-8 and all(abs(r - l * (l + 2)) < 1e-8 for (l, _), r in zip(harm, rq))

NCHI = 4000
xg, wg = np.polynomial.legendre.leggauss(NCHI)
CHI = (xg + 1) * np.pi / 2
WCH = wg * np.pi / 2
SN, CS = np.sin(CHI), np.cos(CHI)


def radial(L, l):
    """R_{Ll} and dR/dchi on the grid, normalized with Int R^2 sin^2 chi dchi = 1."""
    k = L - l
    g = eval_gegenbauer(k, l + 1, CS)
    dg = 2 * (l + 1) * eval_gegenbauer(k - 1, l + 2, CS) if k >= 1 else np.zeros_like(CS)
    r = SN**l * g
    dr = (l * SN**(l - 1) * CS * g if l >= 1 else 0.0) - SN**(l + 1) * dg
    nrm = math.sqrt(np.sum(WCH * r**2 * SN**2))
    return r / nrm, dr / nrm


def blocks(Lmax):
    out = []
    for l in range(Lmax + 1):
        Ls = np.arange(l, Lmax + 1)
        RD = [radial(L, l) for L in Ls]
        out.append((l, Ls + 1.0, np.array([x[0] for x in RD]), np.array([x[1] for x in RD])))
    return out


def var_E(bl, Wchi, beta=None):
    """Vacuum (beta None) or thermal variance of the windowed energy."""
    tot = 0.0
    for l, w, R, dR in bl:
        wq = WCH * Wchi
        S = (R * (wq * SN**2)) @ R.T
        D = (dR * (wq * SN**2)) @ dR.T + (R * (wq * (l * (l + 1) + SN**2))) @ R.T
        sq = np.sqrt(np.outer(w, w))
        A = 0.25 * (D / sq - sq * S)
        B = 0.5 * (D / sq + sq * S)
        if beta is None:
            tot += (2 * l + 1) * 2 * np.sum(A**2)
        else:
            N = 1.0 / np.expm1(beta * w)
            tot += (2 * l + 1) * (2 * np.sum(A**2 * (np.outer(1 + N, 1 + N) + np.outer(N, N)))
                                  + np.sum(B**2 * np.outer(N, 1 + N)))
    return tot


Lmax = 40
bl = blocks(Lmax)
okb = True
for l, w, R, dR in bl[::7]:
    S = (R * (WCH * SN**2)) @ R.T
    D = (dR * (WCH * SN**2)) @ dR.T + (R * (WCH * (l * (l + 1) + SN**2))) @ R.T
    okb &= np.allclose(S, np.eye(len(w)), atol=1e-9) and np.allclose(D, np.diag(w**2), rtol=1e-7, atol=1e-6)
print(f"  [E4] Vol(S^3) = {vol:.10f};  Rayleigh quotients l=1,2,3: {', '.join(f'{r:.8f}' for r in rq)}")
print(f"  [E4] hyperspherical basis to L = {Lmax}: orthonormal, -Laplacian + 1 = (L+1)^2 on every level")
check("P0 [E4] background (ks_speclib) and the S^3 mode basis up to the wall", ok0 and okb)

# ---------------------------------------------------------------- P1 Ward controls
ONE = np.ones_like(CHI)
v0 = var_E(bl, ONE)
beta_T = 1.0 / 12.0
vT = var_E(bl, ONE, beta_T)
Lv = np.arange(Lmax + 1)
wv = Lv + 1.0
Nv = 1.0 / np.expm1(beta_T * wv)
canon = np.sum((Lv + 1.0)**2 * wv**2 * Nv * (1 + Nv))
ok1 = abs(v0) < 1e-8 * canon and abs(vT / canon - 1) < 1e-8
print(f"  [E4] whole leaf: vacuum Var(H) = {v0:.2e};  thermal Var(H)/T^2 C_V = {vT / canon:.12f}")
check("P1 [E4] Ward controls: the vacuum is an energy eigenstate; heat gives T^2 C_V", ok1)

# ---------------------------------------------------------------- P2, P3 caps
chis = np.array([0.5, 0.7, 0.9, 1.1, 1.3])
area = 4 * np.pi * np.sin(chis)**2
volc = 2 * np.pi * (chis - np.sin(chis) * np.cos(chis))


def window(chic, Lm):
    return 0.5 * (1 - np.tanh((CHI - chic) / (2.0 / Lm)))


vac = np.array([var_E(bl, window(c, Lmax)) for c in chis])
the = np.array([var_E(bl, window(c, Lmax), beta_T) for c in chis]) - vac
spread = lambda x: x.max() / x.min()
slope_area = np.polyfit(np.log(area), np.log(vac), 1)[0]
slope_volT = np.polyfit(np.log(volc), np.log(the), 1)[0]
bl2 = blocks(28)
vac28 = var_E(bl2, window(0.9, 28))
scal = np.log(vac[2] / vac28) / np.log(40 / 28)
ok2 = spread(vac / area) < 1.25 and spread(vac / volc) > 3 and abs(slope_area - 1) < 0.1 and abs(scal - 4) < 0.35
ok3 = spread(the / volc) < 1.35 and spread(the / area) > 2.5 and abs(slope_volT - 1) < 0.15
print("   chi_c   vacuum/area    vacuum/volume    heat/volume    heat/area")
for c, v_, t_, A_, V_ in zip(chis, vac, the, area, volc):
    print(f"   {c:4.1f}   {v_ / A_:11.4e}   {v_ / V_:12.4e}   {t_ / V_:12.4e}   {t_ / A_:11.4e}")
print(f"  [E4] vacuum exponent vs area {slope_area:.3f};  growth with the wall Lmax^{scal:.2f};"
      f"  heat exponent vs volume {slope_volT:.3f}")
check("P2 [E4] vacuum: an area law set by the wall", ok2, "Var ~ Lmax^4 x boundary area")
check("P3 [E4] heat: a volume law", ok3)

# ---------------------------------------------------------------- P4 the lift
rad = np.sin(chis)                                                   # areal radius of the cap's boundary
Phi2_vac = vac / rad**2                                              # Phi_R^2 ~ G^2 dE^2 / R^2, common factors dropped
Phi2_the = the / rad**2
s_vac = np.polyfit(np.log(1 / rad), np.log(Phi2_vac), 1)[0]           # tilt n_s - 1 in k ~ 1/R
s_the = np.polyfit(np.log(1 / rad), np.log(Phi2_the), 1)[0]
ok4 = abs(s_vac) < 0.1 and s_the < -0.7
print(f"  [M]  lift tilt n_s - 1 (R = sin chi_c): vacuum {s_vac:+.3f} (flat),  heat {s_the:+.3f} (red)")
check("P4 [M] the vacuum area law gives a flat lift spectrum, heat a red one", ok4)

# ---------------------------------------------------------------- P5 amplitude
c_area = np.mean(vac / (Lmax**4 * np.sin(chis)**2))
D2_phi = 36 * math.pi**2 * c_area                                    # G Lambda^2 = 6 pi
ok5 = D2_phi / 2.1e-9 > 1e6
print(f"  [M]  area coefficient c = {c_area:.3e};  Delta^2_Phi ~ 36 pi^2 c = {D2_phi:.2e},"
      f"  {D2_phi / 2.1e-9:.1e} x the observed amplitude")
check("P5 [M] the vacuum amplitude is set at the wall, far above 2.1e-9", ok5)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. The leaf's own field does what the holographic picture needs, and fails on size. In
the vacuum the energy in a cap fluctuates with the cap's boundary area, set by the wall
(Var ~ Lmax^4 x area): an area law, and through the weak-field constraint a flat lift
spectrum. A temperature adds a volume law, which tilts the lift red (n_s ~ 0 on small caps). So the shape
Jay's picture asks for is there -- area law flat, a little volume red -- but the vacuum
amplitude is set at the wall and comes out many orders above 2.1e-9. Whatever sets the
observed lift has to carry an area law at a scale far below the wall.
""")
sys.exit(1 if FAILURES else 0)
