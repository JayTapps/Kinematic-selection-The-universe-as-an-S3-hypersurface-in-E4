#!/usr/bin/env python3
"""
test_654 -- THE PAGE TURNOVER: M_Page = sqrt(beta/(1+beta)) M_0, beta > 1 MODE BY MODE,
AND THE LEAF'S GRAVITATIONAL CHANNEL IS ONE CORRUGATION FIELD (s = 0).

Ledger row 122; derivation Proposition 41.3 and Remark 41.3a; cleanup list item 2 (X4).

The Page curve is the smaller of two saddles' entropies (Proposition 41.3): the empty cut, whose
entropy is the radiation's coarse-grained entropy S_rad, and the throat, A/4G. With
beta = dS_rad / (-dS_BH) the radiation's entropy per unit of area entropy lost, the exchange is at
    beta (A_0 - A) = A,   so   M_Page = sqrt(beta/(1+beta)) M_0 .
beta = 1 gives M_0/sqrt2, the old statement of Proposition 41.3.

Units: G = c = hbar = k_B = 1, M = 1 for the spectra (T_H = 1/8 pi).

Pre-registered checks (written before the first run):

  P1 [exact, sympy] The turnover. S_rad = beta*4pi(M0^2 - M^2), S_BH = 4 pi M^2; the exchange
     is at M^2 = beta M0^2/(1+beta); beta = 1 gives M0/sqrt2; with M^2 P = alpha constant,
     M(t)^3 = M0^3 - 3 alpha t, so t_Page/tau = 1 - (beta/(1+beta))^(3/2).

  P2 [exact + grid] beta > 1 mode by mode. For a mode at x = omega/T emitted with occupation
     Gamma*n (bosons, n = 1/(e^x - 1)) or Gamma*n (fermions, n = 1/(e^x + 1)) into empty space,
     0 < Gamma <= 1, the entropy carried exceeds the energy over T:
       s(Gamma n) > Gamma n x .
     At Gamma = 1: s_B(n) = ln(1+n) + n x and s_F(n) = -ln(1-n) + n x (sympy, exact);
     s is concave with s(0) = 0, so s(Gamma n) >= Gamma s(n). Checked on a grid of
     Gamma in (0, 1], x in (0.01, 60): min of s - Gamma n x is positive, for both statistics.
     So Sdot > P/T, beta > 1 strictly, and M_Page > M_0/sqrt2 for any hole radiating into empty
     space. Equality needs n = 0: the reversible limit, a hole in a bath at its own temperature.

  P3 [exact, sympy] Blackbody emission (Gamma = 1 in every mode, a 3-dimensional phase space):
     beta = int x^2 s(n) / int x^3 n = 4/3 for bosons and for fermions, so
     M_Page = sqrt(4/7) M_0 = 0.7559 M_0.

  P4 [numeric] Greybody factors, computed here. Regge-Wheeler potentials
     V = f (l(l+1)/r^2 + 2M(1 - s^2)/r^3) for s = 0, 1, 2 and Chandrasekhar's
     V = W^2 + dW/dr*, W = k sqrt(f)/r (k = j + 1/2) for massless s = 1/2, integrated from
     r - 2M = 2M delta (pure ingoing) to large r, amplitudes read with the local wavenumber.
       (a) flux conservation Gamma + |R|^2 = 1 to 1e-7 on every run;
       (b) s = 0, l = 0 at low frequency: Gamma -> 16 M^2 omega^2 (the absorption cross-section
           tends to the horizon area, 16 pi M^2; Das, Gibbons and Mathur 1997), ratio within 0.2%
           at M omega = 0.00025, approached linearly: (ratio - 1)/(M omega) at 0.00025 within 2%
           of its value 2 pi.
           [Re-posed after the first run, 2 December 2026. As first registered, (b) asked for the
           ratio within 1% at M omega = 0.002 and failed with 1.0130. The solver was right: the
           ratio approaches 1 linearly, 1 + 2 pi M omega + O(omega^2) (1.0267, 1.0130, 1.0064,
           1.0032, 1.0016 at M omega = 0.004 down to 0.00025), so 1% at 0.002 was too tight a
           tolerance for the limit. The re-posed check reads the limit at smaller frequency and
           its approach.]
       (c) s = 0 at M omega = 1.2: sum (2l+1) Gamma_l pi/omega^2 within 6% of the photon
           sphere's capture cross-section 27 pi M^2;
       (d) the reading radius does not matter: Gamma at r_max and 2 r_max agree to 1e-3.

  P5 [numeric] Page's fluxes and entropy ratios reproduced (Page 1976; Page 1983):
     photon M^2 P = 3.37e-5 (1.5%), graviton 3.84e-6 (1.5%), one two-component neutrino
     4.09e-5 (3%; Page 1976's 81% of 2.011e-4 over four species); beta_photon = 1.5003,
     beta_graviton = 1.3481, beta_neutrino = 1.6391 (0.5%). The massless scalar's values are
     reported (no outside benchmark asserted beyond P4's limits).

  P6 [numeric] The leaf's gravitational channel. Gravity is induced by one corrugation field
     (derivation §34j, Remark 34j.8); the metric is composite and not integrated over (§41.4,
     Remark 34k.4), so the TT radiation is the corrugation's stretch and not a second channel.
     The corrugation moves at c on the induced metric (Remark 34j.7) and is conformally coupled
     on the stack (test_262); on Schwarzschild R = 0, so it is the s = 0 field above, g = 1.
     For a hole radiating photons and the corrugation (T_H below every neutrino mass):
       beta_KS in (1.70, 1.78), M_Page/M_0 in (0.79, 0.80), and beta_KS > 4/3 > 1.
     GR's photons and gravitons: beta in (1.480, 1.490), M_Page/M_0 = 0.773, t_Page/tau = 0.538
     and the area entropy lost at the turnover 1/(1+beta) = 0.4025 (Page 2013: 1.4847, 0.5381,
     40.25%), each within 0.3%.

  P7 [numeric] The same with massless neutrinos (one flavour, nu and nu-bar; three flavours):
     beta and M_Page for the leaf and for GR, all with beta > 1 and M_Page > M_0/sqrt2; and the
     leaf's power M^2 P for photons and the corrugation against GR's photons and gravitons, so the
     evaporation time tau = M_0^3/(3 M^2 P) of a hole radiating only these is shorter on the leaf
     by the ratio of powers (reported; asserted only to lie in (0.3, 0.4)).

  Controls (must fail):
  C1 Amplification Gamma > 1 (absent on Schwarzschild, where flux conservation gives
     Gamma <= 1): at Gamma = 50, x = 1 the bound s(Gamma n) > Gamma n x fails, so P2 uses
     Gamma <= 1 and the greybody factors' unitarity.
  C2 The idealised saddle S_1 = (A_0 - A)/4G, i.e. beta = 1, returns M_0/sqrt2 exactly and
     violates P2's strict bound; it is the reversible limit, not free evaporation.
  C3 Unit greybody (Gamma = 1, geometric degeneracy) for s = 0 overshoots P4's scalar power
     by more than a factor of 10 (the barrier matters).
  C4 Counting the TT channel beside the corrugation (s = 0 plus two helicity-2 states) changes
     beta_KS by more than 0.01: the channel count is not a detail.

Exits 0 if every check passes, 1 otherwise.
"""

import math
import sys

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


# ----------------------------------------------------------------------------------------------
# P1: the turnover
# ----------------------------------------------------------------------------------------------
def p1():
    b, M0, M, alpha, t = sp.symbols("beta M_0 M alpha t", positive=True)
    S_rad = b * 4 * sp.pi * (M0**2 - M**2)
    S_bh = 4 * sp.pi * M**2
    sol = sp.solve(sp.Eq(S_rad, S_bh), M)
    sol = [s for s in sol if s.is_positive is not False]
    ok_form = len(sol) == 1 and sp.simplify(sol[0] - sp.sqrt(b / (1 + b)) * M0) == 0
    ok_beta1 = sp.simplify(sol[0].subs(b, 1) - M0 / sp.sqrt(2)) == 0
    # M^2 dM/dt = -alpha  =>  M^3 = M0^3 - 3 alpha t ; tau = M0^3/(3 alpha)
    tau = M0**3 / (3 * alpha)
    t_page = (M0**3 - sol[0] ** 3) / (3 * alpha)
    ratio = sp.simplify(t_page / tau)
    ok_time = sp.simplify(ratio - (1 - (b / (1 + b)) ** sp.Rational(3, 2))) == 0
    check("P1 M_Page = sqrt(beta/(1+beta)) M_0; beta = 1 gives M_0/sqrt2; "
          "t_Page/tau = 1 - (beta/(1+beta))^(3/2)", ok_form and ok_beta1 and ok_time,
          f"M_Page = {sol[0]}, t_Page/tau = {ratio}")


# ----------------------------------------------------------------------------------------------
# P2, P3: the entropy bound and blackbody
# ----------------------------------------------------------------------------------------------
def s_bose(n):
    n = np.asarray(n, dtype=float)
    out = np.zeros_like(n)
    m = n > 0
    out[m] = (1 + n[m]) * np.log1p(n[m]) - n[m] * np.log(n[m])
    return out


def s_fermi(n):
    n = np.asarray(n, dtype=float)
    out = np.zeros_like(n)
    m = (n > 0) & (n < 1)
    out[m] = -n[m] * np.log(n[m]) - (1 - n[m]) * np.log1p(-n[m])
    return out


def p2_p3():
    x, n = sp.symbols("x n", positive=True)
    nb = 1 / (sp.exp(x) - 1)
    nf = 1 / (sp.exp(x) + 1)
    sB = (1 + n) * sp.log(1 + n) - n * sp.log(n)
    sF = -n * sp.log(n) - (1 - n) * sp.log(1 - n)
    idB = sp.simplify(sp.expand_log(sB.subs(n, nb) - (sp.log(1 + nb) + nb * x), force=True))
    idF = sp.simplify(sp.expand_log(sF.subs(n, nf) - (-sp.log(1 - nf) + nf * x), force=True))
    # numeric confirmation of the identities at several x (sympy may leave a log form)
    xs = [0.1, 1.0, 3.7, 12.0]
    idB_num = max(abs(float((sB.subs(n, nb) - (sp.log(1 + nb) + nb * x)).subs(x, v))) for v in xs)
    idF_num = max(abs(float((sF.subs(n, nf) - (-sp.log(1 - nf) + nf * x)).subs(x, v))) for v in xs)
    conc = sp.simplify(sp.diff(sB, n, 2)) , sp.simplify(sp.diff(sF, n, 2))
    ok_conc = sp.simplify(conc[0] + 1 / (n * (1 + n))) == 0 and sp.simplify(conc[1] + 1 / (n * (1 - n))) == 0

    G = np.linspace(1e-4, 1.0, 400)[:, None]
    X = np.geomspace(0.01, 60.0, 400)[None, :]
    nB = 1 / np.expm1(X)
    nF = 1 / (np.exp(X) + 1)
    gapB = s_bose(G * nB) - G * nB * X
    gapF = s_fermi(G * nF) - G * nF * X
    relB = (gapB / (G * nB * X)).min()
    relF = (gapF / (G * nF * X)).min()
    check("P2 s(Gamma n) > Gamma n x mode by mode (bosons and fermions, 0 < Gamma <= 1): "
          "Sdot > P/T, beta > 1 strictly",
          idB_num < 1e-12 and idF_num < 1e-12 and ok_conc and gapB.min() > 0 and gapF.min() > 0,
          f"identities to {max(idB_num, idF_num):.1e}; s'' = -1/n(1+n), -1/n(1-n); "
          f"min relative excess B {relB:.3e}, F {relF:.3e}")

    # P3: blackbody
    numB = sp.integrate(x**2 * (sp.log(1 + nb) + nb * x), (x, 0, sp.oo))
    denB = sp.integrate(x**3 * nb, (x, 0, sp.oo))
    numF = sp.integrate(x**2 * (-sp.log(1 - nf) + nf * x), (x, 0, sp.oo))
    denF = sp.integrate(x**3 * nf, (x, 0, sp.oo))
    rB = sp.nsimplify(sp.N(numB / denB, 30), rational=True, tolerance=1e-25)
    rF = sp.nsimplify(sp.N(numF / denF, 30), rational=True, tolerance=1e-25)
    mp = math.sqrt(4 / 7)
    check("P3 blackbody beta = 4/3 (bosons and fermions); M_Page = sqrt(4/7) M_0",
          rB == sp.Rational(4, 3) and rF == sp.Rational(4, 3),
          f"beta_B = {rB}, beta_F = {rF}, M_Page = {mp:.4f} M_0")

    # C1: amplification violates the bound
    xv, Gv = 1.0, 50.0
    nv = 1 / math.expm1(xv)
    gap = float(s_bose(np.array([Gv * nv]))[0] - Gv * nv * xv)
    check("C1 [control] amplification Gamma = 50 violates s(Gamma n) > Gamma n x", gap < 0,
          f"s - Gamma n x = {gap:.3f}")


# ----------------------------------------------------------------------------------------------
# P4: greybody factors
# ----------------------------------------------------------------------------------------------
M = 1.0


def potential(spin, l, r):
    f = 1 - 2 * M / r
    if spin == 0.5:
        k = l  # here l carries k = j + 1/2 = 1, 2, ...
        sf = math.sqrt(f)
        W = k * sf / r
        dW_drs = k * (M * sf / r**3 - f * sf / r**2)  # f dW/dr
        return W * W + dW_drs
    return f * (l * (l + 1) / r**2 + 2 * M * (1 - spin**2) / r**3)


def greybody(spin, l, w, r_max=None, want_rmax=False):
    """Transmission probability for frequency w (M = 1). Returns (Gamma, |R|^2)."""
    lam = l * (l + 1) + 1 if spin != 0.5 else l * l + 1
    delta = min(1e-6, 1e-4 * w * w / lam)
    r0 = 2 * M * (1 + delta)
    rs0 = r0 + 2 * M * math.log(r0 / (2 * M) - 1)
    if r_max is None:
        r_max = max(300.0, 40.0 * (l + 1) / w)
    psi0 = complex(math.cos(w * rs0), -math.sin(w * rs0))

    def rhs(rs, y):
        psi, phi, Y = y[0], y[1], y[2].real
        r = 2 * M + math.exp(Y)
        return [phi, (potential(spin, l, r) - w * w) * psi, 1.0 / r]

    def at_rmax(rs, y):
        return 2 * M + math.exp(y[2].real) - r_max
    at_rmax.terminal = True

    y0 = np.array([psi0, -1j * w * psi0, complex(math.log(r0 - 2 * M))], dtype=complex)
    span = r_max - rs0 + 50.0 * M * math.log(r_max) + 100.0
    sol = solve_ivp(rhs, (rs0, rs0 + span), y0, method="DOP853", rtol=1e-10, atol=1e-12,
                    events=at_rmax, max_step=min(0.5 / w, 50.0))
    psi, phi = sol.y[0, -1], sol.y[1, -1]
    r_end = 2 * M + math.exp(sol.y[2, -1].real)
    k = math.sqrt(w * w - potential(spin, l, r_end))
    A = (1j * k * psi - phi) / (2j * k)   # incoming coefficient
    B = (1j * k * psi + phi) / (2j * k)   # outgoing coefficient
    gam = w / (k * abs(A) ** 2)
    refl = abs(B) ** 2 / abs(A) ** 2
    return gam, refl


def p4():
    worst = 0.0
    # (b) low-frequency s = 0, l = 0
    wb = 0.00025
    g, rr = greybody(0, 0, wb)
    worst = max(worst, abs(g + rr - 1))
    ratio_b = g / (16 * wb**2)
    slope_b = (ratio_b - 1) / wb
    # (c) capture cross-section at M w = 1.2
    w = 1.2
    sig = 0.0
    for l in range(0, 14):
        g2, rr2 = greybody(0, l, w)
        worst = max(worst, abs(g2 + rr2 - 1))
        sig += math.pi / w**2 * (2 * l + 1) * g2
    ratio_c = sig / (27 * math.pi)
    # (d) reading radius
    dmax = 0.0
    for spin, l, wv in [(0, 0, 0.01), (1, 1, 0.05), (2, 2, 0.2), (0.5, 1, 0.03)]:
        rm = max(300.0, 40.0 * (l + 1) / wv)
        g1, r1 = greybody(spin, l, wv, r_max=rm)
        g2_, r2 = greybody(spin, l, wv, r_max=2 * rm)
        worst = max(worst, abs(g1 + r1 - 1), abs(g2_ + r2 - 1))
        dmax = max(dmax, abs(g1 - g2_) / g1)
    check("P4 greybody factors: flux conservation, Gamma_0 -> 16 M^2 w^2, capture 27 pi M^2, "
          "reading radius",
          worst < 1e-7 and abs(ratio_b - 1) < 0.002 and abs(slope_b / (2 * math.pi) - 1) < 0.02
          and abs(ratio_c - 1) < 0.06 and dmax < 1e-3,
          f"max|Gamma+|R|^2-1| = {worst:.1e}; Gamma_0/16w^2 = {ratio_b:.5f} at Mw = {wb}, "
          f"slope {slope_b:.3f} (2 pi = {2*math.pi:.3f}); "
          f"sigma/27piM^2 = {ratio_c:.4f}; reading-radius drift {dmax:.1e}")


# ----------------------------------------------------------------------------------------------
# P5-P7: spectra
# ----------------------------------------------------------------------------------------------
NODES, WEIGHTS = np.polynomial.legendre.leggauss(64)
W_LO, W_HI = 1e-3, 1.0
OMEGAS = 0.5 * (W_HI - W_LO) * NODES + 0.5 * (W_HI + W_LO)
WTS = 0.5 * (W_HI - W_LO) * WEIGHTS
T_H = 1 / (8 * math.pi)

CHANNELS = {  # spin: (list of l or k, degeneracy function, statistics)
    0: (range(0, 5), lambda l: 2 * l + 1, "B"),
    1: (range(1, 5), lambda l: 2 * (2 * l + 1), "B"),        # two helicities
    2: (range(2, 6), lambda l: 2 * (2 * l + 1), "B"),        # two helicities
    0.5: (range(1, 5), lambda k: 2 * k, "F"),                # one helicity: 2j + 1 = 2k states
}


def spectrum(spin, unit_gamma=False):
    ls, deg, stat = CHANNELS[spin]
    P = 0.0
    S = 0.0
    for l in ls:
        for w, wt in zip(OMEGAS, WTS):
            g = 1.0 if unit_gamma else greybody(spin, l, w)[0]
            x = w / T_H
            nth = 1 / math.expm1(x) if stat == "B" else 1 / (math.exp(x) + 1)
            nout = g * nth
            s = (s_bose if stat == "B" else s_fermi)(np.array([nout]))[0]
            P += wt * deg(l) * w * nout / (2 * math.pi)
            S += wt * deg(l) * s / (2 * math.pi)
    return P, S


def beta_of(parts):
    P = sum(p for p, s in parts)
    S = sum(s for p, s in parts)
    return S * T_H / P, P


def mpage(b):
    return math.sqrt(b / (1 + b))


def main():
    print("=== test_654: the Page turnover ===")
    p1()
    p2_p3()
    p4()

    print("... computing the four channels' spectra")
    sc = spectrum(0)
    ph = spectrum(1)
    gr = spectrum(2)
    nu = spectrum(0.5)
    b0, b1, b2, bnu = (beta_of([c])[0] for c in (sc, ph, gr, nu))
    print(f"    M^2 P: scalar {sc[0]:.4e}, photon {ph[0]:.4e}, graviton {gr[0]:.4e}, "
          f"neutrino (one two-component) {nu[0]:.4e}")
    print(f"    beta : scalar {b0:.4f}, photon {b1:.4f}, graviton {b2:.4f}, neutrino {bnu:.4f}")

    ok5 = (abs(ph[0] / 3.37e-5 - 1) < 0.015 and abs(gr[0] / 3.84e-6 - 1) < 0.015
           and abs(nu[0] / 4.09e-5 - 1) < 0.03
           and abs(b1 / 1.5003 - 1) < 0.005 and abs(b2 / 1.3481 - 1) < 0.005
           and abs(bnu / 1.6391 - 1) < 0.005)
    check("P5 Page's fluxes and entropy ratios reproduced (photon, graviton, neutrino)", ok5,
          f"photon {ph[0]:.3e}/{b1:.4f}, graviton {gr[0]:.3e}/{b2:.4f}, "
          f"neutrino {nu[0]:.3e}/{bnu:.4f}; massless scalar {sc[0]:.3e}/{b0:.4f}")

    bKS, PKS = beta_of([sc, ph])
    bGR, PGR = beta_of([ph, gr])
    tKS = 1 - mpage(bKS) ** 3
    tGR = 1 - mpage(bGR) ** 3
    ok6 = (1.70 < bKS < 1.78 and 0.79 < mpage(bKS) < 0.80 and bKS > 4 / 3
           and 1.480 < bGR < 1.490 and abs(mpage(bGR) / 0.773 - 1) < 0.003
           and abs(tGR / 0.5381 - 1) < 0.003 and abs((1 / (1 + bGR)) / 0.4025 - 1) < 0.003)
    check("P6 the leaf (photons + one corrugation field) against GR (photons + gravitons)", ok6,
          f"leaf: beta {bKS:.4f}, M_Page {mpage(bKS):.4f} M_0, t_Page/tau {tKS:.4f}; "
          f"GR: beta {bGR:.4f}, M_Page {mpage(bGR):.4f} M_0, t_Page/tau {tGR:.4f}, "
          f"area lost {1/(1+bGR):.4f}")

    nu2 = (2 * nu[0], 2 * nu[1])
    nu6 = (6 * nu[0], 6 * nu[1])
    rows = []
    for label, parts_ks, parts_gr in [
        ("one massless flavour", [sc, ph, nu2], [ph, gr, nu2]),
        ("three massless flavours", [sc, ph, nu6], [ph, gr, nu6]),
    ]:
        bk, _ = beta_of(parts_ks)
        bg, _ = beta_of(parts_gr)
        rows.append((label, bk, mpage(bk), bg, mpage(bg)))
    ok7a = all(r[1] > 1 and r[3] > 1 and r[2] > 1 / math.sqrt(2) and r[4] > 1 / math.sqrt(2)
               for r in rows)
    life = PGR / PKS
    check("P7 with massless neutrinos; the leaf's power and evaporation time",
          ok7a and 0.3 < life < 0.4,
          "; ".join(f"{r[0]}: leaf beta {r[1]:.4f} ({r[2]:.4f} M_0), GR {r[3]:.4f} ({r[4]:.4f} M_0)"
                    for r in rows)
          + f"; M^2 P leaf {PKS:.4e} vs GR {PGR:.4e}, tau_leaf/tau_GR = {life:.4f}")

    # Controls
    check("C2 [control] the idealised saddle (beta = 1) gives M_0/sqrt2 and fails P2's strict bound",
          abs(mpage(1.0) - 1 / math.sqrt(2)) < 1e-15 and not (1.0 > 1.0),
          f"M_Page(beta = 1) = {mpage(1.0):.6f} M_0")
    sc_unit = spectrum(0, unit_gamma=True)
    check("C3 [control] unit greybody for s = 0 overshoots the scalar power by > 10x",
          sc_unit[0] / sc[0] > 10, f"ratio {sc_unit[0]/sc[0]:.1f}")
    bdbl, _ = beta_of([sc, ph, gr])
    check("C4 [control] adding a TT channel beside the corrugation moves beta by > 0.01",
          abs(bdbl - bKS) > 0.01, f"beta with both {bdbl:.4f} vs {bKS:.4f}")

    n_fail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - n_fail} pass, {n_fail} fail")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
