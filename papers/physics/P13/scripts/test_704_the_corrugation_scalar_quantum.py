#!/usr/bin/env python3
"""test_704 -- the corrugation's scalar quantum: no scalar radiation from a binary, and no relic.

Derivation §84.5, ledger row 203. From AI Studio's audit of 24 December 2026 (Seam B and Exploration 1, in
working docs/current/ai_studio_audit_24dec26/), every step recomputed here.

Setting. The leaf's one normal field is the lift at first order and the corrugation f at second (§34ca). The swept
area depends on |grad f|^2 and matter sees f through df (x) df, so the action is even under f -> -f. With the
canonical field fh = sqrt(sigma) f and Proposition 34k.1's kernel sigma*delta + T, matter couples by
    L_int = (1/2 sigma) T^{mu nu} d_mu fh d_nu fh          (dimension eight).
Units hbar = c = 1, G = 1 (M_Pl = 1), sigma = 9/4.

Claims registered before the run:
 P1 (exact) f -> -f leaves the swept area sigma*sqrt(1 + |grad f|^2) and the induced metric's df (x) df unchanged:
    no term linear in f, so no single-quantum emission.
 P2 (exact, and on random on-shell momenta) the contraction T^{mu nu}(p1, p2) K_{mu nu}(k1, k2) for a real massless
    bath scalar is (t^2 + u^2 - s^2)/2 = -tu, so M(phi phi -> fh fh) = -tu/(2 sigma) = -s^2 sin^2(theta)/(8 sigma).
 P3 (exact) sigma_tot = (1/2)(1/32 pi s) Int |M|^2 dcos = s^3/(3840 pi sigma^2).
 P4 (exact and numeric) the rate density per species, with 1/2 for identical initial particles, is
    gamma = 12 T^12/(pi^5 sigma^2), both from Gondolo-Gelmini's integral (Int x^10 K1 = 2^9 Gamma(6) Gamma(5)) and from
    the direct Maxwell-Boltzmann phase-space integral.
 P5 Gamma/H = (N/135)(T/M_Pl)^7 to 2% for N species at g* = 106.75; equilibrium needs T_dec in [0.85, 1.06] M_Pl for
    N in [100, 400].
 P6 the density cap rho = (pi^2/30) g* T^4 < sigma stops the bath at T_max = 0.503 M_Pl < T_dec, where
    Gamma/H <= 0.025 for N <= 400.
 P7 freeze-in from T_max down: the fraction of equilibrium is Int Gamma/H dT/T = (Gamma/H)(T_max)/7 (numeric
    integral to 1e-6), and Delta N_eff from the channel is below 1e-4 for N <= 400; a thermal population would have
    given (4/7)(10.75/106.75)^(4/3) = 0.0268, half of the two graviton helicities' 0.0536.
 P8 a binary's pair emission against the quadrupole formula, (hbar Omega/M_Pl c^2)^6: below 1e-280 for PSR B1913+16
    (P_b = 27906.98 s) and below 1e-239 at Omega = 1e3 rad/s.
 C1 (control) without the cap, a bath at 1.1 M_Pl would bring the quantum into equilibrium (Gamma/H > 1 for
    N = 100): the cap is what keeps it out.

Exits 0 if every check passes, 1 otherwise. Runs in a few seconds.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate, special

ok = True


def gate(name, cond, info=""):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{info}]" if info else ""), flush=True)


SIG = 9.0/4.0                       # sigma in Planck units (G = 1)
GSTAR = 106.75

# P1 ---------------------------------------------------------------- parity
fx, fy, fz = sp.symbols('f_x f_y f_z', real=True)
area = sp.sqrt(1 + fx**2 + fy**2 + fz**2)
grad = sp.Matrix([fx, fy, fz])
metric = grad*grad.T
flip = {fx: -fx, fy: -fy, fz: -fz}
gate("P1 the swept area and df(x)df are even under f -> -f",
     sp.simplify(area.subs(flip, simultaneous=True) - area) == 0
     and sp.simplify(metric.subs(flip, simultaneous=True) - metric) == sp.zeros(3, 3))

# P2 ---------------------------------------------------------------- matrix element
eta = np.diag([1., -1., -1., -1.])
dot = lambda a, b: a @ eta @ b
rng = np.random.default_rng(704)
worst = 0.
for _ in range(200):
    E = rng.uniform(0.5, 3.)
    n1 = rng.normal(size=3); n1 /= np.linalg.norm(n1)
    n2 = rng.normal(size=3); n2 /= np.linalg.norm(n2)
    p1, p2 = E*np.r_[1, n1], E*np.r_[1, -n1]          # centre of mass
    k1, k2 = E*np.r_[1, n2], E*np.r_[1, -n2]
    T = -(np.outer(p1, p2) + np.outer(p2, p1)) + np.linalg.inv(eta)*dot(p1, p2)   # T^{mu nu}
    K = -(np.outer(k1, k2) + np.outer(k2, k1))                                     # K_{mu nu} (indices lowered below)
    contr = np.einsum('mn,mn->', T, eta @ K @ eta)
    s, t, u = dot(p1 + p2, p1 + p2), dot(p1 - k1, p1 - k1), dot(p1 - k2, p1 - k2)
    worst = max(worst, abs(contr - (t*t + u*u - s*s)/2)/s**2, abs(contr + t*u)/s**2)
S, Th, sg = sp.symbols('s theta sigma', positive=True)
tt, uu = -S*(1 - sp.cos(Th))/2, -S*(1 + sp.cos(Th))/2
Msym = sp.simplify(-tt*uu/(2*sg))
gate("P2 T.K = (t^2 + u^2 - s^2)/2 = -tu on shell, so M = -tu/2sigma = -s^2 sin^2/8sigma",
     worst < 1e-12 and sp.simplify(Msym + S**2*sp.sin(Th)**2/(8*sg)) == 0, f"worst {worst:.1e}")

# P3 ---------------------------------------------------------------- cross section
c = sp.symbols('c')
sig_tot = sp.Rational(1, 2)/(32*sp.pi*S)*sp.integrate((S**2*(1 - c**2)/(8*sg))**2, (c, -1, 1))
gate("P3 sigma_tot = s^3/(3840 pi sigma^2)", sp.simplify(sig_tot - S**3/(3840*sp.pi*sg**2)) == 0, str(sp.simplify(sig_tot)))

# P4 ---------------------------------------------------------------- rate density
mellin = mp.quad(lambda x: x**10*mp.besselk(1, x), [0, mp.inf])
gg = integrate.quad(lambda s_: s_**1.5*special.k1(np.sqrt(s_))*s_**3/(3840*np.pi), 0, np.inf, limit=400)[0]/(64*np.pi**4)
E1, E2 = sp.symbols('E1 E2', positive=True)
direct = (sp.Rational(1, 2)/(2*sp.pi)**6*4*sp.pi*2*sp.pi
          * sp.integrate(E1**2*E2**2*8*E1**3*E2**3*sp.exp(-E1 - E2), (E1, 0, sp.oo), (E2, 0, sp.oo))
          * sp.integrate((1 - c)**4, (c, -1, 1))/(3840*sp.pi))
target = 12/np.pi**5
gate("P4 gamma = 12 T^12/(pi^5 sigma^2): Gondolo-Gelmini and the direct phase-space integral",
     abs(mellin - 2**9*120*24) < 1e-6 and abs(gg/target - 1) < 1e-6 and sp.simplify(direct - 12/sp.pi**5) == 0,
     f"Mellin {float(mellin):.1f}, GG/target {gg/target:.8f}, direct {direct}")

# P5 ---------------------------------------------------------------- Gamma/H and decoupling
Gam_coef = 2*target/(float(special.zeta(3))/np.pi**2)               # Gamma = N * Gam_coef T^9/sigma^2
H_coef = np.sqrt(8*np.pi**3*GSTAR/90)                                 # H = H_coef T^2
ratio_coef = Gam_coef/(H_coef*SIG**2)                                 # Gamma/H = N * ratio_coef * T^7
Tdec = lambda N: (1/(N*ratio_coef))**(1/7)
gate("P5 Gamma/H = (N/135) T^7 to 2%; T_dec in [0.85, 1.06] for N in [100, 400]",
     abs(1/ratio_coef/135 - 1) < 0.02 and 0.85 < Tdec(400) < Tdec(100) < 1.06,
     f"1/coef = {1/ratio_coef:.1f}, T_dec(100) = {Tdec(100):.3f}, T_dec(400) = {Tdec(400):.3f}")

# P6 ---------------------------------------------------------------- the density cap
Tmax = (30*SIG/(np.pi**2*GSTAR))**0.25
GH_max = 400*ratio_coef*Tmax**7
gate("P6 the cap stops the bath at T_max = 0.503 < T_dec, with Gamma/H <= 0.025",
     abs(Tmax - 0.503) < 5e-4 and Tmax < Tdec(400) and GH_max <= 0.025, f"T_max = {Tmax:.4f}, Gamma/H(T_max, N=400) = {GH_max:.4f}")

# P7 ---------------------------------------------------------------- freeze-in and Delta N_eff
frac_num = integrate.quad(lambda T_: 400*ratio_coef*T_**7/T_, 0, Tmax)[0]
dneff_th = 4/7*(10.75/GSTAR)**(4/3)
gate("P7 fraction = (Gamma/H)(T_max)/7; Delta N_eff < 1e-4; thermal 0.0268, half of two helicities",
     abs(frac_num/(GH_max/7) - 1) < 1e-6 and frac_num*dneff_th < 1e-4 and abs(dneff_th - 0.0268) < 5e-5
     and abs(2*dneff_th - 0.0536) < 1e-4,
     f"fraction {frac_num:.2e}, Delta N_eff < {frac_num*dneff_th:.1e}, thermal {dneff_th:.4f}")

# P8 ---------------------------------------------------------------- pairs from a binary
hbar_eVs, MPl_eV = 6.582119569e-16, 1.220890e28
r_psr = (hbar_eVs*2*np.pi/27906.98/MPl_eV)**6
r_ligo = (hbar_eVs*1e3/MPl_eV)**6
gate("P8 pair emission / quadrupole ~ (hbar Omega/M_Pl c^2)^6: < 1e-280 (B1913+16), < 1e-239 (1e3 rad/s)",
     r_psr < 1e-280 and r_ligo < 1e-239, f"{r_psr:.1e}, {r_ligo:.1e}")

# C1 ---------------------------------------------------------------- control: a linear coupling
GH_nocap = 100*ratio_coef*1.1**7
gate("C1 control: without the cap a bath at 1.1 M_Pl would bring the quantum into equilibrium (Gamma/H > 1, N = 100)",
     GH_nocap > 1, f"{GH_nocap:.2f}")

print("OVERALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
