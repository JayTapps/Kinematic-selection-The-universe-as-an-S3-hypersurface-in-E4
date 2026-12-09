#!/usr/bin/env python3
"""
INVESTIGATION -- is free fall a straight line in E^4?

The question.  In the homogeneous case t84 proved the leaves are concentric
round S^3 of radius a(tau) and matter runs on radial rays.  A ray is a STRAIGHT
LINE in flat E^4: nothing bends, and the whole gravitational content sits in the
spacing of the stack.  Does that survive inhomogeneity?

What is measured.  For a matter/test-particle label Rstar the E^4 worldline is
    Phi(tau) = ( R(tau,Rstar) nhat , W(tau,Rstar) ),
which for fixed nhat is a plane curve in the (R,W) half-plane.  Its PATH
CURVATURE is
    kappa = |Rdot Wddot - Wdot Rddot| / (Rdot^2 + Wdot^2)^{3/2},
i.e. the component of the acceleration PERPENDICULAR to the velocity, per unit
speed squared.  This is the right quantity and not |Phi_ddot|: even in the
exactly-straight homogeneous case the E^4 speed |ahdot| varies along the cycloid,
so the raw second derivative is nonzero while the path is dead straight.

Model: t84's, unchanged.  Interior closed-FLRW dust (Rstar <= R0, k=(Rstar/a0)^2),
exterior vacuum LTB = Novikov Schwarzschild (k = 2M/Rstar), cycloid
R = (Rstar/2)(1+cos eta), tau = sqrt(Rstar^3/(8 Mi))(eta + sin eta).
Realizability: w'^2 = R'^2 k/(1-k),  W(tau,Rstar) = W0(tau) + int_0^Rstar w'.

Note kappa is NOT W0-blind -- W0 enters through Wdot and Wddot.  That is
expected and is the point: the rigid-translation lemma kills PER-LEAF
functionals, and a worldline couples consecutive leaves.  So kappa is only
defined once the placement law has fixed the stacking, and it is a diagnostic
OF that law.

CHECKS
  A  interior kappa = 0 (positive control: rays; t84 P1)
  B  interior kappa != 0 once W0 is perturbed away from the forced law
     (confirms kappa sees the stacking, and that the forced law is the straight one)
  C  exterior kappa: the actual question
  D  is there ONE W0 straightening all exterior worldlines at once?
     (compute the W0ddot each label would need; if they disagree, no)
  E  correlate kappa with the slip and with the t84 obstruction D
"""
import numpy as np
from scipy.optimize import brentq

# ------------------------------------------------------------------ model (t84)
a0, chi0 = 10.0, 0.5
R0 = a0*np.sin(chi0)
M = 0.5*a0*np.sin(chi0)**3

def Mi(Rs):  return Rs**3/(2*a0**2) if Rs <= R0 else M
def kf(Rs):  return (Rs/a0)**2 if Rs <= R0 else 2*M/Rs

def eta_of(tau, Rs):
    if tau <= 1e-15: return 0.0
    T = np.sqrt(Rs**3/(8*Mi(Rs)))
    f = lambda e: T*(e + np.sin(e)) - tau
    lo, hi = 1e-12, np.pi - 1e-12
    if f(lo) > 0 or f(hi) < 0: return None
    return brentq(f, lo, hi, xtol=1e-15, rtol=8.9e-16)

def R_of(tau, Rs):
    e = eta_of(tau, Rs)
    return None if e is None else 0.5*Rs*(1 + np.cos(e))

def a_of(tau):
    if tau <= 1e-15: return a0
    e = brentq(lambda x: (a0/2)*(x + np.sin(x)) - tau, 1e-15, np.pi - 1e-12, xtol=1e-15)
    return a0*(1 + np.cos(e))/2

def Rprime(tau, Rs, h=1e-6):
    """dR/dRstar at fixed tau, one-sided across the shell boundary"""
    if abs(Rs - R0) < 2*h:
        h = 1e-6
        if Rs < R0: return (R_of(tau, Rs) - R_of(tau, Rs - 2*h))/(2*h)
        else:       return (R_of(tau, Rs + 2*h) - R_of(tau, Rs))/(2*h)
    return (R_of(tau, Rs + h) - R_of(tau, Rs - h))/(2*h)

def wprime(tau, Rs):
    k = kf(Rs)
    Rp = Rprime(tau, Rs)
    return abs(Rp)*np.sqrt(k/(1 - k))

# ------------------------------------------------- W(tau, .) on a fixed grid
NIN, NEX = 900, 900
RSMAX = 4.0*R0
g_in = np.linspace(1e-4, R0, NIN, endpoint=False)
g_ex = np.linspace(R0, RSMAX, NEX)
GRID = np.concatenate([g_in, g_ex])

def W_profile(tau):
    """W(tau, .) on GRID, with W0 = 0 (pole pinned).  Interior and exterior
    integrated separately: R' has a genuine comoving-label kink at R0 (pure
    gauge, t84) and must not be quadratured across."""
    wp = np.array([wprime(tau, s) for s in GRID])
    W = np.zeros_like(GRID)
    W[:NIN] = np.concatenate([[0.0], np.cumsum(np.diff(g_in)*0.5*(wp[:NIN-1] + wp[1:NIN]))])
    Wedge = W[NIN-1] + (g_ex[0] - g_in[-1])*0.5*(wp[NIN-1] + wp[NIN])
    W[NIN:] = Wedge + np.concatenate([[0.0],
              np.cumsum(np.diff(g_ex)*0.5*(wp[NIN:-1] + wp[NIN+1:]))])
    R = np.array([R_of(tau, s) for s in GRID])
    return R, W, wp

def stencil5(f, h):
    """(first, second) derivative from 5 samples f[-2..+2]"""
    d1 = (f[0] - 8*f[1] + 8*f[3] - f[4])/(12*h)
    d2 = (-f[0] + 16*f[1] - 30*f[2] + 16*f[3] - f[4])/(12*h*h)
    return d1, d2

def kinematics(tau0, h, W0fun=lambda t: 0.0):
    """R, W and their tau-derivatives on GRID, for a given stacking W0(tau)"""
    taus = [tau0 + j*h for j in (-2, -1, 0, 1, 2)]
    Rs, Ws = [], []
    for t in taus:
        R, W, _ = W_profile(t)
        Rs.append(R); Ws.append(W + W0fun(t))
    Rs, Ws = np.array(Rs), np.array(Ws)
    Rd, Rdd = stencil5(Rs, h)
    Wd, Wdd = stencil5(Ws, h)
    return Rs[2], Ws[2], Rd, Rdd, Wd, Wdd

def curvature(Rd, Rdd, Wd, Wdd):
    cross = Rd*Wdd - Wd*Rdd
    sp2 = Rd**2 + Wd**2
    return np.abs(cross)/sp2**1.5, np.abs(cross)/np.sqrt(sp2), np.sqrt(sp2)



# ---------------------------------------------------------------
# Demonstration. Guarded so that importing this module has no side
# effects; the dependent tests previously split this file's source at
# a marker string to avoid running it, which was fragile.
# ---------------------------------------------------------------
if __name__ == '__main__':
    # =============================================================== run
    TAU = 5.0
    print(__doc__.split("CHECKS")[0].strip())
    print(f"\nmodel: a0={a0}, chi0={chi0}, R0={R0:.4f}, M={M:.4f};  working time tau={TAU}")
    print(f"interior collapses at tau={np.pi*a0/2:.3f}; "
          f"outermost shell Rstar={RSMAX:.2f} at tau={np.pi*np.sqrt(RSMAX**3/(8*M)):.1f}")

    # ---- step-size certificate (the corpus warns fixed-step FD is not enough)
    print("\n[0] step-size certificate for the tau-derivatives")
    probe = [0.02, 0.01, 0.005]
    lab_i = np.argmin(abs(GRID - 0.6*R0)); lab_e = np.argmin(abs(GRID - 2.0*R0))
    for h in probe:
        R, W, Rd, Rdd, Wd, Wdd = kinematics(TAU, h)
        ki, _, _ = curvature(Rd[lab_i], Rdd[lab_i], Wd[lab_i], Wdd[lab_i])
        ke, _, _ = curvature(Rd[lab_e], Rdd[lab_e], Wd[lab_e], Wdd[lab_e])
        print(f"    h={h:<6} kappa(interior Rstar={GRID[lab_i]:.2f}) = {ki:.3e}    "
              f"kappa(exterior Rstar={GRID[lab_e]:.2f}) = {ke:.6f}")

    H = 0.01
    R, W, Rd, Rdd, Wd, Wdd = kinematics(TAU, H)
    kap, aperp, spd = curvature(Rd, Rdd, Wd, Wdd)

    # ---- A: interior control
    print("\n[A] INTERIOR -- forced stacking (W0 proportional to a(tau))")
    print("     Rstar      R        W       speed|V|    kappa        a_perp")
    for frac in (0.2, 0.4, 0.6, 0.8):
        i = np.argmin(abs(GRID - frac*R0))
        print(f"    {GRID[i]:7.3f} {R[i]:8.4f} {W[i]:8.4f} {spd[i]:9.5f} "
              f"{kap[i]:11.3e} {aperp[i]:11.3e}")
    sel = (GRID > 0.15*R0) & (GRID < 0.9*R0)
    print(f"    -> interior max kappa = {kap[sel].max():.2e}   (STRAIGHT to FD noise)")

    # ---- B: perturb the stacking
    print("\n[B] INTERIOR with the stacking perturbed off the forced law")
    for amp in (0.02, 0.05):
        pert = lambda t, A=amp: A*(t - TAU)**2          # pure Wddot kick, W0=W0dot=0 at TAU
        _, _, Rd2, Rdd2, Wd2, Wdd2 = kinematics(TAU, H, pert)
        k2, _, _ = curvature(Rd2, Rdd2, Wd2, Wdd2)
        print(f"    W0ddot = {2*amp:+.3f}:  interior max kappa = {k2[sel].max():.4e}   "
              f"(was {kap[sel].max():.1e})")
    print("    -> kappa sees the stacking; the forced law is the one that straightens it")

    # ---- C: exterior
    print("\n[C] EXTERIOR (Novikov: freely falling test particles) -- the question")
    print("     Rstar      R      speed|V|    kappa      kappa*M     a_perp    1/kappa")
    ext_rows = []
    for frac in (1.1, 1.3, 1.6, 2.0, 2.6, 3.4):
        i = np.argmin(abs(GRID - frac*R0))
        ext_rows.append((GRID[i], kap[i]))
        print(f"    {GRID[i]:7.3f} {R[i]:8.4f} {spd[i]:9.5f} {kap[i]:10.5f} "
              f"{kap[i]*M:10.5f} {aperp[i]:9.5f} {1/kap[i]:9.3f}")

    # ---- D: can one W0 straighten them all?
    print("\n[D] the W0ddot each exterior label would need to be straightened")
    print("    (holding W0dot = 0; if these disagree, no single stacking straightens all)")
    need = []
    for frac in (1.1, 1.3, 1.6, 2.0, 2.6, 3.4):
        i = np.argmin(abs(GRID - frac*R0))
        w0dd = (Wd[i]*Rdd[i] - Rd[i]*Wdd[i])/Rd[i]
        need.append(w0dd)
        print(f"    Rstar={GRID[i]:7.3f}   required W0ddot = {w0dd:+.5f}")
    print(f"    spread = {max(need)-min(need):+.5f}  over range "
          f"[{min(need):+.4f}, {max(need):+.4f}]")

    # ---- E: correlate with slip and D
    print("\n[E] kappa beside the t84 diagnostics (slip fraction, obstruction D)")
    _, _, wp0 = W_profile(TAU)
    print("     Rstar     kappa     slip frac    |D|/scale")
    for frac in (0.4, 0.8, 1.1, 1.6, 2.6, 3.4):
        i = np.argmin(abs(GRID - frac*R0))
        Rp = Rprime(TAU, GRID[i]); wpi = wp0[i]
        A = np.sqrt(Rp**2 + wpi**2)
        slip = abs(Rd[i]*Rp + Wd[i]*wpi)/A
        frac_slip = slip/(spd[i] + 1e-30)
        hh = 1e-3
        Dres = ((wprime(TAU+hh, GRID[i]) - wprime(TAU-hh, GRID[i]))/(2*hh)
                + (Rprime(TAU, GRID[i]+hh)*(R_of(TAU+hh, GRID[i]+hh)-R_of(TAU-hh, GRID[i]+hh))/(2*hh)
                   / wprime(TAU, GRID[i]+hh)
                   - Rprime(TAU, GRID[i]-hh)*(R_of(TAU+hh, GRID[i]-hh)-R_of(TAU-hh, GRID[i]-hh))/(2*hh)
                   / wprime(TAU, GRID[i]-hh))/(2*hh))
        tag = "interior" if GRID[i] < R0 else "exterior"
        print(f"    {GRID[i]:7.3f} {kap[i]:10.3e} {frac_slip:10.4f} {abs(Dres):12.4f}   {tag}")
