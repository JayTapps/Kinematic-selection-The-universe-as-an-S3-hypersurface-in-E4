"""x07 -- the Standard Model's Higgs quartic at the wall, Lambda = sqrt(6 pi) M_Pl.

What this is: a MEASUREMENT of two inherited numbers, lambda(Lambda) and beta_lambda(Lambda), by running
the Standard Model's couplings up from the top mass. It is not a test of the base: canon does not predict
either number (see NOTES 5.2 H5 and its 11 November follow-up). [OS] throughout.

Method: two-loop renormalization-group equations for (g1, g2, g3, y_t, lambda), top Yukawa only, started
from Buttazzo et al. (arXiv:1307.3536) eqs (55)-(60), which are NNLO-matched values at mu = M_t.
Conventions: V = lambda |H|^4 (m_h^2 = 2 lambda v^2), g1^2 = (5/3) g_Y^2.
The two-loop beta functions are written from memory of the standard expressions (Machacek-Vaughn;
Luo-Xiao). So the first gate is a validation, registered before the first run:

V1. With Buttazzo's central inputs (M_t = 173.34, M_h = 125.15, alpha_3 = 0.1184) the run reproduces
    their eqs (61a)-(61e) at M_Pl = 1.2209e19 GeV:
    g1 = 0.6154, g2 = 0.5055, g3 = 0.4873, y_t = 0.3825 each to 0.004, and lambda = -0.0143 to 0.004.
    (They run at three loops; two loops should agree at that level. If V1 fails, the betas here are
    wrong and nothing below is to be used.)
V2. The run reproduces the slope of their fit: d lambda(M_Pl)/d M_t = -0.0066 per GeV to 15%.

Then, reported and not gated: lambda and beta_lambda at the wall for today's inputs, the scale where
beta_lambda vanishes, lambda's minimum, and the top mass at which lambda(wall) = 0.
"""
import math

PI = math.pi
K1 = 1.0/(16*PI**2)
MPL = 1.2209e19                      # GeV, G^(-1/2)
WALL = math.sqrt(6*PI)*MPL           # G = 6 pi / Lambda^2
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


def start(Mt, Mh, a3, MW=80.384):
    """Buttazzo et al. eqs (55), (57)-(60): MS-bar couplings at mu = Mt."""
    dt, dh, da, dw = Mt - 173.34, Mh - 125.15, (a3 - 0.1184)/0.0007, (MW - 80.384)/0.014
    lam = 0.12604 + 0.00206*dh - 0.00004*dt
    yt = 0.93690 + 0.00556*dt - 0.00042*da
    g3 = 1.1666 + 0.00314*da - 0.00046*dt
    g2 = 0.64779 + 0.00004*dt + 0.00011*dw
    gY = 0.35830 + 0.00011*dt - 0.00020*dw
    return [math.sqrt(5.0/3.0)*gY, g2, g3, yt, lam]


def beta(y):
    g1, g2, g3, yt, lam = y
    gp2 = 0.6*g1**2                  # g'^2
    g22, g32, yt2 = g2**2, g3**2, yt**2
    b_g1 = K1*g1**3*(41/10) + K1**2*g1**3*(199/50*g1**2 + 27/10*g22 + 44/5*g32 - 17/10*yt2)
    b_g2 = K1*g2**3*(-19/6) + K1**2*g2**3*(9/10*g1**2 + 35/6*g22 + 12*g32 - 3/2*yt2)
    b_g3 = K1*g3**3*(-7) + K1**2*g3**3*(11/10*g1**2 + 9/2*g22 - 26*g32 - 2*yt2)
    b_yt = (K1*yt*(9/2*yt2 - 17/20*g1**2 - 9/4*g22 - 8*g32)
            + K1**2*yt*(-12*yt2**2 + yt2*(393/80*g1**2 + 225/16*g22 + 36*g32)
                        + 1187/600*g1**4 - 9/20*g1**2*g22 + 19/15*g1**2*g32
                        - 23/4*g22**2 + 9*g22*g32 - 108*g32**2 + 6*lam**2 - 12*lam*yt2))
    b1_lam = (24*lam**2 - 6*yt2**2 + 3/8*(2*g22**2 + (g22 + gp2)**2) + lam*(12*yt2 - 9*g22 - 3*gp2))
    b2_lam = (-312*lam**3 + 36*lam**2*(gp2 + 3*g22)
              - lam*(73/8*g22**2 - 39/4*g22*gp2 - 629/24*gp2**2)
              + 305/16*g22**3 - 289/48*g22**2*gp2 - 559/48*g22*gp2**2 - 379/48*gp2**3
              - 32*g32*yt2**2 - 8/3*gp2*yt2**2 - 9/4*g22**2*yt2
              + lam*yt2*(85/6*gp2 + 45/2*g22 + 80*g32)
              + gp2*yt2*(-19/4*gp2 + 21/2*g22)
              - 144*lam**2*yt2 - 3*lam*yt2**2 + 30*yt2**3)
    return [b_g1, b_g2, b_g3, b_yt, K1*b1_lam + K1**2*b2_lam]


def run(y0, mu0, mu1, steps=4000, track=False):
    t0, t1 = math.log(mu0), math.log(mu1)
    h = (t1 - t0)/steps
    y, out = list(y0), []
    for i in range(steps):
        k1 = beta(y)
        k2 = beta([a + h/2*b for a, b in zip(y, k1)])
        k3 = beta([a + h/2*b for a, b in zip(y, k2)])
        k4 = beta([a + h*b for a, b in zip(y, k3)])
        y = [a + h/6*(p + 2*q + 2*r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
        if track:
            out.append((math.exp(t0 + (i + 1)*h), list(y)))
    return (y, out) if track else y


# ------------------------------------------------------------------ validation
Mt0, Mh0, a30 = 173.34, 125.15, 0.1184
yP = run(start(Mt0, Mh0, a30), Mt0, MPL)
target = [0.6154, 0.5055, 0.4873, 0.3825, -0.0143]
print("      at M_Pl, central Buttazzo inputs:")
for nm, v, tg in zip(("g1", "g2", "g3", "y_t", "lambda"), yP, target):
    print(f"        {nm:7s} run {v:+.4f}   Buttazzo (three-loop) {tg:+.4f}   diff {v - tg:+.4f}")
gate("V1 the two-loop run reproduces Buttazzo's couplings at M_Pl to 0.004",
     all(abs(v - tg) < 0.004 for v, tg in zip(yP, target)))
slope = (run(start(Mt0 + 0.5, Mh0, a30), Mt0 + 0.5, MPL)[4] - run(start(Mt0 - 0.5, Mh0, a30), Mt0 - 0.5, MPL)[4])
print(f"      d lambda(M_Pl)/d M_t = {slope:+.4f} per GeV   (Buttazzo's fit: -0.0066)")
gate("V2 the slope in M_t matches their fit to 15%", abs(slope/(-0.0066) - 1) < 0.15)

# ------------------------------------------------------------------ the measurement
offset = -0.0143 - yP[4]            # two-loop minus three-loop at M_Pl, applied as a constant shift below
print(f"\n      wall: Lambda = sqrt(6 pi) M_Pl = {WALL:.3e} GeV   (ln(Lambda/M_Pl) = {math.log(WALL/MPL):.3f})")
print(f"      constant shift applied to lambda to match three loops at M_Pl: {offset:+.4f}")


def at_wall(Mt, Mh, a3):
    y, tr = run(start(Mt, Mh, a3), Mt, WALL, track=True)
    lam_w = y[4] + offset
    b_w = beta(y)[4]
    lam_min, mu_min = min((yy[4] + offset, mu) for mu, yy in tr)
    mu_b0 = next((mu for mu, yy in tr if mu > 1e12 and beta(yy)[4] > 0), float('nan'))
    mu_l0 = next((mu for mu, yy in tr if yy[4] + offset < 0), float('nan'))
    return lam_w, b_w, lam_min, mu_min, mu_b0, mu_l0


# today's inputs, quoted from memory of the 2024 Review of Particle Physics (to verify):
# (Verified 12 November: M_t = 172.57 +- 0.29 is the 2024 summary table's direct average; the 2025 top review
#  quotes the LHC combination 172.52 +- 0.33. M_h = 125.20 +- 0.11 and alpha_s = 0.1180 +- 0.0009 stand in 2025.
#  Comment only; no code changed.)
Mt, dMt = 172.57, 0.29
Mh, dMh = 125.20, 0.11
a3, da3 = 0.1180, 0.0009
lw, bw, lmin, mumin, mub0, mul0 = at_wall(Mt, Mh, a3)
print(f"\n      inputs: M_t = {Mt} +- {dMt}, M_h = {Mh} +- {dMh}, alpha_3(M_Z) = {a3} +- {da3}")
print(f"      lambda(wall)        = {lw:+.4f}")
print(f"      beta_lambda(wall)   = {bw:+.2e}   (per unit ln mu)")
print(f"      lambda's minimum    = {lmin:+.4f} at mu = {mumin:.1e} GeV;  beta_lambda = 0 at {mub0:.1e} GeV")
print(f"      lambda crosses zero at mu = {mul0:.1e} GeV")
e_t = (at_wall(Mt + dMt, Mh, a3)[0] - at_wall(Mt - dMt, Mh, a3)[0])/2
e_h = (at_wall(Mt, Mh + dMh, a3)[0] - at_wall(Mt, Mh - dMh, a3)[0])/2
e_a = (at_wall(Mt, Mh, a3 + da3)[0] - at_wall(Mt, Mh, a3 - da3)[0])/2
e_th = 0.002                         # two- versus three-loop and matching, the size of the V1 difference
tot = math.sqrt(e_t**2 + e_h**2 + e_a**2 + e_th**2)
print(f"      errors on lambda(wall): M_t {e_t:+.4f}, M_h {e_h:+.4f}, alpha_3 {e_a:+.4f}, theory ~{e_th}; total {tot:.4f}")
print(f"      so lambda(wall) = {lw:+.4f} +- {tot:.4f}: {abs(lw)/tot:.1f} sigma from zero")

lo, hi = 168.0, 174.0
for _ in range(40):
    mid = (lo + hi)/2
    if at_wall(mid, Mh, a3)[0] > 0:
        lo = mid
    else:
        hi = mid
print(f"      lambda(wall) = 0 at M_t = {lo:.2f} GeV   (Buttazzo's stability bound: M_t < 171.53 +- 0.42)")
lw0, bw0, lmin0, mumin0, mub00, _ = at_wall(lo, Mh, a3)
print(f"      at that M_t: beta_lambda(wall) = {bw0:+.2e}, lambda's minimum = {lmin0:+.4f} at {mumin0:.1e} GeV")

print("\nVALIDATION PASSED" if ok else "\nVALIDATION FAILED: do not use the numbers above")
