#!/usr/bin/env python3
"""
test_615 -- CENSORSHIP FROM A CAUSAL CEILING: THE KERNEL'S CAPS, CEILING-FLAMM IN MEAN-DENSITY FORM, AND GR'S NAKED-
            SINGULARITY DUST CLOUD (EARDLEY-SMARR, CHRISTODOULOU) REACHING THE CEILING FIRST, AT A VISIBLE POINT

For W6 (draft sections 2-4 and Appendix V).

Conventions. Planck units G = c = 1. sigma = 9/4, Lambda^2 = 6 pi (companion paper W1). Marginally bound
Lemaitre-Tolman-Bondi dust: R(t, r)^{3/2} = r^{3/2} - (3/2) sqrt(2 M(r)) t, with M(r) = 4 pi int_0^r rho0 r'^2 dr'.

PRE-REGISTERED:
  P1 [exact] The caps: the kernel K = diag(sigma - rho, sigma + t1, sigma + t2, sigma + t3) is positive iff rho < sigma
     and -t_i < sigma (tension capped, pressure not); for a gauge field, rho = (E^2 + B^2)/2 < sigma.
  P2 [exact] Ceiling-Flamm: a ball of areal radius R and mean density rho_bar has 2M/R = (8 pi/3) rho_bar R^2; at
     rho_bar = sigma this is (Lambda R)^2, so it is inside its own horizon iff R >= 1/Lambda; for mean density rho_bar,
     iff R >= sqrt(sigma/rho_bar)/Lambda; and the tension's Hubble rate H^2 = 8 pi sigma/3 equals Lambda^2.
  P3 [exact + numeric] LTB: the crash time t_c(r) = sqrt(2 r^3/(9 M(r))) and the apparent-horizon time t_c(r) - 4M(r)/3
     follow from the marginally bound solution (symbolic). For rho0 = rho_c (1 - r^2/L^2), L = 1: a small cloud
     (rho_c = 0.01, boundary r_b = 0.8) has every shell's apparent horizon after the central crash t_c(0) = 1/sqrt(6 pi
     rho_c) (globally naked in GR); a large cloud (rho_c = 0.2, r_b = 0.9) has its outer shell trapped before t_c(0)
     (covered).
  P4 [exact + numeric] With the ceiling, in the small cloud: the centre reaches rho = sigma at
     t* = t_c(0)(1 - sqrt(rho_c/sigma)) < t_c(0) (exact for the central density 1/(6 pi (t_c(0) - t)^2)), and at t*
     every shell is untrapped, max_r 2M(r)/R(t*, r) <= 0.1 (numeric, 400 shells). So the ceiling is reached at a visible
     point and GR's singularity at t_c(0) does not form; by P2 the region at the ceiling is below one cutoff length.
  P5 [numeric] Visible only below one cutoff length. In the small cloud, the outgoing radial light ray
     dt/dr = R'(t, r) from the centre at t* (started at r = 1e-6, rtol 1e-12) stays untrapped all the way to the
     boundary, 2M/R <= 0.12 along it with R' > 0, and reaches r_b with 2M_b/R_b < 1 before the boundary shell's
     apparent horizon, so it escapes into the exterior. The stretch of the ray on which GR's dust density exceeds
     sigma ends at an areal radius below 0.12/Lambda, about a tenth of the cutoff length.
  P6 [exact + numeric] The curvature of collapsing dust. For marginally bound LTB dust the Kretschmann scalar is
     R_abcd R^abcd = 48 mu^2 - 128 pi mu rho + 192 pi^2 rho^2, with mu = M(r)/R^3 and rho = M'/(4 pi R^2 R'): checked
     against the scalar computed from the metric's Riemann tensor at four points of the small cloud (relative 1e-12).
     With mu = (4 pi/3) rho_bar and rho, rho_bar < sigma it is below (832/3) pi^2 sigma^2 (the cross term is negative),
     so no curvature diverges.

  P7 [exact] (added 12 November 2026 after P1-P6 had run; registered before its own run) The sharp bound. The form
     48 mu^2 - 128 pi rho mu + 192 pi^2 rho^2 is positive definite (discriminant 128^2 - 4.48.192 < 0), hence convex, so
     on the rectangle 0 <= rho < sigma, 0 <= mu < 4 pi sigma/3 its supremum is at a vertex; the vertex values are 0,
     (256/3) pi^2 sigma^2, 192 pi^2 sigma^2 and (320/3) pi^2 sigma^2, so R_abcd R^abcd < 192 pi^2 sigma^2, approached as
     rho -> sigma at mu -> 0.

Re-posed checks: none.

Edit (11 November 2026): P5 and P6 added, to gate the paper's tracing of the light ray from the centre at t* and its
Corollary 2.1 (pressure and curvature); rerun.

Edit (23 December 2026): W6 version 1.5 reads P4 and P5 as statements about general relativity's pointwise dust. The
measure's condition is positivity on the walled modes, and test_703 shows the cap is reached only behind a horizon and
that the small cloud's measure exists through t_c(0). W6 1.5 no longer uses P5's light ray. Checks unchanged; rerun.
"""
import sys
import time
import numpy as np
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


sig = sp.Rational(9, 4)
Lam = sp.sqrt(6 * sp.pi)

# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] the kernel's caps")
rho, t1, t2, t3, E, B = sp.symbols("rho t1 t2 t3 E B", real=True)
Kd = [sig - rho, sig + t1, sig + t2, sig + t3]
ok1 = sp.solve(sp.Lt(Kd[0], 0), rho) == sp.solve(sp.Gt(rho, sig), rho) and sp.simplify(Kd[1].subs(t1, -sig)) == 0 \
    and sp.simplify(Kd[0].subs(rho, (E ** 2 + B ** 2) / 2) - (sig - (E ** 2 + B ** 2) / 2)) == 0
check("K > 0 iff rho < sigma and -t_i < sigma; gauge field (E^2+B^2)/2 < sigma", ok1)

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] Ceiling-Flamm in mean-density form")
R, rb = sp.symbols("R rho_bar", positive=True)
M = 4 * sp.pi * rb * R ** 3 / 3
comp = sp.simplify(2 * M / R)
ok2 = sp.simplify(comp - sp.Rational(8, 3) * sp.pi * rb * R ** 2) == 0 and sp.simplify(comp.subs(rb, sig) - (Lam * R) ** 2) == 0
Rh = sp.solve(sp.Eq(comp, 1), R)[0]
ok2 = ok2 and sp.simplify(Rh - sp.sqrt(sig / rb) / Lam) == 0 and sp.simplify(Rh.subs(rb, sig) - 1 / Lam) == 0 \
    and sp.simplify(8 * sp.pi * sig / 3 - Lam ** 2) == 0
check("2M/R = (8pi/3) rho R^2 = (Lambda R)^2 at sigma; horizon at R = sqrt(sigma/rho)/Lambda; H^2 = Lambda^2", ok2)

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact + numeric] the LTB counterexample in GR")
t, r, Mr = sp.symbols("t r M_r", positive=True)
R32 = r ** sp.Rational(3, 2) - sp.Rational(3, 2) * sp.sqrt(2 * Mr) * t
tc = sp.solve(sp.Eq(R32, 0), t)[0]
tah = sp.solve(sp.Eq(R32, (2 * Mr) ** sp.Rational(3, 2)), t)[0]
ok3s = sp.simplify(tc - sp.sqrt(2 * r ** 3 / (9 * Mr))) == 0 and sp.simplify(tah - (tc - 4 * Mr / 3)) == 0


def cloud(rho_c, rbnd, n=400):
    rs = np.linspace(1e-4, rbnd, n)
    Mf = 4 * np.pi * rho_c * (rs ** 3 / 3 - rs ** 5 / 5)
    tcs = np.sqrt(2 * rs ** 3 / (9 * Mf))
    tahs = tcs - 4 * Mf / 3
    tc0 = 1 / np.sqrt(6 * np.pi * rho_c)
    return rs, Mf, tcs, tahs, tc0


rs, Mf, tcs, tahs, tc0 = cloud(0.01, 0.8)
naked = bool(np.all(tahs > tc0))
_, _, _, tahs2, tc02 = cloud(0.2, 0.9)
covered = bool(tahs2[-1] < tc02)
check("t_c = sqrt(2r^3/9M), t_AH = t_c - 4M/3; small cloud naked in GR, large cloud covered", ok3s and naked and covered,
      f"small: min t_AH - t_c(0) = {np.min(tahs) - tc0:.4f}; large: outer t_AH = {tahs2[-1]:.4f} < t_c(0) = {tc02:.4f}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact + numeric] with the ceiling the centre stops first, at a visible point")
rc, tc0s = sp.symbols("rho_c t_c0", positive=True)
rho_centre = 1 / (6 * sp.pi * (tc0s - t) ** 2)
tstar = sp.solve(sp.Eq(rho_centre.subs(tc0s, 1 / sp.sqrt(6 * sp.pi * rc)), sig), t)
tstar_pred = (1 / sp.sqrt(6 * sp.pi * rc)) * (1 - sp.sqrt(rc / sig))
ok4s = any(sp.simplify(ts - tstar_pred) == 0 for ts in tstar) and \
    sp.simplify(rho_centre.subs({tc0s: 1 / sp.sqrt(6 * sp.pi * rc), t: 0}) - rc) == 0
ts_num = tc0 * (1 - np.sqrt(0.01 / 2.25))
R32n = rs ** 1.5 - 1.5 * np.sqrt(2 * Mf) * ts_num
Rn = R32n ** (2 / 3)
comp_max = float(np.max(2 * Mf / Rn))
check("t* = t_c(0)(1 - sqrt(rho_c/sigma)) < t_c(0); max 2M/R at t* <= 0.1", ok4s and ts_num < tc0 and comp_max <= 0.1,
      f"t* = {ts_num:.4f}, t_c(0) = {tc0:.4f}, max 2M/R = {comp_max:.4f}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [numeric] the light ray from the centre at t* escapes; the ceiling region it crosses is below 1/Lambda")
from scipy.integrate import solve_ivp
rq, tq = sp.symbols("r_q t_q", positive=True)
Mq = 4 * sp.pi * sp.Rational(1, 100) * (rq ** 3 / 3 - rq ** 5 / 5)
Rq = (rq ** sp.Rational(3, 2) - sp.Rational(3, 2) * sp.sqrt(2 * Mq) * tq) ** sp.Rational(2, 3)
Rqp = sp.diff(Rq, rq)
rhoq = sp.diff(Mq, rq) / (4 * sp.pi * Rq ** 2 * Rqp)
fR, fRp, frho = [sp.lambdify((tq, rq), e, "numpy") for e in (Rq, Rqp, rhoq)]
fM = sp.lambdify(rq, Mq, "numpy")
rbnd, r0 = 0.8, 1e-6
ray = solve_ivp(lambda x, y: [fRp(y[0], x)], (r0, rbnd), [ts_num], rtol=1e-12, atol=1e-14, dense_output=True)
rr = np.linspace(r0, rbnd, 4001)
tt = ray.sol(rr)[0]
compr = 2 * fM(rr) / fR(tt, rr)
above = np.where(frho(tt, rr) > 9 / 4)[0]
R_exit = float(fR(tt[above.max()], rr[above.max()])) if above.size else 0.0
Mb = float(fM(rbnd))
t_ah_b = np.sqrt(2 * rbnd ** 3 / (9 * Mb)) - 4 * Mb / 3
Lam_n = np.sqrt(6 * np.pi)
ok5 = (ray.success and compr.max() <= 0.12 and fRp(tt, rr).min() > 0 and compr[-1] < 1 and tt[-1] < t_ah_b
       and R_exit < 0.12 / Lam_n)
check("ray untrapped to the edge and out; crosses rho > sigma only within R < 0.12/Lambda", ok5,
      f"max 2M/R {compr.max():.4f}; edge at t = {tt[-1]:.4f} < t_AH = {t_ah_b:.4f}; ceiling stretch ends at "
      f"R = {R_exit:.4f} = {R_exit * Lam_n:.3f}/Lambda")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact + numeric] the Kretschmann scalar of collapsing dust, and its bound below the cap")
import mpmath as mpm
tk, rk, thk, phk = sp.symbols("t_k r_k theta_k phi_k", positive=True)
Xk = [tk, rk, thk, phk]
Mk = 4 * sp.pi * sp.Rational(1, 100) * (rk ** 3 / 3 - rk ** 5 / 5)
Rk = (rk ** sp.Rational(3, 2) - sp.Rational(3, 2) * sp.sqrt(2 * Mk) * tk) ** sp.Rational(2, 3)
gk = [-1, sp.diff(Rk, rk) ** 2, Rk ** 2, Rk ** 2 * sp.sin(thk) ** 2]
gki = [1 / x for x in gk]
Gm = [[[gki[a] * ((sp.diff(gk[a], Xk[c]) if a == b else 0) + (sp.diff(gk[a], Xk[b]) if a == c else 0)
                  - (sp.diff(gk[b], Xk[a]) if b == c else 0)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]
Kr = 0
for a in range(4):
    for b in range(4):
        for c in range(4):
            for d in range(c + 1, 4):
                v = sp.diff(Gm[a][b][d], Xk[c]) - sp.diff(Gm[a][b][c], Xk[d]) + sum(
                    Gm[a][c][e] * Gm[e][b][d] - Gm[a][d][e] * Gm[e][b][c] for e in range(4))
                if v != 0:
                    Kr += 2 * (gk[a] * v) ** 2 * gki[a] * gki[b] * gki[c] * gki[d]
mu_k = Mk / Rk ** 3
rho_k = sp.diff(Mk, rk) / (4 * sp.pi * Rk ** 2 * sp.diff(Rk, rk))
form = 48 * mu_k ** 2 - 128 * sp.pi * mu_k * rho_k + 192 * sp.pi ** 2 * rho_k ** 2
fK, fF = sp.lambdify((tk, rk, thk), Kr, "mpmath"), sp.lambdify((tk, rk), form, "mpmath")
mpm.mp.dps = 30
rel = max(abs(fK(tv, rv, 0.7) / fF(tv, rv) - 1) for tv, rv in [(0.5, 0.3), (1.5, 0.6), (2.1, 0.2), (2.0, 0.75)])
mpm.mp.dps = 15
mus, rhs, rbs = sp.symbols("mu rho rho_bar", positive=True)
bound_ok = (sp.expand((48 * mus ** 2 + 192 * sp.pi ** 2 * rhs ** 2).subs(mus, 4 * sp.pi * rbs / 3)
                      - (sp.Rational(256, 3) * sp.pi ** 2 * rbs ** 2 + 192 * sp.pi ** 2 * rhs ** 2)) == 0
            and sp.Rational(256, 3) + 192 == sp.Rational(832, 3))
check("Kretschmann = 48 mu^2 - 128 pi mu rho + 192 pi^2 rho^2; below (832/3) pi^2 sigma^2 under the cap",
      float(rel) < 1e-12 and bound_ok, f"max relative difference {float(rel):.1e}")

# ------------------------------------------------------------------------------------------------- P7
print("P7  [exact] the sharp supremum: 192 pi^2 sigma^2")
sg_ = sp.symbols("sigma", positive=True)
mu7, rh7 = sp.symbols("mu7 rho7", nonnegative=True)
form7 = 48 * mu7 ** 2 - 128 * sp.pi * rh7 * mu7 + 192 * sp.pi ** 2 * rh7 ** 2
disc = (128 * sp.pi) ** 2 - 4 * 48 * 192 * sp.pi ** 2
verts = [form7.subs({mu7: m_, rh7: r_}) for m_ in (0, 4 * sp.pi * sg_ / 3) for r_ in (0, sg_)]
vmax = sp.simplify(sp.Max(*verts))
ok7 = sp.simplify(disc) < 0 and sp.simplify(vmax - 192 * sp.pi ** 2 * sg_ ** 2) == 0 and \
    sorted(sp.simplify(v / (sp.pi ** 2 * sg_ ** 2)) for v in verts) == sorted([0, sp.Rational(256, 3), 192, sp.Rational(320, 3)])
check("positive definite; vertex values 0, 256/3, 192, 320/3 (pi^2 sigma^2); supremum 192 pi^2 sigma^2", ok7,
      f"vertices {[sp.simplify(v / (sp.pi ** 2 * sg_ ** 2)) for v in verts]}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_615: FAILURES:", FAILURES)
    sys.exit(1)
print("test_615: ALL PASS")
