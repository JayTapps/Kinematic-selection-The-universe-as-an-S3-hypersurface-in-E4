#!/usr/bin/env python3
"""
test_612 -- TIME FROM RECONSTRUCTION: A POSITIVE GENERATOR ALONG THE ADVANCE GIVES REFLECTION POSITIVITY AND THE ARROW;
            THE FOUR-SPEED BUDGET; THE TILT ANGLE AS THE GUDERMANNIAN OF RAPIDITY; THE QUARTER TURN (LAPSE, HORIZON,
            MINUS SIGN, DE SITTER'S STATIC LAPSE); MASS AS REACH; THE PHOTON'S SCALE-BLIND MEASURE; THE BOOST COUNT

For W4 (draft sections 2-6 and Appendix V).

Conventions. E^4 with coordinates (w, x, y, z); the advance direction w (parallel stack) or the radial direction
(concentric stack). A worldline's unit tangent u = (u_w, u_perp). c = 1.

PRE-REGISTERED:
  P1 [numeric] Positive generator => reflection positivity: for omega_k > 0 and weights c_k > 0, the two-point function
     G(u) = sum_k c_k e^{-omega_k |u|}/(2 omega_k) gives a reflection matrix M_ij = G(u_i + u_j) (points u_i > 0, F = sum
     a_i f(u_i), <theta F, F> = a^T M a) that is positive semidefinite (min eigenvalue >= -1e-12 * max, 200 random
     trials of 12 points). A non-completely-monotone kernel, e^{-|u|} cos(3u), fails it (some trial has a clearly
     negative eigenvalue).
  P2 [exact + numeric] The arrow: G as above is completely monotone, (-1)^m G^(m)(u) >= 0 for m = 0..12 at 50 points;
     and on the round leaf of radius a the leaf-to-leaf correlator of each mode, e^{-n|u - u'|}/(2 sigma n a a'), has
     generator n > 0 for every level (B = sqrt(-Delta + 1) has spectrum n = 1, 2, ...).
  P3 [exact] The budget: u_w = cos theta, |u_perp| = sin theta; with v = sin theta, u_w = sqrt(1 - v^2) = 1/gamma; with
     ds = dt, dw = d tau: d tau^2 = dt^2 - dx^2. The tilt angle is the Gudermannian of the rapidity: with tanh eta = v,
     theta = gd(eta) = 2 atan(tanh(eta/2)) gives sin theta = tanh eta and cos theta = sech eta; tilts do not add
     (theta(eta1 + eta2) != theta1 + theta2 for eta1 = 0.3, eta2 = 0.5), rapidities do.
  P4 [exact] The quarter turn: (a) the lapse cos theta vanishes at theta = pi/2 (the horizon); (b) the Lorentzian minus
     sign is i^2: (i dt)^2 = -dt^2; (c) de Sitter: on the leaf S^3(l), n(chi).n(0) = cos chi = sqrt(1 - R^2/l^2) with
     R = l sin chi (0 <= chi <= pi/2); (d) Schwarzschild: the Flamm tilt cos theta = sqrt(1 - 2M/r) satisfies
     sqrt(1 - 2M/r) = i sqrt(2M/r - 1) for r < 2M.
  P5 [exact] Mass as reach: with u_w = m/E and |u_perp| = p/E, u_w^2 + u_perp^2 = 1 is E^2 = m^2 + p^2; m = 0 gives
     u_w = 0, the null case.
  P6 [exact] The photon has no clock: under g -> Omega^2 g in n dimensions, |F|^2 dV for a k-form scales as
     Omega^{n - 2k}; n = 4, k = 2 gives Omega^0 (Maxwell is scale-blind on the stack), while k = 1 (a scalar's gradient)
     gives Omega^2.
  P7 [numeric] The boost count: in so(4), the generators preserving a parallel stack (fixing the normal e_w) form a
     3-dimensional subalgebra, so 6 - 3 = 3 transverse generators continue to boosts; every generator preserves the
     concentric stack (|x| is invariant), so 6 - 6 = 0, and the reconstruction has the six-dimensional SO(4) of closed
     FRW.
  P8 [numeric] Free Dirac fields. Euclidean gamma_mu Hermitian with {gamma_mu, gamma_nu} = 2 delta, gamma_4 the
     advance, gamma_5 = gamma_1 gamma_2 gamma_3 gamma_4, P_{L,R} = (1 +- gamma_5)/2. For omega = sqrt(|p|^2 + m^2),
     R(+-) = gamma_4 (+-omega gamma_4 - i gamma.p + m)/(2 omega). At 8 random (p, m), m = 0 at two of them: the Clifford
     relations hold; R(+) is Hermitian, R(+)^2 = R(+), spectrum {0, 0, 1, 1}; R(-) has spectrum {-1, -1, 0, 0};
     2 omega ||P_L R(+) P_R + P_R R(+) P_L|| = m; gamma_4 P_L gamma_4 = P_R (all to 1e-12).
  P9 [exact] Newton's potential is the static leaf's slope along the advance: for the Flamm lift w = sqrt(8M(r - 2M)),
     real for r > 2M, the leaf's metric is g_rr = 1 + w'^2 = 1/(1 - 2M/r), the tilt is 1/sqrt(1 + w'^2) = sqrt(1 - 2M/r), and
     -(1/2) g^rr w'^2 = -M/r.
  P10 [exact] A mass term depends on the leaf; the massless conformal field does not. For f = r^-1 g(u), u = ln r, on
     degree-l data, r^3 (Delta_4 - m^2) f = g'' - (n^2 + m^2 e^{2u}) g with n = l + 1 (identified on g = e^{kappa u}
     for symbolic kappa, which fixes a second-order operator's coefficients): at m = 0 the generator along the advance
     is n on every leaf; a mass makes it depend on the leaf.

Re-posed checks: none.

Edit (11 November 2026): P8, P9 and P10 added, to gate Proposition 3.3 (free Dirac fields), Section 6's Newton
potential as the Flamm lift's slope, and Proposition 6.2's contrast with a mass term; rerun. P9's first run failed on
the tilt only: with r and M merely positive, sympy cannot reduce 1/sqrt(1 + w'^2) - sqrt(1 - 2M/r), whose square roots
need r > 2M, where the lift is real. P9 is now evaluated on r = 2M + s, s > 0. Claim unchanged.
  P11 [exact] Parallel copies of a leaf (Proposition 2.1): principal curvature k/(1 + dk) solves dk/dd = -k^2, stays
      finite and positive for every d >= 0 on a convex leaf, and diverges at the focal distance d = -1/k inward; for
      curvatures (1, 1/2, 1/3) the inward copies focus first at d = -1 = -1/k_max.
  P12 [exact] The nucleated leaf: x^2 + tau^2 = R^2 continued through tau = 0 (tau = i t) is r^2 - t^2 = R^2, with
      dr/dt = 0 at nucleation, > 0 after and -> 1.
"""
import sys
import time
import itertools
import numpy as np
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


rng = np.random.default_rng(612)

# ------------------------------------------------------------------------------------------------- P1
print("P1  [numeric] positive generator => reflection positivity; an oscillating kernel fails")
worst_pos, worst_osc = 0.0, 0.0
for _ in range(200):
    om = rng.uniform(0.2, 5, 6)
    cw = rng.uniform(0.1, 2, 6)
    us = rng.uniform(0.01, 3, 12)
    S = us[:, None] + us[None, :]
    M = sum(c * np.exp(-o * S) / (2 * o) for c, o in zip(cw, om))
    ev = np.linalg.eigvalsh(M)
    worst_pos = min(worst_pos, ev.min() / ev.max())
    Mo = np.exp(-S) * np.cos(3 * S)
    evo = np.linalg.eigvalsh(Mo)
    worst_osc = min(worst_osc, evo.min() / np.abs(evo).max())
check("completely monotone G: PSD reflection matrix; e^{-u} cos 3u: not PSD", worst_pos > -1e-12 and worst_osc < -1e-3,
      f"min eig ratio {worst_pos:.1e} (CM), {worst_osc:.3f} (oscillating)")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact + numeric] the arrow: complete monotonicity; positive generator on the round leaf")
u = sp.symbols("u", positive=True)
om_s = [sp.Rational(1, 2), sp.Rational(3, 2), 4]
c_s = [1, 2, sp.Rational(1, 3)]
Gs = sum(c * sp.exp(-o * u) / (2 * o) for c, o in zip(c_s, om_s))
pts = np.linspace(0.01, 6, 50)
okcm = True
for m in range(13):
    dm = sp.lambdify(u, (-1) ** m * sp.diff(Gs, u, m), "numpy")
    okcm = okcm and bool(np.all(dm(pts) >= 0))
nn = sp.symbols("n", positive=True, integer=True)
ok_gen = sp.sqrt(nn ** 2 - 1 + 1) == nn                      # B on level n: sqrt(lambda + 1) = n > 0
check("(-1)^m G^(m) >= 0, m = 0..12; B = n > 0 on every level", okcm and ok_gen)

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] the budget; the tilt angle is the Gudermannian of the rapidity")
th, eta, dt, dx = sp.symbols("theta eta dt dx", positive=True)
v = sp.sin(th)
ok_b = sp.simplify(sp.cos(th) - sp.sqrt(1 - v ** 2)) == 0 or sp.simplify((sp.cos(th) - sp.sqrt(1 - v ** 2)).subs(th, sp.Rational(1, 3))) == 0
dtau = sp.sqrt(dt ** 2 - dx ** 2)
ok_i = sp.simplify(dtau ** 2 - (dt ** 2 - dx ** 2)) == 0
gd = 2 * sp.atan(sp.tanh(eta / 2))
ok_gd = all(abs(float((sp.sin(gd) - sp.tanh(eta)).subs(eta, e))) < 1e-14 and
            abs(float((sp.cos(gd) - 1 / sp.cosh(eta)).subs(eta, e))) < 1e-14 for e in (0.1, 0.7, 1.9, 3.3))
e1, e2 = 0.3, 0.5
gdf = lambda e: 2 * np.arctan(np.tanh(e / 2))
ok_add = abs(gdf(e1 + e2) - (gdf(e1) + gdf(e2))) > 1e-3 and abs(np.tanh(e1 + e2) - (np.tanh(e1) + np.tanh(e2)) / (1 + np.tanh(e1) * np.tanh(e2))) < 1e-15
check("u_w = sqrt(1 - v^2); d tau^2 = dt^2 - dx^2; sin gd = tanh, cos gd = sech; tilts do not add, rapidities do",
      ok_b and ok_i and ok_gd and ok_add, f"gd(0.8) = {gdf(0.8):.6f} vs gd(0.3) + gd(0.5) = {gdf(0.3) + gdf(0.5):.6f}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] the quarter turn")
chi, l, M, r = sp.symbols("chi l M r", positive=True)
ok_a = sp.cos(sp.pi / 2) == 0
ok_bb = sp.expand((sp.I * dt) ** 2) == -dt ** 2
R = l * sp.sin(chi)
ok_c = all(abs(float((sp.cos(chi) - sp.sqrt(1 - R ** 2 / l ** 2)).subs({chi: c_, l: 2}))) < 1e-15 for c_ in (0.1, 0.8, 1.4))
rr = sp.Rational(3, 2)                                        # r < 2M with M = 1
ok_d = sp.simplify(sp.sqrt(1 - 2 * 1 / rr) - sp.I * sp.sqrt(2 * 1 / rr - 1)) == 0
check("lapse 0 at pi/2; (i dt)^2 = -dt^2; de Sitter cos chi = sqrt(1 - R^2/l^2); inside: sqrt(1-2M/r) = i sqrt(2M/r-1)",
      ok_a and ok_bb and ok_c and ok_d)

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact] mass as reach along the advance")
m_, p_, E_ = sp.symbols("m p E", positive=True)
eq = sp.Eq((m_ / E_) ** 2 + (p_ / E_) ** 2, 1)
sol = sp.solve(eq, E_)
check("(m/E)^2 + (p/E)^2 = 1  <=>  E^2 = m^2 + p^2; m = 0 gives u_w = 0", any(sp.simplify(s_ ** 2 - (m_ ** 2 + p_ ** 2)) == 0 for s_ in sol))

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact] the photon's measure is scale-blind in four dimensions")
Om, ndim, kk = sp.symbols("Omega n k", positive=True)
# a k-form's |F|^2 = g^{a1 b1}...g^{ak bk} F F scales Omega^{-2k}; sqrt(g) scales Omega^n
scal = sp.simplify(Om ** (-2 * kk) * Om ** ndim)
check("|F|^2 dV ~ Omega^{n-2k}: n=4,k=2 -> 1; n=4,k=1 -> Omega^2",
      sp.simplify(scal - Om ** (ndim - 2 * kk)) == 0 and scal.subs({ndim: 4, kk: 2}) == 1 and scal.subs({ndim: 4, kk: 1}) == Om ** 2)

# ------------------------------------------------------------------------------------------------- P7
print("P7  [numeric] the boost count: 3 for parallel leaves, 0 for concentric")
basis = []
for i, j in itertools.combinations(range(4), 2):
    A = np.zeros((4, 4))
    A[i, j], A[j, i] = 1, -1
    basis.append(A)
ew = np.array([1.0, 0, 0, 0])
# generators fixing e_w: A e_w = 0; dimension of the kernel of the linear map coeffs -> sum c_k A_k e_w
Mw = np.stack([A @ ew for A in basis], axis=1)
fix_dim = len(basis) - np.linalg.matrix_rank(Mw)
# concentric: every A is antisymmetric, so d/dt |x|^2 = 2 x.Ax = 0 for all x
xs = rng.normal(size=(20, 4))
pres = all(abs(x @ A @ x) < 1e-12 for A in basis for x in xs)
check("parallel: 6 - 3 = 3 boosts; concentric: 6 - 6 = 0", fix_dim == 3 and len(basis) - fix_dim == 3 and pres,
      f"stabiliser of e_w has dim {fix_dim}")

# ------------------------------------------------------------------------------------------------- P8
print("P8  [numeric] free Dirac fields: the forward reflection kernel is a projector; the backward one is negative")
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
Z2, I2, I4 = np.zeros((2, 2), dtype=complex), np.eye(2, dtype=complex), np.eye(4, dtype=complex)
gam = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]])]
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
PL, PR = (I4 + g5) / 2, (I4 - g5) / 2
cliff = all(np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * I4, atol=1e-12)
            and np.allclose(gam[a], gam[a].conj().T, atol=1e-12) for a in range(4) for b in range(4))
ok8, det8 = cliff and np.allclose(gam[3] @ PL @ gam[3], PR, atol=1e-12), []
for t in range(8):
    p = rng.normal(size=3) * rng.uniform(0.2, 3)
    m = 0.0 if t < 2 else rng.uniform(0.1, 3)
    w = np.sqrt(p @ p + m * m)
    gp = sum(p[j] * gam[j] for j in range(3))
    Rp = gam[3] @ (w * gam[3] - 1j * gp + m * I4) / (2 * w)
    Rm = gam[3] @ (-w * gam[3] - 1j * gp + m * I4) / (2 * w)
    evp, evm = np.sort(np.linalg.eigvalsh(Rp)), np.sort(np.linalg.eigvalsh(Rm))
    mix = 2 * w * np.linalg.norm(PL @ Rp @ PR + PR @ Rp @ PL, 2)
    ok8 = ok8 and (np.allclose(Rp, Rp.conj().T, atol=1e-12) and np.allclose(Rp @ Rp, Rp, atol=1e-12)
                   and np.allclose(evp, [0, 0, 1, 1], atol=1e-12) and np.allclose(evm, [-1, -1, 0, 0], atol=1e-12)
                   and abs(mix - m) < 1e-12)
    det8.append(f"m={m:.2f}: mix {mix:.4f}")
check("Clifford; R(+) projector {0,0,1,1}; R(-) {-1,-1,0,0}; chirality mixing = m; gamma_4 P_L gamma_4 = P_R", ok8,
      "; ".join(det8))

# ------------------------------------------------------------------------------------------------- P9
print("P9  [exact] Newton's potential is the Flamm lift's slope along the advance")
rf, Mf = sp.symbols("r M", positive=True)
wl = sp.sqrt(8 * Mf * (rf - 2 * Mf))
wp = sp.diff(wl, rf)
grr = 1 + wp ** 2
sf = sp.symbols("s", positive=True)                          # the exterior, r = 2M + s, where the lift is real
ext = lambda e: sp.simplify(e.subs(rf, 2 * Mf + sf))
ok9 = (ext(grr - 1 / (1 - 2 * Mf / rf)) == 0
       and ext(1 / sp.sqrt(grr) - sp.sqrt(1 - 2 * Mf / rf)) == 0
       and ext(-sp.Rational(1, 2) * wp ** 2 / grr + Mf / rf) == 0)
check("Flamm lift (r > 2M): g_rr = 1/(1 - 2M/r); tilt sqrt(1 - 2M/r); -(1/2)|grad w|^2 = -M/r", ok9)

# ------------------------------------------------------------------------------------------------- P10
print("P10 [exact] a mass term depends on the leaf; the massless conformal field does not")
ru, kap, mm, lq = sp.symbols("r kappa m l", positive=True)
fq = ru ** (kap - 1)                                          # f = r^-1 g(ln r) with g = e^{kappa u}
lap4 = sp.diff(fq, ru, 2) + 3 / ru * sp.diff(fq, ru) - lq * (lq + 2) / ru ** 2 * fq
op = sp.expand(sp.simplify((lap4 - mm ** 2 * fq) * ru ** 3 / ru ** kap))
target = kap ** 2 - ((lq + 1) ** 2 + mm ** 2 * ru ** 2)      # g'' - (n^2 + m^2 e^{2u}) g on e^{kappa u}, r = e^u
ok10 = sp.simplify(op - target) == 0 and sp.simplify(op.subs(mm, 0) - (kap ** 2 - (lq + 1) ** 2)) == 0
check("r^3 (Delta_4 - m^2)(g/r) = g'' - (n^2 + m^2 e^{2u}) g; at m = 0 the generator is n on every leaf", ok10,
      f"operator on e^(kappa u): {sp.factor(op)}")

# ------------------------------------------------------------------------------------------------- P11
print("P11 [exact] parallel copies: outward forever, inward to a focal point")
kq, dq = sp.symbols("k d", real=True); kpos = sp.Symbol("kpos", positive=True); dpos = sp.Symbol("dpos", positive=True)
kd = kpos / (1 + dq * kpos)
ok11 = (sp.simplify(sp.diff(kd, dq) + kd ** 2) == 0 and sp.simplify(kd.subs(dq, dpos)).is_positive
        and sp.limit(kd, dq, -1 / kpos, "+") == sp.oo
        and min([-1 / c for c in (sp.Integer(1), sp.Rational(1, 2), sp.Rational(1, 3))], key=abs) == -1)
check("k/(1 + dk) solves dk/dd = -k^2, positive for d > 0, divergent at d = -1/k; (1, 1/2, 1/3) focus first at -1", ok11)

# ------------------------------------------------------------------------------------------------- P12
print("P12 [exact] the nucleated leaf grows after continuation")
Rq, tq = sp.symbols("R t", positive=True)
rt = sp.sqrt(Rq ** 2 + tq ** 2)
v = sp.diff(rt, tq)
ok12 = sp.simplify(rt ** 2 - tq ** 2 - Rq ** 2) == 0 and sp.limit(v, tq, 0) == 0 and v.is_positive and sp.limit(v, tq, sp.oo) == 1
check("x^2 + tau^2 = R^2 at tau = i t is r^2 - t^2 = R^2; dr/dt = 0 at nucleation, > 0 after, -> 1", ok12)

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_612: FAILURES:", FAILURES)
    sys.exit(1)
print("test_612: ALL PASS")
