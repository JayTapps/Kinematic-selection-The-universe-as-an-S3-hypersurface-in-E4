"""test_622 -- the monotone advance is forced (derivation Theorem 3.1): the checkable steps of each route.

  P1  Parallel hypersurfaces (Steiner). For a hypersurface with shape operator K, the parallel hypersurface at
      signed normal distance d has shape operator K(d) = K (I + dK)^{-1}. For a convex leaf (K > 0): outward
      (d > 0) every principal curvature k/(1 + dk) stays finite and positive for all d, so the outward parallel
      family exists forever; inward (d < 0) it reaches a focal point at d = -1/k_max, where K(d) blows up and the
      leaf stops being a hypersurface. Checked symbolically, and on a triaxial ellipsoid's curvatures.
  P2  For the round leaf the inward end is the centre: k = 1/a, focal distance a, so the concentric stack is
      a in (0, infinity) with its only end at a = 0, on the small side.
  P3  Steiner's chain: the rungs of the parallel body satisfy dW_k/dd = (k+1) W_{k+1}, all >= 0 for d >= 0
      (monotone Hadwiger); on the round leaf S = W_1/4G = 6 pi^2 a^2/4G, so dS/da = 3 pi^2 a/G > 0: the
      entropy grows exactly when the advance is outward.
  P4  Nucleation (Coleman). The O(4)-symmetric leaf x^2 + tau^2 = R^2 continued through tau = 0 (tau = i t)
      is r^2 - t^2 = R^2: r(t) = sqrt(R^2 + t^2), at rest at t = 0, increasing for t > 0, dr/dt -> 1. The
      de Sitter throat, a = l cosh(tau/l), is the same curve: a' = 0 at the throat, a' > 0 after.
  P5  Reconstruction. For a positive spectral measure, f(tau) = int e^{-tau lam} d mu is completely monotone for
      tau > 0 ((-1)^n f^(n) >= 0, checked to n = 6 on a positive measure), and the backward operator e^{+tau H}
      is unbounded on a spectrum unbounded above: the reconstructed evolution is a forward semigroup only.
  P6  Remark 25.8. The outward speed of a round leaf whose centre rises at Vdot is adot - Vdot cos(chi); it is
      positive for every chi iff |Vdot| < adot.
  P7  Observation. Closed FRW with w = -1 at Planck-like values (Omega_m = 0.315, Omega_Lambda = 0.685,
      Omega_k = -0.0009): H^2/H0^2 = Omega_m a^-3 + Omega_k a^-2 + Omega_Lambda stays positive for all a >= 1, so
      the observed expansion never turns over; the vacuum term, w = -1, keeps every later leaf growing.

Gates the derivation's Theorem 3.1 (the advance is forced), written 12 November 2026 when Jay agreed the single
postulate: P2's monotone advance and its direction follow from the postulate, and P2 is retired as a postulate.
The first run's P3 expected dS/da = 3 pi a/G; the correct value, from W_1 = 6 pi^2 a^2, is 3 pi^2 a/G.
"""
import sys
import sympy as sp
import mpmath as mp

FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok: FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

d, k, a, t, R, l, tau, lam = sp.symbols('d k a t R l tau lam', real=True)
kp = sp.Symbol('kp', positive=True)

# P1
kd = sp.simplify(kp/(1 + d*kp))
check("P1a principal curvature of the parallel hypersurface is k/(1 + dk) (Riccati: dk/dd = -k^2)",
      sp.simplify(sp.diff(kd, d) + kd**2) == 0 and kd.subs(d, 0) == kp)
check("P1b outward (d > 0): k/(1+dk) finite and positive for all d >= 0", sp.ask(sp.Q.positive(kd.subs(d, sp.Symbol('dd', positive=True)))) is not False
      and sp.limit(kd, d, sp.oo) == 0)
check("P1c inward: focal point at d = -1/k, where the curvature blows up", sp.limit(kd, d, -1/kp, '+') == sp.oo)
ks = [sp.Rational(1, 1), sp.Rational(1, 2), sp.Rational(1, 3)]       # a triaxial ellipsoid's curvatures at a point
focal = min([-1/kk for kk in ks], key=lambda v: abs(v))
check("P1d triaxial curvatures (1, 1/2, 1/3): the inward family focuses first at d = -1/k_max = -1",
      focal == -1 and all(sp.limit(kk/(1 + d*kk), d, -1/kk, '+') == sp.oo for kk in ks))

# P2
check("P2 round leaf k = 1/a: focal distance a, the centre", sp.solve(sp.Eq(1 + d/kp**-1, 0), d) == [-1/kp])

# P3
W0 = 2*sp.pi**2*a**3; W1 = 6*sp.pi**2*a**2; W2 = 6*sp.pi**2*a; W3 = 2*sp.pi**2
chain = [sp.simplify(sp.diff(W0, a) - W1), sp.simplify(sp.diff(W1, a) - 2*W2), sp.simplify(sp.diff(W2, a) - 3*W3)]
G = sp.Symbol('G', positive=True)
S = W1/(4*G)
check("P3 Steiner chain dW_k/da = (k+1)W_{k+1}, every rung non-decreasing; dS/da = 3 pi^2 a/G > 0",
      chain == [0, 0, 0] and sp.simplify(sp.diff(S, a) - 3*sp.pi**2*a/G) == 0)

# P4
r_t = sp.sqrt(R**2 + t**2)
check("P4a x^2 + tau^2 = R^2 continued (tau = i t) is r^2 - t^2 = R^2", sp.simplify((r_t**2 - t**2) - R**2) == 0)
Rp, tp = sp.symbols('Rp tp', positive=True)
drdt = sp.diff(sp.sqrt(Rp**2 + tp**2), tp)
check("P4b at rest at nucleation, growing after, dr/dt -> 1", sp.limit(drdt, tp, 0) == 0 and sp.simplify(drdt) == tp/sp.sqrt(Rp**2 + tp**2)
      and sp.limit(drdt, tp, sp.oo) == 1)
lp = sp.Symbol('lp', positive=True)
adS = lp*sp.cosh(tp/lp)
check("P4c de Sitter throat a = l cosh(tau/l): a' = 0 at the throat, a' > 0 after", sp.diff(adS, tp).subs(tp, 0) == 0 and
      sp.simplify(sp.diff(adS, tp) - sp.sinh(tp/lp)) == 0)

# P5
mp.mp.dps = 30
weights = [mp.mpf(1)/n**2 for n in range(1, 40)]; lams = [mp.mpf(n) for n in range(1, 40)]
f = lambda x: mp.fsum(w*mp.e**(-x*L) for w, L in zip(weights, lams))
ok5 = all(((-1)**n)*mp.diff(f, x0, n) >= 0 for n in range(7) for x0 in [mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(2)])
back = [mp.e**(mp.mpf('0.1')*L) for L in [10, 100, 1000]]
check("P5 positive spectral measure: completely monotone to n = 6; e^{+tau H} grows without bound with the spectrum",
      ok5 and back[2] > back[1] > back[0] and back[2] > mp.mpf(10)**40)

# P6
chi, adot, Vdot = sp.symbols('chi adot Vdot', real=True)
speed = adot - Vdot*sp.cos(chi)
grid = [(1.0, 0.5), (1.0, 0.99), (1.0, 1.01), (1.0, -0.7), (2.0, 2.5)]
res = [(min(float(speed.subs({adot: A, Vdot: V, chi: c})) for c in [i*3.14159265/60 for i in range(121)]) > 0) == (abs(V) < A) for A, V in grid]
check("P6 outward speed adot - Vdot cos chi > 0 for all chi iff |Vdot| < adot", all(res))

# P7
Om, OL, Ok = 0.315, 0.685, -0.0009
H2 = lambda x: Om*x**-3 + Ok*x**-2 + OL
m = min(H2(1 + 0.01*i) for i in range(0, 100000))
check("P7 closed FRW with w = -1: H^2 > 0 for every a >= 1 (no turnover)", m > 0 and H2(1e6) > 0.68, f"min H^2/H0^2 = {m:.4f}")

print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
sys.exit(1 if FAIL else 0)
