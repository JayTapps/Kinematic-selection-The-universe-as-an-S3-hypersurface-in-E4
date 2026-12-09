#!/usr/bin/env python3
"""
test_66 — intrinsic smoothness with extrinsic roughness, made explicit.

A Nash-Kuiper corrugation has extrinsic curvature (second fundamental form) that grows
without bound as the corrugation frequency N rises, yet the intrinsic curvature it produces
-- given by the Gauss equation, a quadratic in the second fundamental form -- stays smooth.
The rough pieces cancel in the Gauss product.

Cleanest codim-1 instance (Theorema Egregium): a 1-D corrugation graph z = w(x) over the
(x,y) plane in E^3. The rough principal curvature kappa_x ~ a*N is multiplied by kappa_y = 0
in det(II), so the Gaussian (intrinsic) curvature is identically zero at every N, while the
metric deficit the corrugation absorbs is ~a^2/2, controlled by amplitude alone. This is the
elementary cancellation the full iterated construction is built from.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] Gaussian curvature K_G == 0 identically for z = (a/N) sin(N x) at every N.
  P2 [symbolic] Period-averaged induced metric <g_xx> == 1 + a^2/2 (amplitude-only, N-independent).
  P3 [numeric+control] max|II_xx| grows linearly as a*N across N in {10, 100, 1000, 10000} while K_G stays 0.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

x, y, a, N = sp.symbols('x y a N', positive=True)
w = (a/N)*sp.sin(N*x)                      # corrugation: slope ~a (bounded), curvature ~a*N (rough)

wx, wy = sp.diff(w,x), sp.diff(w,y)
wxx, wyy, wxy = sp.diff(w,x,2), sp.diff(w,y,2), sp.diff(sp.diff(w,x),y)

I  = sp.Matrix([[1+wx**2, wx*wy],[wx*wy, 1+wy**2]])     # induced metric
den = sp.sqrt(1+wx**2+wy**2)
II = sp.Matrix([[wxx, wxy],[wxy, wyy]])/den             # second fundamental form

Kxx = sp.simplify(II[0,0])
H   = sp.simplify(sp.Rational(1,2)*(I.inv()*II).trace())   # mean curvature (extrinsic)
KG  = sp.simplify(II.det()/I.det())                        # Gaussian curvature (intrinsic) = det II / det I

print("corrugation            w   =", w)
print("slope                  w_x =", sp.simplify(wx), "   (bounded, ~a)")
print("extrinsic II_xx            =", Kxx, "   (rough, ~a*N -> infinity)")
print("mean curvature H           =", H,   "   (rough, ~a*N)")
print("Gaussian curvature K_G     =", KG,  "   <-- identically zero at every N (intrinsic stays smooth)")

avg_gxx = sp.simplify(sp.integrate(1+wx**2, (x,0,2*sp.pi/N))/(2*sp.pi/N))
print("avg induced g_xx over period =", avg_gxx, "  -> metric stretch a^2/2 (set by amplitude, independent of N)")

# numerical sweep: extrinsic curvature scale grows with N, intrinsic stays 0
import numpy as np
print("\n N      max|II_xx|(a=0.1)      K_G")
_ii_max = []
for n in [10, 100, 1000, 10000]:
    f = sp.lambdify(x, Kxx.subs({a:0.1, N:n}), 'numpy')
    xs = np.linspace(0, 2*np.pi/n, 4000)
    _ii_max.append(float(np.max(np.abs(f(xs)))))
    print(f" {n:<6d} {_ii_max[-1]:.4f}                 {float(KG.subs({a:0.1,N:n})):.1e}")

print("""
Reading:
  - extrinsic curvature scales as a*N and diverges with corrugation frequency
  - the metric the corrugation realizes is controlled by a alone (stretch a^2/2)
  - the intrinsic (Gaussian) curvature is identically 0 -- the rough kappa_x is killed in the
    Gauss product det(II) = kappa_x * kappa_y because the transverse principal curvature is 0
  => rough extrinsic K, smooth intrinsic R. On a curved base the same product gives R = base
     curvature + O(a^2) controlled corrections, the O(a*N) pieces again cancelling. This is the
     mechanism by which the leaf carries a GW as a wrinkle in K (rough) while the metric GR reads
     (intrinsic) stays smooth. (control: test_26, where a curvature-squared action instead assigns
     this same corrugation infinite bending energy -- the optional dynamical theory, declined.)
""")

# ---- G11 gated checks ----
check("P1 [symbolic] Gaussian curvature K_G == 0 identically", sp.simplify(KG) == 0)
check("P2 [symbolic] <g_xx> = 1 + a^2/2 (independent of N)", sp.simplify(avg_gxx - (1 + a**2/2)) == 0)
check("P3 [numeric+control] max|II_xx| diverges linearly with N while K_G = 0", _ii_max[-1] > 500*_ii_max[0] and abs(float(KG.subs({a:0.1, N:10000}))) < 1e-15)
sys.exit(1 if FAIL else 0)
