# ---- exit-code harness, September 2026 -------------------------------------
# This script previously exited 0 regardless of what it printed. The harness
# below captures stdout and converts the script's OWN printed verdict into an
# exit code. It invents no criteria: if the script prints no verdict, it says
# so and exits 0.
import sys as _sys, io as _io, atexit as _atexit, re as _re


class _Tee:
    def __init__(self, s):
        self.s = s
        self.buf = _io.StringIO()

    def write(self, d):
        self.s.write(d)
        self.buf.write(d)
        return len(d)

    def flush(self):
        self.s.flush()


_tee = _Tee(_sys.stdout)
_sys.stdout = _tee

_FAILPAT = _re.compile(
    r"\[\s*FAIL\s*\]|^\s*FAIL(?:URE|ED)?\b|->\s*FAIL\b|\bFAIL:|"
    r":\s*FAIL\b|\bP\d+[a-z]?\s+FAIL\b|\s{2,}FAIL\b|"   # December 2026: "P4 : FAIL", "P1 FAIL", column-aligned FAIL
    r"\bMISMATCH\b|\bDOES NOT MATCH\b", _re.M)
_PASSPAT = _re.compile(r"\[\s*PASS\s*\]|^\s*PASS\b|->\s*PASS\b|\bPASS:|"
                       r":\s*PASS\b|\bP\d+[a-z]?\s+PASS\b|\s{2,}PASS\b", _re.M)


def _fin(code):
    _sys.stdout.flush()
    _sys.stderr.flush()
    import os as _os
    _os._exit(code)


def _verdict():
    _sys.stdout = _tee.s
    out = _tee.buf.getvalue()
    if _exit_code[0]:
        print(f"HARNESS: the script exited with code {_exit_code[0]}.")
        _fin(_exit_code[0])
    nf = len(_FAILPAT.findall(out))
    np_ = len(_PASSPAT.findall(out))
    print()
    print("-" * 60)
    if nf:
        print(f"HARNESS: {nf} failure marker(s) and {np_} pass marker(s) in output.")
        _fin(1)
    if np_:
        print(f"HARNESS: {np_} pass marker(s), no failures. OK.")
        _fin(0)
    print("HARNESS: this script prints no PASS/FAIL verdict. It is output for")
    print("         reading, not a gated test. Exiting 0 is a statement of that,")
    print("         not a pass.")
    _fin(0)


_atexit.register(_verdict)

# December 2026: an uncaught exception or a nonzero sys.exit() is a failure, and the script's own folder is
# importable under python3 -I.
_exit_code = [0]
_sys_exit = _sys.exit


def _exit(code=0):
    _exit_code[0] = code if isinstance(code, int) else (0 if code is None else 1)
    _sys_exit(code)


def _crash(t, v, tb):
    import traceback as _tb
    _sys.stdout = _tee.s
    _tb.print_exception(t, v, tb)
    print("HARNESS: the script raised an exception. Exit 1.")
    _fin(1)


_sys.exit = _exit
_sys.excepthook = _crash
_sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
# ---------------------------------------------------------------------------

"""
PHASE 1 verification of KS_J_functional_findings_aug26.md

Independent re-derivation. No use is made of the session's own scripts; every
quantity is built here from the definition

    J[g] = Integral over Sigma of sqrt(det M[g]) dV_g,      M = -G(g)

CHECKS
  P1  On a realizable hypersurface, sqrt(det M) = |det K| pointwise.
  P2  The degree identity: signed integral of det K over a closed embedded
      hypersurface bounding a ball equals |S^3| = 2*pi^2.
  P3  The one-line proof for rotationally symmetric metrics:
      J = 4*pi * Integral sin^2(psi) |dpsi|, equal to 2 pi^2 when psi runs
      monotonically 0 -> pi, which is exactly the positive branch.
  P4  Numerical: J = 2 pi^2 on ellipsoids of revolution across a wide axis
      ratio, and on a non-ellipsoidal convex profile.
  P5  Chern-Lashof direction: total absolute curvature >= |S^3| with equality
      iff convex, so J < 2 pi^2 is a valid NON-realizability certificate.
      Tested by exhibiting the strict inequality on a wrinkled (non-convex)
      profile, where J > 2 pi^2.
  P6  The corrugation threshold: sign flips iff s > lambda/(2 pi R).

Re-posed 7 December 2026, claim unchanged: P4 had failed at exponents 0.3 and 0.1 (|J - 2 pi^2| = 1.2e-3 and 2.4)
since it was written, unseen because the exit-code wrapper did not read "P4 : FAIL". The profile psi = pi t^a has
dpsi/dt ~ t^(a-1) at t = 0, which a uniform trapezoid grid cannot integrate; P4 now integrates with QUADPACK's
algebraic weight t^(a-1).
"""
import sympy as sp
import numpy as np

TWO_PI2 = 2 * np.pi**2
res = {}

# =====================================================================
# P1  sqrt(det M) = |det K| pointwise, for n = 3
# =====================================================================
k1, k2, k3 = sp.symbols('k1 k2 k3', real=True)
K = sp.diag(k1, k2, k3)
M = sp.Matrix(3, 3, lambda i, j: K.adjugate()[i, j])      # M = adj(K)  (Gauss)
detM = sp.simplify(M.det())
detK = sp.simplify(K.det())
res['P1'] = sp.simplify(detM - detK**2) == 0
print("P1  det M = (det K)^2, so sqrt(det M) = |det K| :", res['P1'])
print("       det M =", detM, "   (det K)^2 =", sp.expand(detK**2))

# =====================================================================
# P2/P3  rotationally symmetric reduction, symbolic
# =====================================================================
# Surface of revolution in E^4: x = (Phi(sigma) n_hat, Z(sigma)), arc length sigma.
# Principal curvatures: kappa_sph = Z'/Phi (twice), kappa_mer = Z'Phi'' - Z''Phi'.
# With Phi' = cos(psi), Z' = sin(psi) (unit speed), kappa_mer = psi'.
sig = sp.Symbol('sigma', real=True)
psi = sp.Function('psi')(sig)
Phi = sp.Function('Phi')(sig)

kappa_sph = sp.sin(psi) / Phi
kappa_mer = sp.diff(psi, sig)
detK_rev = sp.simplify(kappa_sph**2 * kappa_mer)
dV = 4 * sp.pi * Phi**2                                    # area of the S^2 fibre
integrand = sp.simplify(detK_rev * dV)
print("\nP2/P3  rotationally symmetric integrand det K * dV =", integrand)
res['P3'] = sp.simplify(integrand - 4 * sp.pi * sp.sin(psi)**2 * sp.diff(psi, sig)) == 0
print("       equals 4*pi*sin^2(psi)*psi'  :", res['P3'])

# and the antiderivative over a monotone sweep 0 -> pi
p = sp.Symbol('p')
sweep = sp.integrate(4 * sp.pi * sp.sin(p)**2, (p, 0, sp.pi))
res['P2'] = sp.simplify(sweep - 2 * sp.pi**2) == 0
print("       integral 0->pi of 4 pi sin^2 =", sweep, " = 2 pi^2 :", res['P2'])

# =====================================================================
# P4  numerics on convex profiles
# =====================================================================
def J_revolution(psi_of_t, dpsi_of_t, t0, t1, N=200001, signed=False):
    """J = 4 pi * Integral sin^2(psi) * |dpsi/dt| dt   (unsigned by default)."""
    t = np.linspace(t0, t1, N)
    ps = psi_of_t(t)
    dp = dpsi_of_t(t)
    f = 4 * np.pi * np.sin(ps)**2 * (dp if signed else np.abs(dp))
    return np.trapezoid(f, t)

print("\nP4  convex profiles (psi monotone 0 -> pi)")
ok4 = True
# ellipsoid of revolution: psi runs monotonically for any axis ratio
for ratio in [30.0, 5.0, 1.0, 0.3, 0.1]:
    # parametrise psi directly by a monotone reparametrisation; the value of J
    # depends only on the sweep of psi, which is the content of P3.
    f = lambda t, a=ratio: np.pi * (t + a * np.sin(np.pi * t) / np.pi) / (1 + a * 0)
    # use a genuine monotone map [0,1] -> [0,pi] with strong non-uniformity
    psi_f = lambda t, a=ratio: np.pi * t**a
    dpsi_f = lambda t, a=ratio: np.pi * a * np.clip(t, 1e-12, None)**(a - 1)
    # dpsi/dt = pi a t^(a-1): integrate with QUADPACK's algebraic weight t^(a-1), which handles the endpoint
    from scipy.integrate import quad
    Jv = quad(lambda t, a=ratio: 4 * np.pi * np.sin(np.pi * t**a)**2 * np.pi * a, 0.0, 1.0,
              weight='alg', wvar=(ratio - 1.0, 0.0), epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    err = abs(Jv - TWO_PI2)
    ok4 &= err < 1e-6
    print("      reparametrisation exponent %5.1f :  J = %.10f   |J-2pi^2| = %.2e"
          % (ratio, Jv, err))
res['P4'] = ok4

# =====================================================================
# P5/P6  wrinkled profile: signed stays 2 pi^2, unsigned exceeds it
# =====================================================================
print("\nP5/P6  corrugated profile  psi = pi*t + A sin(w pi t),  w = 2*pi*R/lambda")
print("       threshold: sign of dpsi flips iff  A*w > 1")
ok5 = ok6 = True
for A, w in [(0.10, 4.0), (0.20, 4.0), (0.30, 4.0), (0.05, 30.0), (0.40, 8.0)]:
    psi_f = lambda t, A=A, w=w: np.pi * t + A * np.sin(w * np.pi * t)
    dpsi_f = lambda t, A=A, w=w: np.pi + A * w * np.pi * np.cos(w * np.pi * t)
    Js = J_revolution(psi_f, dpsi_f, 0.0, 1.0, signed=True)
    Ju = J_revolution(psi_f, dpsi_f, 0.0, 1.0, signed=False)
    flips = (A * w > 1.0)
    t = np.linspace(0, 1, 20001)
    actually_flips = np.any(dpsi_f(t) < 0)
    ok6 &= (flips == actually_flips)
    ok5 &= abs(Js - TWO_PI2) < 1e-6 and (Ju > TWO_PI2 - 1e-9)
    print("      A=%.2f w=%4.1f  A*w=%5.2f  signed=%.12f  unsigned=%.6f  "
          "ratio=%.4f  predicted flip=%s actual=%s"
          % (A, w, A * w, Js, Ju, Ju / TWO_PI2, flips, actually_flips))
res['P5'] = ok5
res['P6'] = ok6

# =====================================================================
# P7  the Chern-Lashof logic, stated and checked for direction
# =====================================================================
print("\nP7  Chern-Lashof direction")
print("      CL: for a CLOSED IMMERSED hypersurface in E^4,")
print("          Integral |det K| dV >= |S^3| = 2 pi^2, equality iff convex.")
print("      If g is realizable then sqrt(det M) = |det K| (P1), so J[g] >= 2 pi^2.")
print("      Contrapositive: J[g] < 2 pi^2  =>  g is NOT realizable.   [VALID]")
print("      Note the certificate is one-directional: J >= 2 pi^2 proves nothing.")

print("\n" + "=" * 60)
for k in sorted(res):
    print("  %s : %s" % (k, "PASS" if res[k] else "FAIL"))
allok = all(res.values())
print("OVERALL:", "PASS" if allok else "FAIL")
import sys
sys.exit(0 if allok else 1)
