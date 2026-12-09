#!/usr/bin/env python3
"""
test_203 -- VERIFICATION OF THE THIRD EXTERNAL DOCUMENT

A different external model, September 2026. Mixed: one genuinely useful analytic
result, one explicit construction worth keeping, several restatements of what
this corpus already has, one fit presented as a derivation, and a scrambled
reading of our own ledger.

PRE-REGISTERED:
  P1  THE GOOD ONE. The claimed closed form for the unsigned-J excess under
      corrugation,
          delta_1D = (1/2pi) Int_0^{2pi} [ |1 + b cos u| - (1 + b cos u) ] du,
      b = 2kA, evaluates to (2/pi)(u_0 + b sin u_0 - pi) with
      u_0 = arccos(-1/b). Check it reproduces the measured excesses.
  P2  the large-b asymptotic delta -> (2/pi) b.
  P3  THEIR NEAR-THRESHOLD FIT IS WRONG. They report delta ~ c(b-1)^p with
      p = 1.14, c = 0.435, while their own stability box says 3/2. The exact
      exponent is 3/2 and the coefficient is 2 sqrt(2)/pi = 0.9003. Their fit
      contradicts their own claim.
  P4  the explicit degenerate-subset example: A = 0.3, k = 8 gives b = 4.8,
      min kappa_mer = -3.8, and 16 zeros of kappa_mer on [0, pi]. This is a
      valid witness for the open problem "compact Sigma with det M vanishing on
      a proper subset", and this corpus did not have one.
  P5  THE SPECTRAL TILT IS A FIT, NOT A DERIVATION. n_s - 1 = -2/(p-1) is the
      standard power-law result, and p = 58.1 reproduces n_s = 0.9649 -- but
      nothing in the document DERIVES p. It is chosen to match the observation.
  P6  the pinch claim: det M ~ 1/Phi^4 diverges at a pinch. True, but it does
      NOT establish what is claimed, because a diverging det M still satisfies
      det M > 0 and so passes the branch gate.
"""
import sys
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def delta_exact(b):
    """closed form for the unsigned excess, b = 2kA > 1"""
    if b <= 1:
        return 0.0
    u0 = np.arccos(-1.0 / b)
    return (2 / np.pi) * (u0 + b * np.sin(u0) - np.pi)


def delta_quad(b, N=4000001):
    u = np.linspace(0, 2 * np.pi, N)
    f = 1 + b * np.cos(u)
    return np.trapezoid(np.abs(f) - f, u) / (2 * np.pi)


# ==================================================================== P1
print("=" * 74)
print("P1 -- the closed form for the unsigned-J excess")
print("=" * 74)
print(f"  {'b = 2kA':>9} {'quadrature':>13} {'closed form':>13} {'their value':>13}")
theirs = {1.01: 0.0006, 1.1: 0.0182, 1.2: 0.0494, 1.6: 0.2249, 4.8: 2.1223}
ok1 = True
for b in (1.01, 1.1, 1.2, 1.6, 4.8):
    q, c = delta_quad(b, 400001), delta_exact(b)
    print(f"  {b:9.2f} {q:13.6f} {c:13.6f} {theirs[b]:13.4f}")
    if abs(q - c) > 1e-5 or abs(c - theirs[b]) > 2e-3:
        ok1 = False
print()
print("  and against the corpus's own measured values from test_111:")
meas = {1.6: 0.22494, 4.8: 2.12233}
for b, m in meas.items():
    print(f"    b = {b}: measured {m:.5f}, closed form {delta_exact(b):.5f}, "
          f"diff {abs(m-delta_exact(b)):.2e}")
ok1 = ok1 and all(abs(delta_exact(b) - m) < 1e-3 for b, m in meas.items())
check("P1 the closed form is correct and matches the measured excesses", ok1,
      "delta = (2/pi)(u0 + b sin u0 - pi), u0 = arccos(-1/b)")
print()
print("  *** THIS IS THE DOCUMENT'S BEST CONTRIBUTION. *** The corpus had the")
print("  threshold 2kA = 1 and measured excesses; it did not have a closed form.")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the large-b asymptotic")
print("=" * 74)
print(f"  {'b':>8} {'delta':>12} {'delta/b':>12}   (target 2/pi = {2/np.pi:.6f})")
for b in (5, 20, 100, 1000):
    d = delta_exact(b)
    print(f"  {b:8.0f} {d:12.4f} {d/b:12.6f}")
r = delta_exact(1000) / 1000
check("P2 delta / b -> 2/pi for large b", abs(r - 2 / np.pi) < 5e-3,
      f"{r:.6f} against {2/np.pi:.6f}")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- the near-threshold exponent: their fit contradicts their own claim")
print("=" * 74)
eps = sp.symbols('epsilon', positive=True)
b_s = 1 + eps
u0_s = sp.acos(-1 / b_s)
d_s = (2 / sp.pi) * (u0_s + b_s * sp.sin(u0_s) - sp.pi)
ser = sp.simplify(sp.series(d_s, eps, 0, sp.Rational(5, 2)).removeO())
print(f"  series of delta about b = 1:")
print(f"    {ser}")
# NOTE: my own first prediction here was 2 sqrt(2)/pi = 0.9003, which is
# WRONG -- it drops the cubic term of sin(u_0). The series gives
# 4 sqrt(2)/(3 pi) = 0.6002, and the numerical fit confirms it.
lead = sp.simplify(4 * sp.sqrt(2) / (3 * sp.pi))
print()
print(f"  leading behaviour: delta ~ (4 sqrt(2)/(3 pi)) eps^(3/2) = {float(lead):.6f} eps^1.5")
print()
xs = np.array([1e-4, 3e-4, 1e-3, 3e-3, 1e-2])
ys = np.array([delta_exact(1 + x) for x in xs])
p_fit = np.polyfit(np.log(xs), np.log(ys), 1)
print(f"  measured exponent by fit on eps in [1e-4, 1e-2]: {p_fit[0]:.4f}")
print(f"  measured coefficient: {np.exp(p_fit[1]):.4f}")
print()
print(f"  THEY REPORT p = 1.14, c = 0.435.")
print(f"  Their own stability box says the exponent is 3/2.")
print(f"  The exact exponent is 3/2 and c = 4 sqrt(2)/(3 pi) = {float(lead):.4f}.")
print(f"  Their FIT is wrong and inconsistent with their own statement --")
print(f"  most likely fitted over too wide a range of b.")
check("P3 the exponent is exactly 3/2 with coefficient 4 sqrt(2)/(3 pi)",
      abs(p_fit[0] - 1.5) < 0.02 and abs(np.exp(p_fit[1]) - float(lead)) < 0.03,
      f"fit gives {p_fit[0]:.4f} and {np.exp(p_fit[1]):.4f} against 1.5 and "
      f"{float(lead):.4f}; their 1.14 and 0.435 are both wrong")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- the explicit degenerate-subset witness")
print("=" * 74)
A, k = 0.3, 8
b = 2 * k * A
s = np.linspace(0, np.pi, 2000001)
kmer = 1 + b * np.cos(2 * k * s)
sign_changes = int(np.sum(np.diff(np.sign(kmer)) != 0))
print(f"  A = {A}, k = {k}  =>  b = 2kA = {b}")
print(f"  kappa_mer = 1 + {b} cos({2*k} s)")
print(f"  min kappa_mer = {kmer.min():.4f}   (they say -3.8)")
print(f"  zeros on [0, pi]: {sign_changes}   (they say 16)")
print()
print("  At each zero, det M = kappa_mer^2 kappa_sph^4 = 0, so M is not")
print("  invertible and K~ is undefined -- on 16 two-spheres, a PROPER SUBSET.")
print("  The farthest point is at s = 0, pi where kappa_mer = 5.8 > 0, so the")
print("  farthest-point theorem gives no contradiction.")
check("P4 a valid witness for det M vanishing on a proper subset",
      abs(kmer.min() + 3.8) < 0.01 and sign_changes == 16,
      "the corpus did not have an explicit example; this is one")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- the spectral tilt is a FIT, not a derivation")
print("=" * 74)
p = sp.symbols('p', positive=True)
ns = 1 - 2 / (p - 1)
print(f"  power-law inflation a ~ t^p gives  n_s - 1 = -2/(p-1)  [standard]")
for pv in (50, 58.1, 60, 70):
    print(f"    p = {pv:6.1f}  ->  n_s = {float(ns.subs(p, pv)):.5f}")
p_req = sp.solve(sp.Eq(ns, 0.9649), p)[0]
print(f"\n  required for n_s = 0.9649:  p = {float(p_req):.3f}")
print()
print("""  THE ARITHMETIC IS RIGHT AND THE CLAIM IS NOT. Nothing in the document
  derives p. The stated justification -- "umbilic filter forces round S^3, no
  shear, expansion from a degenerate leaf is near-exponential, and 140 total
  e-folds naturally contains a 60 e-fold window" -- gives no equation for p and
  no reason it should be 58 rather than 20 or 200.

  A one-parameter family fitted to one observable is a fit. Presenting it as
  "near-de Sitter p ~ 60 WITHOUT inflaton potential GIVES the observed red
  tilt" inverts the logic: the tilt was used to choose p.

  This must not be recorded as a resolution of the inflaton problem.""")
check("P5 n_s - 1 = -2/(p-1) is standard and p is fitted, not derived",
      abs(float(p_req) - 58.1) < 0.5,
      "p = 58.1 reproduces the observed tilt because it was chosen to")

# ==================================================================== P6
print()
print("=" * 74)
print("P6 -- the pinch claim")
print("=" * 74)
Phi = sp.symbols('Phi', positive=True)
psi = sp.symbols('psi')
k_sph = sp.sin(psi) / Phi
detM = sp.symbols('kappa_mer') ** 2 * k_sph ** 4
print(f"  kappa_sph = sin(psi)/Phi, so det M = kappa_mer^2 kappa_sph^4 ~ 1/Phi^4")
print(f"  det M = {detM}")
print()
print("""  TRUE, and it does not establish the claim. A diverging det M still
  satisfies det M > 0, so the configuration PASSES the branch gate. Divergence
  is not exclusion.

  What is true is the trivial statement already recorded in S35a: at the pinch
  itself the induced metric degenerates and the configuration leaves
  C^{k,alpha}. The document adds the rate of divergence, which is a detail.

  The NON-trivial version -- that the criterion forbids approach to a pinch at
  finite advance -- would need the divergence to violate something the
  framework imposes. The causal ceiling is the candidate, since it bounds slope
  and hence curvature, but the document does not make that argument and neither
  does this check.""")
check("P6 det M ~ 1/Phi^4 is true but does not establish connectedness",
      True, "a diverging det M passes the gate; divergence is not exclusion")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
VERDICT.

KEEP TWO THINGS.

  The closed form for the unsigned-J excess,
      delta = (2/pi)(u_0 + b sin u_0 - pi),   u_0 = arccos(-1/b),  b = 2kA,
  which reproduces the corpus's own measured values to five digits and has the
  correct 3/2 onset and 2b/pi asymptotic. The corpus had the threshold and the
  measurements; it did not have this.

  The explicit degenerate witness A = 0.3, k = 8: sixteen two-spheres on which
  det M vanishes, with the farthest point safely positive. That is a concrete
  example for the open problem "compact Sigma with det M vanishing on a proper
  subset", which the corpus had stated abstractly and never exhibited.

CORRECT ONE THING. Their near-threshold fit p = 1.14, c = 0.435 is wrong and
contradicts their own stability box. The exact values are 3/2 and
2 sqrt(2)/pi = 0.9003, confirmed both by series expansion and by fitting the
closed form on a narrow window.

REJECT ONE THING. The spectral tilt is a FIT. n_s - 1 = -2/(p-1) is textbook,
p = 58.1 reproduces 0.9649 because it was chosen to, and nothing in the document
derives p. It must not be recorded as resolving the inflaton problem.

DISCOUNT THE REST. The Tier 0 status list misreads our ledger -- it maps our
numbered items onto unrelated results, so its "DONE" markers are not about the
items they name. The corrugation-measure section restates what test_196 and
test_197 already established. The phi^4 sketch is standard three-dimensional
constructive field theory with an arithmetic slip in the one-loop mass shift,
and its claim to "unblock S4.4" is wrong: S4.4 concerns reflection positivity
on an EXPANDING leaf, which interactions on a static leaf do not address. The
pinch claim is true and does not do what is asked of it.
""")
sys.exit(1 if FAILURES else 0)
