"""test_688: the d-leg shared-label rate, the complete-graph tensor ladder d^2/4, and its crossing with the
conformal Fisher ladder d^2/(d+1) at d = 3 (derivation §69.3; ledger rows 130, 184, 195).

Put d sites at the tips of a star with arms a_1, ..., a_d (pairwise distances a_i + a_j). The sharp lower bound on
the price per bit of a label shared by all d sites is Zhou's quadratic mass (Zhou, arXiv:2611.38525), attained by
one compatible system on every real tree (Grenfell, Hexagon 2612.03435):
    Q_d*(a) = max over the simplex of 2 sum_{i,j} p_i p_j d_ij = max_p 4 sum_i a_i p_i (1 - p_i).
OpenAI's tripod rate D_* = L - R_eff (L = sum a_i, R_eff = (sum 1/a_i)^{-1}) is its d = 3 case.

Registered checks (all must PASS):
  P1  On 120 random arm vectors (d = 2..6), Q_d* from the exact active-set solution equals a numerical maximum
      over the simplex to 1e-6.
  P2  Where every a_i > (d - 2) R_eff, the maximiser is p_i = 1/2 - (d - 2) R_eff/(2 a_i) and
      Q_d* = L - (d - 2)^2 R_eff (symbolically in d at equal arms, numerically on the random vectors).
  P3  d = 3: Q_3* = L - R_eff on every positive arm vector (a_i > R_eff always holds), OpenAI's tripod rate.
  P4  d = 2: Q_2* = L, the wire's length. d >= 4: Q_d* < L - R_eff on every sampled vector, so L - R_eff is not
      the d-leg rate there.
  P5  Drop-out: at a = (1, 1, 1, 1/10), a_4 <= 2 R_eff, the fourth arm leaves the active set and Q_4*(a) equals
      the three-arm value 8/3.
  P6  Equal arms: the complete-graph wires d(d - 1) over Q_d* = 4(1 - 1/d) give d^2/4 (Zhou; Pokutta, Lemmata
      2611.00022), and over L - R_eff = d - 1/d give d^2/(d + 1), the conformal Fisher ladder [M5], exactly for
      d = 2..12.
  P7  The ladders cross only at d = 3: d^2/4 = d^2/(d+1) iff d = 3 (exact over d = 2..10^4), where both are 9/4.
Controls (must detect the planted error):
  C1  The resistor formula L - R_eff in place of Q_d* fails P6's d^2/4 at d = 4.
  C2  A wrong interior coefficient, L - (d - 2) R_eff, fails P2 at d = 5.
"""
import sys
import itertools
import numpy as np
import sympy as sp
from scipy.optimize import minimize

results = []
def check(name, cond, detail=""):
    results.append(bool(cond))
    print(("[PASS] " if cond else "[FAIL] ") + name + (("  (" + detail + ")") if detail else ""))

def q_exact(a):
    """Max of 4 sum a_i p_i (1 - p_i) over the simplex: concave, so the max is the best interior KKT point of
    some active set (the inactive arms at p_i = 0)."""
    d = len(a); best = -np.inf
    for k in range(1, d + 1):
        for S in itertools.combinations(range(d), k):
            aS = np.array([a[i] for i in S]); R = 1.0/np.sum(1.0/aS)
            p = 0.5 - (len(S) - 2)*R/(2*aS)
            if np.all(p >= -1e-14):
                best = max(best, 4*np.sum(aS*p*(1 - p)))
    return best

def q_numeric(a):
    d = len(a)
    f = lambda x: -4*np.sum(a*(np.exp(x)/np.exp(x).sum())*(1 - np.exp(x)/np.exp(x).sum()))
    return max(-minimize(f, np.random.default_rng(s).normal(size=d), method="BFGS").fun for s in range(10))

rng = np.random.default_rng(688)
vecs = [rng.uniform(0.2, 2.5, size=d) for d in (2, 3, 4, 5, 6) for _ in range(24)]

# P1
dev = max(abs(q_exact(a) - q_numeric(a)) for a in vecs)
check("P1 Q_d* (active sets) = numerical simplex maximum", dev < 1e-6, f"max deviation {dev:.2e}")

# P2
ok2 = True
for a in vecs:
    d = len(a); L = a.sum(); R = 1/np.sum(1/a)
    if np.all(a > (d - 2)*R):
        ok2 &= abs(q_exact(a) - (L - (d - 2)**2*R)) < 1e-10
dd = sp.Symbol('d', positive=True); u = sp.Symbol('u', positive=True)
# equal arms u: R = u/d, p_i = 1/2 - (d-2)/(2d), Q = 4 d u p(1-p)
p_eq = sp.Rational(1, 2) - (dd - 2)/(2*dd)
sym_ok = sp.simplify(4*dd*u*p_eq*(1 - p_eq) - (dd*u - (dd - 2)**2*u/dd)) == 0
check("P2 interior: Q_d* = L - (d-2)^2 R_eff (random vectors; symbolic at equal arms)", ok2 and sym_ok)

# P3
v3 = [a for a in vecs if len(a) == 3]
ok3 = all(np.all(a > 1/np.sum(1/a)) and abs(q_exact(a) - (a.sum() - 1/np.sum(1/a))) < 1e-10 for a in v3)
check("P3 d = 3: Q_3* = L - R_eff on every arm vector (OpenAI's tripod rate)", ok3)

# P4
ok4a = all(abs(q_exact(a) - a.sum()) < 1e-12 for a in vecs if len(a) == 2)
ok4b = all(q_exact(a) < a.sum() - 1/np.sum(1/a) - 1e-12 for a in vecs if len(a) >= 4)
check("P4 d = 2: Q_2* = L; d >= 4: Q_d* < L - R_eff", ok4a and ok4b)

# P5
a = np.array([1, 1, 1, 0.1]); R = 1/np.sum(1/a)
check("P5 drop-out at (1, 1, 1, 1/10): Q_4* = 8/3, the three-arm value", a[3] <= 2*R and abs(q_exact(a) - 8/3) < 1e-12,
      f"2 R_eff = {2*R:.4f}, Q_4* = {q_exact(a):.6f}")

# P6
ok6 = True
for d in range(2, 13):
    e = np.ones(d)
    ok6 &= abs(d*(d - 1)/q_exact(e) - d*d/4) < 1e-12
    ok6 &= sp.Rational(d*(d - 1))/(sp.Rational(d) - sp.Rational(1, d)) == sp.Rational(d*d, d + 1)
check("P6 equal arms: wires/Q_d* = d^2/4, wires/(L - R_eff) = d^2/(d+1), d = 2..12", ok6)

# P7
cross = [d for d in range(2, 10001) if d*d*(d + 1) == 4*d*d]
check("P7 d^2/4 = d^2/(d+1) only at d = 3, value 9/4", cross == [3] and sp.Rational(9, 4) == sp.Rational(9, 3 + 1)*1)

# Controls
e4 = np.ones(4); L4 = 4.0; R4 = 1/4
check("C1 control: the resistor formula misses d^2/4 at d = 4", abs(12/(L4 - R4) - 4) > 0.1, f"12/(L-R) = {12/(L4-R4):.4f}")
a5 = rng.uniform(1.0, 2.0, size=5); R5 = 1/np.sum(1/a5)
check("C2 control: L - (d-2) R_eff fails at d = 5", abs(q_exact(a5) - (a5.sum() - 3*R5)) > 1e-3)

print(f"{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
