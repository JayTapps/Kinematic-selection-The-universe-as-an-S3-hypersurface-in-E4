"""test_666 -- nonnegative scalar curvature makes the realizability symbol TT-injective everywhere on det M > 0.

Derivation §88.2; ledger row 172. From Gemini's independent-route draft, Part I.4 (rh/gemini_nov26, 17 November),
gated by Fable's x18 I.4 as a random search; here proved symbolically and applied to static leaves.

Setting (§88.2): the symbol is TT-injective at xi iff xi^T T_1 xi != 0, T_1 = sigma_1 g - K, so the TT slice serves
exactly where T_1 is definite; with k1 <= k2 <= k3 that is where k1 + k2 and k2 + k3 share a sign. By Gauss,
R = 2 sigma_2(K). On {det M > 0}, det K != 0; T_1(-K) = -T_1(K), so take det K > 0.

Claims registered before the run:
 P1. (symbolic) If det K > 0 and K > 0, T_1 > 0. If det K > 0 and K has a negative eigenvalue, K = diag(-a, -b, c)
     with a, b, c > 0, and sigma_2 = ab - c(a + b) >= 0 gives c <= ab/(a + b) < min(a, b), so T_1's eigenvalues
     c - b, c - a, -(a + b) are all negative. So R >= 0 on {det M > 0} makes T_1 definite.
 P2. (random search, 2e5 draws) no K with det K != 0, sigma_2 >= 0 and T_1 indefinite.
 P3. The exact condition on the indefinite branch is c < min(a, b), weaker than R >= 0: diag(-3, -2, 1.5) has R < 0
     and T_1 definite; §88.2's diag(2, 3, -3) has R = -18 and T_1 indefinite (controls).
 P4. Static spherical leaves (time-symmetric, R = 16 pi G rho): M = diag(Q, P, P), K~ = cof(M)/sqrt(det M) has
     eigenvalues (|P|/sqrt Q, sqrt Q sgn P, sqrt Q sgn P). On the Schwarzschild exterior (rho = 0), the Plummer leaf at
     every radius off its seam, and a uniform ball inside and outside, T_1 is definite wherever det M > 0, the funnels
     (P < 0) included.

Exits 0 if every check passes, 1 otherwise.
"""
import random
import sys

import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


def T1_eigs(k):
    s1 = sum(k)
    return [s1 - v for v in k]


def definite(ev):
    return all(v > 0 for v in ev) or all(v < 0 for v in ev)


# P1
a, b, c = sp.symbols('a b c', positive=True)
s2 = a*b - c*(a + b)
cmax = a*b/(a + b)
okP1 = sp.simplify(s2.subs(c, cmax)) == 0                      # sigma_2 >= 0 <=> c <= ab/(a+b)
okP1 &= sp.simplify(cmax - b + b**2/(a + b)) == 0               # c - b <= -b^2/(a+b) < 0
okP1 &= sp.simplify(cmax - a + a**2/(a + b)) == 0               # c - a <= -a^2/(a+b) < 0
okP1 &= sp.simplify(sp.Matrix(T1_eigs([-a, -b, c])) - sp.Matrix([c - b, c - a, -a - b])) == sp.zeros(3, 1)
k1, k2, k3 = sp.symbols('k1 k2 k3', positive=True)
okP1 &= all(sp.simplify(e - s) == 0 for e, s in zip(T1_eigs([k1, k2, k3]), [k2 + k3, k1 + k3, k1 + k2]))
gate("P1 det K > 0 and sigma_2 >= 0 force T_1 definite (both branches, symbolic)", okP1)

# P2
random.seed(5)
bad = 0
for _ in range(200000):
    k = [random.uniform(-3, 3) for _ in range(3)]
    if k[0]*k[1]*k[2] != 0 and k[0]*k[1] + k[0]*k[2] + k[1]*k[2] >= 0 and not definite(T1_eigs(k)):
        bad += 1
gate("P2 no counterexample in 2e5 random shape operators", bad == 0)

# P3
kA = [-3, -2, 1.5]
kB = [2, 3, -3]
s2A = kA[0]*kA[1] + kA[0]*kA[2] + kA[1]*kA[2]
s2B = kB[0]*kB[1] + kB[0]*kB[2] + kB[1]*kB[2]
print(f"      diag(-3,-2,1.5): R = {2*s2A}, T_1 = {T1_eigs(kA)};  diag(2,3,-3): R = {2*s2B}, T_1 = {T1_eigs(kB)}")
gate("P3 controls: R < 0 with T_1 definite (the exact condition c < min(a,b) is weaker); §88.2's diag(2,3,-3) not",
     s2A < 0 and definite(T1_eigs(kA)) and s2B < 0 and not definite(T1_eigs(kB)))

# P4
r = sp.symbols('r', positive=True)


def check_profile(mfun, radii, name):
    m_ = mfun
    Q = 2*m_/r**3
    P = sp.diff(m_, r)/r**2 - m_/r**3
    R = 4*sp.diff(m_, r)/r**2
    good = True
    for rv in radii:
        Qv, Pv, Rv = (float(e.subs(r, rv)) for e in (Q, P, R))
        if Qv <= 0 or abs(Pv) < 1e-12:
            continue
        K = [abs(Pv)/Qv**0.5, Qv**0.5*(1 if Pv > 0 else -1), Qv**0.5*(1 if Pv > 0 else -1)]
        s2 = K[0]*K[1] + K[0]*K[2] + K[1]*K[2]
        good &= abs(2*s2 - Rv) < 1e-9*max(1, abs(Rv)) and Rv >= -1e-12 and definite(T1_eigs(K))
    print(f"      {name}: checked at {len(radii)} radii, R = 2 sigma_2(K~) and T_1 definite: {good}")
    return good


radii = [0.05*i for i in range(1, 200)]
okP4 = check_profile(sp.Integer(1) + 0*r, [3 + 0.1*i for i in range(100)], "Schwarzschild exterior")
okP4 &= check_profile(sp.Rational(1, 100)*r**3/(r**2 + 1)**sp.Rational(3, 2), radii, "Plummer, m = 0.01, lambda = 1")
Rb = 5
mball = sp.Piecewise((sp.Rational(1, 50)*(r/Rb)**3, r < Rb), (sp.Rational(1, 50), True))
okP4 &= check_profile(mball, [0.1*i for i in range(1, 100)], "uniform ball, m = 0.02, radius 5")
gate("P4 static leaves with rho >= 0: T_1 definite wherever det M > 0, funnels included", okP4)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
