#!/usr/bin/env python3
"""
test_300 -- WHY THE PHOTON HAS NO CLOCK: u_w = 0 FROM CONFORMAL INVARIANCE ON THE STACK

Write-up: KS_extensions_writeup_oct26.md, G8. Canon: §2 (the four-speed budget, Corollaries
2.2-2.3, 2.5), Prop 4a.2 and §4a.2 (conformal fields see the static cylinder; a mass breaks the
weight), Remark 34j.7 (modes continue to energy = momentum), §38 (Spin(4) = SU(2) x SU(2)).

QUESTION (Jay, 16 October). Does the split work for a massless photon? Why can it not spend any of
its budget on the advance?

FRAMING. E4 has no time. The leaf is the E4 object; the advance is the normal; OS turns the
advance into time. Statements are labelled [E4], [OS] or [M].

PRE-REGISTERED:
  P1 [OS] the budget is the mass shell. For a wave packet with dispersion omega = sqrt(k^2 + mu^2)
          the group velocity u_perp = d omega/dk and the clock rate u_w = mu/omega satisfy
          u_w^2 + u_perp^2 = 1 identically; mu -> 0 gives u_w = 0, u_perp = 1.
  P2 [E4] under g -> Omega^2 g the Hodge star on k-forms in n dimensions scales as Omega^(n-2k),
          computed for random metrics: in n = 4 it is unchanged on 2-forms and scales as Omega^2 on
          1-forms; in n = 3 and n = 5 it is not scale-blind on 2-forms. Only the 4D field strength
          is blind to scale.
  P3 [E4] on the cylinder R x S^3 (flat E4 = e^(2 sigma)(d sigma^2 + gamma), r = e^sigma), the
          left-invariant form sigma_3 on the unit S^3 is a curl eigenform, *d sigma_3 = kappa
          sigma_3 with |kappa| = 2 = n + 1 at the first level, and the right-invariant form has
          the opposite sign. The Euclidean mode A = exp(-omega sigma) sigma_3 solves Maxwell on the
          cylinder exactly when omega^2 = kappa^2: it falls off along the advance at exactly its
          curl eigenvalue.
  P4 [E4] the Maxwell density F^*F is the same for flat E4 and the cylinder; the Proca density
          A^*A differs by e^(2 sigma). A mass makes the measure depend on the advance; a massless
          vector does not.
  P5 [E4/OS] the two decaying modes built on the left- and right-invariant forms have self-dual
          and anti-self-dual field strength, one each: after OS, the photon's two helicities are
          the two SU(2) factors of the leaf's SO(4).
"""
import sys
import itertools
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------- P1
print("P1  the budget is the mass shell")
k, mu = sp.symbols('k mu', positive=True)
om = sp.sqrt(k**2 + mu**2)
u_perp = sp.diff(om, k)
u_w = mu / om
check("u_w^2 + u_perp^2 = 1 for omega = sqrt(k^2 + mu^2)", sp.simplify(u_w**2 + u_perp**2 - 1) == 0)
check("massless: u_w = 0 and u_perp = 1", sp.limit(u_w, mu, 0) == 0 and sp.limit(u_perp, mu, 0) == 1)

# ---------------------------------------------------------------- P2
print("P2  which Hodge star is blind to scale")


def hodge(form, g, kdeg):
    import math
    n = g.shape[0]
    gi = np.linalg.inv(g)
    sq = np.sqrt(abs(np.linalg.det(g)))
    up = form
    for ax in range(kdeg):
        up = np.moveaxis(np.tensordot(gi, up, axes=([1], [ax])), 0, ax)
    out = np.zeros([n] * (n - kdeg))
    for perm in itertools.permutations(range(n)):
        sgn = round(np.linalg.det(np.eye(n)[list(perm)]))
        out[perm[kdeg:]] += sgn * up[perm[:kdeg]] * sq / math.factorial(kdeg)
    return out


def rand_form(n, kdeg, rng):
    f = np.zeros([n] * kdeg)
    for idx in itertools.combinations(range(n), kdeg):
        v = rng.normal()
        for perm in itertools.permutations(range(kdeg)):
            sgn = round(np.linalg.det(np.eye(kdeg)[list(perm)]))
            f[tuple(idx[p] for p in perm)] = sgn * v
    return f


rng = np.random.default_rng(300)
ok2 = True
details = []
for n, kdeg in [(4, 2), (4, 1), (3, 2), (5, 2), (3, 1)]:
    Mx = rng.normal(size=(n, n))
    g = Mx @ Mx.T + n * np.eye(n)
    Om = 1.7
    f = rand_form(n, kdeg, rng)
    s1, s2 = hodge(f, g, kdeg), hodge(f, Om**2 * g, kdeg)
    ratio = np.sum(s2 * s1) / np.sum(s1 * s1)
    expected = Om**(n - 2 * kdeg)
    ok2 &= np.isclose(ratio, expected) and np.allclose(s2, expected * s1)
    details.append(f"n={n},k={kdeg}: {ratio:.4f} (Omega^{n-2*kdeg} = {expected:.4f})")
check("Hodge star scales as Omega^(n-2k); unchanged only for 2-forms in n = 4", ok2, "; ".join(details))

# ---------------------------------------------------------------- P3-P5 symbolic geometry on the cylinder
th, ph, ps, sg, w = sp.symbols('theta phi psi sigma omega', real=True)
X3 = [th, ph, ps]
X4 = [sg, th, ph, ps]
g3 = sp.Rational(1, 4) * sp.Matrix([[1, 0, 0], [0, 1, sp.cos(th)], [0, sp.cos(th), 1]])   # unit S^3, Euler angles
g4 = sp.diag(1, 1, 1, 1)
g4[1:, 1:] = g3
sq3 = sp.sin(th) / 8          # sqrt(det g3) on 0 < theta < pi
sq4 = sq3


def d1(A, X):
    n = len(X)
    return sp.Matrix(n, n, lambda i, j: sp.diff(A[j], X[i]) - sp.diff(A[i], X[j]))


def star2_in3(F, g, sq):   # (*F)_i = 1/2 sqrt g eps_{jki} F^{jk}
    gi = g.inv()
    Fu = gi * F * gi.T
    return [sp.simplify(sum(sq * sp.LeviCivita(j, kk, i) * Fu[j, kk] for j in range(3) for kk in range(3)) / 2) for i in range(3)]


def star2_in4(F, g, sq):   # (*F)_{rl} = 1/2 sqrt g eps_{mnrl} F^{mn}
    gi = g.inv()
    Fu = gi * F * gi.T
    return sp.Matrix(4, 4, lambda r, l: sp.simplify(sum(sq * sp.LeviCivita(m, nn, r, l) * Fu[m, nn]
                                                         for m in range(4) for nn in range(4)) / 2))


sigL = [0, sp.cos(th) / 2, sp.Rational(1, 2)]       # sigma_3 = (d psi + cos theta d phi)/2, left-invariant
sigR = [0, sp.Rational(1, 2), sp.cos(th) / 2]       # (d phi + cos theta d psi)/2, right-invariant

print("P3  curl eigenforms on the leaf, and Maxwell on the cylinder")
kap = {}
for name, a in (("left", sigL), ("right", sigR)):
    sd = star2_in3(d1(a, X3), g3, sq3)
    ratios = [sp.simplify(sd[i] / a[i]) for i in range(3) if a[i] != 0]
    kap[name] = ratios[0] if all(sp.simplify(r - ratios[0]) == 0 for r in ratios) else None
check("*d sigma_3 = kappa sigma_3 with |kappa| = 2 = n + 1 (left- and right-invariant forms)",
      kap['left'] is not None and kap['right'] is not None and abs(kap['left']) == 2 and abs(kap['right']) == 2,
      f"kappa_left = {kap['left']}, kappa_right = {kap['right']}")
check("the two have opposite signs", kap['left'] == -kap['right'])

ok3 = True
for name, a in (("left", sigL), ("right", sigR)):
    A = [0] + [sp.exp(-w * sg) * ai for ai in a]
    F = d1(A, X4)
    gi = g4.inv()
    Fu = gi * F * gi.T
    J = [sp.simplify(sum(sp.diff(sq4 * Fu[m, nn], X4[m]) for m in range(4))) for nn in range(4)]
    nz = [j for j in J if j != 0]
    sol = sp.solve(nz[0], w) if nz else []
    ok3 &= bool(nz) and set(sol) == {-2, 2} and all(sp.simplify(j.subs(w, 2)) == 0 for j in nz)
    print(f"      {name}: Maxwell on the cylinder requires omega in {sol}")
check("A = exp(-omega sigma) sigma_3 solves Maxwell on the cylinder iff omega^2 = kappa^2 = 4", ok3)

# ---------------------------------------------------------------- P4
print("P4  Maxwell is blind to the advance; a mass is not")
gflat = sp.exp(2 * sg) * g4
sqf = sp.exp(4 * sg) * sq4
A = [0] + [sp.exp(-2 * sg) * ai for ai in sigL]
F = d1(A, X4)


def dens2(F, g, sq):   # F_{mn} F^{mn} sqrt g
    gi = g.inv()
    return sp.simplify(sum((gi * F * gi.T)[m, nn] * F[m, nn] for m in range(4) for nn in range(4)) * sq)


def dens1(A, g, sq):
    gi = g.inv()
    return sp.simplify(sum(gi[m, nn] * A[m] * A[nn] for m in range(4) for nn in range(4)) * sq)


r_max = sp.simplify(dens2(F, gflat, sqf) / dens2(F, g4, sq4))
r_pro = sp.simplify(dens1(A, gflat, sqf) / dens1(A, g4, sq4))
check("Maxwell density: flat E4 / cylinder = 1", r_max == 1, str(r_max))
check("Proca density: flat E4 / cylinder = e^(2 sigma), so a mass knows the leaf", sp.simplify(r_pro - sp.exp(2 * sg)) == 0, str(r_pro))

# ---------------------------------------------------------------- P5
print("P5  the two helicities are the two SU(2)s")
sd_sign = {}
for name, a in (("left", sigL), ("right", sigR)):
    A = [0] + [sp.exp(-2 * sg) * ai for ai in a]
    F = d1(A, X4)
    sF = star2_in4(F, g4, sq4)
    if sp.simplify(sF - F) == sp.zeros(4):
        sd_sign[name] = +1
    elif sp.simplify(sF + F) == sp.zeros(4):
        sd_sign[name] = -1
    else:
        sd_sign[name] = 0
    print(f"      {name}-invariant decaying mode: *F = {'+' if sd_sign[name] > 0 else '-' if sd_sign[name] < 0 else '?'}F")
check("one mode is self-dual and the other anti-self-dual", sorted(sd_sign.values()) == [-1, 1])

print()
print(f"test_300: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
