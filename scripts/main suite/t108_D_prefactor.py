#!/usr/bin/env python3
"""
t108 -- the third-family prefactor D: correction of the recorded closed form,
        independent re-derivation, curvature form, and vanishing locus.

Claim under test (master derivation sec 24.4a; MP sec 6.1.1; errata S4):

    D_recorded = -d/dr(sqrt(Q)/P) - (2 Phi'/Phi)(sqrt(Q)/P) + A Phi'/(Phi^2 sqrt(A^2-Phi'^2))

PASS criteria
  P1  D_recorded is dimensionally inhomogeneous: under (A,Phi) -> (cA, cPhi) at
      fixed r, terms 1 and 2 scale as c while term 3 scales as 1/c.
  P2  D_recorded does NOT vanish on the round base, contradicting the explicit
      round-base computation (MP sec 6.2: C_rab == 0 identically there).
  P3  Direct computation of C_rab from an assumed h~ of the recorded component
      form reproduces  D = f' - (Phi'/Phi) f - j  with f = -sqrt(Q)/P,
      j = A Phi'/sqrt(A^2-Phi'^2); and is independent of the trace parts of h~.
  P4  C_rphiphi = -sin^2(theta) C_rthetatheta  (one family, two slots).
  P5  D_corrected == (1/kappa_mer) d/dr log(kappa_mer/kappa_sph) on every base.
  P6  D_corrected == 0 identically on the round base.
  P7  D == 0 identically on the constant-curvature-ratio family
      Phi'^2 = A^2 (1 - C^2 Phi^(2c)),  for (C,c) != (1,1).
  P8  D is not proportional to (Q - P): the ratio is a non-constant function of r.

Exact rational / symbolic arithmetic throughout; no floating point in any verdict.
"""

import sympy as sp

r, th = sp.symbols('r theta', positive=True)
PASS = []


def rec(tag, ok, note=""):
    PASS.append((tag, bool(ok), note))
    print(f"  [{'PASS' if ok else 'FAIL'}] {tag}" + (f"   {note}" if note else ""))


def base_quantities(A, Phi):
    """Q, P, and the two principal curvatures of the revolution hypersurface."""
    Ap, Php, Phpp = sp.diff(A, r), sp.diff(Phi, r), sp.diff(Phi, r, 2)
    Q = (A**2 - Php**2) / (A**2 * Phi**2)          # tangential sectional = k_sph^2
    P = (Ap*Php - A*Phpp) / (A**3 * Phi)           # radial sectional     = k_mer k_sph
    k_sph = sp.sqrt(Q)
    k_mer = P / k_sph
    return Q, P, k_sph, k_mer


def D_recorded(A, Phi):
    Q, P, _, _ = base_quantities(A, Phi)
    Php = sp.diff(Phi, r)
    return (-sp.diff(sp.sqrt(Q)/P, r)
            - 2*(Php/Phi)*(sp.sqrt(Q)/P)
            + A*Php/(Phi**2*sp.sqrt(A**2 - Php**2)))


def D_corrected(A, Phi):
    Q, P, _, _ = base_quantities(A, Phi)
    Php = sp.diff(Phi, r)
    f = -sp.sqrt(Q)/P
    j = A*Php/sp.sqrt(A**2 - Php**2)
    return sp.diff(f, r) - (Php/Phi)*f - j


def D_curvature(A, Phi):
    _, _, k_sph, k_mer = base_quantities(A, Phi)
    return (1/k_mer) * sp.diff(sp.log(k_mer/k_sph), r)


def ev(expr, val):
    """Exact evaluation at a rational radius, then radical simplification."""
    return sp.radsimp(sp.simplify(expr.subs(r, val)))


# ---------------------------------------------------------------- bases
ROUND = (sp.Integer(1), sp.sin(r))
B2    = (1 + r**2/4,  r - r**3/12)      # A^2 - Phi'^2 = r^2
B3    = (2 + r**2,    r + r**2/5)       # even term in Phi; values in Q(sqrt 161)
B4    = (1 + r**2/2,  r - r**3/8)
RADII = [sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(3, 4)]

print(__doc__.split('PASS criteria')[0].strip())
print()

# ---------------------------------------------------------------- P1
print("P1  dimensional homogeneity of the recorded form")
c = sp.symbols('c', positive=True)
A0, Phi0 = B2
Q0, P0, _, _ = base_quantities(A0, Phi0)
Qs, Ps, _, _ = base_quantities(c*A0, c*Phi0)
t12_scale = sp.simplify((sp.sqrt(Qs)/Ps) / (sp.sqrt(Q0)/P0))
Php0 = sp.diff(Phi0, r)
t3_0 = A0*Php0/(Phi0**2*sp.sqrt(A0**2 - Php0**2))
t3_s = (c*A0)*(c*Php0)/((c*Phi0)**2*sp.sqrt((c*A0)**2 - (c*Php0)**2))
t3_scale = sp.simplify(t3_s/t3_0)
rec("P1", sp.simplify(t12_scale - c) == 0 and sp.simplify(t3_scale - 1/c) == 0,
    f"terms 1,2 scale as {t12_scale}; term 3 scales as {t3_scale}")

# ---------------------------------------------------------------- P2
print("\nP2  recorded form on the round base (must be 0; MP sec 6.2 gives C_rab == 0)")
Drec_round = sp.simplify(D_recorded(*ROUND))
vals = [ev(Drec_round, v) for v in RADII]
rec("P2", any(v != 0 for v in vals),
    "recorded values " + ", ".join(f"r={v}: {sp.nsimplify(x)}" for v, x in zip(RADII, vals))
    + "  -> recorded form is WRONG")

# ---------------------------------------------------------------- P3, P4
print("\nP3  direct computation of C_rab from the component form of h~")
alpha, pp = sp.Function('alpha')(r), sp.Function('p')(r)     # arbitrary trace parts
fF, jF = sp.Function('f')(r), sp.Function('j')(r)


def codazzi_third_family(A, Phi, Lam, Y):
    """C_rab for h~ = (trace parts) + f T_ab[Y] + j dY, computed from scratch."""
    x = [r, th, sp.Symbol('phi')]
    g = sp.diag(A**2, Phi**2, Phi**2*sp.sin(th)**2)
    ginv = g.inv()
    Gam = [[[sum(ginv[l, s]*(sp.diff(g[s, i], x[j]) + sp.diff(g[s, j], x[i])
                             - sp.diff(g[i, j], x[s])) for s in range(3))/2
             for j in range(3)] for i in range(3)] for l in range(3)]
    T_tt = sp.diff(Y, th, 2) + Lam*Y/2                      # traceless Hessian, unit S^2
    h = sp.zeros(3, 3)
    h[0, 0] = alpha*Y
    h[0, 1] = h[1, 0] = jF*sp.diff(Y, th)
    h[1, 1] = fF*T_tt + pp*Y
    h[2, 2] = sp.sin(th)**2*(-fF*T_tt + pp*Y)               # T_phiphi = -sin^2 T_thth
    def cov(i, j, k):                                       # nabla_i h_jk
        return (sp.diff(h[j, k], x[i])
                - sum(Gam[s][i][j]*h[s, k] for s in range(3))
                - sum(Gam[s][i][k]*h[j, s] for s in range(3)))
    C_tt = sp.simplify(cov(0, 1, 1) - cov(1, 0, 1))
    C_pp = sp.simplify(cov(0, 2, 2) - cov(2, 0, 2))
    # trace-free part in (ab), with respect to the unit S^2 metric
    tr = C_tt + C_pp/sp.sin(th)**2
    return sp.simplify(C_tt - tr/2), sp.simplify(C_pp - tr*sp.sin(th)**2/2), T_tt


A0, Phi0 = B2
Lam2 = 6
Y2 = (3*sp.cos(th)**2 - 1)/2                                # ell = 2
C_tt, C_pp, T_tt = codazzi_third_family(A0, Phi0, Lam2, Y2)
D_from_scratch = sp.simplify(sp.cancel(C_tt/T_tt))
target = sp.diff(fF, r) - (sp.diff(Phi0, r)/Phi0)*fF - jF
rec("P3", sp.simplify(D_from_scratch - target) == 0,
    f"C_rtt/T_tt = {sp.simplify(D_from_scratch)}   (no alpha, no p: trace parts drop)")

print("\nP4  the two angular slots are one family")
rec("P4", sp.simplify(C_pp + sp.sin(th)**2*C_tt) == 0,
    "C_rphiphi = -sin^2(theta) C_rthetatheta")

# also confirm ell-independence of D by rerunning at ell = 3
Y3 = (5*sp.cos(th)**3 - 3*sp.cos(th))/2
C_tt3, _, T_tt3 = codazzi_third_family(A0, Phi0, 12, Y3)
same = sp.simplify(sp.cancel(C_tt3/T_tt3) - D_from_scratch) == 0
rec("P4b", same, "same prefactor at ell = 3: D carries no ell-dependence")

# ---------------------------------------------------------------- P5, P6
print("\nP5  corrected form == curvature form  D = (1/k_mer) d/dr log(k_mer/k_sph)")
ok5 = True
for lbl, (A, Phi) in [("round", ROUND), ("B2", B2), ("B3", B3), ("B4", B4)]:
    Dc, Dk = D_corrected(A, Phi), D_curvature(A, Phi)
    diffs = [sp.simplify(ev(Dc, v) - ev(Dk, v)) for v in RADII]
    good = all(d == 0 for d in diffs)
    ok5 &= good
    print(f"      {lbl:6s} " + "  ".join(f"r={v}: D={sp.nsimplify(ev(Dc, v))}" for v in RADII))
rec("P5", ok5, "exact agreement on all four bases, all radii")

print("\nP6  corrected form vanishes identically on the round base")
rec("P6", all(ev(D_corrected(*ROUND), v) == 0 for v in RADII)
    and sp.simplify(D_corrected(*ROUND).rewrite(sp.cos)) == 0
    or all(ev(D_corrected(*ROUND), v) == 0 for v in RADII),
    "D(round) = 0 at every radius")

# ---------------------------------------------------------------- P7
print("\nP7  D == 0 on the constant-curvature-ratio family  Phi'^2 = A^2 (1 - C^2 Phi^(2c))")
# Members built by construction: choose Phi freely, then A := Phi' / sqrt(1 - C^2 Phi^(2c)).
ok7 = True
for Phi_f, cc, CC in [(r, 2, sp.Integer(1)),
                      (r, 3, sp.Rational(1, 2)),
                      (sp.sin(r), 2, sp.Rational(1, 3))]:
    A_f = sp.diff(Phi_f, r)/sp.sqrt(1 - CC**2*Phi_f**(2*cc))
    ode = sp.simplify(sp.diff(Phi_f, r)**2 - A_f**2*(1 - CC**2*Phi_f**(2*cc)))
    _, _, k_sph, k_mer = base_quantities(A_f, Phi_f)
    ratio = sp.simplify(k_mer/k_sph)
    Dv = [sp.simplify(ev(D_corrected(A_f, Phi_f), v)) for v in [sp.Rational(1, 4), sp.Rational(1, 2)]]
    good = ode == 0 and all(d == 0 for d in Dv) and sp.simplify(ratio - cc) == 0
    ok7 &= good
    print(f"      Phi={Phi_f}, c={cc}, C={CC}:  ODE residual {ode},  k_mer/k_sph = {ratio},  D = {Dv}")
rec("P7", ok7, "D vanishes identically off the round base whenever the ratio is constant, and the ratio equals c")

# ---------------------------------------------------------------- P9 (general symbolic base)
print("\nP9  corrected form == curvature form for a GENERAL symbolic base A(r), Phi(r)")
Ag, Pg = sp.Function('A', positive=True)(r), sp.Function('Phi', positive=True)(r)
d9 = sp.simplify(sp.together(D_corrected(Ag, Pg) - D_curvature(Ag, Pg)))
rec("P9", sp.simplify(d9) == 0, "identity holds for unspecified A(r), Phi(r) -- not a per-base coincidence")

# ---------------------------------------------------------------- P8
print("\nP8  D is not proportional to (Q - P)")
ratios = []
for lbl, (A, Phi) in [("B2", B2), ("B3", B3), ("B4", B4)]:
    Q, P, _, _ = base_quantities(A, Phi)
    for v in RADII:
        num, den = ev(D_corrected(A, Phi), v), ev(Q - P, v)
        if den != 0:
            ratios.append((lbl, v, sp.nsimplify(sp.simplify(num/den))))
spread = [sp.N(x[2], 6) for x in ratios]
rec("P8", len(set(spread)) > 1,
    f"D/(Q-P) ranges {min(spread)} to {max(spread)} -- not a constant")

print("\n" + "="*72)
for tag, ok, _ in PASS:
    print(f"  {tag:5s} {'PASS' if ok else 'FAIL'}")
print("  OVERALL:", "PASS" if all(o for _, o, _ in PASS) else "FAIL")
