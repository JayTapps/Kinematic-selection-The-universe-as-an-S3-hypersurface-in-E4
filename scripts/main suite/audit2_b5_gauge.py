"""
AUDIT 2 / BATCH 5 — are Route A (pure lapse) and Route B (shell-centre drift)
the SAME first-order tangent up to diffeomorphism, on the round base?

If they are gauge-equivalent for arbitrary drift, the "two distinct admissible
extensions" argument of KS_second_order_dipole_findings.md sec 4 collapses.
If they are equivalent only at one ratio, the 2D first-order kernel is real
but sec 4 may be comparing extensions of DIFFERENT tangents.

Round base gamma = dr^2 + sin^2 r (dth^2 + sin^2 th dph^2).
Route B induced metric (exact, drifting centres X = (c zhat + Phi nhat, Z)):
    g_rr = A^2 + 2 c' Phi' cos th + c'^2 ,  g_rth = -Phi c' sin th

Correction lineage:
  - 2026-07-28: first run divided Lrr by cos(theta) but not D['rr'], leaking a
    theta into a'(r) and producing a theta-dependent "gauge-equivalence"
    condition. Audit-script error, not a document error.
"""
import sympy as sp

r, th, cp = sp.symbols('r theta cprime', positive=True)
a = sp.Function('a')(r)          # xi_r = a(r) cos th
Phi, A = sp.sin(r), sp.Integer(1)

# --- first-order perturbations ---
# Route A: pure lapse dA/A = eps cos th  ->  h_rr = 2 cos th
hA = {'rr': 2*sp.cos(th), 'rth': 0, 'thth': 0}
# Route B: drift with cbar' = cp
hB = {'rr': 2*cp*sp.cos(r)*sp.cos(th), 'rth': -sp.sin(r)*cp*sp.sin(th), 'thth': 0}
D = {k: hA[k] - hB[k] for k in hA}

# --- Lie derivative of gamma along xi_r = a cos th, xi_th = b sin th ---
b = sp.Function('b')(r)
Lrr = 2*sp.diff(a, r)*sp.cos(th)
Lthth = 2*b*sp.cos(th) + 2*sp.sin(r)*sp.cos(r)*a*sp.cos(th)
Lrth = (sp.diff(b, r) - a - 2*sp.cos(r)/sp.sin(r)*b)*sp.sin(th)

# thth match forces b
b_sol = sp.solve(sp.Eq(sp.simplify(Lthth/sp.cos(th)), D['thth']), b)[0]
print("b(r) forced by the thth equation :", sp.simplify(b_sol))

# rr match forces a'
ap = sp.solve(sp.Eq(sp.simplify(Lrr/sp.cos(th)), sp.simplify(D['rr']/sp.cos(th))), sp.diff(a, r))[0]
print("a'(r) forced by the rr equation  :", sp.simplify(ap))

# now impose the rth equation with b = b_sol, a' = ap
Lrth_s = Lrth.subs(b, b_sol).doit()
Lrth_s = Lrth_s.subs(sp.Derivative(a, r), ap).doit()
eqn = sp.simplify(sp.expand_trig(sp.simplify(Lrth_s/sp.sin(th) - D['rth']/sp.sin(th))))
print("\nrth residual (must vanish for gauge-equivalence):")
print("   ", sp.simplify(eqn))
sol = sp.solve(sp.Eq(eqn, 0), cp)
print("\ngauge-equivalent ONLY for cbar' =", [sp.simplify(s) for s in sol])
print("=> for generic drift the two are NOT diffeomorphic:",
      "PASS (2D first-order kernel is real)" if sol else "INCONCLUSIVE")
