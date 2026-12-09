"""Does a FREE drift profile w(r) make Route B gauge-equivalent to Route A?
(v1 of this check assumed w constant; that was too weak a question.)"""
import sympy as sp
r, th = sp.symbols('r theta', positive=True)
a = sp.Function('a')(r); b = sp.Function('b')(r); w = sp.Function('w')(r)

D_rr = 2*(1 - w*sp.cos(r))          # hA_rr - hB_rr, over cos th
D_rth = w*sp.sin(r)                 # -(hB_rth), over sin th
L_rr = 2*sp.diff(a, r)
L_thth = 2*(b + sp.sin(r)*sp.cos(r)*a)
L_rth = sp.diff(b, r) - 2*sp.cos(r)/sp.sin(r)*b - a

b_sol = sp.solve(sp.Eq(L_thth, 0), b)[0]                 # thth forces b
ap = sp.solve(sp.Eq(L_rr, D_rr), sp.diff(a, r))[0]       # rr forces a'
expr = L_rth.subs(b, b_sol).doit().subs(sp.Derivative(a, r), ap).doit()
sol = sp.solve(sp.Eq(sp.simplify(expr - D_rth), 0), w)
print("gauge-equivalent iff  w(r) =", [sp.simplify(s) for s in sol])
print("admissible drift quoted by the document:  beta = -tan(r)")
print("equal?", sp.simplify(sol[0] + sp.tan(r)) == 0)
