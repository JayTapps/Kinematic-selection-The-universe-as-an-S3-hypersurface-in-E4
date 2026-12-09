"""AUDIT 2 / BATCH 5 - is the l=1 sector PURE LIE (diffeomorphism), or does it
need a conformal part too?  KS_amplitude_half_findings.md calls both directions
"pure gauge" and concludes they carry no invariant content.

h = 2*sigma*gamma + L_xi gamma  on round S^3, l=1 ansatz
   xi_r = q(r)cos th, xi_th = k(r) sin th, sigma = s(r) cos th
"""
import sympy as sp
r = sp.symbols('r', positive=True)
q = sp.Function('q')(r); k = sp.Function('k')(r); s = sp.Function('s')(r)
lam, beta = sp.symbols('lambda beta')

# Lie derivative components (coefficients of cos th / sin th)
L_rr   = 2*sp.diff(q, r)
L_thth = 2*(k + sp.sin(r)*sp.cos(r)*q)
L_rth  = sp.diff(k, r) - 2*sp.cos(r)/sp.sin(r)*k - q
# conformal part 2*sigma*gamma
c_rr, c_thth, c_rth = 2*s, 2*s*sp.sin(r)**2, 0

def solve_case(name, t_rr, t_rth, t_thth, pure_lie):
    eqs = [sp.Eq(c_rr + L_rr, t_rr),
           sp.Eq(c_thth + L_thth, t_thth),
           sp.Eq(c_rth + L_rth, t_rth)]
    if pure_lie:
        eqs = [e.subs(s, 0).doit() for e in eqs]
    # eliminate: thth -> k ; rr -> relation ; substitute into rth
    ksol = sp.solve(eqs[1], k)[0]
    e3 = eqs[2].subs(k, ksol).doit()
    e3 = sp.simplify(e3.lhs - e3.rhs)
    if pure_lie:
        # rr fixes q' directly
        qp = sp.solve(eqs[0], sp.diff(q, r))[0]
        e3 = sp.simplify(e3.subs(sp.Derivative(q, r), qp).doit())
        e3 = sp.simplify(sp.expand_trig(e3))
    print(f"  {name:22s} residual rth equation: {sp.simplify(e3)}")
    return sp.simplify(e3)

print("PURE LIE ONLY (sigma = 0):")
e = solve_case("l=1 lapse dipole", 2*lam, 0, 0, True)
print("    -> forces:", sp.solve(sp.Eq(e, 0), lam) or "q' = 0, hence lambda = 0")
e = solve_case("shell-centre drift", 0, beta, 0, True)
print("    -> forces:", sp.solve(sp.Eq(e, 0), beta))

print("\nCONFORMAL + LIE (sigma free):  solvable for arbitrary amplitude?")
for name, t in [("l=1 lapse dipole", (2*lam, 0, 0)), ("shell-centre drift", (0, beta, 0))]:
    ssol = sp.solve(sp.Eq(c_thth + L_thth, t[2]), s)[0]      # thth fixes sigma
    print(f"  {name:22s} sigma(r) = {sp.simplify(ssol)}  -> nonzero unless k,q vanish")
