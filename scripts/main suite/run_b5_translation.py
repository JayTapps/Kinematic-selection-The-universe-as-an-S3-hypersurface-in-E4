"""Is the l=1 CONFORMAL mode on S^3 a physical shape change, or a rigid translation?

If it is a translation, it is an AMBIENT ISOMETRY of E^4 and carries no invariant
content -- which would make the amplitude-half document's conclusion right and my
S1 finding wrong.

Test: translate the unit S^3 in E^4 by a small vector a. Compute the induced metric
of the translated surface as a radial graph, to first order.
"""
import sympy as sp

eps = sp.Symbol('epsilon')
chi, th, ph = sp.symbols('chi theta phi', positive=True)

# unit S^3 embedded in E^4, hyperspherical
n = sp.Matrix([sp.cos(chi),
               sp.sin(chi)*sp.cos(th),
               sp.sin(chi)*sp.sin(th)*sp.cos(ph),
               sp.sin(chi)*sp.sin(th)*sp.sin(ph)])

# translate along the first axis by eps
a = sp.Matrix([eps, 0, 0, 0])
X = n + a

# radial function of the translated surface: |X| to first order
r = sp.series(sp.sqrt((X.T*X)[0]), eps, 0, 2).removeO()
r = sp.expand(sp.simplify(r))
print("radial function of translated S^3 :  r =", r)
print("  -> u = r - 1 =", sp.simplify(r - 1), "  which is eps * cos(chi)")
print("  cos(chi) is the l=1 harmonic on S^3 (Laplacian eigenvalue 3 = 1*(1+2)) :",
      sp.simplify(-(sp.diff(sp.sin(chi)**2*sp.diff(sp.cos(chi), chi), chi)/sp.sin(chi)**2)
                  - 3*sp.cos(chi)) == 0)

# induced metric of a radial graph g[u] = (1+u)^2 gamma + du (x) du, to first order
u = eps*sp.cos(chi)
g_chichi = sp.expand((1+u)**2 + sp.diff(u, chi)**2)
g_thth   = sp.expand((1+u)**2*sp.sin(chi)**2)
h_chichi = sp.expand(g_chichi).coeff(eps, 1)
h_thth   = sp.expand(g_thth).coeff(eps, 1)
print("\nfirst-order induced metric perturbation:")
print("   h_chichi =", h_chichi, "   = 2u          ->", sp.simplify(h_chichi - 2*sp.cos(chi)) == 0)
print("   h_thth   =", h_thth,   "   = 2u*gamma_thth ->",
      sp.simplify(h_thth - 2*sp.cos(chi)*sp.sin(chi)**2) == 0)
print("\n=> h = 2u*gamma exactly: a PURE CONFORMAL l=1 perturbation.")
print("=> so the l=1 conformal mode IS a rigid translation of the leaf in E^4,")
print("   i.e. an AMBIENT ISOMETRY carrying no invariant content.")
