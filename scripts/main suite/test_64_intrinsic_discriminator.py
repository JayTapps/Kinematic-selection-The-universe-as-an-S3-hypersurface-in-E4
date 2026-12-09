#!/usr/bin/env python3
"""
test_64 — the exclusions live in INTRINSIC invariants, so isometric corrugation cannot
reach them. Demonstrated on the homogeneous-TT / Bianchi case via the Berger (squashed)
sphere, which is exactly the squashing direction test_67 found is TT.

g_e = sigma1^2 + sigma2^2 + (1+e) sigma3^2   (e=0 -> round S^3; e != 0 -> squashed)

If the 3-Ricci is isotropic (Ric = lambda * g) only at e=0 and splits for e != 0, then the
squash is a genuine INTRINSIC deformation (an anisotropy of the 3-geometry), determined by
the induced metric alone -> preserved under any isometric (Nash-Kuiper) embedding. The
filter's "conformal/shear-free relative to round S^3" therefore cannot be defeated by
corrugation.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] At e = 0 (round S^3), mixed Ricci R^i_j is isotropic (proportional to identity).
  P2 [symbolic+control] For e != 0 (Berger squashed sphere), R^1_1 - R^3_3 = e != 0 (nonzero anisotropy e=1/2 -> 1/2).
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

psi, th, ph, e = sp.symbols('psi theta phi e', real=True)
coords = [psi, th, ph]
s1 = sp.Matrix([0, -sp.sin(psi),  sp.cos(psi)*sp.sin(th)])
s2 = sp.Matrix([0,  sp.cos(psi),  sp.sin(psi)*sp.sin(th)])
s3 = sp.Matrix([1,  0,            sp.cos(th)])
g = sp.simplify(s1*s1.T + s2*s2.T + (1+e)*s3*s3.T)
ginv = sp.simplify(g.inv())

def ricci(g, coords):
    n=len(coords); gi=g.inv()
    G=[[[sp.simplify(sum(gi[k,l]*(sp.diff(g[l,i],coords[j])+sp.diff(g[l,j],coords[i])
        -sp.diff(g[i,j],coords[l])) for l in range(n))/2) for j in range(n)]
        for i in range(n)] for k in range(n)]
    R=sp.zeros(n,n)
    for i in range(n):
        for j in range(n):
            t=0
            for k in range(n):
                t+=sp.diff(G[k][i][j],coords[k])-sp.diff(G[k][i][k],coords[j])
                for l in range(n):
                    t+=G[k][k][l]*G[l][i][j]-G[k][j][l]*G[l][i][k]
            R[i,j]=sp.simplify(t)
    return R

Ric = ricci(g, coords)
# mixed Ricci R^i_j = g^{ik}R_kj ; isotropic iff proportional to identity
Mix = sp.simplify(ginv*Ric)
print("Ricci (mixed) R^i_j as a matrix in the frame:")
sp.pprint(sp.simplify(Mix))

eigs = Mix.eigenvals()
print("\neigenvalues of R^i_j (these are the principal Ricci curvatures):")
for val, mult in eigs.items():
    print("   ", sp.simplify(val), " (mult", mult, ")")

# anisotropy = spread of principal Ricci curvatures
vals = list(eigs.keys())
spread = sp.simplify(sp.Max(*[sp.simplify(v) for v in vals]) - sp.Min(*[sp.simplify(v) for v in vals])) if len(vals)>1 else 0
print("\nat e=0 (round):")
print("   R^i_j =", sp.simplify(Mix.subs(e,0)))
print("   isotropic (Einstein):", sp.simplify(Mix.subs(e,0) - sp.eye(3)*sp.simplify(Mix.subs(e,0)[0,0])) == sp.zeros(3,3))

print("\nfor e != 0 the principal curvatures split -> intrinsic anisotropy, a function of e:")
diff = sp.simplify(sp.simplify(Mix[0,0]) - sp.simplify(Mix[2,2]))
print("   (R^1_1 - R^3_3) =", diff)
print("   nonzero for e != 0 ->", sp.simplify(diff.subs(e, sp.Rational(1,2))))

print("\nother exclusions, intrinsic scalar curvature (standard):")
print("   round S^3 (radius a):  R = +6/a^2   (positive)")
print("   flat E^3            :  R =  0        (marginal)")
print("   H^3 (radius a)      :  R = -6/a^2   (negative)")
print("\nAll discriminators (Ricci anisotropy; scalar curvature) are functions of the")
print("induced metric only => fixed by an isometric embedding => corrugation-proof.")

# ---- G11 gated checks ----
_iso0 = sp.simplify(Mix.subs(e,0) - sp.eye(3)*sp.simplify(Mix.subs(e,0)[0,0])) == sp.zeros(3,3)
check("P1 [symbolic] round S^3 (e=0) has isotropic mixed Ricci", _iso0)
check("P2 [symbolic+control] Berger squash (e != 0) splits R^1_1 - R^3_3 = e", sp.simplify(diff - e) == 0 and sp.simplify(diff.subs(e, sp.Rational(1,2))) == sp.Rational(1,2))
sys.exit(1 if FAIL else 0)
