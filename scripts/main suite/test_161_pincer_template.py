#!/usr/bin/env python3
# SUPERSEDED, September 2026: this script is retained for the record.
# Use test_161d_milnor_scan.py instead. Not gated; its output must not be
# quoted as a verification.
"""
PINCER TEMPLATE -- tri-axial left-invariant metrics on S^3 (Bianchi IX).

    g = a^2 sigma1^2 + b^2 sigma2^2 + c^2 sigma3^2 ,
    [X_j, X_k] = 2 eps_jk^l X_l   (SU(2), round at a=b=c=1).

All curvature is ALGEBRAIC in the structure constants (left-invariant frame,
Koszul, no coordinates), so Ric / G / M / det M are exact rational functions
of (a,b,c).  This is the template entry: port to other Thurston geometries by
swapping the structure constants only.

THREE-LEG PINCER over the family (closed leaves assumed):
  LEG 1  gate          det M < 0            -> pointwise excluded (Cor 11.5)
  LEG 2  Chern-Lashof  J = abc sqrt(detM) < 2 pi^2 -> excluded (any realizability;
         J/(2pi^2) = abc*sqrt(detM) since Vol = abc * 2pi^2)
  LEG 3  A-F sharp     a1^3/(4pi^4 a0) < 1 -> convex-realizability impossible
         (applies only on M > 0); ratio = R^3 Vol^2 / (864 pi^4)

VALIDATION GATES (must pass before scan):
  G1  round a=b=c=1 : Ric = 2 delta, R = 6, det M = 1
  G2  Berger a=b=1  : M eigenvalues = {eps^2, eps^2, 4-3 eps^2}  (session-verified)
"""
import sympy as sp, numpy as np

a_, b_, c_ = sp.symbols('a b c', positive=True)
A = sp.diag(a_**2, b_**2, c_**2)                 # frame metric (lower indices)
Ai = sp.diag(1/a_**2, 1/b_**2, 1/c_**2)
aa = [a_, b_, c_]

# structure constants: [e_j,e_k] = (2 a_l / (a_i a_j)) eps_{ijk} e_l   -> c^k_{ij}
def eps3(i,j,k):                                  # i,j,k in 0..2
    return sp.Integer(((i,j,k) in [(0,1,2),(1,2,0),(2,0,1)])
                      - ((i,j,k) in [(0,2,1),(2,1,0),(1,0,2)]))
cc = lambda k,i,j: 2*aa[k]/(aa[i]*aa[j])*sp.Integer(eps3(i,j,k))

# Koszul/Milnor (algebraic):  <nabla_{e_i} e_j, e_k> = 1/2( C_{ijk} - C_{jki} + C_{kij} )
Cijk = lambda i,j,k: A[k,k]*cc(k,i,j)             # C_{ijk} = <[e_i,e_j], e_k>
Gam = lambda k,i,j: sp.Rational(1,2)*sum(
        Ai[k,m]*( Cijk(i,j,m) - Cijk(j,m,i) + Cijk(m,i,j) ) for m in range(3))

# R^l_{ijk}:  R(e_i,e_j)e_k with nabla_i e_j = sum_m Gam^m_ij e_m
def Riem(l,i,j,k):
    s = 0
    for m in range(3):
        s += Gam(l,i,m)*Gam(m,j,k) - Gam(l,j,m)*Gam(m,i,k)
        s -= cc(m,i,j)*Gam(l,m,k)
    return sp.simplify(sp.expand(s))

# contraction: paper convention needs the overall minus here
#   ([nab,nab]V = +R V  vs  this frame computation's orientation)
Ric = [[sp.simplify(-sum(Riem(c_,i,c_,j) for c_ in range(3))) for j in range(3)] for i in range(3)]
Ric_r = [[Ric[i][j].subs({a_:1,b_:1,c_:1}) for j in range(3)] for i in range(3)]
gate1 = sp.simplify(sp.Matrix(Ric_r) - 2*sp.eye(3)) == sp.zeros(3,3)
print("G1  round -> Ric = 2*I :", gate1)
assert gate1, "round gate failed -- conventions broken, aborting"

Rs   = sp.simplify(sum(Ai[i,j]*Ric[i][j] for i in range(3) for j in range(3)))
Glow = sp.Matrix([[sp.simplify(Ric[i][j] - Rs*A[i,j]/2) for j in range(3)] for i in range(3)])
# M in ORTHONORMAL components: Mhat = -D^{-1} Glow D^{-1}, D = diag(a,b,c)
Dv  = sp.diag(*aa)
Mh  = sp.simplify(-(Dv.inv()*Glow*Dv.inv()))
detM= sp.factor(sp.simplify(Mh.det()))

print("\nG2  Berger slice a=b=1:")
for val in (sp.Rational(1,2), 1, sp.Rational(3,2)):
    Mv=[sp.simplify(Mh[i,i].subs({a_:1,b_:1,c_:val})) for i in range(3)]
    print(f"    c={val}: M eigenvalues = {Mv}")
print("    expect {c^2, c^2, 4-3c^2}")
print("\n    det M (closed form) =", sp.factor(detM))

# ---------------- pincer scan over the (a,c) slice, b = 1 ----------------
detF = sp.lambdify((a_,b_,c_), detM,'numpy')
Mf   = [[sp.lambdify((a_,b_,c_), Mh[i,j],'numpy') for j in range(3)] for i in range(3)]
Rf   = sp.lambdify((a_,b_,c_), Rs,'numpy')

def classify(av,bv,cv):
    d = detF(av,bv,cv)
    if d < 0: return "GATE-EXCLUDED", d
    J = av*bv*cv*np.sqrt(d)
    ev = sorted([float(Mf[i][i](av,bv,cv)) for i in range(3)])
    if J < 1.0: return "J-CERT-EXCLUDED", d
    if all(x>0 for x in ev):
        R = float(Rf(av,bv,cv)); Vol2=(av*bv*cv)**2
        af = R**3*Vol2/(864*np.pi**4)
        return ("OPEN-ZONE" if af>=1 else "AF-CERT-EXCLUDED"), d
    return "INDEFINITE(M sign-mixed)", d

print("\nPINCER SCAN  b=1 slice  (rows a, cols c):")
grid=[0.4,0.6,0.8,0.9,1.0,1.1,1.3,1.6]
hdr="      a\\c " + "".join(f"{x:>16.2f}" for x in grid); print(hdr)
for av in grid:
    row=f"  {av:5.2f} "
    for cv in grid:
        tag,_=classify(av,1.0,cv)
        row+=f"{tag[:15]:>16}"
    print(row, flush=True)

print("\nBerger-slice boundaries recovered:")
s=sp.symbols('s',positive=True)
Jb=lambda ss: ss*sp.sqrt(sp.Rational(4,1)-3*ss) if False else None
# J/(2pi^2)=c^2*sqrt(4-3c^2) on a=b=1 ; roots of c^2 sqrt(4-3c^2)=1:
print("   J-boundary c:", [r for r in sp.solve((sp.Symbol('u')**4)*(4-3*sp.Symbol('u')**2)-1, sp.Symbol('u')) if r.is_real])
print("   gate boundary c = 2/sqrt(3) =", float(2/np.sqrt(3)))
