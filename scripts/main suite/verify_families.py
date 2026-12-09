"""Verify the general-base delta-Ktilde formula and the h-tilde components,
so the derivation written into the paper is checked before it is written.

  Ktilde = sqrt(det M) M^-1
  dKtilde = sqrt(det M)[ 1/2 tr(M^-1 dM) M^-1 - M^-1 dM M^-1 ]

Test base: A = 1+r^2, Phi = r + r^3/10  (non-round, disjoint from derivation bases)
"""
import sympy as sp
r, th, ph, eps = sp.symbols('r theta phi epsilon')
L = sp.Symbol('Lambda')
X = [r, th, ph]; N = 3

A = 1 + r**2
P_ = r + r**3/10                       # Phi
ell = 2
Y = sp.legendre(ell, sp.cos(th))       # axisymmetric shell harmonic, Lambda=l(l+1)
Lam = ell*(ell+1)

def build(perturb):
    g = sp.diag((A*(1+eps*perturb))**2, P_**2, P_**2*sp.sin(th)**2)
    return g

g = build(Y)
ginv = g.inv()
dg=[[[sp.diff(g[i,j],X[k]) for k in range(N)] for j in range(N)] for i in range(N)]
Gam=[[[sum(ginv[l,m]*(dg[m][i][j]+dg[m][j][i]-dg[i][j][m]) for m in range(N))/2
       for j in range(N)] for i in range(N)] for l in range(N)]
Ric = sp.zeros(N,N)
for i in range(N):
    for j in range(N):
        s=0
        for l in range(N):
            s+= sp.diff(Gam[l][i][j],X[l]) - sp.diff(Gam[l][i][l],X[j])
            for m in range(N):
                s+= Gam[l][l][m]*Gam[m][i][j] - Gam[l][j][m]*Gam[m][i][l]
        Ric[i,j]=s
Rs = sum(ginv[i,j]*Ric[i,j] for i in range(N) for j in range(N))
Mmix = sp.simplify(ginv*( -(Ric - Rs*g/2) ))      # M^a_b

M0 = sp.simplify(Mmix.subs(eps,0))
M1 = sp.simplify(sp.diff(Mmix, eps).subs(eps,0))

Q = sp.simplify((A**2 - sp.diff(P_,r)**2)/(A**2*P_**2))
Pr= sp.simplify((sp.diff(A,r)*sp.diff(P_,r) - A*sp.diff(P_,r,2))/(A**3*P_))
print("M0 diag matches (Q,P,P):",
      sp.simplify(M0[0,0]-Q)==0, sp.simplify(M0[1,1]-Pr)==0, sp.simplify(M0[2,2]-Pr)==0)

# --- my claimed formula for delta-Ktilde -------------------------------
detM0 = sp.simplify(M0.det())
sq = sp.sqrt(detM0)
M0inv = M0.inv()
trterm = sp.simplify((M0inv*M1).trace())
dK_formula = sp.simplify(sq*( sp.Rational(1,2)*trterm*M0inv - M0inv*M1*M0inv ))

# --- direct: Ktilde(eps) then differentiate ---------------------------
detM = Mmix.det()
Kt = sp.sqrt(detM)*Mmix.inv()
dK_direct = sp.simplify(sp.diff(Kt, eps).subs(eps,0))
print("delta-Ktilde formula == direct differentiation:",
      sp.simplify(dK_formula - dK_direct).is_zero_matrix)

# --- h-tilde = dKtilde lowered with g0 --------------------------------
g0 = g.subs(eps,0)
htil = sp.simplify(g0*dK_direct)
print("\nh-tilde components (general base, l=2):")
Aexp = A; Pp = sp.diff(P_, r)
claim_rth = sp.simplify(Aexp*Pp*sp.diff(Y,th)/sp.sqrt(Aexp**2-Pp**2))
print("   h_rth  claimed  A*Phi'*d_th Y / sqrt(A^2-Phi'^2) :",
      sp.simplify(htil[0,1] - claim_rth) == 0)
print("   h_rr   :", sp.simplify(htil[0,0]) != 0)
print("   h_thth :", sp.simplify(htil[1,1]) != 0)
