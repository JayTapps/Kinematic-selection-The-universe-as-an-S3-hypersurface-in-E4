#!/usr/bin/env python3
# SUPERSEDED, September 2026: this script is retained for the record.
# Use test_161d_milnor_scan.py instead. Not gated; its output must not be
# quoted as a verification.
"""
T-E v2 -- ADJUDICATOR between two Ricci pipelines for
    g = a^2 s1^2 + b^2 s2^2 + c^2 s3^2   on SU(2) (Bianchi IX).

v2 fixes: (1) Euler-coordinate metric had theta-psi / phi-psi cross terms
swapped -- g_{theta psi}=0, g_{phi psi}=c^2 cos(theta); (2) all sp.simplify
removed (memory freeze).

Basis-independent comparison: eigenvalues of M = -G^a_b, det M, scalar R.
GATES:
  V0  round a=b=c=1     : both give M-eigs {1,1,1}, R = 6
  V1  Berger a=b=1,c=e  : session-verified M-eigs {e^2, e^2, 4-3e^2}
"""
import sympy as sp
import numpy as np

th, ph, ps = sp.symbols('theta phi psi', real=True)
X = [th, ph, ps]
st, ct = sp.sin(th), sp.cos(th)
sp_, cp_ = sp.sin(ps), sp.cos(ps)

def P1_ricci(a, b, c, point=(sp.Rational(7,10), sp.Rational(9,10), sp.Rational(13,10))):
    # sigma1 = cp dth + sp st dphi ; sigma2 = -sp dth + cp st dphi ; sigma3 = dps + ct dphi
    g = sp.Matrix([
        [a*a*cp_*cp_ + b*b*sp_*sp_,             (a*a - b*b)*st*sp_*cp_,        0          ],
        [(a*a - b*b)*st*sp_*cp_,                st*st*(a*a*sp_*sp_ + b*b*cp_*cp_) + c*c*ct*ct, c*c*ct],
        [0,                                     c*c*ct,                        c*c       ]])
    gi = g.inv()
    Gam = [[[(sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m]))
              for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
    Ric = sp.zeros(3,3)
    for i in range(3):
        for j in range(3):
            acc = 0
            for l in range(3):
                acc += sp.diff(Gam[l][i][j],X[l]) - sp.diff(Gam[l][i][l],X[j])
                for m in range(3):
                    acc += Gam[l][l][m]*Gam[m][i][j] - Gam[l][j][m]*Gam[m][i][l]
            Ric[i,j] = acc                      # no simplify -- speed/memory
    sub = dict(zip(X, point))
    Rs  = float(sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3)).subs(sub))
    Gl  = Ric - sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3))*g/2
    Mm  = -gi*Gl
    Mn  = np.array([[float(Mm[i,j].subs(sub)) for j in range(3)] for i in range(3)])
    ev  = np.sort(np.linalg.eigvals(Mn).real)
    return ev, float(np.linalg.det(Mn)), Rs

# ================= P2 : algebraic Milnor pipeline =================
aa_sym = sp.symbols('a b c', positive=True)

def P2_milnor(a, b, c):
    aa = [a, b, c]
    A  = sp.diag(*[x*x for x in aa]); Ai = sp.diag(*[1/(x*x) for x in aa])
    def eps3(i,j,k):
        return sp.Integer(((i,j,k) in [(0,1,2),(1,2,0),(2,0,1)])
                          - ((i,j,k) in [(0,2,1),(2,1,0),(1,0,2)]))
    cc   = lambda k,i,j: 2*aa[k]/(aa[i]*aa[j])*eps3(i,j,k)
    Cijk = lambda i,j,k: aa[k]**2*cc(k,i,j)
    Gam  = lambda k,i,j: sp.Rational(1,2)*sum(
            Ai[k,m]*(Cijk(i,j,m)-Cijk(j,m,i)+Cijk(m,i,j)) for m in range(3))
    def Riem(l,i,j,k):
        s=0
        for m in range(3):
            s += Gam(l,i,m)*Gam(m,j,k) - Gam(l,j,m)*Gam(m,i,k)
            s -= cc(m,i,j)*Gam(l,m,k)
        return s                                  # no simplify
    Ric = [[sp.simplify(-sum(Riem(c_,i,c_,j) for c_ in range(3))) for j in range(3)] for i in range(3)]
    Rs  = float(sp.simplify(sum(Ai[i,j]*Ric[i][j] for i in range(3) for j in range(3))).subs(dict(zip(aa_sym,(a,b,c)))))
    Glow= sp.Matrix([[sp.simplify(Ric[i][j]-Rs*A[i,j]/2) for j in range(3)] for i in range(3)])
    Dvi = sp.diag(*[1/x for x in aa])
    Mh  = -(Dvi*Glow*Dvi)
    Mn  = np.array([[float(sp.N(Mh[i,j].subs(dict(zip(aa_sym,(a,b,c)))))) for j in range(3)] for i in range(3)])
    ev  = np.sort(np.linalg.eigvals(Mn).real)
    return ev, float(np.linalg.det(Mn)), Rs

# ================= adjudication =================
print("T-E v2 adjudicator -- P1 (coordinate truth) vs P2 (Milnor algebra)\n")
CASES = [("V0 round       ", (1,1,1)),
         ("V1 Berger e=.5 ", (1,1,0.5)),
         ("V1'Berger e=1.5", (1,1,1.5)),
         ("V2 tri-axial   ", (1.2, 1.0, 0.9))]
allok=True
for nm,(a,b,c) in CASES:
    ev1,d1,R1 = P1_ricci(float(a),float(b),float(c))
    ev2,d2,R2 = P2_milnor(float(a),float(b),float(c))
    okd = abs(d1-d2) < 1e-6*max(1,abs(d1))
    okr = abs(R1-R2) < 1e-6*max(1,abs(R1))
    oke = np.allclose(ev1,ev2,atol=1e-6)
    allok &= (okd and okr and oke)
    print(f"--- {nm} (a,b,c)=({a:.2f},{b:.2f},{c:.2f})")
    print(f"    P1 eigs {np.round(ev1,6)}  det={d1:+.6f}  R={R1:.6f}")
    print(f"    P2 eigs {np.round(ev2,6)}  det={d2:+.6f}  R={R2:.6f}")
    print(f"    match: eigs {oke} | det {okd} | R {okr}\n", flush=True)
print("OVERALL:", "PASS -- pipelines agree" if allok else "FAIL -- see split rows")
