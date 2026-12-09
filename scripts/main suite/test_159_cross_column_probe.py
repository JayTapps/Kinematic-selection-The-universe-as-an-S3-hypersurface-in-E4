#!/usr/bin/env python3
# SUPERSEDED, September 2026: this script is retained for the record.
# Use test_159c_quarter_pin.py (contaminated single-scale extraction) instead. Not gated; its output must not be
# quoted as a verification.
"""
T-C -- conformal cross-column probe: is the mixed term B(TT, conf) zero?

If delta^2 J extends off-TT to a spectral operator <h, P(Lap) h>, its mixed
second derivative between any TT tensor and any conformal direction vanishes.
Measuring it converts the kernel-equality strategy from hope into target.

METHOD (single-parameter, reuses single-symbol compile_metric):
    w(alpha) := e^2-coeff of J[gamma + e*(h + alpha*k)],   k = 2u*gamma
             = 1/2 [ Q(h) + 2 alpha B(h,k) + alpha^2 Q(k) ].
Q(k) = 0 on conformal directions (Bochner cancellation, established), so
w(alpha) is LINEAR in alpha with slope 2 B(h,k).  Sample alpha in
{-1,-1/2,0,1/2,1}; least-squares the slope; alpha = 0 reproduces the known
TT coefficient as internal control; pure-conformal line (alpha -> inf) is the
quartic-onset control column.

Probes: u = x4 (ambient translation mode) and u = zonal l=2 (generic).
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sympy as sp, numpy as np, time
from scipy.integrate import dblquad
from ks_jlib import compile_metric, J, chi, th, e, TP
S,C = sp.sin(chi), sp.cos(chi)
gam = sp.diag(1, S**2, S**2*sp.sin(th)**2)

# ---- symbolic norms for the control prediction (test_123 machinery) ----
X=[chi,th,sp.Symbol('phi')]; gi=gam.inv()
Y=(3*sp.cos(th)**2-1)/2; Lam=6
Tth=sp.diff(Y,th,2)+Lam*Y/2; Tph=-sp.sin(th)**2*Tth
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
def TT(a):
    b=(S**2*sp.diff(a,chi)+3*S*C*a)/Lam; c=-a*S**2/2
    d=-S**2*(sp.diff(b,chi)+2*(C/S)*b-a/2)/(1-sp.Rational(Lam,2))
    h=sp.zeros(3,3); h[0,0]=a*Y; h[0,1]=h[1,0]=b*sp.diff(Y,th)
    h[1,1]=c*Y+d*Tth; h[2,2]=c*sp.sin(th)**2*Y+d*Tph
    return h
def lap_tensor(h):
    D=[[[sp.together(sp.diff(h[i,j],X[n])-sum(Gam[l][n][i]*h[l,j] for l in range(3))
                                         -sum(Gam[l][n][j]*h[i,l] for l in range(3)))
         for j in range(3)] for i in range(3)] for n in range(3)]
    L=sp.zeros(3,3)
    for i in range(3):
        for j in range(3):
            acc=0
            for m in range(3):
                for nn in range(3):
                    if gi[m,nn]==0: continue
                    t=sp.diff(D[nn][i][j],X[m])
                    for l in range(3):
                        t-=Gam[l][m][nn]*D[l][i][j]+Gam[l][m][i]*D[nn][l][j]+Gam[l][m][j]*D[nn][i][l]
                    acc+=gi[m,nn]*t
            L[i,j]=sp.cancel(sp.together(acc))
    return L
def ip(A,Bt):
    ex=0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    if gi[i,k]!=0 and gi[j,l]!=0: ex+=gi[i,k]*gi[j,l]*A[i,j]*Bt[k,l]
    f=sp.lambdify((chi,th),sp.together(ex)*S**2*sp.sin(th),'numpy')
    return 2*np.pi*dblquad(lambda t_,c_: f(c_,t_),1e-9,np.pi-1e-9,
                           lambda _:1e-9,lambda _:np.pi-1e-9,epsabs=1e-12)[0]

# ---- probe ----
h   = TT(sp.sin(chi)**4)                      # the standard TT test tensor
Lh  = lap_tensor(h)
n0,n1,n2 = ip(h,h), ip(h,Lh), ip(Lh,Lh)
w0_pred = -(n2 - 5*n1 + 6*n0)/16.0            # known TT coefficient, law side
print(__doc__.split("Probes")[0].strip())
print(f"\ncontrol: w(0) predicted from law side = {w0_pred:.5f}\n")

ALPHAS = [-1.0, -0.5, 0.0, 0.5, 1.0]
EPS    = (0.008, 0.004)

for uname,u in [("u = x4   (translation mode)", sp.cos(chi)),
                ("u = zonal l=2 (4cos^2-1)",    4*sp.cos(chi)**2-1)]:
    k = 2*u*gam                                 # conformal direction 2u*gamma
    t0=time.time()
    ws=[]
    for al in ALPHAS:
        g = gam + e*(h + sp.Float(al)*k) if al!=0 else gam + e*h
        Cm=compile_metric(g); J0,_=J(Cm,0.0,n=200)
        res=[]
        for ev in EPS:
            Jv,_=J(Cm,ev,n=200); res.append((Jv-J0)/ev**2)
        w = 2*res[1]-res[0]     # Richardson: 2*f(small) - f(large), EPS ordered (large, small)
        ws.append(w)
        print(f"  {uname[:22]:22s} alpha={al:+5.2f}  w = {w:14.6f}", flush=True)
    # linear fit through the five points
    A_=np.array(ALPHAS); W_=np.array(ws)
    sl, ic = np.polyfit(A_, W_, 1)
    linres = np.max(np.abs(W_-(sl*A_+ic)))
    B_half = sl/2.0                            # = B(h,k)
    print(f"  -> slope = {sl:+12.6f}   => B(TT,conf)/||..|| basis = {B_half:+12.6f}"
          f"   linearity residual {linres:.2e}")
    print(f"     intercept {ic:.5f} vs control prediction {w0_pred:.5f}"
          f"   [{time.time()-t0:.0f}s]\n", flush=True)
