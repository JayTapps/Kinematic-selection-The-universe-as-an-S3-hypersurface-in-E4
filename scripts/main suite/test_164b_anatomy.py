#!/usr/bin/env python3
# SUPERSEDED, September 2026: this script is retained for the record.
# Use test_164b_the_wall.py instead. Not gated; its output must not be
# quoted as a verification.
"""
T-K2 v3 -- ANATOMY, corrected understanding:

NO rank loss anywhere in (0,2). The radial sectional curvature
    P(equator) = 1 - 2*eps   EXACTLY
crosses zero LINEARLY at eps = 1/2: the leaf loses LOCAL CONVEXITY there
(Thm A dichotomy), which is exactly when J escapes 2 pi^2 (Chern-Lashof).
det M = Q P^2 only KISSES zero (P enters squared) -- M stays invertible.

  [a] quadratic-well profile: detM_min vs eps around 1/2, with analytic
      well-depth (2*eps-1)^2 * scale overlay
  [c] eigen-anatomy just above 1/2: radial eig (doubly degenerate) negative
      near equator; base eig still positive
  [d] kink/smoothness: J at 0.5 +/- small -- expect SMOOTH quadratic onset,
      no kink (departure begins as eps passes 1/2)
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sympy as sp
import numpy as np
from ks_jlib import compile_metric, J, evaluate, chi, th

gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)
uu  = sp.cos(chi)**2
TPv = 2*np.pi**2

xc,wc = np.polynomial.legendre.leggauss(140); C=(xc+1)*np.pi/2
xt,wt = np.polynomial.legendre.leggauss(140); T=(xt+1)*np.pi/2
CC,TT=np.meshgrid(C,T,indexing='ij')

def probe(ev, n=130):
    Cm = compile_metric(gam*sp.exp(2*float(ev)*uu))
    Ji,_ = J(Cm, 0.0, n=n)
    dm,_ = evaluate(Cm, CC, TT, 0.0)
    return float(Ji-TPv), float(dm.min())

print(__doc__.split("[a]")[0].strip()); print()

print("[a] quadratic well: detM_min vs eps (overlay: analytic depth ~ C*(2eps-1)^2)")
rows=[]
for ev in np.arange(0.40, 0.61, 0.02):
    _,dmin = probe(float(ev), n=140)
    rows.append((float(ev), dmin))
    print(f"    eps={ev:.2f}  detM_min = {dmin:.6e}", flush=True)
# fit c*(2eps-1)^2 to the three deepest points
import numpy.polynomial.polynomial as P
EE = np.array([r[0] for r in rows]); DD = np.array([r[1] for r in rows])
X = (2*EE-1)**2
c_fit = float(np.sum(X*DD)/np.sum(X*X))
print(f"    fitted well-depth coefficient c*(2eps-1)^2 -> c = {c_fit:.6e}")
print(f"    analytic check at eps=0.5: P(equator) = 1-2(0.5) = {1-2*0.5:.1f} (zero)")

print("\n[c] eigen-anatomy at eps = 0.51:")
ev = 0.51
Cm = compile_metric(gam*sp.exp(2*float(ev)*uu))
fG,fdG,fg,fgi,fdet = Cm
GA  = np.array([[[np.broadcast_to(np.asarray(fG[l][i][j](CC,TT,float(ev)),dtype=float),CC.shape)
                  for j in range(3)] for i in range(3)] for l in range(3)])
gm  = np.array([[np.broadcast_to(np.asarray(fg[i][j](CC,TT,float(ev)),dtype=float),CC.shape) for j in range(3)] for i in range(3)])
gmi = np.array([[np.broadcast_to(np.asarray(fgi[i][j](CC,TT,float(ev)),dtype=float),CC.shape) for j in range(3)] for i in range(3)])
dG=np.zeros((3,3,3,3)+CC.shape)
for kk in range(2):
    for l in range(3):
        for i in range(3):
            for jj in range(3):
                dG[kk,l,i,jj]=np.broadcast_to(np.asarray(fdG[kk][l][i][jj](CC,TT,float(ev)),dtype=float),CC.shape)
Ric=np.zeros((3,3)+CC.shape)
for i in range(3):
    for j in range(3):
        acc=np.zeros(CC.shape)
        for l in range(3):
            acc+=dG[l,l,i,j]-dG[j,l,i,l]
            for m in range(3):
                acc+=GA[l,l,m]*GA[m,i,j]-GA[l,j,m]*GA[m,i,l]
        Ric[i,j]=acc
Rs = np.einsum('ij...,ij...->...',gmi,Ric)
Gl = Ric - Rs*gm/2
M  = -np.einsum('im...,mj...->ij...',gmi,Gl)
Mt = np.moveaxis(M,[0,1],[-2,-1])
dmA = np.linalg.det(Mt)
k1,k2 = np.unravel_index(np.argmin(dmA), dmA.shape)
ch0 = float(C[k1]); th0 = float(T[k2])
evs = np.linalg.eigvalsh(Mt[k1,k2,:,:])
print(f"    worst-detM node: chi={ch0:.4f} theta={th0:.4f}")
print(f"    detM there = {dmA.min():.4e}")
print(f"    M eigs there = {np.round(evs,5)}   (expect one negative radial pair-mate)")
print(f"    analytic P(equator) at eps=0.51: {1-2*0.51:+.4f}")

print("\n[d] onset smoothness around eps = 1/2:")
for dev in (-8e-3,-4e-3,+4e-3,+8e-3):
    Ji,_ = probe(0.5+dev, n=280)
    print(f"    eps = {0.5+dev:.4f}  J - 2pi^2 = {Ji:+.6e}", flush=True)
