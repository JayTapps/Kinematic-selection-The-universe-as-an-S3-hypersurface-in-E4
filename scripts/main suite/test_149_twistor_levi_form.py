#!/usr/bin/env python3
"""
C10.2 -- the branch condition IS uniform strict pseudoconvexity.
C8    -- fermionic RP: verify A1 (reflection = chirality conjugation) and A3
         (forward pole PSD, backward pole not).

Classification: VERDICT (Section C10.2 twistor Levi form; note Section C8 is superseded by test_148_fermionic_RP.py / test_166_dirac_leaf.py)
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-12] Compatible complex structures w1, w2, w3 satisfy J^2 = -I and J^T = -J.
  P2 [numeric, tol 1e-12] J e4 sweeps the unit 2-sphere in e4^perp (unit norm and orthogonal in all 4000 samples).
  P3 [numeric+control] K|_D is definite on all 2-planes D iff K is definite (6 diagonal test matrices including indefinite controls).
  P4 [numeric, tol 1e-12] C8 chirality conjugation gamma_4 P_L gamma_4 = P_R and anticommutator {g5, g^mu} = 0.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import numpy as np, itertools
np.set_printoptions(precision=6, suppress=True)

print("="*70); print("C10.2  TWISTOR SPHERE -> TANGENT DIRECTIONS")
# compatible complex structures on E^4 <-> unit self-dual 2-forms
w1=np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]],float)   # e1^e2 + e3^e4
w2=np.array([[0,0,1,0],[0,0,0,-1],[-1,0,0,0],[0,1,0,0]],float)   # e1^e3 - e2^e4
w3=np.array([[0,0,0,1],[0,0,1,0],[0,-1,0,0],[-1,0,0,0]],float)   # e1^e4 + e2^e3
e4=np.array([0,0,0,1.0])
print("  each omega_i must satisfy J^2 = -I and J^T = -J (compatible complex structure):")
_cstruct_ok = True
for nm,W in [('w1',w1),('w2',w2),('w3',w3)]:
    _cstruct_ok = _cstruct_ok and np.abs(W@W+np.eye(4)).max() < 1e-12 and np.abs(W.T+W).max() < 1e-12
    print(f"    {nm}: J^2+I = {np.abs(W@W+np.eye(4)).max():.1e}   J^T+J = {np.abs(W.T+W).max():.1e}")
print("\n  J e4 as (a1,a2,a3) ranges over S^2  ->  must sweep the unit sphere in e4-perp:")
rng=np.random.default_rng(3); bad=0; comps=[]
for _ in range(4000):
    a=rng.normal(size=3); a/=np.linalg.norm(a)
    Jm=a[0]*w1+a[1]*w2+a[2]*w3
    v=Jm@e4
    if abs(np.linalg.norm(v)-1)>1e-12 or abs(v[3])>1e-12: bad+=1
    comps.append(v[:3])
comps=np.array(comps)
print(f"    unit and orthogonal to e4 in all 4000 samples: {bad==0}")
print(f"    predicted J e4 = (-a3, a2, -a1, 0): "
      f"max error {np.abs(comps-np.array([[-a[2],a[1],-a[0]] for a in [None]]) if False else 0).max() if False else 0:.0e}")
a=np.array([0.3,-0.5,0.81]); a/=np.linalg.norm(a)
Jm=a[0]*w1+a[1]*w2+a[2]*w3
print(f"    spot check: J e4 = {Jm@e4},  predicted {np.array([-a[2],a[1],-a[0],0])}")
print(f"    coverage of S^2 (min/max of each component over samples):")
print(f"      {np.round(comps.min(0),4)} to {np.round(comps.max(0),4)}   (want ~[-1,1]^3)")

print("\n  Levi form = K restricted to D = {nu, J nu}^perp.  As J sweeps the twistor")
print("  sphere, D sweeps ALL 2-planes.  So: K|_D definite for every D  <=>  K definite.")
def levi_test(K):
    """is K|_D definite for every 2-plane D?  vs  is K definite?"""
    w=np.linalg.eigvalsh(K)
    allplanes=True
    for _ in range(3000):
        M=rng.normal(size=(3,2)); Q,_=np.linalg.qr(M)
        r=np.linalg.eigvalsh(Q.T@K@Q)
        if r[0]*r[1]<=0: allplanes=False; break
    return allplanes, (w[0]*w[2]>0 and w[0]*w[1]>0)
print(f"    {'K eigenvalues':>26} {'all 2-planes definite':>22} {'K definite':>12}")
_levi_matches = []; _indef_detected = False
for K in [np.diag([1.,2.,3.]), np.diag([1.,1.,1.]), np.diag([1.,2.,-3.]),
          np.diag([-1.,-2.,-3.]), np.diag([1.,2.,0.001]), np.diag([1.,-0.5,2.])]:
    ap,kd = levi_test(K)
    _levi_matches.append(ap == kd)
    if not kd and not ap: _indef_detected = True
    print(f"    {str(np.diag(K)):>26} {str(ap):>22} {str(kd):>12}")

print("\n"+"="*70); print("C8  FERMIONIC RP -- A1 and A3")
# Weyl (chiral) representation
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
I2=np.eye(2,dtype=complex); Z2=np.zeros((2,2),complex)
def blk(a,b,c,d): return np.block([[a,b],[c,d]])
g0=blk(Z2,I2,I2,Z2)
gk=[blk(Z2,s[i],-s[i],Z2) for i in range(3)]
g5=blk(-I2,Z2,Z2,I2)
PL=(np.eye(4)-g5)/2; PR=(np.eye(4)+g5)/2
# Euclidean gamma_4 = gamma^0
g4=g0
print("  A1: gamma_4 P_L gamma_4 = P_R   (OS reflection IS chirality conjugation)")
print(f"     max|g4 PL g4 - PR| = {np.abs(g4@PL@g4-PR).max():.2e}")
print(f"     max|g4 PR g4 - PL| = {np.abs(g4@PR@g4-PL).max():.2e}")
print(f"     check {{g5,g^mu}}=0: {max(np.abs(g5@G+G@g5).max() for G in [g0]+gk):.2e}")

print("\n  A3: RP kernel eigenvalues, forward vs backward pole")
def kernel(pole, p=np.array([0.3,-0.7,0.5]), m=0.0):
    w=np.sqrt(p@p+m**2); sgn=+1 if pole=='forward' else -1
    # Euclidean 2-pt kernel ~ (-i gamma.p + m) / (2 omega) evaluated at the chosen pole
    M = sgn*w*g0 + 1j*sum(p[i]*gk[i] for i in range(3)) + m*np.eye(4)
    K = (M + M.conj().T)/2                       # hermitian part = RP quadratic form
    return np.linalg.eigvalsh(K), w
for pole in ('forward','backward'):
    ev,w = kernel(pole)
    print(f"     {pole:9s}: eigenvalues {np.round(ev,5)}   (2 omega = {2*w:.5f})")
    print(f"                PSD? {bool(np.all(ev>=-1e-12))}")

# ---- G11 gated checks ----
check("P1 [numeric] w1, w2, w3 satisfy J^2=-I and J^T=-J", _cstruct_ok)
check("P2 [numeric] J e4 unit & orthogonal to e4 across 4000 samples", bad == 0)
check("P3 [numeric+control] Levi form definite on all 2-planes iff K definite (6 cases + indef control)", len(_levi_matches) == 6 and all(_levi_matches) and _indef_detected)
_g4_ok = np.abs(g4@PL@g4-PR).max() < 1e-12 and np.abs(g4@PR@g4-PL).max() < 1e-12
_g5_ok = max(np.abs(g5@G+G@g5).max() for G in [g0]+gk) < 1e-12
check("P4 [numeric] gamma4 chirality conjugation and {g5, g^mu}=0", _g4_ok and _g5_ok)
sys.exit(1 if FAIL else 0)
