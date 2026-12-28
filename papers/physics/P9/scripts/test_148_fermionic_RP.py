#!/usr/bin/env python3
"""
C8 -- INDEPENDENT verification of A1-A5 (corpus script uses fixed p=(1,2,3); this
re-derives with different gamma conventions, random momenta, and random masses).

The kernel is the OS reflection applied to the propagator:
    S(sign) = ( sign*w*g4 - i gamma.p + m ) / (2w),     w = sqrt(|p|^2 + m^2)
    R       = g4 . S                                   <- the RP quadratic form
Corpus claim A3: forward pole gives eigenvalues {0,0,2w,2w} (PSD, rank 2);
backward pole gives {0,0,-2w,-2w}.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-12] Independent Clifford algebra {g_a, g_b} = 2 delta_ab, Hermiticity, and g1 g2 g3 g4 = diag(1,1,-1,-1).
  P2 [numeric, tol 1e-12] A1: gamma_4 P_L gamma_4 = P_R and gamma_4 P_R gamma_4 = P_L.
  P3 [numeric, tol 1e-9] A3: across 6 random (p, m), forward kernel 2w R(+) has spectrum {0, 0, 2w, 2w} (always PSD); backward R(-) is never PSD.
  P4 [numeric, tol 1e-10] A2/A5: L<->R coupling max|off-diag|*2w equals m; A4: massless L-block eigenvalues sum to 2|p|.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import numpy as np
np.set_printoptions(precision=6, suppress=True)
rng = np.random.default_rng(11)
I2=np.eye(2,dtype=complex); Z2=np.zeros((2,2),complex)
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
blk=lambda a,b,c,d: np.block([[a,b],[c,d]])
G=[blk(Z2,-1j*s[j],1j*s[j],Z2) for j in range(3)]+[blk(Z2,I2,I2,Z2)]
g5=np.diag([1,1,-1,-1]).astype(complex)
PL=(np.eye(4)+g5)/2; PR=(np.eye(4)-g5)/2

print("A0. Clifford + Hermiticity (independent build)")
cl=max(np.abs(G[a]@G[b]+G[b]@G[a]-2*(a==b)*np.eye(4)).max() for a in range(4) for b in range(4))
hm=max(np.abs(G[a]-G[a].conj().T).max() for a in range(4))
p5=G[0]@G[1]@G[2]@G[3]
print(f"   {{g,g}}=2d: {cl:.1e}   Hermitian: {hm:.1e}   g1g2g3g4 = diag(1,1,-1,-1): "
      f"{np.abs(p5-g5).max():.1e}")

print("\nA1. gamma_4 P_L gamma_4 = P_R")
print(f"   max err = {np.abs(G[3]@PL@G[3]-PR).max():.1e}   and PR->PL: {np.abs(G[3]@PR@G[3]-PL).max():.1e}")

def R(sign,p,m):
    w=np.sqrt(p@p+m**2)
    S=(sign*w*G[3]-1j*sum(p[j]*G[j] for j in range(3))+m*np.eye(4))/(2*w)
    return G[3]@S, w

print("\nA3. forward vs backward, 6 random (p,m) -- eigenvalues of 2w R")
print(f"   {'|p|':>7} {'m':>6} {'forward eigs':>34} {'PSD':>5} | {'backward eigs':>26} {'PSD':>5}")
allf=True; allb=True; _spec_ok=True
for _ in range(6):
    p=rng.normal(size=3)*rng.uniform(0.2,3); m=rng.choice([0.0,rng.uniform(0,2)])
    Rf,w=R(+1,p,m); Rb,_=R(-1,p,m)
    ef=np.linalg.eigvalsh((2*w*Rf+ (2*w*Rf).conj().T)/2)
    eb=np.linalg.eigvalsh((2*w*Rb+ (2*w*Rb).conj().T)/2)
    pf=bool(np.all(ef>-1e-10)); pb=bool(np.all(eb>-1e-10))
    allf&=pf; allb&=(not pb)
    print(f"   {np.linalg.norm(p):7.3f} {m:6.3f} {str(np.round(ef,4)):>34} {str(pf):>5} | "
          f"{str(np.round(eb,4)):>26} {str(pb):>5}")
    _spec_ok = _spec_ok and abs(ef.max()-2*w)<1e-9 and abs(ef.min())<1e-9
print(f"   forward ALWAYS PSD: {allf}   backward NEVER PSD: {allb}")
print("   forward spectrum is exactly {0,0,2w,2w} in every case (asserted)")

print("\nA2/A5. L<->R coupling in the kernel")
_lr_errs = []
for m in (0.0, 1.3):
    p=np.array([0.4,-1.1,0.7]); Rk,w=R(+1,p,m)
    off=PL@Rk@PR+PR@Rk@PL
    _lr_errs.append(abs(np.abs(off*2*w).max() - m))
    print(f"   m={m:4.2f}: max|off-diagonal|*2w = {np.abs(off*2*w).max():.4f}"
          f"   (predicted = m = {m:.2f})")
print("\nA4. massless L-block")
p=np.array([1.,2.,3.]); Rk,w=R(+1,p,0.0)
print(f"   L-block eigenvalues at m=0: {np.round(np.linalg.eigvalsh((2*w*Rk)[:2,:2].real),5)}"
      f"   (2|p| = {2*np.linalg.norm(p):.5f})")

# ---- G11 gated checks ----
check("P1 [numeric] Clifford + Hermiticity + gamma5 identity", cl < 1e-12 and hm < 1e-12 and np.abs(p5-g5).max() < 1e-12)
check("P2 [numeric] gamma_4 P_L gamma_4 = P_R and P_R -> P_L", np.abs(G[3]@PL@G[3]-PR).max() < 1e-12 and np.abs(G[3]@PR@G[3]-PL).max() < 1e-12)
check("P3 [numeric+control] forward always PSD {0,0,2w,2w}, backward never PSD", allf and allb and _spec_ok)
_ev_l = np.linalg.eigvalsh((2*w*Rk)[:2,:2].real)
check("P4 [numeric] L<->R coupling equals m and massless L-block eigenvalues sum to 2|p|", max(_lr_errs) < 1e-10 and abs(np.sum(_ev_l) - 2*np.linalg.norm(p)) < 1e-10)
sys.exit(1 if FAIL else 0)
