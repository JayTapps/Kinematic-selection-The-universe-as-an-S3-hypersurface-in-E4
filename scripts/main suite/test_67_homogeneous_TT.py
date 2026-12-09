#!/usr/bin/env python3
"""
test_67 — homogeneous transverse-traceless tensors on round S^3, and the Bianchi link.

I had claimed (in conversation and the plan) "there is no l=0 TT harmonic on S^3".
This test checks it directly by computing div(h) for the homogeneous squashing tensor
of round S^3, h = sigma^3 (x) sigma^3 - (1/3) g, which is the Bianchi IX anisotropy
direction (squashing along the Hopf fibre).

If h is traceless AND divergence-free, it is a genuine HOMOGENEOUS TT mode -> the
claim "no l=0 TT" is FALSE, and the correct statement is that the homogeneous TT modes
EXIST and ARE exactly the excluded Bianchi anisotropy.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] All three constant-in-frame Bianchi IX tensors (h3, h12, hdiff) on S^3 are traceless and divergence-free (TT).
  P2 [control] The same TT test rejects the metric g itself (trace 3).
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

psi, th, ph = sp.symbols('psi theta phi', real=True)
coords = [psi, th, ph]

# left-invariant 1-forms of SU(2)=S^3, as coefficient vectors in (dpsi, dtheta, dphi)
s1 = sp.Matrix([0, -sp.sin(psi),  sp.cos(psi)*sp.sin(th)])
s2 = sp.Matrix([0,  sp.cos(psi),  sp.sin(psi)*sp.sin(th)])
s3 = sp.Matrix([1,  0,            sp.cos(th)])

# round metric g = s1 s1^T + s2 s2^T + s3 s3^T
g = sp.simplify(s1*s1.T + s2*s2.T + s3*s3.T)
ginv = sp.simplify(g.inv())
print("round metric g =")
sp.pprint(g)

def christoffel(g, ginv, coords):
    n = len(coords)
    G = [[[0]*n for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                acc = 0
                for l in range(n):
                    acc += ginv[k,l]*(sp.diff(g[l,i],coords[j])
                                      + sp.diff(g[l,j],coords[i])
                                      - sp.diff(g[i,j],coords[l]))
                G[k][i][j] = sp.trigsimp(sp.simplify(acc/2))
    return G

def div_sym2(h, ginv, G, coords):
    # (div h)_k = g^{ij} ( d_i h_{jk} - G^l_{ij} h_{lk} - G^l_{ik} h_{jl} )
    n = len(coords)
    out = []
    for k in range(n):
        tot = 0
        for i in range(n):
            for j in range(n):
                nab = sp.diff(h[j,k], coords[i])
                for l in range(n):
                    nab -= G[l][i][j]*h[l,k]
                    nab -= G[l][i][k]*h[j,l]
                tot += ginv[i,j]*nab
        out.append(sp.trigsimp(sp.simplify(tot)))
    return out

G = christoffel(g, ginv, coords)

def test_tensor(name, h):
    h = sp.simplify(h)
    tr = sp.simplify(sum(ginv[i,j]*h[i,j] for i in range(3) for j in range(3)))
    dv = div_sym2(h, ginv, G, coords)
    is_tt = (tr == 0) and all(d == 0 for d in dv)
    print(f"\n[{name}]  traceless: {tr==0} (trace={tr})   transverse: {all(d==0 for d in dv)} (div={dv})")
    print(f"   --> TT: {is_tt}")
    return is_tt

# the three homogeneous squashing / shear directions (constant in the frame), traceless
h3  = s3*s3.T - sp.Rational(1,3)*g          # diagonal squash along Hopf fibre (Bianchi IX axis)
h12 = s1*s2.T + s2*s1.T                       # off-diagonal homogeneous shear
hdiff = s1*s1.T - s2*s2.T                      # diagonal traceless shear in 1-2 plane

r1 = test_tensor("sigma3 sigma3 - g/3  (Bianchi IX squash)", h3)
r2 = test_tensor("sigma1 sigma2 + sigma2 sigma1 (off-diag)", h12)
r3 = test_tensor("sigma1^2 - sigma2^2 (diag shear)", hdiff)

print("\n" + "="*60)
homogeneous_TT_exists = r1 and r2 and r3
print(f"homogeneous TT modes exist on S^3: {homogeneous_TT_exists}")
print("interpretation: these constant-in-frame TT tensors ARE the Bianchi IX")
print("anisotropy directions. They do NOT average to zero (they are constant).")
print("=> 'no l=0 TT mode' is FALSE. Correct statement: homogeneous TT = Bianchi,")
print("   excluded as non-zero-average; GW are the INHOMOGENEOUS (zero-average) TT modes.")

# ---- G11 gated checks ----
check("P1 [symbolic] all 3 homogeneous Bianchi IX frame tensors are TT on S^3", r1 and r2 and r3)
_ctrl = test_tensor("g itself (control: trace 3, so not TT)", g)
check("P2 [control] the same TT test rejects the background metric g", not _ctrl)
sys.exit(1 if FAIL else 0)
