#!/usr/bin/env python3
"""
test_63a — second-order scalar embedding: what traceless content the radial graph
produces, and where the irreducible TT residual (the SIGW seed) comes from.

Radial graph over S^3:  X = (1+f) n_hat,  induced metric g = (1+f)^2 gamma + df (x) df  (exact).
Expand f = e f1 + e^2 f2 + ... :

  O(1):   g0 = gamma
  O(e):   g1 = 2 f1 gamma                      (pure conformal -- scalar enters as conformal rescaling)
  O(e^2): g2 = (2 f2 + f1^2) gamma + df1 (x) df1

So tracefree(g2) = tracefree(df1 (x) df1): the conformal freedom f2 absorbs the trace, and the
ONLY traceless second-order content the radial graph carries is the gradient-square of f1.
(verified symbolically below). The question is then: what is the TT part of tracefree(df1 df1)?

Work in the local sub-horizon (flat E^3) patch -- the regime that sources observable SIGW and
where the standard kernel lives.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] (1 + e f1 + e^2 f2)^2 at O(e^2) equals f1^2 + 2 f2 (trace absorbed by f2).
  P2 [numeric, tol 1e-12] Single mode and collinear mode pairs have ||TT part|| < 1e-12.
  P3 [numeric] Orthogonal and generic non-collinear mode pairs have nonzero ||TT part|| > 0.1.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp
import numpy as np

# ---- 1. symbolic check of the O(e^2) expansion ----
e, f1, f2 = sp.symbols('e f1 f2', real=True)
g_scalar = (1 + e*f1 + e**2*f2)**2          # conformal factor (1+f)^2, trace channel only
ser = sp.series(g_scalar, e, 0, 3).removeO()
coeff2 = sp.expand(ser.coeff(e,2))
print("conformal factor (1+f)^2 at O(e^2):", coeff2, "  -> trace piece (2 f2 + f1^2), f2 free to absorb trace")
print("=> tracefree(g2) = tracefree(df1 (x) df1)   [radial graph's only traceless 2nd-order content]\n")

# ---- 2. TT projection in flat E^3 ----
def TT_project(M, q):
    q = np.asarray(q, float); qn = q/np.linalg.norm(q)
    P = np.eye(3) - np.outer(qn, qn)            # transverse projector
    PMP = P @ M @ P
    return PMP - 0.5*P*np.trace(PMP)            # (Lambda M)_ij = (PMP)_ij - 1/2 P_ij tr(PM)

def cross_source(k1, k2):
    # tensor structure of the cross term in d_i f1 d_j f1 between modes k1,k2
    k1=np.asarray(k1,float); k2=np.asarray(k2,float)
    return np.outer(k1,k2)+np.outer(k2,k1)

print("TT content of the second-order scalar source d_i f1 d_j f1:\n")
cases = {
    "single mode k=(1,0,0)            ": ((1,0,0),(1,0,0)),
    "collinear  k1=(1,0,0) k2=(2,0,0) ": ((1,0,0),(2,0,0)),
    "orthogonal k1=(1,0,0) k2=(0,1,0) ": ((1,0,0),(0,1,0)),
    "generic    k1=(1,0,0) k2=(0.6,0.8,0.3)": ((1,0,0),(0.6,0.8,0.3)),
}
_amps63 = {}
for name,(k1,k2) in cases.items():
    q = np.asarray(k1,float)+np.asarray(k2,float)   # output wavevector k1+k2
    M = cross_source(k1,k2)
    MTT = TT_project(M, q)
    amp = np.sqrt(np.sum(MTT*MTT))
    _amps63[name.strip()] = float(amp)
    print(f"  {name}:  ||TT part|| = {amp:.4f}   (q=k1+k2={tuple(np.round(q,2))})")

print("""
Reading:
  - single mode / collinear modes  -> TT part = 0
    (source structure is aligned with q = k1+k2, so it is pure scalar/longitudinal;
     the DC/homogeneous piece of a single mode is a constant shear = Bianchi, which
     averages to zero over directions in a statistically isotropic field -- test_67 link)
  - non-collinear mode pairs       -> TT part != 0  ==> this is the scalar-induced TT (SIGW seed)

Amplitude scaling:  source ~ d f1 d f1 ~ (k f1)^2 with f1 ~ Phi ~ zeta ~ 5e-5
  => TT strain ~ zeta^2 ~ 2.5e-9  (modulo an O(1) transfer/Green's-function factor = test_63b)
  => corrugation slope ~ sqrt(strain) ~ zeta ~ 5e-5, subdominant to primordial ~3e-3.

Residual the LEAF must carry = (GR's propagated SIGW solution) - (radial graph's instantaneous
tracefree(df1 df1)); both are O(zeta^2) with the same source, differing by the wave kernel.
That kernel comparison is test_63b.
""")

# ---- G11 gated checks ----
check("P1 [symbolic] O(e^2) conformal factor equals f1^2 + 2*f2", sp.expand(coeff2 - (f1**2 + 2*f2)) == 0)
check("P2 [numeric] single and collinear modes have ||TT|| < 1e-12", _amps63["single mode k=(1,0,0)"] < 1e-12 and _amps63["collinear  k1=(1,0,0) k2=(2,0,0)"] < 1e-12)
check("P3 [numeric] orthogonal and generic pairs have nonzero ||TT|| > 0.1", _amps63["orthogonal k1=(1,0,0) k2=(0,1,0)"] > 0.5 and _amps63["generic    k1=(1,0,0) k2=(0.6,0.8,0.3)"] > 0.1)
sys.exit(1 if FAIL else 0)
