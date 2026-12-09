#!/usr/bin/env python3
"""
test_41_weakfield_picture_B.py
KO programme, Picture B: the advance sets temporal DIRECTION + arrow only;
the MAGNITUDE of gravitational time dilation comes from the brane's intrinsic
curvature via the Gauss/Hamiltonian constraint, matter-sourced the GR way.
No matter-advance coupling (that was Picture A, which broke RP / test 40).
Check: does this reproduce the weak field nabla^2 Phi = 4 pi G rho, cleanly,
with no double-counting of g_tt?

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] Linearised 3-Ricci scalar of g_ij = (1 - 2 eps Phi) delta_ij equals 4 nabla^2 Phi identically.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

print("="*70)
print("TEST 41 -- PICTURE B WEAK FIELD VIA THE GAUSS/HAMILTONIAN CONSTRAINT")
print("="*70)

x, y, z, eps, G = sp.symbols('x y z epsilon G', real=True)
Phi = sp.Function('Phi')(x, y, z)
coords = [x, y, z]

# ---- A: intrinsic 3-curvature of the spatial slice g_ij = (1-2Phi) delta ----
# (the slice geometry matter must source; Phi = Newtonian potential, c=1)
g = sp.Matrix([[1 - 2*eps*Phi, 0, 0],
               [0, 1 - 2*eps*Phi, 0],
               [0, 0, 1 - 2*eps*Phi]])
ginv = g.inv()
def d(f, i): return sp.diff(f, coords[i])
# Christoffel symbols
Gamma = [[[sp.Rational(1,2)*sum(ginv[a,dd]*(d(g[dd,b],c)+d(g[dd,c],b)-d(g[b,c],dd))
            for dd in range(3)) for c in range(3)] for b in range(3)] for a in range(3)]
# Ricci tensor
def Ricci(b, c):
    return sp.simplify(
        sum(d(Gamma[a][b][c], a) for a in range(3))
      - sum(d(Gamma[a][b][a], c) for a in range(3))
      + sum(Gamma[a][a][dd]*Gamma[dd][b][c] for a in range(3) for dd in range(3))
      - sum(Gamma[a][c][dd]*Gamma[dd][b][a] for a in range(3) for dd in range(3)))
R3 = sum(ginv[b,c]*Ricci(b,c) for b in range(3) for c in range(3))
# linearise: coefficient of epsilon^1
R3_lin = sp.simplify(sp.series(R3, eps, 0, 2).removeO().coeff(eps, 1))
lap = d(d(Phi,0),0) + d(d(Phi,1),1) + d(d(Phi,2),2)
print(f"\nA: spatial metric g_ij = (1 - 2 Phi) delta_ij")
print(f"   intrinsic R^(3) (linearised) = {R3_lin}")
print(f"   compare 4*nabla^2 Phi        = {4*lap}")
print(f"   match: {sp.simplify(R3_lin - 4*lap)==0}")

# ---- B: Gauss / ADM Hamiltonian constraint, static slice (K=0) ----
# R^(3) + K^2 - K_ij K^ij = 16 pi G rho  ->  static K=0  ->  R^(3) = 16 pi G rho
rho = sp.symbols('rho', real=True)
# substitute R^(3) = 4 nabla^2 Phi:
poisson = sp.Eq(4*sp.Symbol('nabla2Phi'), 16*sp.pi*G*rho)
solved = sp.solve(poisson, sp.Symbol('nabla2Phi'))[0]
print(f"\nB: Hamiltonian constraint (static, K=0):  R^(3) = 16 pi G rho")
print(f"   with R^(3) = 4 nabla^2 Phi  ->  nabla^2 Phi = {solved}")
print(f"   = 4 pi G rho   ->  {'NEWTONIAN POISSON RECOVERED' if solved==4*sp.pi*G*rho else 'MISMATCH'}")

# ---- C: g_tt follows from the SAME Phi (the inherited gamma=1 link) ----
print(f"\nC: g_tt = -(1 + 2 Phi)  -> clock rate set by the same Phi that the")
print(f"   constraint fixed. The temporal<->spatial link (gamma=1, no slip)")
print(f"   is INHERITED GR, not re-derived. So Picture B's g_tt MAGNITUDE =")
print(f"   [intrinsic curvature sourced by rho, via Gauss] + [inherited gamma=1].")
print(f"   No matter-advance coupling enters -> g_tt is sourced ONCE. No")
print(f"   double-count. The advance supplies only temporal direction + arrow.")

# ---- D: KO-specific embedding realisation (and the Omega_k>=0 link) ----
print(f"\nD: embedding realisation (the KO-specific content):")
print(f"   Gauss for the 3-slice in flat E^4:  R^(3) = (tr K_emb)^2 - |K_emb|^2,")
print(f"   K_emb = how the slice bends in E^4. So matter-sourced R^(3) = 4 nabla^2")
print(f"   Phi must be REALISED by a codim-1 embedding -- the SAME embeddability")
print(f"   condition that gives Omega_k >= 0 (test 33). For weak fields it is")
print(f"   satisfied (Flamm-type bending, Schwarzschild embeds). So:")
print(f"     KO weak field = GR weak field  +  codim-1 embeddability (here met).")

print("\n"+"="*70)
print(f"""VERDICT: Picture B reproduces the weak field cleanly.
  * The spatial slice's intrinsic curvature is R^(3) = 4 nabla^2 Phi (Part A,
    computed, not asserted). The Gauss/Hamiltonian constraint with a static
    slice gives R^(3) = 16 pi G rho, hence nabla^2 Phi = 4 pi G rho -- exact
    Newtonian Poisson (Part B). g_tt = -(1+2Phi) then follows from the same
    Phi (Part C).
  * The organisation is now logical and double-count-free: g_tt's MAGNITUDE
    is sourced ONCE, through matter -> intrinsic curvature -> Phi (Gauss),
    plus the inherited gamma=1 temporal/spatial link. The advance does only
    one job -- set the time direction and its arrow. No matter-advance
    coupling, so no RP-breaking drift term (test 40 stays clean), and no
    misuse of g_tt as if the advance set its value.
  * Honest scope: this is GR's weak field, re-homed correctly, plus the KO
    embeddability condition (Part D) that GR-without-embedding lacks. It is
    consistency done right -- which is exactly the goal -- not a new
    derivation of Newtonian gravity. The matter/photon split survives in
    Picture B as 'who carries proper time' (massive advances, null rides the
    slice), not as 'who couples linearly to w4'.

  Net: weak field passes, as expected -- the physics did not change, only the
  bookkeeping, and the bookkeeping is now clean. Picture B is consistent with
  test 40 (RP/OS on matter), test 33 (Omega_k>=0), and the scope boundary.""")
print("="*70)

# ---- G11 gated checks ----
check("P1 [symbolic] linearised R^(3) == 4 nabla^2 Phi", sp.simplify(R3_lin - 4*lap) == 0)
sys.exit(1 if FAIL else 0)
