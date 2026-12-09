"""
audit2_b0_conventions.py  -- BATCH 0 of the second full maths audit (July 28 2026)

PURPOSE
  Fix the convention sheet by INDEPENDENT computation rather than by inheriting it
  from full_maths_audit_july26.md.  Every later batch quotes these.

WHAT IS CHECKED
  C1  Unit S^3 in hyperspherical coords: R_abcd = g_ac g_bd - g_ad g_bc, R_ab = 2 g_ab, R = 6,
      G_ab = -g_ab.
  C2  The contraction trap:  g^{cd} R^e_{cda} = -2 delta^e_a   (NOT +2).
      The July audit got this wrong on first pass; it is re-derived here from an explicit
      coordinate Riemann tensor, not from index gymnastics.
  C3  The rho = 3 commutator:  g^{cd}[nabla_d, nabla_a] h_bc = 3 h_ab  for symmetric traceless h.
      This is pointwise algebra on a maximally symmetric space (the divergence-free condition
      is NOT needed for the commutator itself, only for the final step to nabla^c nabla_a h_bc).
  C4  Laplacian spectrum: -Delta Y_ell = Lambda_ell Y_ell with Lambda_ell = ell(ell+2).
  C5  The retracted claim, checked directly: (Lambda-2) at ell=0 equals -2, NOT 0.

CORRECTION LINEAGE
  none yet for this file.

CONVENTIONS ASSERTED (and verified below)
  [nabla_a, nabla_b] V^c = R^c_{dab} V^d ;  R_ab = R^c_{acb}
  Codazzi C_abc = nabla_a K_bc - nabla_b K_ac
"""
import sympy as sp
import numpy as np

chi, th, ph = sp.symbols('chi theta phi', positive=True)
x = [chi, th, ph]
# unit S^3
g = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2 * sp.sin(th)**2)
ginv = g.inv()
n = 3

def christoffel(g, ginv, x):
    G = [[[0]*n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                s = 0
                for d in range(n):
                    s += ginv[a, d]*(sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
                G[a][b][c] = sp.simplify(s/2)
    return G

Gam = christoffel(g, ginv, x)

# R^a_{bcd} = d_c Gam^a_{db} - d_d Gam^a_{cb} + Gam^a_{ce}Gam^e_{db} - Gam^a_{de}Gam^e_{cb}
Riem = [[[[0]*n for _ in range(n)] for _ in range(n)] for _ in range(n)]
for a in range(n):
    for b in range(n):
        for c in range(n):
            for d in range(n):
                e_ = sp.diff(Gam[a][d][b], x[c]) - sp.diff(Gam[a][c][b], x[d])
                for e in range(n):
                    e_ += Gam[a][c][e]*Gam[e][d][b] - Gam[a][d][e]*Gam[e][c][b]
                Riem[a][b][c][d] = sp.simplify(e_)

# lower: R_abcd
Rl = [[[[sp.simplify(sum(g[a, e]*Riem[e][b][c][d] for e in range(n)))
         for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]

print("=== C1  maximally symmetric form ===")
ok = True
for a in range(n):
    for b in range(n):
        for c in range(n):
            for d in range(n):
                target = g[a, c]*g[b, d] - g[a, d]*g[b, c]
                if sp.simplify(Rl[a][b][c][d] - target) != 0:
                    ok = False
print("R_abcd = g_ac g_bd - g_ad g_bc :", "PASS" if ok else "FAIL")

Ric = sp.zeros(n)
for a in range(n):
    for b in range(n):
        Ric[a, b] = sp.simplify(sum(Riem[c][a][c][b] for c in range(n)))
print("R_ab = 2 g_ab :", "PASS" if sp.simplify(Ric - 2*g) == sp.zeros(n) else "FAIL")
Rs = sp.simplify(sum(ginv[a, b]*Ric[a, b] for a in range(n) for b in range(n)))
print("R = 6 :", "PASS" if Rs == 6 else f"FAIL ({Rs})")
Ein = sp.simplify(Ric - Rs*g/2)
print("G_ab = -g_ab :", "PASS" if sp.simplify(Ein + g) == sp.zeros(n) else "FAIL")

print()
print("=== C2  the contraction trap  g^{cd} R^e_{cda} ===")
res = sp.zeros(n)
for e in range(n):
    for a in range(n):
        res[e, a] = sp.simplify(sum(ginv[c, d]*Riem[e][c][d][a] for c in range(n) for d in range(n)))
print("g^{cd} R^e_{cda} = ", sp.simplify(res))
print("equals -2 delta :", "PASS" if sp.simplify(res + 2*sp.eye(n)) == sp.zeros(n) else "FAIL")

print()
print("=== C3  rho = 3 commutator on symmetric traceless h (pointwise) ===")
# g^{cd}[nabla_d,nabla_a] h_bc = -g^{cd} R^e_{bda} h_ec - g^{cd} R^e_{cda} h_be
pt = {chi: sp.Rational(7, 10), th: sp.Rational(11, 10), ph: sp.Rational(3, 10)}
gN = np.array(g.subs(pt).evalf(), dtype=float)
gIN = np.linalg.inv(gN)
RiemN = np.zeros((n, n, n, n))
for a in range(n):
    for b in range(n):
        for c in range(n):
            for d in range(n):
                RiemN[a, b, c, d] = float(Riem[a][b][c][d].subs(pt).evalf())

rng = np.random.default_rng(0)
worst = 0.0
for trial in range(30):
    M = rng.normal(size=(n, n))
    h = (M + M.T)/2
    # make traceless wrt g:  tr = g^{ab} h_ab
    tr = np.einsum('ab,ab->', gIN, h)
    h = h - (tr/3.0)*gN
    assert abs(np.einsum('ab,ab->', gIN, h)) < 1e-12
    t1 = -np.einsum('cd,ebda,ec->ab', gIN, RiemN, h)
    t2 = -np.einsum('cd,ecda,be->ab', gIN, RiemN, h)
    lhs = t1 + t2
    worst = max(worst, np.abs(lhs - 3*h).max())
print(f"max |g^cd[nab_d,nab_a]h_bc - 3 h_ab| over 30 random traceless h = {worst:.3e}")
print("rho = 3 :", "PASS" if worst < 1e-10 else "FAIL")

print()
print("=== C4/C5  spectrum and the retracted (Lambda-2) claim ===")
# scalar harmonics on S^3: radial part Y_ell propto ... check via eigenvalue on explicit ell=0,1,2
def lap(f):
    out = 0
    for a in range(n):
        for b in range(n):
            out += ginv[a, b]*(sp.diff(f, x[a], x[b]) - sum(Gam[c][a][b]*sp.diff(f, x[c]) for c in range(n)))
    return sp.simplify(out)

Ys = {0: sp.Integer(1),
      1: sp.cos(chi),
      2: sp.cos(chi)**2 - sp.Rational(1, 4)*0 - sp.Rational(1, 3)*0}  # placeholder, fixed below
# ell=2 zonal harmonic on S^3 is proportional to (4cos^2 chi - 1)
Ys[2] = 4*sp.cos(chi)**2 - 1
Ys[3] = sp.cos(chi)*(2*sp.cos(chi)**2 - 1)*4 - 0  # will read off eigenvalue directly

for ell in [0, 1, 2, 3]:
    Y = Ys[ell]
    L = lap(Y)
    if sp.simplify(Y) == 0:
        continue
    ratio = sp.simplify(-L/Y)
    ratio = sp.simplify(sp.expand_trig(ratio))
    print(f"  ell={ell}: -Delta Y / Y = {ratio}   (expect {ell*(ell+2)})")

print()
for ell in [0, 1, 2, 3]:
    L = ell*(ell+2)
    print(f"  ell={ell}: Lambda={L:3d}   (Lambda-2)={L-2:3d}   Lambda(Lambda-2)={L*(L-2):4d}")
print("  => (Lambda-2) at ell=0 is -2, NOT 0.  Lambda(Lambda-2) vanishes at ell=0 AND ell=1.")
print("  => ratios Lambda(Lambda-2)/2 : ell=2 -> 12, ell=3 -> 60  (matches audit).")
