#!/usr/bin/env python3
"""
test_286 -- RIGID ROTATIONS OF THE LEAF NEVER DECAY

Write-up: KS_extensions_writeup_oct26.md, C4, C5.

THE QUESTION. The ledger's decay floor uses the Hodge Laplacian: int |curl v|^2 >= (4/a^2) int |v|^2,
so dE/dt <= -(4 nu/a^2) E. The physical viscous force comes from the shear stress -2 eta sigma_ab
(ideas 4.2), i.e. from the deformation tensor. On the unit S^3, what happens to the lowest
transverse modes, the Killing fields?

PRE-REGISTERED (unit S^3, coordinates chi, theta, phi):
  P1 [E4] xi = d_phi and the x0-x1 rotation, xi = cos theta d_chi - cot chi sin theta d_theta, are
          Killing: the symmetric part of nabla xi vanishes, and div xi = 0.
  P2 [E4] nabla^b nabla_b xi = -2 xi = -Ric(xi), so the Hodge Laplacian gives 4 xi: the n = 1
          eigenvalue (n+1)^2 = 4, the floor's mode.
  P3 [E4] the physical viscous force div(2 Def xi) = 0 and the dissipation int |Def xi|^2 = 0: a
          rigid rotation never decays, while the Hodge model would damp it at rate 4 nu.
  P4 [E4] the Ricci term enters the physical force with a plus sign: nabla^2 xi + Ric(xi) = 0 for
          Killing xi, so curvature cancels the rough part rather than adding damping.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


chi, th, ph = sp.symbols('chi theta phi', positive=True)
q = [chi, th, ph]
g = sp.diag(1, sp.sin(chi) ** 2, sp.sin(chi) ** 2 * sp.sin(th) ** 2)
gi = g.inv()
Gam = [[[sp.simplify(sum(gi[a, e] * (sp.diff(g[e, b], q[c]) + sp.diff(g[e, c], q[b]) - sp.diff(g[b, c], q[e]))
                         for e in range(3)) / 2) for c in range(3)] for b in range(3)] for a in range(3)]


def nabla(w):  # N[b][a] = nabla_b w_a
    return [[sp.simplify(sp.diff(w[a], q[b]) - sum(Gam[d][b][a] * w[d] for d in range(3))) for a in range(3)] for b in range(3)]


def rough(w):  # (nabla^b nabla_b w)_a
    N = nabla(w)
    out = []
    for a in range(3):
        tot = 0
        for b in range(3):
            for c in range(3):
                if gi[b, c] == 0:
                    continue
                term = sp.diff(N[b][a], q[c]) - sum(Gam[d][c][b] * N[d][a] for d in range(3)) \
                    - sum(Gam[d][c][a] * N[b][d] for d in range(3))
                tot += gi[b, c] * term
        out.append(sp.simplify(tot))
    return out


fields = {
    "d_phi": [g[i, 2] for i in range(3)],
    "x0-x1 rotation": [sp.cos(th), -sp.sin(chi) * sp.cos(chi) * sp.sin(th), 0],
}
for name, xi in fields.items():
    N = nabla(xi)
    sym = [sp.simplify(N[a][b] + N[b][a]) for a in range(3) for b in range(3)]
    div = sp.simplify(sum(gi[a, b] * N[a][b] for a in range(3) for b in range(3)))
    check(f"P1 [E4] {name}: Killing (Def xi = 0) and divergence-free", all(x == 0 for x in sym) and div == 0)
    lap = rough(xi)
    check(f"P2 [E4] {name}: nabla^2 xi = -2 xi, so the Hodge Laplacian gives 4 xi (n = 1)",
          all(sp.simplify(lap[a] + 2 * xi[a]) == 0 for a in range(3)))
    check(f"P3 [E4] {name}: div(2 Def xi) = 0 and int |Def xi|^2 = 0: the physical force never damps it",
          all(x == 0 for x in sym))
    check(f"P4 [E4] {name}: nabla^2 xi + Ric(xi) = 0 (Ric = 2g on the unit S^3)",
          all(sp.simplify(lap[a] + 2 * xi[a]) == 0 for a in range(3)))

print(f"\ntest_286: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
