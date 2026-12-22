#!/usr/bin/env python3
"""test_690 — every mass and spin multipole on the free-fall leaf (Proposition 33.5): Claude's blind check of Gemini's
Step 4, Theorems 1-2 (test_3067), from the leaf metric alone, by the full Ricci scalar of g0 + eps*dh differentiated
at eps = 0 (not the linearised formula test_3067 uses).

Mass multipole M_l (static, weak field, the Hamilton-Jacobi slip of the free-fall congruence):
    dh_thth = r^2 * 2 M_l P_l / r^(l+1),  dh_phph = sin^2 * dh_thth,  dh_rth = (2/(2l-1)) M_l dP_l/dth / r^l.
Spin multipole S_l: dh_rph = (2/l) sqrt(2M) S_l sin^2 P_l'(cos) / r^(l+1/2).

  P1 [exact]  R^(M_l) = 6 l (l-1)/(2l-1) * M_l P_l / r^(l+3) for l = 1, 2, 3, 4, 6, the l = 2 value 4 M_2 P_2 / r^5
              being row 176's R = 4 Q P_2 / r^5.
  P2 [exact]  the spin dipole (l = 1) changes neither the scalar curvature nor the Ricci tensor (pure gauge, Corollary
              32.5); the spin octupole S_3 leaves the leaf scalar-flat with a nonzero Ricci tensor (not gauge).
  C1 [control] dropping the free-fall slip dh_rth gives -2 l (l-1) M_l P_l / r^(l+3) instead (l = 4: -24, not 72/7).
"""
import sys
import sympy as sp

FAIL = 0


def check(name, ok, detail=""):
    global FAIL
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
    if not ok:
        FAIL += 1


r, th, ph, eps, M, Ml = sp.symbols("r theta phi epsilon M M_l", positive=True)
X = [r, th, ph]
g0 = sp.diag(1, r**2, r**2 * sp.sin(th)**2)


def ricci_first_order(dh):
    """Ricci tensor and scalar of g0 + eps dh to first order in eps."""
    g = g0 + eps * dh
    ginv = g0.inv() - eps * g0.inv() * dh * g0.inv()  # first order
    Gam = [[[sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(3)) / 2 for c in range(3)] for b in range(3)] for a in range(3)]
    Gam = [[[sp.expand(sp.series(Gam[a][b][c], eps, 0, 2).removeO()) for c in range(3)] for b in range(3)]
           for a in range(3)]
    Ric = sp.zeros(3, 3)
    for b in range(3):
        for c in range(3):
            e = sum(sp.diff(Gam[a][b][c], X[a]) for a in range(3)) - sum(sp.diff(Gam[a][b][a], X[c]) for a in range(3))
            e += sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for a in range(3) for d in range(3))
            Ric[b, c] = sp.expand(e).coeff(eps, 1)
    # the flat background's Ricci tensor is zero, so the first-order scalar is g0^{bc} Ric1_bc
    R1 = sp.simplify(sum(g0.inv()[b, c] * Ric[b, c] for b in range(3) for c in range(3)))
    return Ric, R1


def mass_dh(l, slip=True):
    P = sp.legendre(l, sp.cos(th))
    dh = sp.zeros(3, 3)
    dh[1, 1] = r**2 * 2 * Ml * P / r**(l + 1)
    dh[2, 2] = sp.sin(th)**2 * dh[1, 1]
    if slip:
        dh[0, 1] = dh[1, 0] = sp.Rational(2, 2 * l - 1) * Ml * sp.diff(P, th) / r**l
    return dh, P


ok, vals = True, []
for l in (1, 2, 3, 4, 6):
    dh, P = mass_dh(l)
    _, R1 = ricci_first_order(dh)
    want = sp.Rational(6 * l * (l - 1), 2 * l - 1) * Ml * P / r**(l + 3)
    good = sp.simplify(R1 - want) == 0
    ok &= good
    vals.append(f"l={l}: {sp.Rational(6 * l * (l - 1), 2 * l - 1)}")
check("P1 [exact] R^(M_l) = 6l(l-1)/(2l-1) M_l P_l / r^(l+3) by the full Ricci scalar", ok, ", ".join(vals))

S = sp.symbols("S", positive=True)


def spin_dh(l):
    x = sp.Symbol("x")
    Pp = sp.diff(sp.legendre(l, x), x).subs(x, sp.cos(th))
    dh = sp.zeros(3, 3)
    dh[0, 2] = dh[2, 0] = sp.Rational(2, l) * sp.sqrt(2 * M) * S * sp.sin(th)**2 * Pp / r**(l + sp.Rational(1, 2))
    return dh


Ric1, R11 = ricci_first_order(spin_dh(1))
Ric3, R13 = ricci_first_order(spin_dh(3))
dip_zero = sp.simplify(R11) == 0 and all(sp.simplify(Ric1[i, j]) == 0 for i in range(3) for j in range(3))
oct_flat = sp.simplify(R13) == 0
oct_ric = any(sp.simplify(Ric3[i, j]) != 0 for i in range(3) for j in range(3))
check("P2 [exact] the spin dipole is pure gauge (Ricci zero); S_3 is scalar-flat with nonzero Ricci (not gauge)",
      dip_zero and oct_flat and oct_ric, f"dipole Ricci zero {dip_zero}; S_3: R = 0 {oct_flat}, Ricci nonzero {oct_ric}")

dh4, P4 = mass_dh(4, slip=False)
_, R4ns = ricci_first_order(dh4)
check("C1 [control] without the free-fall slip, l = 4 gives -24 M_4 P_4 / r^7, not 72/7",
      sp.simplify(R4ns + 24 * Ml * P4 / r**7) == 0, f"R = {sp.factor(R4ns)}")

print(f"\n{'ALL PASS' if FAIL == 0 else f'{FAIL} FAILED'}")
sys.exit(1 if FAIL else 0)
