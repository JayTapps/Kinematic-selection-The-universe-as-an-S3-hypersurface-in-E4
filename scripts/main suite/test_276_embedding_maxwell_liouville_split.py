#!/usr/bin/env python3
"""
test_276 -- LIFT AND SLIP AS THE GRAVITOELECTRIC AND GRAVITOMAGNETIC POTENTIALS, CORRECTED
(intake test_276, 15 October 2026)

Write-up: KS_extensions_writeup_oct26.md, G1-G3.

Corrected version of the intake's test_276, which passed. Changes: P2 now computes the Frobenius
3-form from the wedge product instead of defining it as -B; P4 adds that only the shear
component of the dipole's quadratic stress is pure l = 2 (the diagonal part carries l = 0).

PRE-REGISTERED:
  P1 [E4] the stack connection (-zeta, A_a) gives E_a = -d_a zeta - d_sigma A_a, B = curl A.
  P2 [E4] for a stationary slip, u = d sigma + A_a dx^a: (u ^ du)_{sigma ij} = F_ij exactly,
          so u ^ du = 0 iff B = 0: B is the vorticity of the worldline congruence.
  P3 [E4] (-Delta_{S^3} - 3) on l-harmonics is l(l+2) - 3 = (l-1)(l+3): zero only at l = 1
          (no net dipole on a closed leaf), positive for l >= 2.
  P4 [E4] for a dipole field, T_r_theta = B_r B_theta is pure l = 2 (proportional to
          d_theta P_2), while T_rr = B_r^2 - B^2/2 has a nonzero l = 0 part, J^2/(3 r^6).
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


sg, x, y, z = sp.symbols('sigma x y z', real=True)
X = [sg, x, y, z]

# ---------------------------------------------------------------- P1
zeta = sp.Function('zeta')(*X)
A = [sp.Function(f'A{c}')(*X) for c in 'xyz']
Acov = [-zeta] + A
F = sp.Matrix(4, 4, lambda i, j: sp.diff(Acov[j], X[i]) - sp.diff(Acov[i], X[j]))
okE = all(sp.simplify(F[i, 0] - (-sp.diff(zeta, X[i]) - sp.diff(A[i - 1], sg))) == 0 for i in (1, 2, 3))
curl = [sp.diff(A[2], y) - sp.diff(A[1], z), sp.diff(A[0], z) - sp.diff(A[2], x), sp.diff(A[1], x) - sp.diff(A[0], y)]
okB = sp.simplify(F[2, 3] - curl[0]) == 0 and sp.simplify(F[3, 1] - curl[1]) == 0 and sp.simplify(F[1, 2] - curl[2]) == 0
check("P1 [E4] E = -grad zeta - d_sigma A and B = curl A from the stack connection", okE and okB)

# ---------------------------------------------------------------- P2
As = [sp.Function(f'S{c}')(x, y, z) for c in 'xyz']
u = [sp.Integer(1)] + As                       # u_flat = d sigma + A_a dx^a, stationary
du = sp.Matrix(4, 4, lambda i, j: sp.diff(u[j], X[i]) - sp.diff(u[i], X[j]))


def wedge3(a, b, c):  # (u ^ du)_{abc} = u_a du_bc + u_b du_ca + u_c du_ab
    return u[a] * du[b, c] + u[b] * du[c, a] + u[c] * du[a, b]


Fs = sp.Matrix(4, 4, lambda i, j: sp.diff(([0] + As)[j], X[i]) - sp.diff(([0] + As)[i], X[j]))
ok = all(sp.simplify(wedge3(0, i, j) - Fs[i, j]) == 0 for i in (1, 2, 3) for j in (1, 2, 3))
check("P2 [E4] (u ^ du)_{sigma ij} = F_ij exactly, so Frobenius holds iff B = 0", ok)

# ---------------------------------------------------------------- P3
l = sp.Symbol('l', integer=True, nonnegative=True)
mult = l * (l + 2) - 3
check("P3 [E4] (-Delta - 3) multiplier factors as (l-1)(l+3): -3, 0, 5 at l = 0, 1, 2",
      sp.factor(mult) == (l - 1) * (l + 3) and [mult.subs(l, k) for k in (0, 1, 2)] == [-3, 0, 5])

# ---------------------------------------------------------------- P4
r, th, J = sp.symbols('r theta J', positive=True)
Br, Bt = 2 * J * sp.cos(th) / r ** 3, J * sp.sin(th) / r ** 3
P2 = (3 * sp.cos(th) ** 2 - 1) / 2
ratio = sp.simplify(Br * Bt / sp.diff(P2, th))
check("P4 [E4] T_r_theta = B_r B_theta is pure l = 2", sp.diff(ratio, th) == 0, f"ratio {ratio}")
Trr = Br ** 2 - (Br ** 2 + Bt ** 2) / 2
l0 = sp.simplify(sp.integrate(Trr * sp.sin(th), (th, 0, sp.pi)) / 2)
check("P4 [E4] T_rr carries an l = 0 part, J^2/(3 r^6): only the shear is pure l = 2",
      sp.simplify(l0 - J ** 2 / (3 * r ** 6)) == 0, f"{l0}")

print(f"\ntest_276: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
