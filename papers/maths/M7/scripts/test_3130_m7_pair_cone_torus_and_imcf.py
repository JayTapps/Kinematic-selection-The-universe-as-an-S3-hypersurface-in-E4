"""test_3130: M7 Section 5.4, Formulation B in the pair cone kappa_i + kappa_j > 0.

Pre-registered checks (PASS criteria stated in each line):
  P1  F = s1 s2 - 9 s3 = sum_cyc k1 (k2 - k3)^2 = sum_cyc x (x - y)(x - z) with x, y, z the pair sums
      k2 + k3, k3 + k1, k1 + k2, and 2 s1 = x + y + z (exact, sympy: differences expand to 0).
  P2  Schur: with x = z + a + b, y = z + b (x >= y >= z, any order by symmetry) F expands to a polynomial in
      a, b, z with every coefficient >= 0, so F >= 0 on the closed cone; on the open cone F = 0 forces a = b = 0
      (umbilic). In the cone s2 can be negative: k = (1, 1, -9/10) has pair sums (1/10, 1/10, 2), s2 = -4/5, F > 0.
  P3  First variations under inverse mean curvature flow X_t = nu / s1, checked by finite differences on a
      non-round SO(3)-symmetric sphere of E^4 (r = 1 + 0.15 cos 2 theta + 0.05 cos 4 theta):
      dW0/dt = W0, dW2/dt = 3 int s3/s1 dV, and d/dt (W2 W0^(-1/3)) = -(1/3) W0^(-1/3) int F/s1 dV,
      each to relative error < 1e-6; Gauss-Bonnet W3 = 2 pi^2 to < 1e-10.
  P4  The torus theorem's steps on a non-convex SO(2) x SO(2) sphere psi(s) = (pi/2) s + c sin(2 pi s), c = 0.45:
      the sphere lies in the open pair cone with min s2 < 0; psi stays in (0, pi/2); the increasing rearrangement
      psi* keeps W2 (Lemma 3.1, to 1e-12 relative), raises rho1 and rho2 pointwise and W0, and is convex;
      Q_B(Sigma) > Q_B(Sigma*) >= 1.
  P5  The scale-free limit: on round spheres (W2 W0^(-1/3))^3 = 108 pi^4 for every radius (exact).
  C1  Control: M7 Theorem 4.1's vertex triple (1, -a, -a), a = 5600/12167, is outside the cone (pair sum -2a)
      and has F = -2a(1 + a)^2 < 0, so the Regime IIa counterexample is not a counterexample in the cone.
  C2  Control: Schur's inequality needs the cone: (x, y, z) = (1, 1, -1) gives F = -4 < 0.
  C3  Control: the variation check detects a wrong formula: replacing 3 int s3/s1 by 2 int s3/s1 misses
      dW2/dt by more than 10 %.
Run: python3 -I test_3130_m7_pair_cone_torus_and_imcf.py   (exit 0 iff every check passes)
"""
import sys
import numpy as np
import sympy as sp

results = []


def check(name, ok, detail):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


# ---------------- P1, P2, C1, C2: the Schur identity ----------------
k1, k2, k3 = sp.symbols('k1 k2 k3', real=True)
s1 = k1 + k2 + k3
s2 = k1*k2 + k2*k3 + k3*k1
s3 = k1*k2*k3
F = s1*s2 - 9*s3
x, y, z = k2 + k3, k3 + k1, k1 + k2
schur = x*(x - y)*(x - z) + y*(y - z)*(y - x) + z*(z - x)*(z - y)
cyc = k1*(k2 - k3)**2 + k2*(k3 - k1)**2 + k3*(k1 - k2)**2
d1 = sp.expand(F - cyc)
d2 = sp.expand(F - schur)
d3 = sp.expand(2*s1 - (x + y + z))
check("P1 F = sum k1(k2-k3)^2 = Schur form in the pair sums", d1 == 0 and d2 == 0 and d3 == 0,
      f"F - cyclic = {d1}, F - Schur = {d2}, 2 s1 - (x+y+z) = {d3}")

X, Y, Z, a, b = sp.symbols('X Y Z a b', nonnegative=True)
schurXYZ = X*(X - Y)*(X - Z) + Y*(Y - Z)*(Y - X) + Z*(Z - X)*(Z - Y)
sub = sp.Poly(sp.expand(schurXYZ.subs({X: Z + a + b, Y: Z + b})), a, b, Z)
coeffs = sub.coeffs()
allpos = all(c >= 0 for c in coeffs)
# on the open cone z > 0: F = 0 forces a = b = 0
zero_terms = sp.factor(sub.as_expr())
kin = {k1: 1, k2: 1, k3: sp.Rational(-9, 10)}
pairs = [sp.nsimplify(e.subs(kin)) for e in (x, y, z)]
s2v, Fv = s2.subs(kin), F.subs(kin)
check("P2 Schur: F >= 0 on the cone, and s2 < 0 is possible there",
      allpos and min(pairs) > 0 and s2v < 0 and Fv > 0,
      f"F(z+a+b, z+b, z) = {sp.expand(sub.as_expr())} (coefficients {coeffs}, all >= 0: {allpos}); "
      f"k = (1, 1, -9/10): pair sums {pairs}, s2 = {s2v}, F = {Fv}")

aa = sp.Rational(5600, 12167)
kv = {k1: 1, k2: -aa, k3: -aa}
Fc = sp.simplify(F.subs(kv))
check("C1 [control] M7 Theorem 4.1's vertex is outside the cone and F < 0 there",
      sp.simplify(Fc + 2*aa*(1 + aa)**2) == 0 and Fc < 0 and (k2 + k3).subs(kv) < 0,
      f"pair sum = {(k2 + k3).subs(kv)} = {float((k2 + k3).subs(kv)):.4f}, F = {float(Fc):.4f} = -2a(1+a)^2")

Fneg = schurXYZ.subs({X: 1, Y: 1, Z: -1})
check("C2 [control] Schur needs x, y, z >= 0", Fneg == -4, f"F(1, 1, -1) = {Fneg}")

# ---------------- P3, C3: first variations under IMCF on an SO(3)-symmetric sphere ----------------
th, eps = sp.symbols('theta epsilon', real=True)
r = 1 + sp.Rational(15, 100)*sp.cos(2*th) + sp.Rational(5, 100)*sp.cos(4*th)
Xc = sp.Matrix([r*sp.cos(th), r*sp.sin(th)])          # meridian in the (axis, rho) half-plane


def geom(C):
    Cp = C.diff(th)
    Cpp = Cp.diff(th)
    sp_ = sp.sqrt(Cp[0]**2 + Cp[1]**2)
    N = sp.Matrix([Cp[1], -Cp[0]])/sp_                 # outward unit normal
    km = (Cp[0]*Cpp[1] - Cp[1]*Cpp[0])/sp_**3          # meridian curvature
    rho = C[1]
    return Cp, sp_, N, km, rho


Cp0, sp0, N0, km0, rho0 = geom(Xc)
ko0 = N0[1]/rho0
sig1_0 = km0 + 2*ko0
f_imcf = 1/sig1_0
Yc = Xc + eps*f_imcf*N0
Cp1, sp1, N1, km1, rho1 = geom(Yc)
# integrands (bounded at the poles): dV = 4 pi rho^2 ds, kappa_o = N_rho / rho
Nr = N1[1]
w0 = 4*sp.pi*rho1**2*sp1
w2 = 4*sp.pi*sp1*(2*km1*Nr*rho1 + Nr**2)               # s2 dV = (2 km ko + ko^2) 4 pi rho^2 ds
w3 = 4*sp.pi*sp1*km1*Nr**2                              # s3 dV = km ko^2 4 pi rho^2 ds
sig1_dV = 4*sp.pi*sp1*(km1*rho1**2 + 2*Nr*rho1)         # s1 dV
s2_dV, s3_dV = w2, w3
fW0 = sp.lambdify((th, eps), w0, 'numpy')
fW2 = sp.lambdify((th, eps), w2, 'numpy')
fW3 = sp.lambdify((th, eps), w3, 'numpy')
fS1 = sp.lambdify((th, eps), sig1_dV, 'numpy')
fKm = sp.lambdify((th, eps), km1, 'numpy')
fNr = sp.lambdify((th, eps), Nr, 'numpy')
fRho = sp.lambdify((th, eps), rho1, 'numpy')
fSp = sp.lambdify((th, eps), sp1, 'numpy')

nodes, weights = np.polynomial.legendre.leggauss(400)
T = 0.5*np.pi*(nodes + 1.0)
Wt = 0.5*np.pi*weights


def integ(fn, e):
    return float(np.sum(Wt*fn(T, e)))


W0, W2, W3 = integ(fW0, 0.0), integ(fW2, 0.0), integ(fW3, 0.0)
km_, Nr_, rho_, sp_v = fKm(T, 0.0), fNr(T, 0.0), fRho(T, 0.0), fSp(T, 0.0)
ko_ = Nr_/rho_
s1p, s2p, s3p = km_ + 2*ko_, 2*km_*ko_ + ko_**2, km_*ko_**2
dV = 4*np.pi*rho_**2*sp_v
I3 = float(np.sum(Wt*dV*s3p/s1p))
IF = float(np.sum(Wt*dV*(s1p*s2p - 9*s3p)/s1p))
h = 1e-4
dW0 = (integ(fW0, h) - integ(fW0, -h))/(2*h)
dW2 = (integ(fW2, h) - integ(fW2, -h))/(2*h)
Q = lambda e: integ(fW2, e)*integ(fW0, e)**(-1.0/3.0)
dQ = (Q(h) - Q(-h))/(2*h)
predQ = -(1.0/3.0)*W0**(-1.0/3.0)*IF
e0 = abs(dW0 - W0)/W0
e2 = abs(dW2 - 3*I3)/abs(3*I3)
eQ = abs(dQ - predQ)/abs(predQ)
gb = abs(W3 - 2*np.pi**2)
check("P3 IMCF first variations on a non-round SO(3) sphere",
      e0 < 1e-6 and e2 < 1e-6 and eQ < 1e-6 and gb < 1e-10 and min(s1p) > 0,
      f"dW0/dt = {dW0:.10f} vs W0 = {W0:.10f} (rel {e0:.1e}); dW2/dt = {dW2:.10f} vs 3 int s3/s1 = {3*I3:.10f} "
      f"(rel {e2:.1e}); d(W2 W0^-1/3)/dt = {dQ:.3e} vs -(1/3)W0^-1/3 int F/s1 = {predQ:.3e} (rel {eQ:.1e}); "
      f"|W3 - 2pi^2| = {gb:.1e}; min s1 = {min(s1p):.3f}")
e2wrong = abs(dW2 - 2*I3)/abs(dW2)
check("C3 [control] a wrong variation formula is detected", e2wrong > 0.1,
      f"|dW2/dt - 2 int s3/s1| / |dW2/dt| = {e2wrong:.3f}")

# ---------------- P4: the torus theorem's steps ----------------
M = 200001
s = np.linspace(0.0, 1.0, M)
c = 0.45
psi = 0.5*np.pi*s + c*np.sin(2*np.pi*s)
dpsi = 0.5*np.pi + 2*np.pi*c*np.cos(2*np.pi*s)


def cumtrap(v):
    out = np.zeros_like(v)
    out[1:] = np.cumsum(0.5*(v[1:] + v[:-1])*np.diff(s))
    return out


def surface(ps, dps):
    S = np.sin(ps)
    C = np.cos(ps)
    cs = cumtrap(S)
    rho1 = cs[-1] - cs                                  # int_s^1 sin psi
    rho2 = cumtrap(C)                                   # int_0^s cos psi
    W2 = 4*np.pi**2*np.trapezoid(S + C - S*C, s)        # Lemma 3.1 with r0, r_pi/2 written as integrals
    W0 = 4*np.pi**2*np.trapezoid(rho1*rho2, s)
    return rho1, rho2, W2, W0


rho1a, rho2a, W2a, W0a = surface(psi, dpsi)
inner = slice(2000, M - 2000)
ka = dpsi[inner]
kb = np.cos(psi[inner])/rho1a[inner]
kc = np.sin(psi[inner])/rho2a[inner]
pairmin = min(np.min(ka + kb), np.min(ka + kc), np.min(kb + kc))
s2min = np.min(ka*kb + ka*kc + kb*kc)
trap_ok = psi[1:-1].min() > 0 and psi[1:-1].max() < 0.5*np.pi
psis = np.sort(psi)                                     # increasing rearrangement on the uniform grid
dpsis = np.gradient(psis, s)
rho1s, rho2s, W2s, W0s = surface(psis, dpsis)
QB = W2a**3/(108*np.pi**4*W0a)
QBs = W2s**3/(108*np.pi**4*W0s)
up = np.all(rho1s >= rho1a - 1e-12) and np.all(rho2s >= rho2a - 1e-12)
convex = np.all(dpsis >= -1e-9)
check("P4 the pair-cone torus theorem's steps on a non-convex sphere",
      pairmin > 0 and s2min < 0 and trap_ok and abs(W2s - W2a)/W2a < 1e-12 and up and W0s > W0a and convex
      and QB > QBs >= 1,
      f"c = {c}: min pair sum = {pairmin:.3f} > 0, min s2 = {s2min:.3f} < 0, psi in ({psi[1:-1].min():.3f}, "
      f"{psi[1:-1].max():.3f}); W2 = {W2a:.6f}, W2* = {W2s:.6f}; W0 = {W0a:.6f} < W0* = {W0s:.6f}; "
      f"rho's raised pointwise: {up}; psi* nondecreasing: {convex}; Q_B = {QB:.5f} > Q_B* = {QBs:.5f} >= 1")

# ---------------- P5: the round limit ----------------
A = sp.symbols('A', positive=True)
lim = sp.simplify((6*sp.pi**2*A*(2*sp.pi**2*A**3)**sp.Rational(-1, 3))**3)
check("P5 the scale-free quantity's cube is 108 pi^4 on every round sphere", sp.simplify(lim - 108*sp.pi**4) == 0,
      f"(W2 W0^(-1/3))^3 on S^3(A) = {lim}")

n_pass = sum(results)
print(f"\nSUMMARY: {n_pass} PASS, {len(results) - n_pass} FAIL")
sys.exit(0 if all(results) else 1)
