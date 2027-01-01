#!/usr/bin/env python3
"""test_777: one quarter turn per step along the advance (P1 Sections 2 and 4; derivation §46, §40a.6, Proposition 2.1a;
Hexagon's note of 29 December 2026 on P1).

For an observer on the leaf the advance is the direction they travel in but do not extend in; they write it with i, the
quarter turn (§46), and the reconstruction does the same to correlators: a component with one step along the advance
takes one i, a component with two takes i^2 = -1. The metric of E^4 is never continued (§4a.2c). Applied index by index:

  Maxwell     F = dsigma ^ E + B       E has one step: it turns, E_E = i E; B has none.
  gravity     N^2 (dsigma + A dx)^2    the lift sits on dsigma dsigma: two steps, the minus sign of -N^2 dt^2, the clock rate
                                       N real; the slip sits on dsigma dx: one step, so frame dragging turns with it.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  [exact] Maxwell: with E_E = i E the E^4 density (E_E^2 + B^2)/2 is (B^2 - E^2)/2, minus Maxwell's Lagrangian.
  P2  [exact] the threading form N^2 (i dt + A dx)^2 + gamma dx^2 is real for real N, gamma exactly when A = -i A_L with
      A_L real, and is then -N^2 (dt - A_L dx)^2 + gamma dx^2, the real Lorentzian form with frame dragging A_L; the lift's
      term carries i^2 = -1 and N stays real.
  P3  [exact] so B_g = curl A = -i curl A_L turns with the slip, while the gravitoelectric field E_g = -grad zeta - d_sigma A,
      with d_sigma = -i d_t, is -grad zeta + d_t A_L: real (two steps), the gravitoelectric field of the Lorentzian
      one-form dt - A_L dx.
  P4  [exact] Proposition 2.1a's tilt: with tan alpha = -i beta the tangent addition rule is Einstein's addition, and
      1/sqrt(1 + tan^2 alpha) = gamma exactly.
  P5  [exact + numeric] the Gudermannian, the budget's real triangle: alpha = gd(eta) gives sin alpha = tanh eta = v/c,
      cos alpha = sech eta = 1/gamma, tan alpha = sinh eta; gd^-1(x) = -i gd(ix); and gd(1) + gd(1) != gd(2): the real
      triangle holds at a point and the turn carries composition.
  P6  [exact] the twist identity of P1 Theorem 6(1) is metric-free, so it holds in both readings: for u = e^z (ds + A)
      with z, A independent of s, u ^ du = e^(2z) (ds + A) ^ dA, with A real (E^4) or A = -i A_L (the observer's).
  C1  control: writing sigma = i t on the metric with a real slip, as P1 first did, leaves an imaginary dt dx coefficient,
      2 i N^2 A: the complex metric of Hexagon's note.

First run (29 December). P3 compared E_g with -grad zeta - d_t A_L and failed on the sign of the second term: with
A = -i A_L and d_sigma = -i d_t, d_sigma A = -d_t A_L, so E_g = -grad zeta + d_t A_L. Both terms are real, which is what P3
tests; the sign is that of the Lorentzian one-form dt - A_L dx, whose connection is (-zeta, -A_L). P3 now compares with
-grad zeta + d_t A_L.
"""
import sympy as sp

ok = []


def check(n, c, s=""):
    ok.append(bool(c))
    print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)


I = sp.I
# P1
E, B = sp.symbols('E B', real=True)
EE = I*E
check("P1 Maxwell: E turns, the E^4 density becomes (B^2 - E^2)/2", sp.simplify((EE**2 + B**2)/2 - (B**2 - E**2)/2) == 0,
      "(E_E^2 + B^2)/2 with E_E = iE equals (B^2 - E^2)/2")

# P2
dt, dx, N, g, A, AL, Ar, Ai = sp.symbols('dt dx N gamma A A_L A_r A_i', real=True)
form = sp.expand(N**2*(I*dt + A*dx)**2 + g*dx**2)
gen = sp.expand(form.subs(A, Ar + I*Ai))
coef_dtdx = sp.expand(gen).coeff(dt).coeff(dx)
real_when = sp.solve([sp.im(coef_dtdx)], [Ar], dict=True)
lor = sp.expand(form.subs(A, -I*AL))
target = sp.expand(-N**2*(dt - AL*dx)**2 + g*dx**2)
check("P2 the threading form is real exactly when the slip is turned, A = -i A_L, and is then the Lorentzian frame-dragging form",
      real_when == [{Ar: 0}] and sp.simplify(lor - target) == 0 and sp.expand(lor).coeff(dt, 2) == -N**2,
      f"Im of the dt dx coefficient vanishes only for Re A = 0; with A = -i A_L: {lor} ; dt^2 coefficient -N^2")

# P3
x, y, z, t = sp.symbols('x y z t', real=True)
zeta = sp.Function('zeta', real=True)(x, y, z)
AL3 = [sp.Function(f'AL{k}', real=True)(x, y, z, t) for k in range(3)]
AE3 = [-I*a for a in AL3]
curl = lambda V: [sp.diff(V[2], y) - sp.diff(V[1], z), sp.diff(V[0], z) - sp.diff(V[2], x), sp.diff(V[1], x) - sp.diff(V[0], y)]
BgE, BgL = curl(AE3), curl(AL3)
d_sigma = lambda f: -I*sp.diff(f, t)                          # sigma = i t, so d/dsigma = -i d/dt
Eg = [-sp.diff(zeta, v) - d_sigma(a) for v, a in zip((x, y, z), AE3)]
EgL = [-sp.diff(zeta, v) + sp.diff(a, t) for v, a in zip((x, y, z), AL3)]
check("P3 B_g turns with the slip; E_g has two steps and is real",
      all(sp.simplify(b + I*bl) == 0 for b, bl in zip(BgE, BgL)) and all(sp.simplify(e - el) == 0 for e, el in zip(Eg, EgL)),
      "curl A = -i curl A_L; -grad zeta - d_sigma A = -grad zeta + d_t A_L")

# P4
b1, b2, b = sp.symbols('beta1 beta2 beta', real=True)
t1, t2 = -I*b1, -I*b2
add = sp.simplify((t1 + t2)/(1 - t1*t2))
gam = sp.simplify(1/sp.sqrt(1 + (-I*b)**2) - 1/sp.sqrt(1 - b**2))
check("P4 Proposition 2.1a: tangent addition is Einstein's addition, and cos alpha is gamma exactly",
      sp.simplify(add - (-I)*(b1 + b2)/(1 + b1*b2)) == 0 and gam == 0, f"tan(alpha1 + alpha2) = {add}")

# P5
eta = sp.symbols('eta', real=True)
gd = lambda u: 2*sp.atan(sp.tanh(u/2))
a = gd(eta)
s_ok = sp.simplify(sp.sin(a) - sp.tanh(eta)) == 0 and sp.simplify(sp.cos(a) - 1/sp.cosh(eta)) == 0
t_ok = sp.simplify(sp.sin(a)/sp.cos(a) - sp.sinh(eta)) == 0
inv = max(abs(sp.N(sp.atanh(sp.sin(v)) + I*2*sp.atan(sp.tanh(I*v/2)))) for v in (0.1, 0.3, 0.7, 1.2))
nadd = sp.N(2*gd(1) - gd(2))
check("P5 the Gudermannian: the budget's real triangle, linked to the turn by gd^-1(x) = -i gd(ix), not additive",
      s_ok and t_ok and inv < 1e-14 and abs(nadd) > 0.1,
      f"sin, cos, tan identities hold; |gd^-1(x) + i gd(ix)| <= {inv:.0e}; gd(1) + gd(1) - gd(2) = {nadd:.4f}")

# P6: the twist identity, metric-free, in 4 variables (s, x, y, z)
s = sp.symbols('s', real=True); X = (s, x, y, z)
zz = sp.Function('z', real=True)(x, y, z)
Af = [sp.Function(f'A{k}', real=True)(x, y, z) for k in range(3)]


def wedge_check(Acomp):
    u = [sp.exp(zz)] + [sp.exp(zz)*c for c in Acomp]               # u = e^z (ds + A_k dx^k)
    du = [[sp.diff(u[j], X[i]) - sp.diff(u[i], X[j]) for j in range(4)] for i in range(4)]
    dA = [[0]*4 for _ in range(4)]
    for i in range(1, 4):
        for j in range(1, 4):
            dA[i][j] = sp.diff(Acomp[j-1], X[i]) - sp.diff(Acomp[i-1], X[j])
    w = [1] + list(Acomp)
    ok_ = True
    for (i, j, k) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
        lhs = u[i]*du[j][k] - u[j]*du[i][k] + u[k]*du[i][j]
        rhs = sp.exp(2*zz)*(w[i]*dA[j][k] - w[j]*dA[i][k] + w[k]*dA[i][j])
        ok_ &= sp.simplify(lhs - rhs) == 0
    return ok_


check("P6 the twist identity is metric-free: it holds for a real slip and for the turned one",
      wedge_check(Af) and wedge_check([-I*c for c in Af]), "u ^ du = e^(2z) (ds + A) ^ dA, componentwise")

# C1
c1 = sp.expand(N**2*(I*dt + A*dx)**2).coeff(dt).coeff(dx)
check("C1 control: sigma = it on the metric with a real slip leaves an imaginary cross term", sp.simplify(c1 - 2*I*N**2*A) == 0,
      f"dt dx coefficient {c1}")

print(f"\n{sum(ok)}/{len(ok)} checks pass")
raise SystemExit(0 if all(ok) else 1)
