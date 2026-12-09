#!/usr/bin/env python3
# ---- reading note, 8 October 2026 ------------------------------------------
# Read this script with derivation section 4a.2c as restated on 8 October 2026.
# E4 is space, and the only bridge to spacetime is OS, run forwards or in
# reverse. A "frame" below is a weight on the same E4 and the same leaves, never
# a second space. The checks stand as mathematics. P1, P3 and P5 are the OS
# content: de Sitter's time reflection is reflection through the leaf r = ell,
# its boosts are that leaf's l = 1 tilts, and on the reflection leaf the
# inflaton's Green function is G_min = G_conf + 2 G_P. P2's [M] lines continue
# the weighted metric (sigma = i t): a cross-check against the standard
# picture, not the route KS uses. "The flat frame has no real continuation" is
# not a defect, because KS never continues the metric of E4. RESULT's "Euclidean
# de Sitter in another frame" and "a real Lorentzian region attaches" are
# superseded by that reading. Output left as run. See RETRACTIONS_sep26.md,
# 8 October 2026, "test_272's framing".
"""
test_272 -- THE STACK'S FOUR-SPHERE FRAME: THE REFLECTION LEAF IS THE EQUATOR OF EUCLIDEAN DE
            SITTER, AND ON THE STACK THE INFLATON IS THE CORRUGATION PLUS A WELL ON THAT LEAF

THE QUESTION. Jay (6 October), verbatim: "okay but what is an inflaton when its unboosted across
the OS axis? i dunno if we have thought deeply enough about how it wll look in e4. also can we not
do the OS pipeline reverse? before the b tensor modes? surely we need to see what this looks like,
then we know what geometry can and cannot supply". This is part 1 of that reverse pipeline: the
arena, and the operators restricted to the reflection leaf. Quoted:
  §4a.2, verbatim: "The gap that matters. The inflaton is minimally coupled and effectively
  massless, so it falls between both branches. Any claim that the framework's reflection
  positivity underwrites primordial fluctuations must carry this scope."
  test_262 P1, verbatim: "Minimal coupling on flat E^4 IS conformal coupling on the stack, and
  nothing is chosen."
  test_266 C2, verbatim: "Lap^2 gives P proportional to 1/(n lambda), which is test_263 P3's
  flat spectrum with n^2/(n^2 - 1) included; Lap gives 1/n, test_263 P2's n_s = 3."

THE SETTING, [E4]. Flat E^4 = e^(2u)(du^2 + gamma), u = ln r, leaves r = const. Any leaf r = ell
can be the reflection leaf; u0 = ln ell and sigma = u - u0 is the advance measured from it. A
frame is a conformal factor F(sigma)^2 (dsigma^2 + gamma). Three frames matter: flat,
F = ell e^sigma; the stack (cylinder), F = 1; and F = ell sech(sigma). This side has no time and
no dynamics: sigma is advance. [OS] is the reflection sigma -> -sigma, and [M] readings continue
sigma = i t and are labelled as such.

PRE-REGISTERED:
  P0 [E4] THE STACK IS A FOUR-SPHERE. The stereographic map X_i = 2 ell^2 x_i/(r^2 + ell^2),
          X5 = ell (r^2 - ell^2)/(r^2 + ell^2) puts flat E^4 on the round S^4 of radius ell in R^5
          and pulls its metric back to Omega^2 dx^2, Omega = 2 ell^2/(ell^2 + r^2). In advance
          language e^(2u) Omega^2 = ell^2 sech^2(sigma), the frame F = ell sech(sigma). It has
          Ric = (3/ell^2) g, R = 12/ell^2 and volume (8 pi^2/3) ell^4: Euclidean de Sitter. Leaves
          are latitudes X5 = ell tanh(sigma) of proper radius ell sech(sigma) = 2 ell^2 r/(ell^2 + r^2)
          = ell sin(rho/ell), rho = 2 ell arctan(r/ell). r = 0 is the south pole, r -> infinity the
          north pole, r = ell the equator. Background (ks_speclib): S^3 level n has eigenvalue
          n^2 - 1.
  P1 [OS] THE REFLECTION IS THE EQUATOR'S. sigma -> -sigma (r -> ell^2/r) pulls the flat frame
          back to (ell/r)^4 times itself, so it is only conformal there. It is an isometry of the
          stack frame and of the S^4 frame. The fixed leaf has the largest proper radius, ell:
          the equator. The advance d/dsigma is conformal Killing on S^4 with factor
          -2 tanh(sigma), which vanishes only on the reflection leaf. Moving the reflection leaf by
          an advance c gives the S^4 frame of radius ell e^c.
  P2 [OS] THE JUNCTION, AND THE [M] READING. Leaf bending is k = F'/F^2:
            flat: 1/r, never zero;
            stack: 0 on every leaf;
            S^4: (ell^2 - r^2)/(2 ell^2 r), zero only on the reflection leaf.
          In proper advance s from the equator, a = ell cos(s/ell) obeys (1 - a'^2)/a^2 = 1/ell^2.
          With s = i tau this becomes a = ell cosh(tau/ell) and (1 + adot^2)/a^2 = 1/ell^2, closed
          de Sitter [M], since a'^2 -> -adot^2. At the junction a' = adot = 0. The continued frame
          ell^2 sec^2(t)(-dt^2 + gamma) has Ric = (3/ell^2) g [M]. The stack frame continues to the
          static Einstein universe (R = 6, Ric_tt = 0). The flat factor ell^2 e^(2it) is complex.
  P3 [OS] UNDOING THE BOOSTS. The S^4 rotations in the (X_i, X5) planes push forward to
          V_i = -(ell^2 d_i + K_i)/(2 ell), with K_i = 2 x_i (x.d) - r^2 d_i. These are Killing for
          Omega^2 dx^2 (ell^2 d_i - K_i is not). On the reflection leaf their normal part is -x_i,
          a pure l = 1 tilt (ks_speclib Rayleigh quotient 3). With X0 = i X5, the de Sitter boost
          X0 d_i + X_i d_0 equals i times the rotation. So de Sitter's four boosts, undone, are the
          four l = 1 tilts of the reflection leaf. Those tilts move the foliation's centre, a
          freedom the corpus already holds as a zero mode: §24.8's tie zero at l = 1, test_271 P2's
          lambda - 3 = 0, and test_265 B1's bounce.
  P4 [E4] THE OPERATORS. On S^3 level n, at unit radius, the S^4 Laplacian
          D = -cosh^4 d(sech^2 d .) + cosh^2 (n^2 - 1) satisfies:
          (a) D (D + 2) = cosh^4(sigma) (-d^2 + (n-1)^2)(-d^2 + (n+1)^2). test_266's Lap^2, the
              stack's Paneitz operator, is the S^4 Paneitz operator.
          (b) D + 2 = cosh^3(sigma) (-d^2 + n^2) sech(sigma). The S^4 conformal Laplacian is
              test_262's stage operator, the corrugation's.
          (c) D (cosh(sigma) h) = cosh^3(sigma) (-d^2 + n^2 - 2 sech^2(sigma)) h. A field that is
              minimally coupled on S^4 is the corrugation's operator plus a reflectionless
              Poschl-Teller well of depth 2. The well is centred on the reflection leaf and is one
              unit of advance (one e-fold of radius) wide.
          (d) On S^4 harmonics (sech^(n-1) times a Gegenbauer polynomial in tanh), D = L(L+3) and
              D + 2 = (L+1)(L+2). So the Paneitz eigenvalue is L(L+1)(L+2)(L+3), and
              P^-1 = (D^-1 - (D+2)^-1)/2.
  P5 [OS] ON THE REFLECTION LEAF. Per level n >= 2 at sigma = sigma' = 0:
            corrugation: G = cosh(s) cosh(s') e^(-n|s - s'|)/(2n), giving 1/(2n);
            Paneitz: G = [e^(-(n-1)|ds|)/(2(n-1)) - e^(-(n+1)|ds|)/(2(n+1))]/(4n), giving
              1/(4n(n^2 - 1));
            inflaton (minimal): G from the exact well solutions h = (tanh s -+ n) e^(+-n s),
              regular at both poles, giving n/(2(n^2 - 1)).
          G_min = G_conf + 2 G_P holds off the leaf as well. In position space on the leaf
          (ks_speclib, Funk-Hecke) the three kernels are 1/(4 pi^2 chord^2),
          -(1/8 pi^2) ln chord, and the inflaton's 1/(4 pi^2 chord^2) - (1/4 pi^2) ln chord.
          Per log interval the corrugation piece is blue (n_s - 1 = +2) and the Paneitz piece is
          flat; the two are equal at n^2 = 2, the leaf's own scale. At n = 1 both D^-1 and P^-1
          diverge: that is the homogeneous mode.

KNOWN PHYSICS. Euclidean de Sitter is the round S^4 (Gibbons and Hawking 1977). The no-boundary
state takes half of it and joins Lorentzian de Sitter at the equator (Hartle and Hawking 1983).
A real Euclidean-Lorentzian junction needs a slice with K_ij = 0 (Gibbons and Hartle 1990). The
S^4 Paneitz operator has eigenvalues L(L+1)(L+2)(L+3) (Branson; Beckner 1993). The massless
minimally coupled scalar on S^4 has a constant zero mode and no de Sitter-invariant vacuum (Allen
1985; Allen and Folacci 1987). Its global de Sitter mode equation, which test_262 P4 solved on
the [M] side, is the continued Poschl-Teller well. All of this is standard. What is new here is
the identification: the stack with its reflection is this S^4 in another frame. So the inflaton
has an [E4] home on the stack, and the flat Lap^2 measure is half the difference between the
inflaton's Green function and the corrugation's. The physical expansion stays inherited: H = 1/ell
is a statement in this frame, and which leaf reflects (ell) is not fixed by the geometry.
"""
import os
import sys
import math
import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'libraries'))
import ks_speclib as LB                                  # noqa: E402

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


_rng = np.random.default_rng(272)


def vanishes(expr, tol=1e-10):
    """Zero by simplification; if simplify cannot decide, by evaluation at random real points."""
    e = sp.simplify(sp.expand(expr))
    if e == 0:
        return True
    e = sp.simplify(sp.expand(e.rewrite(sp.exp)))
    if e == 0:
        return True
    fs = sorted(e.free_symbols, key=str)
    f = sp.lambdify(fs, e, 'mpmath')
    for _ in range(8):
        if abs(complex(f(*[_rng.uniform(0.15, 1.4) for _ in fs]))) > tol:
            return False
    return True


def ricci(g, X):
    N = len(X)
    gi = g.inv()
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b])
                                         - sp.diff(g[b, c], X[d])) for d in range(N)) / 2)
             for c in range(N)] for b in range(N)] for a in range(N)]
    Ric = sp.zeros(N, N)
    for b in range(N):
        for c in range(N):
            Ric[b, c] = sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                            + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(N))
                            for a in range(N))
    return Ric


ell = sp.Symbol('ell', positive=True)
s, t = sp.symbols('sigma t', real=True)
chi, th = LB.chi, LB.th
x = sp.symbols('x1:5', real=True)
r2 = sum(xi**2 for xi in x)
Om = 2 * ell**2 / (ell**2 + r2)


def frame_metric(F2, sign=1):
    return sp.diag(sign * F2, F2, F2 * sp.sin(chi)**2, F2 * sp.sin(chi)**2 * sp.sin(th)**2)


# ---------------------------------------------------------------- P0 the stack is a four-sphere
LB.set_grid(40)
vol3 = LB.I(np.ones(LB.CC.shape))
cz = sp.cos(chi)
harm = [(2, LB.x4), (3, LB.x1 * LB.x2), (4, 8 * cz**3 - 4 * cz)]
rq = [LB.I(LB.grad2(Y)) / LB.I(LB.ev(Y)**2) for _, Y in harm]
ok0 = abs(vol3 - 2 * math.pi**2) < 1e-8 and all(abs(q - (nn**2 - 1)) < 1e-8 for (nn, _), q in zip(harm, rq))

Xmap = [2 * ell**2 * xi / (r2 + ell**2) for xi in x] + [ell * (r2 - ell**2) / (r2 + ell**2)]
ok0 &= sp.simplify(sum(Xa**2 for Xa in Xmap) - ell**2) == 0
J = sp.Matrix([[sp.diff(Xa, xb) for xb in x] for Xa in Xmap])
JJ = J.T * J
ok0 &= all(sp.simplify(JJ[i, j] - (Om**2 if i == j else 0)) == 0 for i in range(4) for j in range(4))

rs = sp.Symbol('r', positive=True)
on_ray = {x[0]: rs, x[1]: 0, x[2]: 0, x[3]: 0}
at_sigma = lambda e: sp.simplify(e.subs(on_ray).subs(rs, ell * sp.exp(s)).rewrite(sp.exp))
ok0 &= vanishes(at_sigma(r2 * Om**2) - ell**2 * sp.sech(s)**2)                 # e^(2u) Omega^2
ok0 &= vanishes(at_sigma(Xmap[4]) - ell * sp.tanh(s))                          # latitude
ok0 &= vanishes(at_sigma(sp.sqrt(r2) * Om) - ell * sp.sech(s))                 # proper radius
rho = 2 * ell * sp.atan(rs / ell)
ok0 &= sp.simplify(sp.diff(rho, rs) - Om.subs(on_ray)) == 0
ok0 &= sp.simplify(sp.expand_trig(ell * sp.sin(rho / ell)) - 2 * ell**2 * rs / (ell**2 + rs**2)) == 0

F_s4 = ell * sp.sech(s)
g_s4 = frame_metric(F_s4**2)
Ric = ricci(g_s4, [s, chi, th, LB.ph])
ok_ein = all(vanishes(Ric[i, j] - 3 / ell**2 * g_s4[i, j]) for i in range(4) for j in range(4))
Rsc = sp.simplify(sum(g_s4.inv()[i, i] * Ric[i, i] for i in range(4)))
vol4 = 2 * mp.pi**2 * mp.quad(lambda z: mp.sech(z)**4, [-mp.inf, mp.inf])
ok0 &= ok_ein and sp.simplify(Rsc - 12 / ell**2) == 0 and abs(vol4 - 8 * mp.pi**2 / 3) < 1e-12
print(f"  [E4] ks_speclib: Vol(S^3) = {vol3:.10f}; S^3 levels n = 2, 3, 4 have {', '.join(f'{q:.8f}' for q in rq)} = n^2 - 1")
print(f"  [E4] stereographic: |X|^2 = ell^2, J^T J = Omega^2 I;  e^(2u) Omega^2 = ell^2 sech^2(sigma);"
      f"  X5 = ell tanh(sigma);  R = {Rsc};  Vol/ell^4 = {float(vol4):.10f} = 8 pi^2/3")
check("P0 [E4] the stack is a four-sphere: F = ell sech(sigma) is the round S^4 of radius ell, leaves are latitudes",
      ok0, "Ric = (3/ell^2) g: Euclidean de Sitter")

# ---------------------------------------------------------------- P1 the reflection is the equator's
F_flat, F_cyl = ell * sp.exp(s), sp.Integer(1)
pull = lambda F: sp.simplify((F.subs(s, -s)**2 / F**2).rewrite(sp.exp))
ok1 = vanishes(pull(F_flat) - sp.exp(-4 * s))                                   # (ell/r)^4: conformal only
ok1 &= pull(F_cyl) == 1 and vanishes(pull(F_s4) - 1)                           # isometries
ok1 &= sp.diff(F_s4, s).subs(s, 0) == 0 and sp.simplify(sp.diff(F_s4, s, 2).subs(s, 0)) == -ell
cfac = sp.simplify(sp.diff(F_s4**2, s) / F_s4**2)
ok1 &= vanishes(cfac + 2 * sp.tanh(s))                                          # advance: conformal Killing
c_ = sp.Symbol('c', real=True)
ok1 &= vanishes((ell * sp.exp(c_)) * sp.sech(s - c_) - sp.exp(c_) * F_s4.subs(s, s - c_))
print("  [OS] sigma -> -sigma:  flat frame x (ell/r)^4,  stack frame and S^4 frame unchanged;"
      "  proper radius peaks at ell on the reflection leaf")
print(f"  [E4] the advance d/dsigma: L g = {cfac} g, zero only at sigma = 0")
check("P1 [OS] inversion through a leaf is the S^4's equatorial reflection: conformal in the flat frame, an isometry in the S^4 frame",
      ok1)

# ---------------------------------------------------------------- P2 the junction, and the [M] reading
k_of = lambda F: sp.simplify(sp.diff(F, s) / F**2)
to_r = lambda e: sp.simplify(e.rewrite(sp.exp).subs(s, sp.log(rs / ell)))
k_flat, k_cyl, k_s4 = to_r(k_of(F_flat)), k_of(F_cyl), to_r(k_of(F_s4))
ok2 = sp.simplify(k_flat - 1 / rs) == 0 and k_cyl == 0
ok2 &= sp.simplify(k_s4 - (ell**2 - rs**2) / (2 * ell**2 * rs)) == 0 and sp.solve(sp.Eq(k_s4, 0), rs) == [ell]
sv, tau = sp.symbols('s tau', real=True)
aE = ell * sp.cos(sv / ell)
ok2 &= sp.simplify((1 - sp.diff(aE, sv)**2) / aE**2 - 1 / ell**2) == 0
s_of_sig = ell * sp.asin(sp.tanh(s))                                           # proper advance from the equator
ok2 &= vanishes(sp.diff(s_of_sig, s) - F_s4) and vanishes(aE.subs(sv, s_of_sig) - F_s4)
aL = sp.simplify(aE.subs(sv, sp.I * tau))
ok2 &= sp.simplify(aL - ell * sp.cosh(tau / ell)) == 0
ok2 &= sp.simplify((1 + sp.diff(aL, tau)**2) / aL**2 - 1 / ell**2) == 0
ok2 &= sp.simplify(sp.diff(aE, sv).subs(sv, sp.I * tau)**2 + sp.diff(aL, tau)**2) == 0
ok2 &= sp.diff(aE, sv).subs(sv, 0) == 0 and sp.diff(aL, tau).subs(tau, 0) == 0
g_dS = frame_metric((ell * sp.sec(t))**2, sign=-1)
Ric_dS = ricci(g_dS, [t, chi, th, LB.ph])
ok2 &= all(vanishes(Ric_dS[i, j] - 3 / ell**2 * g_dS[i, j]) for i in range(4) for j in range(4))
g_ESU = frame_metric(sp.Integer(1), sign=-1)
Ric_E = ricci(g_ESU, [t, chi, th, LB.ph])
R_E = sp.simplify(sum(g_ESU.inv()[i, i] * Ric_E[i, i] for i in range(4)))
ok2 &= R_E == 6 and sp.simplify(Ric_E[0, 0]) == 0
ok2 &= abs(complex((ell**2 * sp.exp(2 * sp.I * t)).subs({ell: 1, t: 0.3})).imag) > 0.5
print(f"  [OS] leaf bending: flat {k_flat},  stack {k_cyl},  S^4 {sp.factor(k_s4)}  (zero only at r = ell)")
print("  [M]  s = i tau:  a = ell cos(s/ell) -> ell cosh(tau/ell);  (1 - a'^2)/a^2 = 1/ell^2 -> (1 + adot^2)/a^2 = 1/ell^2;"
      "  ell^2 sec^2 t (-dt^2 + gamma) has Ric = (3/ell^2) g;  the stack -> Einstein static universe, R = 6")
check("P2 [OS] the reflection leaf is the only zero-bending leaf, and across it the S^4 frame continues to global de Sitter, H = 1/ell [M]",
      ok2, "the flat frame has no zero-bending leaf and no real continuation")

# ---------------------------------------------------------------- P3 undoing the boosts
Xs = sp.symbols('X1:6', real=True)
x_of_X = [ell * Xs[j] / (ell - Xs[4]) for j in range(4)]
vel = [Xs[4], 0, 0, 0, -Xs[0]]                                                 # rotation in (X1, X5)
push = [sp.simplify(sum(sp.diff(x_of_X[j], Xs[A]) * vel[A] for A in range(5)).subs(dict(zip(Xs, Xmap))))
        for j in range(4)]
e1 = [1, 0, 0, 0]
K1 = [2 * x[0] * x[j] - r2 * e1[j] for j in range(4)]
V1 = [-(ell**2 * e1[j] + K1[j]) / (2 * ell) for j in range(4)]
W1 = [ell**2 * e1[j] - K1[j] for j in range(4)]
ok3 = all(sp.simplify(push[j] - V1[j]) == 0 for j in range(4))


def lie_of_conformal_metric(xi):
    gg = Om**2
    return sp.Matrix(4, 4, lambda a_, b_: sp.simplify(
        sum(xi[c] * sp.diff(gg, x[c]) for c in range(4)) * (1 if a_ == b_ else 0)
        + gg * (sp.diff(xi[b_], x[a_]) + sp.diff(xi[a_], x[b_]))))


ok3 &= lie_of_conformal_metric(V1) == sp.zeros(4, 4)
ok3 &= lie_of_conformal_metric(W1) != sp.zeros(4, 4)
nrm = sp.simplify(sum(V1[j] * x[j] for j in range(4)))
ok3 &= sp.simplify(nrm + (ell**2 + r2) * x[0] / (2 * ell)) == 0               # on r = ell: (V.x)/r = -x1
q1 = LB.I(LB.grad2(LB.x1)) / LB.I(LB.ev(LB.x1)**2)
ok3 &= abs(q1 - 3) < 1e-8
X0 = sp.Symbol('X0')
Phi = sp.exp(sp.Rational(1, 3) * X0 + sp.Rational(2, 5) * Xs[0]) * (X0**2 + 3 * Xs[0])
B_Phi = X0 * sp.diff(Phi, Xs[0]) + Xs[0] * sp.diff(Phi, X0)
Psi = Phi.subs(X0, sp.I * Xs[4])
V_Psi = Xs[4] * sp.diff(Psi, Xs[0]) - Xs[0] * sp.diff(Psi, Xs[4])
ok3 &= sp.simplify(B_Phi.subs(X0, sp.I * Xs[4]) - sp.I * V_Psi) == 0
ok3 &= sp.expand(X0 * sp.diff(-X0**2 + Xs[0]**2, Xs[0]) + Xs[0] * sp.diff(-X0**2 + Xs[0]**2, X0)) == 0
ok3 &= sp.expand(Xs[4] * sp.diff(Xs[0]**2 + Xs[4]**2, Xs[0]) - Xs[0] * sp.diff(Xs[0]**2 + Xs[4]**2, Xs[4])) == 0
print("  [OS] rotation in (X1, X5) -> V1 = -(ell^2 d_1 + K_1)/(2 ell): Killing for Omega^2 dx^2; ell^2 d_1 - K_1 is not")
print(f"  [OS] normal part on the reflection leaf: (V1.x)/r = -x1 at r = ell;  x1 on S^3 has Rayleigh quotient {q1:.8f} (l = 1)")
print("  [M]  with X0 = i X5 the de Sitter boost X0 d_1 + X1 d_0 is i (X5 d_1 - X1 d_5)")
check("P3 [OS] de Sitter's boosts, undone, are the four l = 1 tilts of the reflection leaf: the foliation's centre moving",
      ok3, "the l = 1 zero mode the corpus already holds: §24.8's tie, test_271 P2, test_265 B1")

# ---------------------------------------------------------------- P4 the operators
n, kk = sp.symbols('n k', positive=True)


def D(f, nn=n):                                     # -Lap on the unit S^4 frame, S^3 level nn
    return -sp.cosh(s)**4 * sp.diff(sp.sech(s)**2 * sp.diff(f, s), s) + sp.cosh(s)**2 * (nn**2 - 1) * f


L_ = lambda m: (lambda f: -sp.diff(f, s, 2) + m**2 * f)
cylP = lambda f: L_(n - 1)(L_(n + 1)(f))            # test_266 C1: r^4 Lap^2 on the stack
ex = sp.exp(kk * s)                                 # e^(k sigma) for all k fixes an operator
ok4a = vanishes((D(D(ex) + 2 * ex) - sp.cosh(s)**4 * cylP(ex)) / ex)
ok4b = vanishes((D(ex) + 2 * ex - sp.cosh(s)**3 * L_(n)(sp.sech(s) * ex)) / ex)
ok4c = vanishes((D(sp.cosh(s) * ex) - sp.cosh(s)**3 * (L_(n)(ex) - 2 * sp.sech(s)**2 * ex)) / ex)
ok4d = True
pts = [-1.3, -0.4, 0.25, 0.9, 1.7]
for L in range(0, 6):
    for m in range(1, L + 2):
        Yh = sp.sech(s)**(m - 1) * sp.gegenbauer(L - m + 1, sp.Rational(2 * m + 1, 2), sp.tanh(s))
        res = sp.lambdify(s, D(Yh, m) - L * (L + 3) * Yh, 'mpmath')
        ok4d &= max(abs(res(p)) for p in pts) < 1e-12
xs_ = sp.Symbol('x', positive=True)
Lsym = sp.Symbol('L', nonnegative=True)
ok4d &= sp.expand(Lsym * (Lsym + 3) * (Lsym * (Lsym + 3) + 2) - Lsym * (Lsym + 1) * (Lsym + 2) * (Lsym + 3)) == 0
ok4d &= sp.simplify(1 / (xs_ * (xs_ + 2)) - (1 / xs_ - 1 / (xs_ + 2)) / 2) == 0
print("  [E4] D = cosh^2(-d^2 + 2 tanh d + n^2 - 1).  D(D+2) = cosh^4 (-d^2+(n-1)^2)(-d^2+(n+1)^2);"
      "  D + 2 = cosh^3 (-d^2 + n^2) sech;  D cosh = cosh^3 (-d^2 + n^2 - 2 sech^2)")
print("  [E4] D on sech^(n-1) C^(n+1/2)_(L-n+1)(tanh) = L(L+3) for L = 0..5, all n <= L+1;  Paneitz L(L+1)(L+2)(L+3)")
check("P4a [E4] test_266's Lap^2 is the S^4 Paneitz operator: D(D+2) in the S^4 frame", ok4a)
check("P4b [E4] the S^4 conformal Laplacian D + 2 is test_262's stage operator: the corrugation", ok4b)
check("P4c [E4] the minimally coupled field is the corrugation plus a reflectionless well -2 sech^2(sigma) on the reflection leaf",
      ok4c, "one unit of advance wide: one e-fold of radius")
check("P4d [E4] on S^4 harmonics D = L(L+3), D + 2 = (L+1)(L+2): Paneitz = minimal x conformal, P^-1 = (D^-1 - (D+2)^-1)/2",
      ok4d)

# ---------------------------------------------------------------- P5 on the reflection leaf
Gc = sp.cosh(s) * sp.exp(-n * s) / (2 * n)                                     # sigma > 0, sigma' = 0
ok5 = vanishes(D(Gc) + 2 * Gc) and sp.simplify(sp.diff(Gc, s).subs(s, 0) + sp.Rational(1, 2)) == 0
Gp = (sp.exp(-(n - 1) * s) / (2 * (n - 1)) - sp.exp(-(n + 1) * s) / (2 * (n + 1))) / (4 * n)
ok5 &= vanishes(cylP(Gp)) and sp.simplify(sp.diff(Gp, s).subs(s, 0)) == 0
ok5 &= sp.simplify(sp.diff(Gp, s, 3).subs(s, 0) - sp.Rational(1, 2)) == 0     # [G'''] = 1
hp = (sp.tanh(s) - n) * sp.exp(n * s)
hm = (sp.tanh(s) + n) * sp.exp(-n * s)
PT = lambda h: -sp.diff(h, s, 2) - 2 * sp.sech(s)**2 * h + n**2 * h
ok5 &= vanishes(PT(hp)) and vanishes(PT(hm))
fp, fm = sp.cosh(s) * hp, sp.cosh(s) * hm
ok5 &= vanishes(D(fp)) and vanishes(D(fm))
for nn in range(2, 7):                                                         # regular at both poles: ~ r^(n-1)
    lim = complex(sp.N((fp * sp.exp(-(n - 1) * s)).subs({n: nn, s: -40}), 30))
    ok5 &= abs(lim + (nn + 1) / 2) < 1e-12
alpha = sp.Symbol('alpha')
jump = sp.diff(alpha * fm / fm.subs(s, 0), s).subs(s, 0) - sp.diff(alpha * fp / fp.subs(s, 0), s).subs(s, 0)
alpha_v = sp.simplify(sp.solve(sp.Eq(jump, -1), alpha)[0])                    # (-d^2 + ...)G = cosh^2 delta
ok5 &= sp.simplify(alpha_v - n / (2 * (n**2 - 1))) == 0
Gm = alpha_v * fm / fm.subs(s, 0)
ok5_split = vanishes(Gm - Gc - 2 * Gp)
G_leaf = {'corrugation': 1 / (2 * n), 'Paneitz': 1 / (4 * n * (n**2 - 1)), 'inflaton': n / (2 * (n**2 - 1))}
ok5 &= sp.simplify(Gc.subs(s, 0) - G_leaf['corrugation']) == 0 and sp.simplify(Gp.subs(s, 0) - G_leaf['Paneitz']) == 0
print(f"  [OS] leaf values per level n: corrugation {G_leaf['corrugation']},  Paneitz {sp.factor(G_leaf['Paneitz'])},"
      f"  inflaton {sp.factor(alpha_v)}  (well solutions (tanh s -+ n) e^(+-n s); ~ r^(n-1) at the pole)")
print(f"  [OS] off the leaf too: G_min(sigma, 0) - G_conf - 2 G_P = 0: {ok5_split}")
check("P5a [OS] on the reflection leaf the inflaton's Green function is the corrugation's 1/(2n) plus twice the flat measure 1/(4n(n^2-1))",
      ok5 and ok5_split, "G_min = G_conf + 2 G_P at every pair of leaves")

LB.set_grid(60)
Kc = 1 / (16 * sp.pi**2 * sp.sin(chi / 2)**2)                                  # 1/(4 pi^2 chord^2)
Kp = -sp.log(2 * sp.sin(chi / 2)) / (8 * sp.pi**2)                             # -(1/8 pi^2) ln chord
kern = {'corrugation': Kc, 'Paneitz': Kp, 'inflaton': Kc + 2 * Kp}
worst = 0.0
for nn in range(2, 7):
    Zv = LB.ev(sp.sin(nn * chi) / sp.sin(chi))
    for key, K in kern.items():
        got = LB.I(LB.ev(K) * Zv) / nn
        want = float(G_leaf[key].subs(n, nn))
        worst = max(worst, abs(got / want - 1))
print(f"  [OS] Funk-Hecke on the leaf, n = 2..6, three kernels: worst relative error {worst:.1e}")
tilt = {key: sp.limit(n * sp.diff(sp.log(n**3 * G), n), n, sp.oo) for key, G in G_leaf.items()}
n_eq = sp.solve(sp.Eq(G_leaf['corrugation'], 2 * G_leaf['Paneitz']), n)
at1 = {key: sp.limit(G, n, 1, '+') for key, G in G_leaf.items()}
ok5b = worst < 1e-7 and tilt == {'corrugation': 2, 'Paneitz': 0, 'inflaton': 2} and n_eq == [sp.sqrt(2)]
ok5b &= at1['inflaton'] == sp.oo and at1['Paneitz'] == sp.oo and at1['corrugation'] == sp.Rational(1, 2)
print(f"  [OS] large-n tilt of n^3 G: {tilt};  pieces equal at n = {n_eq[0]};  at n -> 1: {at1}")
check("P5b [OS] on the leaf: 1/(4 pi^2 chord^2) is blue, -(1/8 pi^2) ln chord is flat, equal at the leaf's own scale; n = 1 diverges",
      ok5b, "the homogeneous mode: §4a.2's gap, located")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. The stack with its reflection is Euclidean de Sitter in another frame. With
F = ell sech(sigma) it is the round S^4 of radius ell, the reflection leaf is the equator, and
inversion through that leaf is an isometry. That leaf is the only one with zero bending, so it is
where a real Lorentzian region attaches. Across it the S^4 frame continues to global de Sitter with
H = 1/ell, and de Sitter's boosts, undone, are the leaf's l = 1 tilts. In this frame KS's Lap^2 is
the S^4 Paneitz operator, which factors as (minimal operator) x (corrugation's operator). On the
stack a minimally coupled field is the corrugation plus a reflectionless well, one e-fold wide,
sitting on the reflection leaf. On that leaf its Green function is the corrugation's blue 1/(2n)
plus twice the flat Lap^2 measure. The geometry does not fix ell (which leaf reflects, and so H),
the field's potential, or the homogeneous mode n = 1, where both the minimal field and the Lap^2
measure diverge.
""")
sys.exit(1 if FAILURES else 0)
