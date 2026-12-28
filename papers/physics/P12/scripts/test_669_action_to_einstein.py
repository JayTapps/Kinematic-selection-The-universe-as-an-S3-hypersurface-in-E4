"""test_669 -- the induced action, varied: Einstein's equations with the observed cosmological term, the tension
absent, every correction of order curvature over Lambda^2, and the Lorentzian action by the continuation.

Derivation §34k (Theorem 34k.10) and the action at a glance at the derivation's front; ledger row 175. From Gemini's
'action at a glance' (working docs/current/intake_gemini_app_02dec26/1_action_at_a_glance.txt, 2 December), written
in with canon's current footnotes: the tension does not gravitate (Proposition 34k.7, row 59), and the wall for
interacting fields is the Hurwitz lattice (row 163).

The measure (P): the one corrugation field f below the step wall, hosted matter Phi with stress T, no integral over
metrics. Integrating out f gives the Euclidean effective action, a functional of the kernel's metric g (Proposition
34k.1) and of Phi:
    I_E[g, Phi] = sigma Vol_E4 - (1/16 pi G) int sqrt(g) R - (1/8 pi G) oint sqrt(h) K + int sqrt(g) L_R2 + I_matter,
with 1/16 pi G = c_1 Lambda^2 (Corollary 34k.2; G Lambda^2 = 6 pi), sigma = Lambda^4/16 pi^2 = 9/4 (Theorem 34j.3), and
L_R2 quadratic in curvature with dimensionless coefficients fixed by the wall (Remark 34j.9).

Claims registered before the run:
 P1. Hilbert's variation, Euclidean signature, on the general spherically symmetric metric
     A dtau^2 + 2C dtau dr + B dr^2 + D^2 dOmega^2 (A, B, C, D functions of tau and r): the Euler-Lagrange expressions
     of sqrt(g) R (angles integrated) with respect to A, B, C, D are -s G^tautau, -s G^rr, -2 s G^taur and
     -(4/D) s G^theta_theta, s = sqrt(AB - C^2) D^2, with G computed independently from the metric. Checked at two
     points for polynomial A, B, C, D, to 25 digits. So with T^ab = -(2/sqrt g) dI_matter/dg_ab the induced action's
     field equation is G_ab = 8 pi G T_ab.
 P2. The tension's sweep counts E^4 distance: in any leaf label lambda it is sigma int W_0 da = sigma int 2 pi^2 a^3
     a' dlambda, the derivative of pi^2 sigma a^4/2, whose Euler-Lagrange expressions in a and the lapse N vanish
     identically. On closed FRW, -N^2 dlambda^2 + a^2 dOmega_3^2, the induced Einstein-Hilbert action with a fluid
     rho(a) gives, from the lapse, H^2 + 1/a^2 = (8 pi G/3) rho, with sigma absent; the proper-volume reading
     -sigma int N 2 pi^2 a^3 dlambda (§5's) would give (8 pi G/3)(rho + sigma) (control).
 P3. The observed term: the reflection leaf's well, rho_L = 3/8 pi G l^2 with w = -1, gives
     G_ab + Lambda_obs g_ab = 8 pi G T_ab with Lambda_obs = 3/l^2; the round S^4 of radius l (de Sitter's Euclidean
     section) solves it with T = 0; and rho_L = sigma/(Lambda l)^2 identically.
 P4. The coefficients: sigma = Lambda^4/16 pi^2 = 9/4 and 1/16 pi G = Lambda^2/96 pi^2 at Lambda^2 = 6 pi; on the round
     leaf of radius a the ladder's Einstein-Hilbert rung (Lambda^2/24 pi^2) W_2 is 3 pi a/2G, and the flat ball's
     boundary action W_1/8 pi G changes along the advance by the same amount (Steiner's chain, Remark 34k.8).
 P5. Osterwalder-Schrader: on closed FRW with matter, tau = i t (a' -> -i adot, a'' -> -addot, the lapse unchanged)
     takes the Euclidean Lagrangian to minus the Lorentzian one, so I_E = -i S_L, and the Euclidean constraint
     (a'/N)^2 - 1 = -(8 pi G/3) rho a^2 continues to Friedmann's.
 P6. The corrections. (a) Gauss-Bonnet, Riem^2 - 4 Ric^2 + R^2, has identically vanishing Euler-Lagrange expressions
     on the FRW minisuperspace (a total derivative in four dimensions), so L_R2 acts through R^2 and Ric^2 alone.
     (b) The Euler-Lagrange expressions of sqrt(g) R^2 and sqrt(g) Ric^2 vanish on the round S^4 (an Einstein metric)
     and on Euclidean Schwarzschild (Ricci-flat; static minisuperspace): every vacuum solution of GR, with or without
     the observed term, solves the induced equations exactly through curvature squared. (c) Where Ric != 0 the
     correction relative to the Einstein tensor is of order R/Lambda^2: at nuclear density (2.3e17 kg/m^3)
     R/Lambda^2 = 8 pi G rho/c^2 Lambda^2 lies between 1e-80 and 1e-78.

Exits 0 if every check passes, 1 otherwise.
"""
import sys

import mpmath as mp
import sympy as sp
from sympy.calculus.euler import euler_equations

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def curvature(g, X, full=False):
    n = len(X)
    gi = g.inv()
    Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(n))/2 for c in range(n)] for b in range(n)] for a in range(n)]
    Riem = [[[[sp.diff(Gam[a][d][b], X[c]) - sp.diff(Gam[a][c][b], X[d])
               + sum(Gam[a][c][e]*Gam[e][d][b] - Gam[a][d][e]*Gam[e][c][b] for e in range(n))
               for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]      # R^a_{bcd}
    Ric = sp.Matrix(n, n, lambda b, d: sum(Riem[a][b][a][d] for a in range(n)))
    R = sum(gi[a, b]*Ric[a, b] for a in range(n) for b in range(n))
    if not full:
        return gi, Ric, R
    Rl = [[[[sum(g[a, e]*Riem[e][b][c][d] for e in range(n)) for d in range(n)] for c in range(n)] for b in range(n)]
          for a in range(n)]
    Ru = [[[[sum(gi[b, f]*gi[c, h]*gi[d, k]*Riem[a][f][h][k] for f in range(n) for h in range(n) for k in range(n))
             for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]          # R^{abcd}
    Riem2 = sum(Rl[a][b][c][d]*Ru[a][b][c][d] for a in range(n) for b in range(n) for c in range(n) for d in range(n))
    Ricu = gi*Ric*gi
    Ric2 = sum(Ric[a, b]*Ricu[a, b] for a in range(n) for b in range(n))
    return gi, Ric, R, Riem2, Ric2


tau, r, th, ph, chi = sp.symbols('tau r theta phi chi', real=True)

# ---------------- P1: Hilbert's variation on the general spherically symmetric Euclidean metric ----------------
A, B, C, D = [sp.Function(nm)(tau, r) for nm in 'ABCD']
X = [tau, r, th, ph]
g = sp.Matrix([[A, C, 0, 0], [C, B, 0, 0], [0, 0, D**2, 0], [0, 0, 0, D**2*sp.sin(th)**2]])
gi, Ric, R = curvature(g, X)
Gl = Ric - R/2*g
Gu = gi*Gl*gi
s = sp.sqrt(A*B - C**2)*D**2
L = (s*R).subs(th, sp.pi/2)
EL = [e.lhs for e in euler_equations(L, [A, B, C, D], [tau, r])]
pred = [-s*Gu[0, 0], -s*Gu[1, 1], -2*s*Gu[0, 1], -(4/D)*s*(Gu[2, 2]*g[2, 2])]
conc = {A: 2 + tau/3 + r**2/5, B: 3 + tau**2/7 - r/11, C: tau*r/13 + sp.Rational(1, 5), D: 1 + r/2 + tau**2/9}
mp.mp.dps = 40
okP1 = True
for pt in ({tau: sp.Rational(1, 3), r: sp.Rational(1, 2)}, {tau: sp.Rational(-2, 5), r: sp.Rational(7, 4)}):
    for e, p in zip(EL, pred):
        ev = sp.N(e.subs(conc).doit().subs(th, sp.pi/2).subs(pt), 35)
        pv = sp.N(p.subs(conc).doit().subs(th, sp.pi/2).subs(pt), 35)
        okP1 &= abs(ev - pv) < sp.Float('1e-25')*max(1, abs(pv)) and abs(pv) > sp.Float('1e-6')
    print(f"      at {pt}: EL_A = {sp.N(EL[0].subs(conc).doit().subs(pt), 12)}", flush=True)
gate("P1 Hilbert: the Euler-Lagrange expressions of sqrt(g) R are -sqrt(g) G^ab (A, B, C, D, two points)", okP1)

# ---------------- FRW minisuperspace (used by P2, P5, P6) ----------------
lam = sp.symbols('lambda', real=True)
N = sp.Function('N')(lam)
a = sp.Function('a')(lam)
Xf = [lam, chi, th, ph]
dO = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)


def frw(sign):
    gg = sp.diag(sign*N**2, a**2*dO[0, 0], a**2*dO[1, 1], a**2*dO[2, 2])
    return gg


Gs, rho0, sig = sp.symbols('G rho_0 sigma', positive=True)
rho = sp.Function('rho')
twopi2 = 2*sp.pi**2


def reduced(expr_density, sign):
    # density per unit coordinate volume with the S^3 factor sin^2(chi) sin(theta) stripped, times 2 pi^2
    root = N*a**3 if sign > 0 else N*a**3        # sqrt(|g|) / (sin^2 chi sin theta)
    return sp.simplify((twopi2*root*expr_density).subs({chi: sp.pi/2, th: sp.pi/2}))


# ---------------- P2: the tension drops out ----------------
gL = frw(-1)
_, RicL, RL = curvature(gL, Xf)
LEH = reduced(RL/(16*sp.pi*Gs), -1)
Lm = -twopi2*N*a**3*rho(a)
Lsweep = sig*twopi2*a**3*sp.diff(a, lam)
okP2 = all(sp.simplify(e.lhs) == 0 for e in euler_equations(Lsweep, [a, N], lam))
eqN = euler_equations(LEH + Lm + Lsweep, [N], lam)[0].lhs
H2 = sp.symbols('H2')
fr = sp.solve(sp.simplify(eqN.subs(N, 1).doit()).subs(sp.Derivative(a, lam), sp.sqrt(H2)*a), H2)
okP2 &= len(fr) == 1 and sp.simplify(fr[0] - (8*sp.pi*Gs/3*rho(a) - 1/a**2)) == 0
eqNbad = euler_equations(LEH + Lm - sig*twopi2*N*a**3, [N], lam)[0].lhs
frb = sp.solve(sp.simplify(eqNbad.subs(N, 1).doit()).subs(sp.Derivative(a, lam), sp.sqrt(H2)*a), H2)
okP2 &= len(frb) == 1 and sp.simplify(frb[0] - (8*sp.pi*Gs/3*(rho(a) + sig) - 1/a**2)) == 0
print(f"      lapse equation: H^2 = {fr[0]};  proper-volume reading: H^2 = {frb[0]}")
gate("P2 the sweep is a total derivative; the lapse gives H^2 + 1/a^2 = (8 pi G/3) rho with sigma absent", okP2)

# ---------------- P3: the observed term ----------------
ell, Lam = sp.symbols('ell Lambda', positive=True)
Xs = [tau, chi, th, ph]
gS4 = sp.diag(1, ell**2*sp.sin(tau/ell)**2, ell**2*sp.sin(tau/ell)**2*sp.sin(chi)**2,
              ell**2*sp.sin(tau/ell)**2*sp.sin(chi)**2*sp.sin(th)**2)
_, RicS, RS = curvature(gS4, Xs)
GS = (RicS - RS/2*gS4)
okP3 = sp.simplify(GS + 3/ell**2*gS4) == sp.zeros(4)
sigL = Lam**4/(16*sp.pi**2)
GL = 6*sp.pi/Lam**2
okP3 &= sp.simplify(3/(8*sp.pi*GL*ell**2) - sigL/(Lam*ell)**2) == 0
# a vacuum stress T = -rho_L g moved to the left is Lambda_obs g with Lambda_obs = 8 pi G rho_L = 3/l^2
okP3 &= sp.simplify(8*sp.pi*Gs*(3/(8*sp.pi*Gs*ell**2)) - 3/ell**2) == 0
gate("P3 the reflection leaf's well: Lambda_obs = 3/l^2, S^4(l) solves G + Lambda_obs g = 0, rho_L = sigma/(Lambda l)^2",
     okP3)

# ---------------- P4: the coefficients ----------------
aa = sp.symbols('a', positive=True)
sub6 = {Lam: sp.sqrt(6*sp.pi)}
W2 = 3/aa**2*twopi2*aa**3          # int sigma_2 dV on S^3(a)
W1 = 3/aa*twopi2*aa**3             # int sigma_1 dV
okP4 = sp.simplify(sigL.subs(sub6) - sp.Rational(9, 4)) == 0
okP4 &= sp.simplify((1/(16*sp.pi*GL)) - Lam**2/(96*sp.pi**2)) == 0
okP4 &= sp.simplify(Lam**2/(24*sp.pi**2)*W2 - 3*sp.pi*aa/(2*GL)) == 0
okP4 &= sp.simplify(sp.diff(W1/(8*sp.pi*GL), aa) - 3*sp.pi*aa/(2*GL)) == 0
gate("P4 sigma = 9/4, 1/16 pi G = Lambda^2/96 pi^2; the Einstein-Hilbert rung 3 pi a/2G = d(W_1/8 pi G)/da", okP4)

# ---------------- P5: the continuation ----------------
gE = frw(1)
_, RicE, RE = curvature(gE, Xf)
LE = reduced(-RE/(16*sp.pi*Gs), 1) + twopi2*N*a**3*rho(a)
LLor = LEH + Lm
ad, add, Nd = sp.symbols('adot addot Ndot')
a1, a2s, N1 = sp.symbols('a1 a2 N1')


def jet(expr):
    return expr.subs(sp.Derivative(a, (lam, 2)), a2s).subs(sp.Derivative(a, lam), a1).subs(sp.Derivative(N, lam), N1)


LEj = jet(sp.expand(LE)).subs({a1: -sp.I*ad, a2s: -add, N1: -sp.I*Nd})
LLj = jet(sp.expand(LLor)).subs({a1: ad, a2s: add, N1: Nd})
okP5 = sp.simplify(LEj + LLj) == 0
eqE = euler_equations(LE, [N], lam)[0].lhs
y = sp.symbols('y')     # y = (a'/N)^2 at N = 1
fe = sp.solve(sp.simplify(eqE.subs(N, 1).doit()).subs(sp.Derivative(a, lam), sp.sqrt(y)), y)
okP5 &= len(fe) == 1 and sp.simplify(fe[0] - (1 - 8*sp.pi*Gs/3*rho(a)*a**2)) == 0
# continued: (a')^2 = -(adot)^2, so adot^2 + 1 = (8 pi G/3) rho a^2: Friedmann
okP5 &= sp.simplify(-fe[0] + 1 - 8*sp.pi*Gs/3*rho(a)*a**2) == 0
gate("P5 tau = it takes L_E to -L_L (I_E = -i S_L); the Euclidean constraint continues to Friedmann's", okP5)

# ---------------- P6: the corrections ----------------
_, RicE2, RE2, Riem2E, Ric2E = curvature(gE, Xf, full=True)
GB = reduced(Riem2E - 4*Ric2E + RE2**2, 1)
okP6a = all(sp.simplify(e.lhs) == 0 for e in euler_equations(GB, [N, a], lam))
gate("P6(a) Gauss-Bonnet's Euler-Lagrange expressions vanish identically (FRW minisuperspace)", okP6a)

LR2 = reduced(RE2**2, 1)
LRic2 = reduced(Ric2E, 1)
okP6b = True
s4 = {N: sp.Integer(1), a: ell*sp.sin(lam/ell)}
for Lx in (LR2, LRic2):
    for e in euler_equations(Lx, [N, a], lam):
        okP6b &= sp.simplify(e.lhs.subs(s4).doit()) == 0
# static minisuperspace: exp(2 Phi) dtau^2 + exp(2 Psi) dr^2 + r^2 dOmega^2
Phi = sp.Function('Phi')(r)
Psi = sp.Function('Psi')(r)
gst = sp.diag(sp.exp(2*Phi), sp.exp(2*Psi), r**2, r**2*sp.sin(th)**2)
_, Ricst, Rst, Riem2st, Ric2st = curvature(gst, [tau, r, th, ph], full=True)
root = sp.exp(Phi + Psi)*r**2
M = sp.symbols('M', positive=True)
schw = {Phi: sp.log(1 - 2*M/r)/2, Psi: -sp.log(1 - 2*M/r)/2}
for dens in (Rst**2, Ric2st):
    Lx = sp.simplify((root*dens).subs(th, sp.pi/2))
    for e in euler_equations(Lx, [Phi, Psi], r):
        okP6b &= sp.simplify(e.lhs.subs(schw).doit()) == 0
# and the R^2 term does act where Ric != 0 (the S^4 control with a stretched lapse)
okP6b &= any(sp.simplify(e.lhs.subs({N: sp.Integer(2), a: ell*sp.sin(lam/ell)}).doit()) != 0
             for e in euler_equations(LR2, [N, a], lam))
gate("P6(b) R^2 and Ric^2 vary to zero on S^4 and on Euclidean Schwarzschild: GR's vacua are exact", okP6b)

mp.mp.dps = 30
Gn, cn, hb = mp.mpf('6.67430e-11'), mp.mpf('2.99792458e8'), mp.mpf('1.054571817e-34')
lp2 = hb*Gn/cn**3
Lam2 = 6*mp.pi/lp2
Rnuc = 8*mp.pi*Gn*mp.mpf('2.3e17')/cn**2
ratio = Rnuc/Lam2
print(f"      nuclear density: R = {mp.nstr(Rnuc, 4)} m^-2, Lambda^2 = {mp.nstr(Lam2, 4)} m^-2, R/Lambda^2 = "
      f"{mp.nstr(ratio, 4)}")
gate("P6(c) inside matter the correction is O(R/Lambda^2): about 1e-79 at nuclear density",
     mp.mpf('1e-80') < ratio < mp.mpf('1e-78'))

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
