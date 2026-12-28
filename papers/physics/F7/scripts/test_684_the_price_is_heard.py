"""test_684: the price of a shared bit is heard, needs convexity, and the tripod is one resistor network (G2 v1.1;
ledger row 184). Claude, 16 December 2026.

Setting (G2; derivation Proposition 34f.8; G = 1 unless stated). OpenAI's price of one bit shared across a closed
convex hypersurface Sigma = boundary of Omega in E^4 is V_1(Omega) = G E, E = W_2/(4 pi G), W_k = int sigma_k dV
(test_683). Gauss's equation in flat E^4 gives R = 2 sigma_2, so the price is intrinsic: (1/8 pi) int R dV_g. The
heat trace of a closed Riemannian 3-manifold is (4 pi t)^(-3/2) (Vol + (t/6) int R + O(t^2)) (Minakshisundaram-Pleijel),
so Tr exp(t Delta) = W_0/(4 pi t)^(3/2) + price/(6 sqrt(pi t)) + O(t^(1/2)) and the spectral zeta function
zeta(s) = Tr'(-Delta)^(-s) has Res_{s=1/2} zeta = price/(6 pi).

P1 [exact + numeric] The normalisation on the unit S^3, from its spectrum alone (eigenvalues k(k+2), multiplicity
   (k+1)^2): Res_{s=1/2} zeta = 1/4 = (3 pi/2)/(6 pi) exactly (zeta(s) = sum_j binom(s+j-1, j)(zeta_R(2s+2j-2) - 1),
   the pole from j = 1), confirmed numerically at s = 1/2 + 1e-9; and the heat trace's t^(-1/2) coefficient,
   from the eigenvalue sum at small t, is price/(6 sqrt(pi)) = sqrt(pi)/4.
P2 [numeric] Off the round leaf (ellipsoids with axes (1, 1, 1, c), c = 1.6 and 0.6): the intrinsic (1/8 pi) int R dV,
   from the induced warped metric A^2 dt^2 + f^2 dOmega_2^2 alone, equals V_1 = 3 int_0^pi h(phi) sin^2 phi dphi from
   the support function h = sqrt(sin^2 phi + c^2 cos^2 phi), and equals W_2/(4 pi) from the principal curvatures.
P3 [exact + numeric] Convexity is needed. The equal double bubble (unit balls centred at +-e_4/2, meeting at 120
   degrees): the price is V_1 of its hull, B^4 + a unit segment, 3 pi/2 + 1 (from the hull's support function
   1 + |cos phi|/2); the energy is the additive V_1 of the union, 3 pi - V_1(lens) = 2 pi - sqrt(3)/4 (the lens's
   support function, exactly); independently, (1/8 pi) int R dV of the double bubble rounded by a rolling ball of
   radius eps, computed from its intrinsic metric, tends to 2 pi - sqrt(3)/4 as eps -> 0 (error O(eps)).
P4 [numeric] One resistor network carries the tripod ratio. On a star of d arms with resistances a_i (d = 3, 4, 5,
   random arms; graph Laplacian pseudoinverse), the tip-to-tip effective resistance is a_i + a_j, OpenAI's pairwise
   wire length, so the wires total (d-1) sum(a) = the tips' Kirchhoff index; the centre-to-joined-tips resistance is
   (sum 1/a)^(-1), so D_* = series - parallel; at equal arms the ratio is d^2/(d+1).
P5 [numeric] The stack's two-leg case (derivation §80.4, test_660): per harmonic n the middle of three leaves at
   advance separations d1, d2 has conditional variance 2 sinh(n d1) sinh(n d2)/sinh(n(d1+d2)). It is exactly 2n times
   the Green function of -d^2/dx^2 + n^2 on [0, d1+d2] with both ends held, evaluated at d1 (solved here by finite
   differences): the two-leg resistance with a mass n, which tends to d1 d2/(d1+d2), Proposition 4.1's, as n -> 0.
P6 [exact + numeric] Thermodynamics of every convex leaf: E = 3/(4 G T) (T = 3 W_3/(2 pi W_2), W_3 = 2 pi^2), so
   C = dE/dT = -3/(4 G T^2) < 0 whatever the shape (Schwarzschild: T_H x 2GM = 1/4 pi); and the Alexandrov-Fenchel
   deficit W_2^2 - 3 W_1 W_3 >= 0 is S <= (2/3) G E^2 = 2 price^2/(3G) (G1's bound in price form), equality on the
   round leaf, strict on both ellipsoids of P2.
C1 [control, must differ] On the double bubble the price and G E differ: G E - price = pi/2 - 1 - sqrt(3)/4 > 0.
C2 [control, must differ] Euclidean tip distances of orthogonal arms, sqrt(a_i^2 + a_j^2), are not the tips'
   resistances: the network reading belongs to the tree metric the tripod principle uses.

First run (16 December): P1, P4, P5 and C1 failed on coding slips, the claims unchanged. P1: sympy left the limit
unevaluated (now Res_{x=1} zeta_R = 1 through Dirichlet's eta, zeta = eta/(1 - 2^(1-x)), eta(1) = ln 2). P4: the
merged-node resistance read the pseudoinverse as 2 L+_00, half of L+_00 + L+_11 - 2 L+_01. P5: the finite-difference
point sat off the grid (now d1 is a node). C1: the predicted constant was mistyped as 3 pi/2 - 1 - sqrt(3)/4 for
pi/2 - 1 - sqrt(3)/4 (= 2 pi - sqrt(3)/4 - (3 pi/2 + 1)); the computed difference, +0.137784, was right.
"""
import math
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import quad

ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
rng = np.random.default_rng(684)

# ---------------- P1: the unit S^3 from its spectrum ----------------
s = sp.symbols('s')
xx = sp.symbols('x')
res_zeta1 = sp.limit((xx - 1)/(1 - 2**(1 - xx)), xx, 1)*sp.dirichlet_eta(1)   # Res_{x=1} zeta_R = 1
res_exact = sp.Rational(1, 2)*res_zeta1*sp.Rational(1, 2)   # j = 1 term s zeta_R(2s): s = 1/2 times Res_s zeta_R(2s) = 1/2
mp.mp.dps = 40
def zeta_S3(sv, J=200):
    return mp.fsum(mp.binomial(sv + j - 1, j)*(mp.zeta(2*sv + 2*j - 2) - 1) for j in range(J))
eps = mp.mpf('1e-9')
res_num = eps*zeta_S3(mp.mpf('0.5') + eps)
t = 1e-4
m = np.arange(1, 4000)
tr = math.exp(t)*float(np.sum(m**2*np.exp(-m**2*t)))     # sum_{k>=0} (k+1)^2 e^{-k(k+2)t} = e^t sum_m m^2 e^{-m^2 t}
W0 = 2*math.pi**2
coef = (tr - W0/(4*math.pi*t)**1.5)*math.sqrt(t)
price_S3 = 3*math.pi/2
check("P1 unit S^3: Res_{s=1/2} zeta = 1/4 = price/(6 pi); heat trace t^(-1/2) coefficient = price/(6 sqrt(pi))",
      res_exact == sp.Rational(1, 4) and abs(float(res_num) - 0.25) < 1e-7 and abs(price_S3/(6*math.pi) - 0.25) < 1e-15
      and abs(coef - price_S3/(6*math.sqrt(math.pi))) < 1e-3,
      f"exact {res_exact}, numeric {float(res_num):.10f}; coefficient {coef:.6f} vs {price_S3/(6*math.sqrt(math.pi)):.6f}")

# ---------------- profile tools (hypersurfaces of revolution about the x4 axis) ----------------
tt = sp.symbols('t', real=True)
def intrinsic_R_integral(rho, z, a, b):
    """int R dV for the metric A^2 dt^2 + f^2 dOmega_2^2 (A = |profile speed|, f = rho): only the metric is used."""
    A = sp.sqrt(sp.diff(rho, tt)**2 + sp.diff(z, tt)**2)
    f = rho
    fs = sp.diff(f, tt)/A                       # df/dS
    fss = sp.diff(fs, tt)/A                     # d^2 f/dS^2
    integrand = 4*sp.pi*(-4*f*fss + 2 - 2*fs**2)*A      # R * 4 pi f^2 * A, with R = -4 f''/f + 2(1 - f'^2)/f^2
    g = sp.lambdify(tt, integrand, 'math')
    return quad(g, a, b, limit=400, epsabs=1e-12, epsrel=1e-12)[0]

# ---------------- P2: ellipsoids, intrinsic against support function and principal curvatures ----------------
p2 = []
for c in (1.6, 0.6):
    rho, z = sp.sin(tt), c*sp.cos(tt)
    price_R = intrinsic_R_integral(rho, z, 0, math.pi)/(8*math.pi)
    V1_h = 3*quad(lambda ph: math.sqrt(math.sin(ph)**2 + c**2*math.cos(ph)**2)*math.sin(ph)**2, 0, math.pi,
                  epsabs=1e-13, epsrel=1e-13)[0]
    q = lambda tv: math.cos(tv)**2 + c**2*math.sin(tv)**2
    km = lambda tv: c/q(tv)**1.5
    kp = lambda tv: c/math.sqrt(q(tv))
    dV = lambda tv: 4*math.pi*math.sin(tv)**2*math.sqrt(q(tv))
    W1 = quad(lambda tv: (km(tv) + 2*kp(tv))*dV(tv), 0, math.pi, epsabs=1e-12)[0]
    W2 = quad(lambda tv: (2*km(tv)*kp(tv) + kp(tv)**2)*dV(tv), 0, math.pi, epsabs=1e-12)[0]
    W3 = quad(lambda tv: km(tv)*kp(tv)**2*dV(tv), 0, math.pi, epsabs=1e-12)[0]
    p2.append((c, price_R, V1_h, W2/(4*math.pi), W1, W2, W3))
check("P2 ellipsoids (1,1,1,c): intrinsic (1/8 pi) int R dV = V_1 (support function) = W_2/(4 pi) (principal curvatures)",
      all(abs(r[1] - r[2]) < 1e-9 and abs(r[1] - r[3]) < 1e-9 for r in p2),
      "; ".join(f"c={r[0]}: {r[1]:.10f}, {r[2]:.10f}, {r[3]:.10f}" for r in p2))

# ---------------- P3: the equal double bubble ----------------
ph = sp.symbols('phi', positive=True)
avg = lambda h: sp.integrate(h*sp.sin(ph)**2, (ph, 0, sp.pi))/(sp.pi/2)          # mean of h over S^3
V1_from_h = lambda h: sp.simplify(sp.Rational(3, 4)*sp.pi*2*avg(h))             # V_1 = (3 pi/4) x mean width
h_hull = sp.Piecewise((1 + sp.cos(ph)/2, ph <= sp.pi/2), (1 - sp.cos(ph)/2, True))
h_lens = sp.Piecewise((1 - sp.cos(ph)/2, ph <= sp.pi/3), (sp.sqrt(3)/2*sp.sin(ph), ph <= 2*sp.pi/3), (1 + sp.cos(ph)/2, True))
V1_hull, V1_lens = V1_from_h(h_hull), V1_from_h(h_lens)
GE_db = sp.simplify(2*sp.Rational(3, 2)*sp.pi - V1_lens)

def rounded_double_bubble(e):
    """(1/8 pi) int R dV of the double bubble rounded by a rolling ball of radius e (upper half doubled)."""
    rc = math.sqrt((1 + e)**2 - 0.25)
    th_p = math.atan2(rc, -0.5)                 # outer arc of the upper sphere: theta in [0, th_p]
    psi0 = math.atan2(0.5, rc)                  # fillet: psi in [0, psi0]
    outer = intrinsic_R_integral(sp.sin(tt), sp.Rational(1, 2) + sp.cos(tt), 0, th_p)
    fillet = intrinsic_R_integral(rc - e*sp.cos(tt), e*sp.sin(tt), 0, psi0)
    return 2*(outer + fillet)/(8*math.pi)
rd = [(e, rounded_double_bubble(e)) for e in (1e-2, 1e-3, 1e-4)]
target = float(GE_db)
errs = [abs(v - target) for _, v in rd]
check("P3 double bubble: price = V_1(hull) = 3 pi/2 + 1; G E = 2 pi - sqrt(3)/4 (additivity, exact) = lim of the rounded "
      "bubble's intrinsic (1/8 pi) int R dV",
      sp.simplify(V1_hull - (sp.Rational(3, 2)*sp.pi + 1)) == 0 and sp.simplify(V1_lens - (sp.pi + sp.sqrt(3)/4)) == 0
      and sp.simplify(GE_db - (2*sp.pi - sp.sqrt(3)/4)) == 0 and errs[2] < 1e-3 and errs[0] > errs[1] > errs[2],
      f"V1(hull) = {V1_hull}, V1(lens) = {sp.simplify(V1_lens)}, GE = {GE_db} = {target:.6f}; rounded: "
      + ", ".join(f"eps={e:g}: {v:.6f}" for e, v in rd))

# ---------------- P4: the resistor star ----------------
def star_resistances(a):
    d = len(a); n = d + 1                        # node 0 the centre, 1..d the tips
    L = np.zeros((n, n))
    for i, ai in enumerate(a, start=1):
        g = 1/ai
        L[0, 0] += g; L[i, i] += g; L[0, i] -= g; L[i, 0] -= g
    Lp = np.linalg.pinv(L)
    Rij = lambda i, j: Lp[i, i] + Lp[j, j] - 2*Lp[i, j]
    tips = {(i, j): Rij(i, j) for i in range(1, n) for j in range(i + 1, n)}
    Lc = np.zeros((2, 2))                        # tips joined into one node
    g = sum(1/ai for ai in a)
    Lc[:] = [[g, -g], [-g, g]]
    Lcp = np.linalg.pinv(Lc)
    R_par = Lcp[0, 0] + Lcp[1, 1] - 2*Lcp[0, 1]   # effective resistance of the two-node network
    return tips, R_par
p4 = True; det4 = []
for d in (3, 4, 5):
    a = rng.uniform(0.3, 2.0, d)
    tips, R_par = star_resistances(a)
    p4 &= all(abs(tips[(i, j)] - (a[i-1] + a[j-1])) < 1e-10 for (i, j) in tips)
    Kf = sum(tips.values())
    p4 &= abs(Kf - (d - 1)*a.sum()) < 1e-10 and abs(R_par - 1/np.sum(1/a)) < 1e-12
    Dstar = a.sum() - R_par
    ones = np.ones(d); te, Rp1 = star_resistances(ones)
    ratio = sum(te.values())/(d - Rp1)
    p4 &= abs(ratio - d**2/(d + 1)) < 1e-12
    det4.append(f"d={d}: Kf={Kf:.6f}=(d-1)sum a, D*={Dstar:.6f}, equal-arm ratio {ratio:.6f}")
check("P4 star network: tip-to-tip resistance a_i + a_j; wires = Kirchhoff index of the tips; D_* = series - parallel; "
      "equal arms d^2/(d+1)", p4, "; ".join(det4))

# ---------------- P5: the stack's two-leg case ----------------
def green_fd(n, d1, d2, M=1000):
    Lx = d1 + d2; hstep = d1/M; N = int(round(Lx/hstep)); assert abs(N*hstep - Lx) < 1e-12
    x = np.linspace(0, Lx, N + 1)[1:-1]
    k = int(round(d1/hstep)) - 1
    main = np.full(N - 1, 2/hstep**2 + n**2); off = np.full(N - 2, -1/hstep**2)
    from scipy.linalg import solve_banded
    ab = np.zeros((3, N - 1)); ab[0, 1:] = off; ab[1] = main; ab[2, :-1] = off
    rhs = np.zeros(N - 1); rhs[k] = 1/hstep
    return solve_banded((1, 1), ab, rhs)[k]
p5 = True; det5 = []
for n, d1, d2 in ((1, 0.4, 0.9), (3, 0.25, 0.5), (7, 0.2, 0.3)):
    var = 2*math.sinh(n*d1)*math.sinh(n*d2)/math.sinh(n*(d1 + d2))
    G = green_fd(n, d1, d2)
    p5 &= abs(var - 2*n*G) < 1e-5*var
    det5.append(f"n={n}: var {var:.7f}, 2nG {2*n*G:.7f}")
nn = 1e-4; d1, d2 = 0.4, 0.9
massless = math.sinh(nn*d1)*math.sinh(nn*d2)/(nn*math.sinh(nn*(d1 + d2)))
p5 &= abs(massless - d1*d2/(d1 + d2)) < 1e-8
check("P5 stack (§80.4): middle-leaf variance = 2n x the two-leg Green function with mass n (finite differences); "
      "n -> 0 gives d1 d2/(d1+d2)", p5, "; ".join(det5) + f"; n->0: {massless:.9f} vs {d1*d2/(d1+d2):.9f}")

# ---------------- P6: thermodynamics ----------------
Gs, Tsym, W2s = sp.symbols('G T W_2', positive=True)
E_of = W2s/(4*sp.pi*Gs); T_of = 3*2*sp.pi**2/(2*sp.pi*W2s)
E_T = sp.simplify(E_of.subs(W2s, sp.solve(sp.Eq(Tsym, T_of), W2s)[0]))
C_T = sp.diff(E_T, Tsym)
schw = sp.simplify((1/(8*sp.pi*Gs*sp.Symbol('M', positive=True)))*2*Gs*sp.Symbol('M', positive=True))
p6 = E_T == 3/(4*Gs*Tsym) and sp.simplify(C_T + 3/(4*Gs*Tsym**2)) == 0 and schw == 1/(4*sp.pi)
bounds = []
for (c, price, _, _, W1, W2, W3) in p2:
    S_, E_ = W1/4, W2/(4*math.pi)
    p6 &= abs(W3 - 2*math.pi**2) < 1e-9 and W2**2 - 3*W1*W3 > 1e-3 and S_ < 2*price**2/3 - 1e-3
    p6 &= abs(E_*(3*W3/(2*math.pi*W2)) - 0.75) < 1e-12
    bounds.append(f"c={c}: S={S_:.5f} < 2 price^2/3={2*price**2/3:.5f}")
W1r, W2r, W3r = 6*math.pi**2, 6*math.pi**2, 2*math.pi**2            # unit S^3: sigma_1 = 3, sigma_2 = 3, sigma_3 = 1
p6 &= abs(W2r**2 - 3*W1r*W3r) < 1e-9 and abs(W1r/4 - 2*(W2r/(4*math.pi))**2/3) < 1e-12
check("P6 every convex leaf: E = 3/(4GT), C = -3/(4GT^2) < 0; S <= 2 price^2/(3G), equality only round", p6,
      f"E(T) = {E_T}, C = {C_T}; Schwarzschild T x 2GM = {schw}; " + "; ".join(bounds))

# ---------------- controls ----------------
diff = float(GE_db - V1_hull)
check("C1 [control] double bubble: G E - price = pi/2 - 1 - sqrt(3)/4 != 0", abs(diff) > 0.1 and
      sp.simplify(GE_db - V1_hull - (sp.pi/2 - 1 - sp.sqrt(3)/4)) == 0, f"difference {diff:+.6f}")
a = np.array([1.0, 1.3, 0.7])
eu = sum(math.hypot(a[i], a[j]) for i in range(3) for j in range(i + 1, 3))
check("C2 [control] Euclidean tip distances are not the tips' resistances", abs(eu - 2*a.sum()) > 0.5,
      f"sum sqrt(a_i^2+a_j^2) = {eu:.4f} vs (d-1) sum a = {2*a.sum():.4f}")

print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
raise SystemExit(0 if ok_all else 1)
