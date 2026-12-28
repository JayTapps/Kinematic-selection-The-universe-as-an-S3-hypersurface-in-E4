"""
test_653_the_tension_does_not_gravitate - ledger row 59, derivation Proposition 34k.7.

The tension sigma does not gravitate. It is the kernel's E^4-constant baseline: any stress constant in E^4
only rescales K and the metric it defines (P1, P2). Its sweep counts E^4 distance between leaves, which is a
distance and not a time (Remark 2.6c), and as a functional of the history that sweep is a boundary term (P7).
In E^4's own label the history's equation is Friedmann's without sigma (P10).

Section 5's identification of the sweep with proper time is the step that made it gravitate (P4(a)).
P4(b), P4(c) and P9 show the other readings: volume fixed gives a free constant, and lapse fixed gives a free
C/a^3. P8: mass changes the volume element through tr T, and light does not.

Registered checks (all exact, sympy):

  P1 [exact] The kernel (Prop 34k.1). With K = sigma I + c I, the metric
     g = (det K)^(1/2) K^-1 = (sigma + c) I: a constant rescaling, so its Riemann tensor is zero
     for every c. Control: c -> c0 + c1 x1 gives a conformally flat metric with nonzero scalar
     curvature, so the check can fail.
  P2 [exact] Prop 34k.1's first-order form, sigma(delta - (T - delta trT/2)/sigma), for
     T = c delta is (sigma + c) delta, agreeing with P1 to first order in c.
  P3 [exact] The null equation is blind to every stress proportional to g_ab:
     T_ab = -lambda g_ab gives T_ab k^a k^b = 0 for every null k of Minkowski space.
     A perfect fluid gives (rho + p)(u.k)^2, zero iff p = -rho. Control: dust, rho > 0, gives > 0.
  P4 [exact] Closed FRW minisuperspace,
       L = (3 pi/4G)(N a - a adot^2/N) - 2 pi^2 (sigma + rho(a)) N a^3.
     (a) Varying N freely, the constraint at N = 1 is H^2 + 1/a^2 = (8 pi G/3)(sigma + rho):
         sigma gravitates (Remark 34j.10's H = Lambda in vacuum).
     (b) With the volume fixed, N a^3 = 1, the sigma term is a constant and the Euler-Lagrange
         equation for a does not contain sigma (d/dsigma of it is 0). The conserved energy gives,
         in proper time, H^2 + 1/a^2 = (8 pi G/3)(rho + rho_L), with rho_L = sigma + C/2 pi^2 and C
         a free constant: sigma is absorbed into an integration constant.
     (c) Lapse fixed, N = 1 imposed before varying (the mimetic class): sigma stays in the
         Euler-Lagrange equation, and the first integral carries a free C/a^3 term, dust-like
         (Chamseddine and Mukhanov 2013). Only fixing the volume removes the tension.
  P5 [exact] rho_L = 3/(8 pi G l^2) equals sigma/(Lambda l)^2 identically, with G = 6 pi/Lambda^2
     and sigma = Lambda^4/16 pi^2 (section 34m's count and the integration constant are one number).
  P6 [exact] Remark 5.7: at the throat of radius l the integrated Hamiltonian constraint,
     int R dV/16 pi G = rho V with R = 6/l^2 and V = 2 pi^2 l^3, gives rho = 3/8 pi G l^2, so
     Lambda_eff = 8 pi G rho = 3/l^2. The free energy F = W2/4 pi G - (1/2 pi l)(W1/4G) equals
     rho W0(l), with W0 = 2 pi^2 l^3, W1 = 6 pi^2 l^2 and W2 = 6 pi^2 l.

  P7 [exact] The Euclidean sweep. In E^4 the distance between leaves is a distance (Remark 2.6c), and the
     native leaf-by-leaf measure counts the tension as sigma W0 per unit advance da (section 34j, Route 2). As a
     functional of the history a(t) (which leaf carries which proper time), S = sigma int 2 pi^2 a^3 (da/dt) dt
     is a boundary term: its Euler-Lagrange expression vanishes identically. Control: the proper-time sweep,
     sigma int 2 pi^2 a^3 N dt, has a nonzero Euler-Lagrange expression.
  P8 [exact] Mass sets the volume, light does not. With the Euclidean stress T = diag(-rho, p, p, p),
     det(sigma I + T) = sigma^4 + sigma^3 trT + O(T^2) and trT = -rho + 3p. Radiation (p = rho/3) leaves the volume
     element sqrt(g) = (det K)^(1/2) unchanged at first order; dust (p = 0) changes it by -rho/2 sigma.
  P9 [exact] The history with the lapse fixed by the postulate (N = 1) and the tension as the E^4 sweep: sigma is
     absent from the Euler-Lagrange equation, and the first integral is H^2 + 1/a^2 = (8 pi G/3)(rho + rho_w) + C/a^3,
     where rho_w is a vacuum energy on the physical volume (the reflection leaf's well). The constant enters as
     C/a^3, the comoving matter's own normalisation.
  P10 [exact] The history in E^4's own label. Take the leaf's E^4 radius a as the label and the lapse
     N_a = dt/da (proper time per unit of E^4 advance) as the history's unknown. The EH and matter terms depend
     on N_a; the tension's sweep sigma W0 da does not. Varying N_a gives H^2 + 1/a^2 = (8 pi G/3) rho, with sigma
     absent and no free constant. Control: the tension on the proper volume, sigma W0 N_a da, puts sigma back.

Exit 0 iff every check passes.
"""
import sys
import sympy as sp

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""))


# ---------- P1: the kernel ----------
sigma, c, c0, c1 = sp.symbols("sigma c c0 c1", positive=True)
x = sp.symbols("x0:4", real=True)
I4 = sp.eye(4)


def metric_from_kernel(K):
    return sp.simplify(sp.sqrt(K.det()) * K.inv())


def scalar_curvature(g, coords):
    n = len(coords)
    ginv = sp.simplify(g.inv())
    Gam = [[[sp.simplify(sum(ginv[a, d] * (sp.diff(g[d, b], coords[cc]) + sp.diff(g[d, cc], coords[b])
                                             - sp.diff(g[b, cc], coords[d])) for d in range(n)) / 2)
             for cc in range(n)] for b in range(n)] for a in range(n)]

    def Riem(a, b, cc, d):  # R^a_{b c d}
        expr = sp.diff(Gam[a][b][d], coords[cc]) - sp.diff(Gam[a][b][cc], coords[d])
        expr += sum(Gam[a][cc][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][cc] for e in range(n))
        return expr

    Ric = sp.Matrix(n, n, lambda b, d: sum(Riem(a, b, a, d) for a in range(n)))
    return sp.simplify(sum(ginv[b, d] * Ric[b, d] for b in range(n) for d in range(n)))


g1 = metric_from_kernel((sigma + c) * I4)
R1 = scalar_curvature(g1, x)
g_ctrl = metric_from_kernel((sigma + c0 + c1 * x[1]) * I4)
R_ctrl = scalar_curvature(g_ctrl, x)
check("P1 kernel: K = (sigma+c)I gives g = (sigma+c)I, flat; control c0 + c1 x1 curves it",
      sp.simplify(g1 - (sigma + c) * I4) == sp.zeros(4) and R1 == 0 and sp.simplify(R_ctrl) != 0,
      f"R = {R1}; control R = {sp.factor(R_ctrl)}")

# ---------- P2: first-order form ----------
T = c * I4
g_first = sigma * (I4 - (T - I4 * T.trace() / 2) / sigma)
check("P2 first-order form gives (sigma + c) delta",
      sp.simplify(g_first - (sigma + c) * I4) == sp.zeros(4))

# ---------- P3: the null equation ----------
lam, rho, p = sp.symbols("lambda rho p", real=True)
th, ph = sp.symbols("theta phi", real=True)
eta = sp.diag(-1, 1, 1, 1)
k = sp.Matrix([1, sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
assert sp.simplify((k.T * eta * k)[0]) == 0
T_vac = -lam * eta
Tkk_vac = sp.simplify((k.T * T_vac * k)[0])
v = sp.symbols("v", real=True)
gam = 1 / sp.sqrt(1 - v ** 2)
u_up = sp.Matrix([gam, gam * v, 0, 0])
u_dn = eta * u_up
T_fl = (rho + p) * u_dn * u_dn.T + p * eta
Tkk_fl = sp.simplify((k.T * T_fl * k)[0])
uk = (u_dn.T * k)[0]
dust = sp.simplify(Tkk_fl.subs(p, 0).subs({rho: 1, v: sp.Rational(1, 3), th: 1, ph: 0}))
check("P3 null equation: lambda g_ab gives T_kk = 0; fluid gives (rho+p)(u.k)^2; control dust > 0",
      Tkk_vac == 0 and sp.simplify(Tkk_fl - (rho + p) * uk ** 2) == 0 and dust > 0,
      f"T_kk(vacuum) = {Tkk_vac}; dust control = {sp.N(dust, 6)}")

# ---------- P4: closed FRW minisuperspace ----------
t = sp.symbols("t", real=True)
G, C, w = sp.symbols("G C w", positive=True)
rho0 = sp.symbols("rho0", positive=True)
a = sp.Function("a")(t)
N = sp.Function("N")(t)
rho_a = rho0 * a ** (-3 * (1 + w))
L = sp.Rational(3, 4) * sp.pi / G * (N * a - a * sp.diff(a, t) ** 2 / N) - 2 * sp.pi ** 2 * (sigma + rho_a) * N * a ** 3

# (a) free N: the Hamiltonian constraint at N = 1
constraint = sp.diff(L, N).subs(N, 1).doit()
H = sp.diff(a, t) / a
claim_a = H ** 2 + 1 / a ** 2 - sp.Rational(8, 3) * sp.pi * G * (sigma + rho_a)
ratio = sp.simplify(constraint / claim_a)
check("P4(a) free N: H^2 + 1/a^2 = (8 pi G/3)(sigma + rho), sigma gravitates",
      ratio.free_symbols <= {G, a, t} and sp.simplify(sp.diff(ratio, sigma)) == 0 and ratio != 0,
      f"constraint = {sp.simplify(ratio)} x claim")

# (b) volume fixed: N = a^-3
A, Ad, Add = sp.symbols("A Ad Add", positive=True)


def euler_lagrange(Lexpr):
    q, qd = sp.symbols("q qd")
    Lq = Lexpr.subs(sp.diff(a, t), qd).subs(a, q)
    dLdqd = sp.diff(Lq, qd)
    dLdq = sp.diff(Lq, q)
    # d/dt dL/dqd with q = a(t), qd = a'(t)
    ddt = sp.diff(dLdqd.subs({q: a, qd: sp.diff(a, t)}), t)
    return sp.simplify(ddt - dLdq.subs({q: a, qd: sp.diff(a, t)}))


L_vol = L.subs(N, a ** -3).doit()
EL_vol = euler_lagrange(L_vol)
sigma_free = sp.simplify(sp.diff(EL_vol, sigma)) == 0
# conserved energy E = adot dL/dadot - L
qd = sp.symbols("qd")
L_vol_q = L_vol.subs(sp.diff(a, t), qd)
E = sp.simplify(qd * sp.diff(L_vol_q, qd) - L_vol_q)
# E = const = -C  ->  (3 pi/4G)(a^4 qd^2 + a^-2) = 2 pi^2 (sigma + rho) + C ; proper time: a' = a^3 qd
ap = sp.symbols("ap")  # da/dtau
E_tau = E.subs(qd, ap / a ** 3)
sol = sp.solve(sp.Eq(E_tau, -C), ap ** 2)
Hsq_plus_curv = sp.simplify(sol[0] / a ** 2 + 1 / a ** 2) if sol else None
rho_L = sigma + C / (2 * sp.pi ** 2)
target = sp.Rational(8, 3) * sp.pi * G * (rho_a + rho_L)
ok_b = Hsq_plus_curv is not None and sp.simplify(Hsq_plus_curv - target) == 0
check("P4(b) volume fixed (N a^3 = 1): sigma absent from the a-equation; "
      "H^2 + 1/a^2 = (8 pi G/3)(rho + rho_L), rho_L = sigma + C/2pi^2 free",
      sigma_free and ok_b, f"d(EL)/dsigma = 0: {sigma_free}")

# (c) control: lapse fixed, N = 1
L_lapse = L.subs(N, 1).doit()
EL_lapse = euler_lagrange(L_lapse)
sigma_in = sp.simplify(sp.diff(EL_lapse, sigma)) != 0
L_lapse_q = L_lapse.subs(sp.diff(a, t), qd)
E2 = sp.simplify(qd * sp.diff(L_lapse_q, qd) - L_lapse_q)
sol2 = sp.solve(sp.Eq(E2, -C), qd ** 2)
H2 = sp.simplify(sol2[0] / a ** 2 + 1 / a ** 2) if sol2 else None
target_c = sp.Rational(8, 3) * sp.pi * G * (sigma + rho_a) + sp.Rational(4, 3) * G * C / (sp.pi * a ** 3)
check("P4(c) lapse fixed (mimetic), N = 1 before varying: sigma stays in the a-equation and C enters as C/a^3",
      sigma_in and H2 is not None and sp.simplify(H2 - target_c) == 0)

# ---------- P5: one number ----------
Lam, ell = sp.symbols("Lambda ell", positive=True)
G_val = 6 * sp.pi / Lam ** 2
sig_val = Lam ** 4 / (16 * sp.pi ** 2)
check("P5 rho_L = 3/(8 pi G l^2) = sigma/(Lambda l)^2",
      sp.simplify(3 / (8 * sp.pi * G_val * ell ** 2) - sig_val / (Lam * ell) ** 2) == 0)

# ---------- P6: Remark 5.7 at the throat ----------
V = 2 * sp.pi ** 2 * ell ** 3
rho_throat = sp.solve(sp.Eq((6 / ell ** 2) * V / (16 * sp.pi * G), rho * V), rho)[0]
W0, W1, W2 = 2 * sp.pi ** 2 * ell ** 3, 6 * sp.pi ** 2 * ell ** 2, 6 * sp.pi ** 2 * ell
F = W2 / (4 * sp.pi * G) - (1 / (2 * sp.pi * ell)) * (W1 / (4 * G))
check("P6 throat: rho = 3/8 pi G l^2, Lambda_eff = 3/l^2, F = rho W0",
      sp.simplify(rho_throat - 3 / (8 * sp.pi * G * ell ** 2)) == 0
      and sp.simplify(8 * sp.pi * G * rho_throat - 3 / ell ** 2) == 0
      and sp.simplify(F - rho_throat * W0) == 0)

# ---------- P7: the Euclidean sweep is a boundary term in the history ----------
L_E4 = -2 * sp.pi ** 2 * sigma * a ** 3 * sp.diff(a, t)        # sigma W0 da, with da = adot dt
L_pt = -2 * sp.pi ** 2 * sigma * a ** 3 * N                    # sigma W0 N dt, proper time
EL_E4 = euler_lagrange(L_E4)
EL_pt = euler_lagrange(L_pt.subs(N, 1))
check("P7 E^4 sweep sigma*int W0 da is a boundary term in the history; the proper-time sweep is not",
      sp.simplify(EL_E4) == 0 and sp.simplify(EL_pt) != 0, f"EL(E4) = {sp.simplify(EL_E4)}; EL(proper time) = {sp.simplify(EL_pt)}")

# ---------- P8: mass sets the volume, light does not ----------
rr, pp, eps = sp.symbols("rr pp eps", positive=True)
T_E = sp.diag(-rr, pp, pp, pp)
detK = sp.expand((sigma * I4 + eps * T_E).det())
first = sp.expand(detK).coeff(eps, 1)
rad_first = first.subs(pp, rr / 3)
dust_first = first.subs(pp, 0)
check("P8 det(sigma I + T): first order sigma^3 trT; radiation 0, dust -sigma^3 rho",
      sp.simplify(first - sigma ** 3 * (-rr + 3 * pp)) == 0 and sp.simplify(rad_first) == 0
      and sp.simplify(dust_first + sigma ** 3 * rr) == 0)

# ---------- P9: the history, lapse fixed, tension as the E^4 sweep ----------
rho_w = sp.symbols("rho_w", positive=True)
L_hist = (sp.Rational(3, 4) * sp.pi / G * (a - a * sp.diff(a, t) ** 2)
          - 2 * sp.pi ** 2 * sigma * a ** 3 * sp.diff(a, t)
          - 2 * sp.pi ** 2 * (rho_a + rho_w) * a ** 3)
EL_hist = euler_lagrange(L_hist)
L_hist_q = L_hist.subs(sp.diff(a, t), qd)
E3 = sp.simplify(qd * sp.diff(L_hist_q, qd) - L_hist_q)
sol3 = sp.solve(sp.Eq(E3, -C), qd ** 2)
H3 = sp.simplify(sol3[0] / a ** 2 + 1 / a ** 2) if sol3 else None
target3 = sp.Rational(8, 3) * sp.pi * G * (rho_a + rho_w) + sp.Rational(4, 3) * G * C / (sp.pi * a ** 3)
check("P9 lapse fixed, tension as the E^4 sweep: sigma absent; H^2 + 1/a^2 = (8 pi G/3)(rho + rho_w) + C/a^3",
      sp.simplify(sp.diff(EL_hist, sigma)) == 0 and H3 is not None and sp.simplify(H3 - target3) == 0
      and sp.simplify(sp.diff(E3, sigma)) == 0)

# ---------- P10: the history in E^4's own label (time = the leaf's E^4 radius) ----------
Na, ad = sp.symbols("N_a adot", positive=True)
A_ = sp.symbols("A_", positive=True)
rhoA = rho0 * A_ ** (-3 * (1 + w))
L_a = (sp.Rational(3, 4) * sp.pi / G * (Na * A_ - A_ / Na) - 2 * sp.pi ** 2 * rhoA * Na * A_ ** 3
       - 2 * sp.pi ** 2 * sigma * A_ ** 3)
con = sp.diff(L_a, Na).subs(Na, 1 / ad)
claim10 = ad ** 2 / A_ ** 2 + 1 / A_ ** 2 - sp.Rational(8, 3) * sp.pi * G * rhoA
r10 = sp.simplify(con / claim10)
L_ctrl = L_a + 2 * sp.pi ** 2 * sigma * A_ ** 3 - 2 * sp.pi ** 2 * sigma * Na * A_ ** 3
con_c = sp.diff(L_ctrl, Na).subs(Na, 1 / ad)
check("P10 history in E^4's label: varying N_a gives H^2 + 1/a^2 = (8 pi G/3) rho, sigma absent; "
      "control (tension on proper volume) puts sigma back",
      sp.diff(r10, sigma) == 0 and sp.diff(r10, ad) == 0 and sp.diff(con, sigma) == 0 and sp.diff(con_c, sigma) != 0,
      f"constraint = {r10} x claim")

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
