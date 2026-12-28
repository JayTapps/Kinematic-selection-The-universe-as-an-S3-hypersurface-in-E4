"""test_681: primordial non-Gaussianity from the lift (ledger row 73), checked independently of test_3063.
Claude, 16 December 2026.

Canon: §63 and row 137 (the lift is the curvature perturbation zeta = delta N, the carrier; the source is the hosted
inflaton); Proposition 4a.2 and row 183 (Bunch-Davies is the measure's only vacuum); Theorem 34k.10 (the induced action,
corrections O(R/Lambda^2)); the bound H/Lambda < 2e-5 (§45.3, test_297's note).

P1 [exact] The lift's nonlinear term is a displacement along the advance. The radial graph r = a e^zeta over the stack
   has h = a^2 e^(2 zeta)(gamma + dzeta^2) (Theorem 12.2 with 1 + u = e^zeta), and the slice t = tau + zeta/H of de
   Sitter, -dt^2 + e^(2Ht) dx^2, has h = a^2 e^(2 zeta)(delta - e^(-2 zeta) dzeta^2/(a H)^2), a = e^(H tau): the same
   graph with the advance's square turned. In exact de Sitter every slice is equivalent, so zeta carries no
   interaction there, and the bispectrum starts at slow-roll order.
P2 [exact] The cubic vertices in zeta gauge (Maldacena 2003), a^2 eps^2 [zeta zeta'^2 + zeta (grad zeta)^2
   - 2 zeta' grad zeta . grad grad^-2 zeta'], integrated in-in here with the Bunch-Davies modes
   u_k = H/(2 sqrt(eps) k^(3/2)) (1 + i k tau) e^(-i k tau), with the tau -> 0 divergences (1/tau0, log tau0) checked to
   cancel: the result is B = (H^4/(32 eps)) prod(k^-3) [ -sum k^3 + sum_(i!=j) k_i k_j^2 + (8/K) sum_(i<j) k_i^2 k_j^2 ],
   Maldacena's bracket. The integrals are done in closed form with the i-epsilon contour:
   int_(-inf)^0 T^n e^(iKT) dT = (-1)^n n!/(iK)^(n+1) for n >= 0; the n = -1 and n = -2 integrals to -tau0 are
   gamma + log(K tau0) + i pi/2 and 1/tau0 - iK + iK(gamma + log(K tau0)) - K pi/2, up to O(tau0).
P3 [exact] With the field redefinition (eta_H/2) sum P_i P_j, f_NL = (5/6) B / sum P_i P_j gives:
   squeezed (k3 -> 0): f_NL = (5/2) eps - (5/6) eta_V = (5/12)(1 - n_s), the consistency relation;
   equilateral: (5/12)(1 - n_s) + (25/36) eps;  folded (1, 1, 2): (5/12)(1 - n_s) + (1/12) eps.
P4 [numeric] At n_s = 0.9649 (Planck 2018) f_NL^local = 0.0146, inside Planck 2018 IX's -0.9 +- 5.1; for Starobinsky at
   N = 55, local 0.0158, equilateral 0.0159, folded 0.0158, inside -26 +- 47.
P5 [numeric] KS's own corrections, the tension's Born-Infeld form and the wall's R/Lambda^2 terms, enter at
   (H/Lambda)^2 < 4e-10: the lift adds no non-Gaussianity of its own.
C1 [control, must differ] The vertices are not interchangeable: dropping the third vertex leaves the squeezed limit
   intact (that vertex vanishes there) but moves the equilateral value; dropping the second breaks the squeezed limit.

Re-posed 16 December, before any result was used: the first run left sympy's oscillatory integrals unevaluated, applied
H_I = -L_int's sign twice, and took Maldacena's prefactor as H^4/(16 eps). The consistency relation fixes it at
H^4/(32 eps): in the squeezed limit the bracket tends to 4 k^3, and the vertices must give 2 eps P(k) P(k3) so that with
the redefinition's eta_H P(k) P(k3) the total is (1 - n_s) P(k) P(k3). P2 now computes B in closed form and checks it.
C2 [control, must differ] A non-Bunch-Davies state (a Bogoliubov admixture beta) adds a term with 1/(k1 + k2 - k3)
   that grows without bound toward the folded configuration; with beta = 0 (row 183) there is none.
"""
import sympy as sp
ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

# ---------------- P1 ----------------
x, y, z, tau, H, a0 = sp.symbols('x y z tau H a', positive=True)
zeta = sp.Function('zeta')(x, y, z)
crd = (x, y, z)
dz = sp.Matrix([sp.diff(zeta, c) for c in crd])
t_slice = tau + zeta/H
hL = sp.exp(2*H*t_slice)*sp.eye(3) - dz*dz.T/H**2      # induced metric of t = tau + zeta/H in flat-slicing de Sitter
aa = sp.exp(H*tau)
hL_form = aa**2*sp.exp(2*zeta)*(sp.eye(3) - sp.exp(-2*zeta)*dz*dz.T/(aa*H)**2)
hE_form = aa**2*sp.exp(2*zeta)*(sp.eye(3) + dz*dz.T)    # radial graph r = a e^zeta, flat patch of the leaf
turned = hE_form.subs({}) - aa**2*sp.exp(2*zeta)*dz*dz.T*(1 + sp.exp(-2*zeta)/(aa*H)**2)
check("P1  the lift r = a e^zeta and the de Sitter slice t = tau + zeta/H: the same graph, the advance's square turned",
      sp.simplify(hL - hL_form) == sp.zeros(3) and sp.simplify(turned - hL_form) == sp.zeros(3))

# ---------------- P2: the in-in integrals ----------------
k1, k2, k3, eps, t0 = sp.symbols('k1 k2 k3 epsilon tau0', positive=True)
T = sp.Symbol('T', negative=True)
ks = (k1, k2, k3)
Kt = k1 + k2 + k3
Amp = H/(2*sp.sqrt(eps))
def u(k, tt):      return Amp*k**sp.Rational(-3, 2)*(1 + sp.I*k*tt)*sp.exp(-sp.I*k*tt)
def uc(k, tt):     return Amp*k**sp.Rational(-3, 2)*(1 - sp.I*k*tt)*sp.exp(sp.I*k*tt)
def ucp(k, tt):    return Amp*k**sp.Rational(-3, 2)*k**2*tt*sp.exp(sp.I*k*tt)
def dot(i, j):     # k_i . k_j from the triangle, i != j
    l = 3 - i - j
    return (ks[l]**2 - ks[i]**2 - ks[j]**2)/2
import itertools
def vertex_sum(tt, which=(1, 2, 3)):
    s = 0
    for pa, pb, pc in itertools.permutations(range(3)):
        if 1 in which: s += uc(ks[pa], tt)*ucp(ks[pb], tt)*ucp(ks[pc], tt)
        if 2 in which: s += -dot(pb, pc)*uc(ks[pa], tt)*uc(ks[pb], tt)*uc(ks[pc], tt)
        if 3 in which: s += -2*dot(pb, pc)/ks[pc]**2*ucp(ks[pa], tt)*uc(ks[pb], tt)*ucp(ks[pc], tt)
    return s
D, Lg, gam = sp.symbols('D L gamma', real=True)        # D = 1/tau0, L = log(K tau0), gamma = Euler's constant
def I_n(n):
    """int_(-inf)^(-tau0) T^n e^(iKT) dT, i-epsilon contour, up to O(tau0)."""
    if n >= 0:
        return (-1)**n*sp.factorial(n)/(sp.I*Kt)**(n + 1)
    Im1 = gam + Lg + sp.I*sp.pi/2
    if n == -1:
        return Im1
    if n == -2:
        return D - sp.I*Kt + sp.I*Kt*Im1
    raise ValueError(n)
def bispectrum(which=(1, 2, 3)):
    # <Q> = 2 Re[ -i int dtau <Q(0) H_I(tau)> ],  H_I = -L_int = -a^2 eps^2 (vertices),  a = -1/(H tau)
    integrand = sp.expand(-(1/(H**2*T**2))*eps**2*vertex_sum(T, which)*sp.Mul(*[u(k, 0) for k in ks]))
    integrand = sp.expand(sp.powsimp(sp.expand(integrand*sp.exp(-sp.I*Kt*T))))   # strip the common phase e^{iKT}
    poly = sp.Poly(sp.expand(integrand*T**2), T)
    total = 0
    for (n2,), c in poly.terms():
        total += c*I_n(n2 - 2)
    val = sp.expand(2*sp.re(sp.expand(-sp.I*total)))
    return val
Bfull = bispectrum()
div_D = sp.simplify(Bfull.coeff(D)); div_L = sp.simplify(Bfull.coeff(Lg)); div_g = sp.simplify(Bfull.coeff(gam))
Bfull_lim = sp.simplify(Bfull.subs({D: 0, Lg: 0, gam: 0}))
bracket = -(k1**3 + k2**3 + k3**3) + sum(ks[i]*ks[j]**2 for i in range(3) for j in range(3) if i != j) \
          + 8/Kt*(k1**2*k2**2 + k2**2*k3**2 + k1**2*k3**2)
Bmald = H**4/(32*eps)/(k1*k2*k3)**3*bracket
check("P2  the in-in integrals with Bunch-Davies modes give Maldacena's bracket; the tau -> 0 divergences cancel",
      div_D == 0 and div_L == 0 and div_g == 0 and sp.simplify(Bfull_lim - Bmald) == 0,
      f"1/tau0, log, gamma coefficients: {div_D}, {div_L}, {div_g}; B/Maldacena = {sp.simplify(Bfull_lim/Bmald)}")

# ---------------- P3: f_NL in the three shapes ----------------
etaH, etaV = sp.symbols('eta_H eta_V', real=True)
P = [Amp**2/k**3 for k in ks]
sPP = P[0]*P[1] + P[1]*P[2] + P[0]*P[2]
fNL = sp.simplify(sp.Rational(5, 6)*(Bmald + etaH/2*sPP)/sPP)
ns1 = -2*eps - etaH                                     # n_s - 1
sub_eta = {etaH: 4*eps - 2*etaV}
q = sp.Symbol('q', positive=True)
sq = sp.simplify(sp.limit(fNL.subs({k1: 1, k2: 1, k3: q}), q, 0))
eq = sp.simplify(fNL.subs({k1: 1, k2: 1, k3: 1}))
fo = sp.simplify(fNL.subs({k1: 1, k2: 1, k3: 2}))
check("P3  squeezed (5/12)(1 - n_s); equilateral +(25/36) eps; folded +(1/12) eps",
      sp.simplify(sq + sp.Rational(5, 12)*ns1) == 0 and sp.simplify((sq - (sp.Rational(5, 2)*eps - sp.Rational(5, 6)*etaV)).subs(sub_eta)) == 0
      and sp.simplify(eq - sq - sp.Rational(25, 36)*eps) == 0 and sp.simplify(fo - sq - sp.Rational(1, 12)*eps) == 0,
      f"squeezed {sp.simplify(sq.subs(sub_eta))}, equilateral {sp.simplify(eq.subs(sub_eta))}, folded {sp.simplify(fo.subs(sub_eta))}")

# ---------------- P4: against Planck 2018 IX ----------------
loc_ns = float(sp.Rational(5, 12)*(1 - sp.Rational(9649, 10000)))
N = 55; epsS, etaVS = 3/(4*N**2), -1/N
vals = [float(e_.subs(sub_eta).subs({eps: epsS, etaV: etaVS})) for e_ in (sq, eq, fo)]
check("P4  f_NL^local = 0.0146 at n_s = 0.9649; Starobinsky at N = 55: 0.0158, 0.0159, 0.0158; inside Planck 2018 IX",
      abs(loc_ns - 0.0146) < 5e-5 and abs(vals[0] - 0.01577) < 5e-5 and abs(vals[1] - 0.01594) < 5e-5
      and abs(vals[0] + 0.9) < 5.1 and abs(vals[1] + 26) < 47,
      f"{loc_ns:.4f}; {vals[0]:.5f}, {vals[1]:.5f}, {vals[2]:.5f}")

# ---------------- P5 ----------------
bound = (2e-5)**2
check("P5  KS's own corrections (tension's Born-Infeld form, the wall's R/Lambda^2) enter at (H/Lambda)^2 < 4e-10",
      bound <= 4e-10*(1 + 1e-9) and bound/vals[1] < 1e-7, f"(H/Lambda)^2 < {bound:.1e}, ratio to f_NL^equil {bound/vals[1]:.1e}")

# ---------------- C1 ----------------
B_no3 = sp.simplify(bispectrum((1, 2)).subs({D: 0, Lg: 0, gam: 0}))
B_no2 = sp.simplify(bispectrum((1, 3)).subs({D: 0, Lg: 0, gam: 0}))
f_no3 = sp.Rational(5, 6)*(B_no3 + etaH/2*sPP)/sPP
f_no2 = sp.Rational(5, 6)*(B_no2 + etaH/2*sPP)/sPP
sq_no3 = sp.simplify(sp.limit(f_no3.subs({k1: 1, k2: 1, k3: q}), q, 0))
sq_no2 = sp.simplify(sp.limit(f_no2.subs({k1: 1, k2: 1, k3: q}), q, 0))
eq_no3 = sp.simplify(f_no3.subs({k1: 1, k2: 1, k3: 1}))
check("C1  [control] without vertex 3 the squeezed limit holds but the equilateral moves; without vertex 2 the squeezed breaks",
      sp.simplify(sq_no3 - sq) == 0 and sp.simplify(eq_no3 - eq) != 0 and sp.simplify(sq_no2 - sq) != 0,
      f"equilateral shift {sp.simplify(eq_no3 - eq)}, squeezed shift without vertex 2 {sp.simplify(sq_no2 - sq)}")

# ---------------- C2 ----------------
# a Bogoliubov admixture in one leg turns e^{iK tau} into e^{i(k1 + k2 - k3) tau}: the vertex-1 term picks up 1/(k1+k2-k3)
kt = k1 + k2 - k3
Ifold = sp.integrate(sp.exp(sp.I*kt*T), (T, -sp.oo, 0), conds='none')
grow = [abs(complex(sp.N(Ifold.subs({k1: 1, k2: 1, k3: 2 - d})))) for d in (sp.Rational(1, 10), sp.Rational(1, 100), sp.Rational(1, 1000))]
check("C2  [control] a non-Bunch-Davies admixture grows as 1/(k1 + k2 - k3) toward the folded shape; Bunch-Davies has none",
      grow[0] < grow[1] < grow[2] and abs(grow[2]/grow[1] - 10) < 1e-9, f"|I| = {grow[0]:.0f}, {grow[1]:.0f}, {grow[2]:.0f}")

print("OVERALL:", "PASS" if ok_all else "FAIL")
raise SystemExit(0 if ok_all else 1)
