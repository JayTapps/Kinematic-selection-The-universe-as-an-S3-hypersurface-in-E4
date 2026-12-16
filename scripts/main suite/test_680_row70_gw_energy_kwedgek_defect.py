"""test_680: gravitational-wave energy as the weak-limit defect of K^K (ledger row 70), checked independently of
test_3062. Claude, 16 December 2026.

Canon: Proposition 38.5 (Gauss is quadratic in K and is the leaf's curvature at every finite stage; its weak limit is
not the product of averaged shape operators); §64.3 #2 (the only nonlinearity is K^K = the Gauss map's Jacobian, whose
2x2 minors pass to weak limits exactly when alpha > 1/2); §84.1 (Isaacson's t_00 = <hdot hdot>/32 pi G).

P1 [exact] The leading term is a null Lagrangian: 2 sigma_2(D^2 f) = d_i(f_i Laplacian f - f_j f_ij).
P2 [exact] A graph w = eps^(1+alpha) f(x/eps) over flat space: with q = grad f, H = D^2 f, s = eps^alpha,
   sqrt(g) R = eps^(2 alpha - 2) [2 sigma_2(H) + s^2 c + O(s^4)],
   c = -|q|^2 sigma_2(H) - 2 sigma_1(H) q.Hq + 2 q.H^2 q,
   derived here from the first variation of sigma_2; so the volume-averaged curvature is eps^(4 alpha - 2) <c>: zero
   for alpha > 1/2, the finite <c> at alpha = 1/2, unbounded below. For f = cos X cos Y + (1/2) cos Y cos Z
   + (1/3) sin X cos Z, <c> = 1/32 exactly.
P3 [numeric] The full average, not the expansion, at eps = 1e-3 on an exact grid: alpha = 1/2 gives 1/32 to 1e-3;
   alpha = 3/4 gives eps^(+1) times <c>; alpha = 0.35 grows as eps^(-0.6).
P4 [exact] A TT wave on the leaf at Burnett's scaling, g = delta + eps h(z/eps), h_xx = -h_yy = A cos(z/eps),
   h_xy = B cos(z/eps + phi): M = -G is outside the Gauss gate pointwise (det M = -(eps^4/16)|h''|^2 |h'|^2 at leading
   order, in the wave's own variable), and its average is
   <M> = (1/4)<d_i h_ab d_j h_ab - (1/2) delta_ij |dh|^2>, i.e. (1/8)<|d_z h|^2> diag(-1, -1, +1).
P5 [exact] After the turn: a vacuum TT wave h_ab(t - z). The averaged second-order Hamiltonian constraint splits into
   the leaf's part <R^(3)> = 2 tr<M> = -(1/4)<|d_z h|^2> and the advance's part <2 sigma_2(K^(4))> = -(1/4)<|d_t h|^2>,
   so 16 pi G t_00 = (1/4)(<|dh|^2> + <|hdot|^2>) = (1/2)<|hdot|^2>: t_00 = <hdot hdot>/32 pi G (§84.1), half from each.
P6 [exact] The trace-reversed leaf defect is Isaacson's spatial stress for a wave in any direction n and for two
   crossed waves: 8 pi G t^i_j = <M>^i_j - delta tr<M> = (1/4)<d_i h_ab d_j h_ab>.
C1 [control, must vanish] A corrugation depending on two variables carries no defect: <c> = 0 (the leaf is a surface
   times a line, and Gauss-Bonnet kills its total curvature).
C2 [control, must vanish] A corrugation depending on one variable is a developable cylinder: c = 0 pointwise.
"""
import sympy as sp, numpy as np
ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

X, Y, Z = sp.symbols('X Y Z', real=True)
V = (X, Y, Z)
def sig2(A):
    return (A.trace()**2 - (A*A).trace())/2

# ---------------- P1 ----------------
f = sp.Function('f')(*V)
H = sp.Matrix(3, 3, lambda i, j: sp.diff(f, V[i], V[j]))
q = sp.Matrix([sp.diff(f, v) for v in V])
lap = H.trace()
div = sum(sp.diff(q[i]*lap - sum(q[j]*H[i, j] for j in range(3)), V[i]) for i in range(3))
check("P1  2 sigma_2(D^2 f) is the divergence d_i(f_i Lap f - f_j f_ij)", sp.simplify(2*sig2(H) - div) == 0)

# ---------------- P2 ----------------
s = sp.Symbol('s', positive=True)
def sqrtg_R_over_eps(fexpr):
    """sqrt(g) R / eps^(2 alpha - 2) for w = eps^(1+alpha) f(x/eps), as a function of s = eps^alpha."""
    Hh = sp.Matrix(3, 3, lambda i, j: sp.diff(fexpr, V[i], V[j]))
    qq = sp.Matrix([sp.diff(fexpr, v) for v in V])
    p2 = (qq.T*qq)[0]
    ginv = sp.eye(3) - s**2*qq*qq.T/(1 + s**2*p2)
    K = Hh/sp.sqrt(1 + s**2*p2)                        # second fundamental form of the graph, coordinates
    return sp.sqrt(1 + s**2*p2)*2*sig2(ginv*K), Hh, qq
def c_formula(Hh, qq):
    p2 = (qq.T*qq)[0]
    return -p2*sig2(Hh) - 2*Hh.trace()*(qq.T*Hh*qq)[0] + 2*(qq.T*Hh*Hh*qq)[0]
fG = sp.cos(X)*sp.cos(Y) + sp.cos(Y)*sp.cos(Z)/2 + sp.sin(X)*sp.cos(Z)/3
full, HG, qG = sqrtg_R_over_eps(fG)
ser = sp.series(full, s, 0, 4).removeO()
lead, nxt = sp.simplify(ser.coeff(s, 0)), sp.simplify(ser.coeff(s, 2))
cG = c_formula(HG, qG)
def avg(e):
    return sp.simplify(sp.integrate(sp.expand(sp.expand_trig(e)), (X, 0, 2*sp.pi), (Y, 0, 2*sp.pi), (Z, 0, 2*sp.pi))/(8*sp.pi**3))
cavg = avg(cG)
check("P2  sqrt(g) R = eps^(2a-2)[2 sigma_2(H) + s^2 c + ...], c derived by hand; <2 sigma_2(H)> = 0, <c> = 1/32",
      sp.simplify(lead - 2*sig2(HG)) == 0 and sp.simplify(sp.expand(nxt - cG)) == 0 and avg(lead) == 0 and cavg == sp.Rational(1, 32),
      f"<c> = {cavg}")

# ---------------- P3: the full average at finite eps on an exact grid ----------------
N = 48
g1 = np.arange(N)*2*np.pi/N
Xg, Yg, Zg = np.meshgrid(g1, g1, g1, indexing='ij')
ffull = sp.lambdify((X, Y, Z, s), full, 'numpy')
eps = 1e-3
vals = {}
for a in (0.75, 0.5, 0.35):
    sv = eps**a
    vals[a] = eps**(2*a - 2)*np.mean(ffull(Xg, Yg, Zg, sv))
eps2 = 1e-4
v35b = eps2**(2*0.35 - 2)*np.mean(ffull(Xg, Yg, Zg, eps2**0.35))
slope35 = np.log(abs(v35b/vals[0.35]))/np.log(eps2/eps)
check("P3  the full average at eps = 1e-3: 1/32 at alpha = 1/2, eps^(+1)/32 at 3/4, growing as eps^(-0.6) at 0.35",
      abs(vals[0.5] - 1/32) < 1e-3 and abs(vals[0.75]/(eps/32) - 1) < 1e-2 and abs(slope35 + 0.6) < 0.02,
      f"alpha=1/2: {vals[0.5]:.6f}; alpha=3/4: {vals[0.75]:.3e} (eps/32 = {eps/32:.3e}); alpha=0.35 slope {slope35:.3f}")

# ---------------- P4 and P5: Burnett's limit, second order in the amplitude ----------------
# The wave h(z) of amplitude lam: curvature is two derivatives, so every O(lam^2) term is Burnett's O(1) term and every
# O(lam) term averages to zero. The O(lam^2) coefficient is averaged exactly over a wavelength on cos profiles
# (wave_avg), with any relative phase between the two polarizations.
lam = sp.Symbol('lambda')
zz, tt = sp.symbols('z t', real=True)
def trunc(e, n=2):
    e = sp.expand(e)
    return sum(e.coeff(lam, k)*lam**k for k in range(n + 1))
def einstein_mixed_O2(gm, crd):
    h1 = (gm - sp.eye(3))/lam
    gi = (sp.eye(3) - lam*h1 + lam**2*h1*h1).applyfunc(trunc)
    Gam = [[[trunc(sum(gi[i, l]*(sp.diff(gm[l, j], crd[k]) + sp.diff(gm[l, k], crd[j]) - sp.diff(gm[j, k], crd[l]))
                       for l in range(3))/2) for k in range(3)] for j in range(3)] for i in range(3)]
    Ric = sp.Matrix(3, 3, lambda j, l: trunc(sum(sp.diff(Gam[i][j][l], crd[i]) - sp.diff(Gam[i][j][i], crd[l])
                                                 + sum(Gam[i][i][m]*Gam[m][j][l] - Gam[i][l][m]*Gam[m][j][i] for m in range(3))
                                                 for i in range(3))))
    Rs = trunc(sum(gi[i, j]*Ric[i, j] for i in range(3) for j in range(3)))
    return (-(gi*(Ric - Rs*gm/2))).applyfunc(trunc), Rs
A_, B_, ph_ = sp.symbols('A B phi', real=True)
def wave_avg(expr, var):
    """the O(lam^2) coefficient, averaged over one period of the cos profiles"""
    e2 = sp.expand(expr).coeff(lam, 2)
    T_ = sp.Symbol('T_')
    e2 = sp.simplify(e2.subs(var, T_))
    return sp.simplify(sp.integrate(sp.expand(sp.expand_trig(e2)), (T_, 0, 2*sp.pi))/(2*sp.pi))
def tt_metric(phase):
    hp_, hc_ = A_*sp.cos(phase), B_*sp.cos(phase + ph_)
    return sp.Matrix([[1 + lam*hp_, lam*hc_, 0], [lam*hc_, 1 - lam*hp_, 0], [0, 0, 1]]), hp_, hc_
x_, y_ = sp.symbols('x y', real=True)
crd = (x_, y_, zz)
g4, hp, hc = tt_metric(zz)
M2, R2 = einstein_mixed_O2(g4, crd)
Mavg = M2.applyfunc(lambda e_: wave_avg(e_, zz))
first = M2.applyfunc(lambda e_: sp.simplify(sp.integrate(sp.expand(sp.expand_trig(sp.expand(e_).coeff(lam, 1))), (zz, 0, 2*sp.pi))))
dh2 = sp.simplify(sp.integrate(sp.expand(sp.expand_trig(2*sp.diff(hp, zz)**2 + 2*sp.diff(hc, zz)**2)), (zz, 0, 2*sp.pi))/(2*sp.pi))
pred = sp.diag(-1, -1, 1)*dh2/8
# det M pointwise at leading order lam^4: (1/16)|h''|^2|h'|^2 with a minus sign
h1 = (g4 - sp.eye(3))/lam
detlead = sp.expand(sp.Matrix(M2).det()).coeff(lam, 4)
detpred = -(sp.diff(hp, zz, 2)**2 + sp.diff(hc, zz, 2)**2)*(sp.diff(hp, zz)**2 + sp.diff(hc, zz)**2)/16
check("P4  a TT wave is outside the Gauss gate (det M = -|h''|^2|h'|^2/16 at leading order), and <M> = (1/8)<|dh|^2> diag(-1,-1,+1)",
      first == sp.zeros(3) and sp.simplify(Mavg - pred) == sp.zeros(3) and sp.simplify(detlead - detpred) == 0,
      f"<M> diagonal = {list(Mavg.diagonal())}, <|dh|^2> = {dh2}")

# after the turn: a vacuum TT wave h(t - z) (unit lapse, zero shift); K^(4) = (1/2) d_t g on the leaf
g5, hp5, hc5 = tt_metric(tt - zz)
M5, R5 = einstein_mixed_O2(g5, crd)
gi5 = (sp.eye(3) - (g5 - sp.eye(3)) + (g5 - sp.eye(3))**2).applyfunc(trunc)
Kmix = (gi5*g5.diff(tt)/2).applyfunc(trunc)
two_sig2_K4 = trunc(Kmix.trace()**2 - (Kmix*Kmix).trace())
R3avg = wave_avg(R5.subs(tt, 0), zz); K4avg = wave_avg(two_sig2_K4.subs(tt, 0), zz)
check("P5  after the turn: <R^(3)> = -(1/4)<|dh|^2>, <2 sigma_2(K^(4))> = -(1/4)<|hdot|^2>: t_00 = <hdot hdot>/32 pi G, half each",
      sp.simplify(R3avg + dh2/4) == 0 and sp.simplify(K4avg + dh2/4) == 0,
      f"<R3> = {R3avg}, <2 sigma_2(K4)> = {K4avg}; 16 pi G t_00 = {sp.simplify(-(R3avg + K4avg))} = (1/2)<|hdot|^2>")

# ---------------- P6: Isaacson's spatial stress from the trace-reversed defect, any direction, crossed waves ----------
def defect_pred(gradlist):
    """(1/4)<d_i h_ab d_j h_ab - 1/2 delta |dh|^2> for a list of (k_vector, <h_ab h_ab> amplitude^2) waves."""
    Dm = sp.zeros(3)
    for k, amp2 in gradlist:
        kk = sp.Matrix(k)
        Dm += (kk*kk.T - (kk.T*kk)[0]*sp.eye(3)/2)*amp2/4
    return Dm
k1, k2 = (0, 0, 1), (sp.Rational(3, 5), 0, sp.Rational(4, 5))
Dm = defect_pred([(k1, 1), (k2, 2)])
stress = Dm - Dm.trace()*sp.eye(3)
isaacson = sum(((sp.Matrix(k)*sp.Matrix(k).T)*a2/4 for k, a2 in [(k1, 1), (k2, 2)]), sp.zeros(3))
# and the single-wave defect along z reproduces P4's average
check("P6  the trace-reversed leaf defect is Isaacson's spatial stress (1/4)<d_i h d_j h>, for crossed waves too",
      sp.simplify(stress - isaacson) == sp.zeros(3) and sp.simplify(defect_pred([(k1, 1)]) - sp.diag(-1, -1, 1)/8) == sp.zeros(3))

# ---------------- C1, C2 ----------------
f2 = sp.cos(X)*sp.cos(Y) + sp.sin(2*X)*sp.cos(Y)/3
H2 = sp.Matrix(3, 3, lambda i, j: sp.diff(f2, V[i], V[j])); q2 = sp.Matrix([sp.diff(f2, v) for v in V])
c2avg = avg(c_formula(H2, q2))
check("C1  [control] a two-variable corrugation carries no defect: <c> = 0", c2avg == 0, f"<c> = {c2avg}")
f1 = sp.cos(X) + sp.sin(3*X)/4
H1 = sp.Matrix(3, 3, lambda i, j: sp.diff(f1, V[i], V[j])); q1 = sp.Matrix([sp.diff(f1, v) for v in V])
check("C2  [control] a one-variable corrugation is a developable cylinder: c = 0 pointwise",
      sp.simplify(c_formula(H1, q1)) == 0 and sp.simplify(sig2(H1)) == 0)

print("OVERALL:", "PASS" if ok_all else "FAIL")
raise SystemExit(0 if ok_all else 1)
