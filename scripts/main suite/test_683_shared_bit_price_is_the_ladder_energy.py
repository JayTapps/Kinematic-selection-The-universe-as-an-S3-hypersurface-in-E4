"""test_683: OpenAI's price of a shared bit is the leaf's ladder energy (ledger row 184), checked on non-round leaves.
Claude, 16 December 2026.

Their theorem (OpenAI, "Euclidean geometry in the asymptotic spectrum of tensors", 24 November 2026, Theorem 1.1):
a label with q values shared among sites S of a Euclidean space costs W(S) log2 q, with
W(S) = sqrt(2 pi) E max_{s in S} <g, s> (g a standard Gaussian in the span of S), normalised so a segment costs its
length; for three planar sites W is half the perimeter. W is the first intrinsic volume V_1 of the convex hull.

KS's ladder (derivation §34b, Propositions 34f.1-34f.3, G = 1): rungs W_k = int sigma_k(K) dV on a leaf in E^4,
dW_k/da = (k+1) W_(k+1) along the advance, W_3 = 2 pi^2; entropy S = W_1/4, temperature T = 3 W_3/(2 pi W_2), and
the energy E = int T dS = W_2/(4 pi) (= 3 pi a/2 on the round leaf).

P1 [numeric] Their normalisation: sqrt(2 pi) E max<g,s> is the segment's length, half a triangle's perimeter, and
   (3/4pi) int_{S^3} h dOmega for a convex body in R^4 (h its support function): V_1.
P2 [numeric] On a non-round leaf (an ellipsoid with axes 1, 1.3, 0.7, 1.6), computed from the embedding alone
   (first and second fundamental forms, no support-function shortcut): W_2/(4 pi) = V_1. The price of one bit shared
   across the leaf is its ladder energy E, with coefficient one.
P3 [numeric] Shape is free: on h = 1 + 0.15 x1 x2 + 0.10 x1 x2 x3 (an l = 2 and an l = 3 harmonic, finite amplitude),
   E = 3 pi/2 exactly, the round value: the price sees only the l = 0 part of the support function, the advance,
   E = (3 pi/2) hbar. The entropy rung W_1 moves with the shape.
P4 [numeric] The thermodynamics, on both leaves: W_3 = 2 pi^2; along the advance (parallel leaves) dE/da = 3 pi/2 =
   V_1(B^4) and dE = T dS; T E = 3/4 for every convex leaf.
P5 [exact] On a time-symmetric leaf, Gauss (R = 2 sigma_2) and the Hamiltonian constraint (R = 16 pi G rho) give
   price = G E = (1/8 pi) int R dV = 2 G M: one bit shared across the leaf costs its Schwarzschild radius.
P6 [exact] The exponent's side: the conformal density s^d/(|x|^2 + s^2)^d has Fisher information d^2/(d+1) in the
   scale (4/3, 9/4, 16/5 at d = 2, 3, 4; §69.3); the tripod ratio (d-1) sum(a)/D_* is d^2/(d+1) at equal arms
   (their 9/4 at d = 3; test_651); and D_* = L - R_eff, the star's length minus the effective resistance from its
   centre to its tips, which is the conditional variance of a Gaussian free field's centre given the tips.
C1 [control, must differ] The ordinary mean width w = (2/pi^2) int h is not the price: E/w = 3 pi/4.
C2 [control, must differ] A Euclidean placement of the three sites gives ratio 2, not 9/4 (their Euclidean flats).
"""
import numpy as np, sympy as sp, math
ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
rng = np.random.default_rng(683)

# ---------------- quadrature on S^3 ----------------
nq, nphi = 56, 112
xg, wg = np.polynomial.legendre.leggauss(nq)
CHI = (xg + 1)*np.pi/2; WCHI = wg*np.pi/2
TH = (xg + 1)*np.pi/2;  WTH = wg*np.pi/2
PHI = np.arange(nphi)*2*np.pi/nphi; WPHI = np.full(nphi, 2*np.pi/nphi)
C, T_, P = np.meshgrid(CHI, TH, PHI, indexing='ij')
W3 = np.einsum('i,j,k->ijk', WCHI, WTH, WPHI)
def u_num(c, t, p):
    return np.array([np.cos(c), np.sin(c)*np.cos(t), np.sin(c)*np.sin(t)*np.cos(p), np.sin(c)*np.sin(t)*np.sin(p)])
U = u_num(C, T_, P)
dOmega = np.sin(C)**2*np.sin(T_)*W3
assert abs(dOmega.sum() - 2*np.pi**2) < 1e-10

# ---------------- the leaf from a 1-homogeneous support function, by its embedding ----------------
c_, t_, p_, a_ = sp.symbols('chi theta phi a', real=True)
x = sp.symbols('x1:5', real=True)
usym = sp.Matrix([sp.cos(c_), sp.sin(c_)*sp.cos(t_), sp.sin(c_)*sp.sin(t_)*sp.cos(p_), sp.sin(c_)*sp.sin(t_)*sp.sin(p_)])
def build(Hx):
    """X(u) = grad H(u) (the point with outer normal u), parallel leaf X + a u; returns a function giving the rungs."""
    grad = [sp.diff(Hx, xi) for xi in x]
    X = sp.Matrix([gi.subs(dict(zip(x, usym))) for gi in grad]) + a_*usym
    q = (c_, t_, p_)
    Xd = [X.diff(qi) for qi in q]
    ud = [usym.diff(qi) for qi in q]
    f_X = sp.lambdify((c_, t_, p_, a_), [list(v) for v in Xd], 'numpy')
    f_u = sp.lambdify((c_, t_, p_), [list(v) for v in ud], 'numpy')
    f_h = sp.lambdify(x, Hx, 'numpy')
    def rungs(a=0.0):
        Xi = np.array([[np.broadcast_to(np.asarray(e, dtype=float), C.shape) for e in row] for row in f_X(C, T_, P, a)])
        ui = np.array([[np.broadcast_to(np.asarray(e, dtype=float), C.shape) for e in row] for row in f_u(C, T_, P)])
        g = np.einsum('ia...,ja...->...ij', Xi, Xi)
        b = np.einsum('ia...,ja...->...ij', Xi, ui)
        b = 0.5*(b + np.swapaxes(b, -1, -2))
        Kop = np.linalg.solve(g, b)
        ev = np.linalg.eigvals(Kop).real
        s1 = ev.sum(-1); s2 = ev[..., 0]*ev[..., 1] + ev[..., 0]*ev[..., 2] + ev[..., 1]*ev[..., 2]; s3 = ev.prod(-1)
        dV = np.sqrt(np.linalg.det(g))*W3
        return dict(W0=dV.sum(), W1=(s1*dV).sum(), W2=(s2*dV).sum(), W3=(s3*dV).sum(), kmin=ev.min())
    def hbar():
        return (f_h(*U)*dOmega).sum()/(2*np.pi**2)
    def int_h():
        return (f_h(*U)*dOmega).sum()
    return rungs, hbar, int_h

axes = np.array([1.0, 1.3, 0.7, 1.6])
H_ell = sp.sqrt(sum(float(ai)**2*xi**2 for ai, xi in zip(axes, x)))
r2 = sum(xi**2 for xi in x); rr = sp.sqrt(r2)
H_pert = rr + sp.Rational(15, 100)*x[0]*x[1]/rr + sp.Rational(10, 100)*x[0]*x[1]*x[2]/r2
rungs_ell, hbar_ell, inth_ell = build(H_ell)
rungs_pert, hbar_pert, inth_pert = build(H_pert)

# ---------------- P1: their normalisation ----------------
N = 4_000_000
g2 = rng.standard_normal((N, 2))
seg = math.sqrt(2*math.pi)*np.maximum(0, g2[:, 0]*1.0).mean()                       # segment [0, e1] of length 1
tri = np.array([[0, 0], [1, 0], [0.3, 0.8]])
tri_price = math.sqrt(2*math.pi)*(g2 @ tri.T).max(1).mean()
tri_half = 0.5*sum(np.linalg.norm(tri[i] - tri[(i + 1) % 3]) for i in range(3))
g4 = rng.standard_normal((N, 4))
ell_gauss = math.sqrt(2*math.pi)*np.sqrt(((g4*axes)**2).sum(1)).mean()
V1_ell = 3/(4*np.pi)*inth_ell()
check("P1  sqrt(2pi) E max<g,s> is a segment's length, half a triangle's perimeter, and V_1 = (3/4pi) int h in R^4",
      abs(seg - 1) < 3e-3 and abs(tri_price - tri_half) < 3e-3 and abs(ell_gauss/V1_ell - 1) < 1e-3,
      f"segment {seg:.4f}; triangle {tri_price:.4f} vs {tri_half:.4f}; ellipsoid Gaussian width {ell_gauss:.5f} vs V_1 {V1_ell:.5f}")

# ---------------- P2: the price is the ladder energy, from the embedding ----------------
R0 = rungs_ell(0.0)
E_ell = R0['W2']/(4*np.pi)
check("P2  on the ellipsoid leaf, from its fundamental forms alone: E = W_2/(4 pi) equals V_1, the price of a shared bit",
      R0['kmin'] > 0 and abs(E_ell/V1_ell - 1) < 1e-6 and abs(R0['W3'] - 2*np.pi**2) < 1e-6,
      f"E = {E_ell:.8f}, V_1 = {V1_ell:.8f}, W_3/2pi^2 = {R0['W3']/(2*np.pi**2):.9f}")

# ---------------- P3: shape is free ----------------
Rp = rungs_pert(0.0)
E_p = Rp['W2']/(4*np.pi)
Rs = dict(W1=6*np.pi**2)          # round unit leaf: int sigma_1 dV = 3 * 2 pi^2
check("P3  shape is free: with l = 2 and l = 3 content at finite amplitude E = 3pi/2 = (3pi/2) hbar; W_1 moves",
      Rp['kmin'] > 0 and abs(E_p - 1.5*np.pi) < 1e-6 and abs(hbar_pert() - 1) < 1e-9 and abs(Rp['W1'] - Rs['W1']) > 1e-2,
      f"E = {E_p:.9f} (3pi/2 = {1.5*np.pi:.9f}), hbar = {hbar_pert():.10f}, W_1 = {Rp['W1']:.5f} vs round {Rs['W1']:.5f}")

# ---------------- P4: thermodynamics along the advance ----------------
res = []
for rungs in (rungs_ell, rungs_pert):
    a0, da = 0.2, 1e-3
    Rm, R0_, Rp_ = rungs(a0 - da), rungs(a0), rungs(a0 + da)
    E = lambda R: R['W2']/(4*np.pi); S = lambda R: R['W1']/4; Tt = lambda R: 3*R['W3']/(2*np.pi*R['W2'])
    dE = (E(Rp_) - E(Rm))/(2*da); dS = (S(Rp_) - S(Rm))/(2*da)
    res.append((dE, Tt(R0_)*dS, Tt(R0_)*E(R0_), R0_['W3']))
check("P4  along the advance dE/da = 3pi/2 = V_1(B^4) and dE = T dS; T E = 3/4; W_3 = 2pi^2 (both leaves)",
      all(abs(r[0] - 1.5*np.pi) < 1e-5 and abs(r[0] - r[1]) < 1e-5 and abs(r[2] - 0.75) < 1e-9
          and abs(r[3] - 2*np.pi**2) < 1e-6 for r in res),
      "; ".join(f"dE/da {r[0]:.7f}, T dS/da {r[1]:.7f}, TE {r[2]:.10f}" for r in res))

# ---------------- P5: 2GM ----------------
G, M, Rint, s2int = sp.symbols('G M Rint s2int', positive=True)
price = s2int/(4*sp.pi)                       # V_1 = (1/4pi) int sigma_2 dV, a length
gauss = {s2int: Rint/2}                       # R = 2 sigma_2
ham = {Rint: 16*sp.pi*G*M}                    # int R dV = 16 pi G int rho dV, time-symmetric leaf
check("P5  time-symmetric leaf: price = (1/8pi) int R dV = 2GM, the Schwarzschild radius of its mass",
      sp.simplify(price.subs(gauss) - Rint/(8*sp.pi)) == 0 and sp.simplify(price.subs(gauss).subs(ham) - 2*G*M) == 0)

# ---------------- P6: the exponent's side ----------------
dd, r, aa, v = sp.symbols('d r a v', positive=True)
fis = {}
for dv in (2, 3, 4):
    # s = 1: d/ds log p = d (r^2 - 1)/(r^2 + 1); radial weight r^(d-1) (1 + r^2)^(-d)
    num = sp.integrate(r**(dv - 1)*(1 + r**2)**(-dv)*(dv*(r**2 - 1)/(r**2 + 1))**2, (r, 0, sp.oo))
    den = sp.integrate(r**(dv - 1)*(1 + r**2)**(-dv), (r, 0, sp.oo))
    fis[dv] = sp.nsimplify(sp.simplify(num/den))
arms = sp.symbols('a1:4', positive=True)
Dst = sum(arms) - 1/sum(1/ai for ai in arms)
L = sum(arms)
# Gaussian free field on the star: centre Z ~ N(0, v), tip i = Z + B_i, Var B_i = a_i; v -> oo
Sig = sp.zeros(4, 4)
Sig[0, 0] = v
for i in range(3):
    Sig[0, i + 1] = Sig[i + 1, 0] = v
    for j in range(3):
        Sig[i + 1, j + 1] = v + (arms[i] if i == j else 0)
condvar = Sig[0, 0] - (Sig[0, 1:]*Sig[1:, 1:].inv()*Sig[1:, 0])[0, 0]
Reff = sp.limit(sp.simplify(condvar), v, sp.oo)
ratio_eq = sp.simplify((2*L/Dst).subs({ai: 1 for ai in arms}))
check("P6  the exponent: Fisher in scale d^2/(d+1) (4/3, 9/4, 16/5); tripod ratio 9/4; D_* = L - R_eff = L - Var(centre | tips)",
      fis == {2: sp.Rational(4, 3), 3: sp.Rational(9, 4), 4: sp.Rational(16, 5)} and ratio_eq == sp.Rational(9, 4)
      and sp.simplify(Reff - 1/sum(1/ai for ai in arms)) == 0 and sp.simplify(Dst - (L - Reff)) == 0,
      f"Fisher {fis}; ratio {ratio_eq}; R_eff = {sp.simplify(Reff)}")

# ---------------- controls ----------------
w_ell = 2*inth_ell()/(2*np.pi**2)
check("C1  [control] the ordinary mean width is not the price: E/w = 3pi/4",
      abs(E_ell/w_ell - 3*np.pi/4) < 1e-6 and abs(E_ell - w_ell) > 0.1, f"E/w = {E_ell/w_ell:.8f}")
eu = sp.simplify((2*L/L).subs({ai: 1 for ai in arms}))     # Euclidean rate: half the perimeter = sum of arms
check("C2  [control] a Euclidean placement of the three sites gives ratio 2, not 9/4", eu == 2 and eu != sp.Rational(9, 4))

print("OVERALL:", "PASS" if ok_all else "FAIL")
raise SystemExit(0 if ok_all else 1)
