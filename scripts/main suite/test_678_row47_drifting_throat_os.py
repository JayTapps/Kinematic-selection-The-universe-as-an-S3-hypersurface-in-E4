"""test_678: the OS step on a drifting throat (ledger row 47), checked independently of test_3059 (Claude, 15 Dec 2026).

On the stack at level n (S^3 eigenvalue n^2 - 1), a field with pump z(sigma) has the leaf operator
H_n = -d^2/dsigma^2 + n^2 - 1 + z''/z (canon Prop 4a.2d's reduction; sigma = ln(r/l)).

P1 [exact] z = sech^nu: z''/z = nu^2 - nu(nu+1) sech^2, so H_n = -d^2 + mu^2 - nu(nu+1) sech^2 with mu^2 = n^2 - 1 + nu^2,
   and sech^nu is an eigenfunction with eigenvalue n^2 - 1 for every nu (nodeless, so the ground state for nu > 0).
P2 [exact] Continuing correlators by sigma = iT (global conformal time) takes H_n h = 0 to the closed-slicing
   Mukhanov-Sasaki equation h_TT + (n^2 - 1 + nu^2 - nu(nu+1) sec^2 T) h = 0, with z = sec^nu T; near T = pi/2,
   z ~ (-eta)^(-nu) (eta = T - pi/2), z''/z = ((nu + 1/2)^2 - 1/4)/eta^2: Hankel index nu + 1/2 = 3/2 + delta for
   nu = 1 + delta, so n_s - 1 = 3 - 2(3/2 + delta) = -2 delta.
P3 [numeric] The leaf spectrum on the reflection leaf, G_n(0,0; delta) = -1/(2 u'(0)/u(0)) for the decaying solution,
   equals Gamma((mu-nu)/2) Gamma((mu+nu+1)/2) / [4 Gamma((mu-nu+1)/2) Gamma((mu+nu+2)/2)] at 8 (n, delta) pairs
   (own mpmath ODE integration, 30 digits, agreement 1e-20), and reduces to Prop 4a.2d's n/(2(n^2-1)) at delta = 0 (exact).
P4 [numeric] Even potentials: the reflected block M_ij = G(-s_i, s_j) of the finite-difference Green matrix is rank one
   and positive semidefinite at every delta (0.3, and 0.05, 0.1, 0.2): s2/s1 < 1e-12, min eig >= -1e-12 x max.
P5 [numeric + lemma] Monotonic drift A = e^(eps sigma) sech sigma, reflected about its throat sigma* = artanh(eps):
   the first-order change of the potential is odd about sigma*; then dG(-x,-y) = -dG(x,y), so the reflected block's
   first-order change is antisymmetric. Checked: (a) the symmetric part of M(eps) - M(0) scales as eps^2 (ratio
   3.5-4.5 on doubling eps), the antisymmetric part as eps (1.8-2.2); (b) G(sigma*, sigma*) is even in eps (< 1e-9).
P6 [numeric + lemma] For any perturbation (the monotonic drift, and one that is not odd, eps sech^2(s - 0.5)) the block
   stays rank one, M = u_L(sigma* - s) u_R(sigma* + t)/W (s2/s1 < 1e-12), and u_L - u_R = O(eps), so the reflection form's
   negative eigenvalue is of order |u_L - u_R|^2: ratio 3.7-4.3 on doubling eps. Reflection positivity holds through
   first order in the drift; exactly, when the drift enters evenly about the reflection leaf (P4).
C1 [control, must differ] Reflecting the even well about a leaf one e-fold off its throat breaks positivity at zeroth
   order (min eig / max < -1e-3).
"""
import sympy as sp, mpmath as mp, numpy as np
ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

# ---------------- P1 ----------------
s, nu, n, T = sp.symbols('sigma nu n T', positive=True)
z = sp.sech(s)**nu
zz = sp.simplify((sp.diff(z, s, 2)/z).rewrite(sp.exp) - (nu**2 - nu*(nu + 1)*sp.sech(s)**2).rewrite(sp.exp))
mu2 = n**2 - 1 + nu**2
Hz = -sp.diff(z, s, 2) + (n**2 - 1 + sp.diff(z, s, 2)/z)*z
ev = sp.simplify((Hz/z).rewrite(sp.exp))
check("P1  z = sech^nu: z''/z = nu^2 - nu(nu+1)sech^2; H_n sech^nu = (n^2 - 1) sech^nu", zz == 0 and sp.simplify(ev - (n**2 - 1)) == 0,
      f"eigenvalue {ev}")

# ---------------- P2 ----------------
h = sp.Function('h')
zT = sp.sec(T)**nu
zTT = sp.simplify(sp.diff(zT, T, 2)/zT - (nu*(nu + 1)*sp.sec(T)**2 - nu**2))
# Euclidean potential continued: sech^2(iT) = sec^2(T), -d^2/dsigma^2 -> +d^2/dT^2
cont = sp.simplify(sp.sech(sp.I*T)**2 - sp.sec(T)**2)
eta = sp.symbols('eta', negative=True)
zeta = (-eta)**(-nu)
lateok = sp.simplify(sp.diff(zeta, eta, 2)/zeta - (((nu + sp.Rational(1, 2))**2 - sp.Rational(1, 4))/eta**2)) == 0
dlt = sp.symbols('delta')
tilt = sp.expand(3 - 2*((1 + dlt) + sp.Rational(1, 2)))
check("P2  sigma = iT gives the closed-slicing MS equation with z = sec^nu T; late time Hankel index 3/2 + delta; n_s - 1 = -2 delta",
      zTT == 0 and cont == 0 and lateok and tilt == -2*dlt, f"n_s - 1 = {tilt}")

# ---------------- P3 ----------------
mp.mp.dps = 30
def G_ode(nn, d):
    nuv = 1 + d; muv2 = nn**2 - 1 + nuv**2
    V = lambda x: muv2 - nuv*(nuv + 1)*mp.sech(x)**2
    Lx = mp.mpf(40); muv = mp.sqrt(muv2)
    # integrate the Riccati variable w = u'/u from large x (decaying branch w -> -sqrt(V)) back to 0
    # t = Lx - x runs forward from the far end; dw/dt = -(V - w^2) along the decaying branch
    sol = mp.odefun(lambda t, w: [-(V(Lx - t) - w[0]**2)], 0, [-mp.sqrt(V(Lx))])
    w0 = sol(Lx)[0]
    return -1/(2*w0)
def G_gamma(nn, d):
    nuv = mp.mpf(1) + d; muv = mp.sqrt(nn**2 - 1 + nuv**2)
    return mp.gamma((muv - nuv)/2)*mp.gamma((muv + nuv + 1)/2)/(4*mp.gamma((muv - nuv + 1)/2)*mp.gamma((muv + nuv + 2)/2))
pairs = [(2, mp.mpf('0.0')), (2, mp.mpf('0.03')), (2, mp.mpf('-0.02')), (3, mp.mpf('0.05')), (4, mp.mpf('0.2')),
         (5, mp.mpf('-0.3')), (7, mp.mpf('0.017')), (10, mp.mpf('0.5'))]
errs = []
for nn, d in pairs:
    a_, b_ = G_ode(nn, d), G_gamma(nn, d)
    errs.append(abs(a_ - b_)/abs(b_))
nn_ = sp.symbols('n', positive=True)
mu0 = sp.sqrt(nn_**2)        # delta = 0: mu = n, nu = 1
g0 = sp.gamma((nn_ - 1)/2)*sp.gamma((nn_ + 2)/2)/(4*sp.gamma(nn_/2)*sp.gamma((nn_ + 3)/2))
static = all(sp.nsimplify(g0.subs(nn_, k)) == sp.Rational(k, 2*(k**2 - 1)) for k in range(2, 12))
check("P3  G_n(0,0; delta) Gamma closed form against own ODE integration; delta = 0 gives n/(2(n^2-1))",
      max(errs) < 1e-20 and static, f"max rel err {mp.nstr(max(errs), 3)}")

# ---------------- P4, P5, C1: finite-difference Green matrices ----------------
def green(Vfun, L=14.0, N=2801):
    x = np.linspace(-L, L, N); hx = x[1] - x[0]
    main = 2/hx**2 + Vfun(x); off = -np.ones(N - 1)/hx**2
    H = np.diag(main) + np.diag(off, 1) + np.diag(off, -1)
    return x, np.linalg.inv(H)/hx
def block(x, G, center=0.0, smax=3.0, m=12):
    i0 = int(np.argmin(abs(x - center))); hx = x[1] - x[0]
    steps = np.linspace(1, int(smax/hx), m).astype(int)
    return np.array([[G[i0 - a, i0 + b] for b in steps] for a in steps]), G[i0, i0]
nn = 2
d = 0.3; nuv = 1 + d
def even_V(dd):
    nv = 1 + dd
    return lambda s_: nn**2 - 1 + nv**2 - nv*(nv + 1)/np.cosh(s_)**2
okP4 = True; worst = 0.0
for dd in (0.3, 0.05, 0.1, 0.2):
    x, G = green(even_V(dd)); M, _ = block(x, G)
    sv = np.linalg.svd(M, compute_uv=False); eg = np.linalg.eigvalsh((M + M.T)/2)
    okP4 &= sv[1]/sv[0] < 1e-12 and eg.min() >= -1e-12*eg.max(); worst = min(worst, eg.min()/eg.max())
check("P4  even wells: reflected block rank one and PSD at every delta", okP4, f"worst min eig/max = {worst:.1e}")

def drift_V(eps):
    # V = n^2 - 1 + A''/A, A = e^(eps sigma) sech sigma, written in s = sigma - sigma*
    ss = np.arctanh(eps)
    return lambda s_: nn**2 - 1 - 1/np.cosh(s_ + ss)**2 + (eps - np.tanh(s_ + ss))**2
x0, G0 = green(drift_V(0.0)); M0, g0c = block(x0, G0)
res = {}
for e_ in (0.01, 0.02, -0.01):
    xe, Ge = green(drift_V(e_)); Me, ge = block(xe, Ge)
    dM = Me - M0
    res[e_] = (np.linalg.norm((dM + dM.T)/2), np.linalg.norm((dM - dM.T)/2), ge)
r_sym = res[0.02][0]/res[0.01][0]; r_asym = res[0.02][1]/res[0.01][1]
even = abs(res[0.01][2] - res[-0.01][2])/res[0.01][2]
check("P5  monotonic drift: first-order change of the reflected block antisymmetric (sym ~ eps^2, antisym ~ eps); G(sigma*,sigma*) even in eps",
      3.5 < r_sym < 4.5 and 1.8 < r_asym < 2.2 and even < 1e-9,
      f"sym ratio {r_sym:.2f}, antisym ratio {r_asym:.2f}, |G(e)-G(-e)|/G = {even:.1e}")

def bad_V(eps):
    return lambda s_: nn**2 - 2/np.cosh(s_)**2 + eps/np.cosh(s_ - 0.5)**2
def neg_ratio(Vf):
    x_, G_ = green(Vf); M_, _ = block(x_, G_)
    sv_ = np.linalg.svd(M_, compute_uv=False); e_ = np.linalg.eigvalsh((M_ + M_.T)/2)
    return sv_[1]/sv_[0], e_.min()/e_.max()
r1 = [neg_ratio(drift_V(e_)) for e_ in (0.05, 0.1)]
r2 = [neg_ratio(bad_V(e_)) for e_ in (0.01, 0.02)]
rk = max(r[0] for r in r1 + r2)
q1 = r1[1][1]/r1[0][1]; q2 = r2[1][1]/r2[0][1]
check("P6  any perturbation: block rank one, reflection form negative only at second order (|u_L - u_R|^2)",
      rk < 1e-12 and 3.7 < q1 < 4.3 and 3.7 < q2 < 4.3 and r1[0][1] < 0,
      f"s2/s1 <= {rk:.1e}; drift ratio {q1:.2f}, not-odd ratio {q2:.2f}; drift at eps = 0.05: {r1[0][1]:.2e}")
xo, Go = green(even_V(0.0))
i1 = int(np.argmin(abs(xo - 1.0))); hx_ = xo[1] - xo[0]; st_ = np.linspace(1, int(3.0/hx_), 12).astype(int)
Moff = np.array([[Go[i1 - a_, i1 + b_] for b_ in st_] for a_ in st_]); eo = np.linalg.eigvalsh((Moff + Moff.T)/2)
check("C1  [control] reflecting about a leaf one e-fold off the throat breaks positivity at zeroth order",
      eo.min()/eo.max() < -1e-3, f"min eig/max = {eo.min()/eo.max():.2e}")
print("OVERALL:", "PASS" if ok_all else "FAIL")
raise SystemExit(0 if ok_all else 1)
