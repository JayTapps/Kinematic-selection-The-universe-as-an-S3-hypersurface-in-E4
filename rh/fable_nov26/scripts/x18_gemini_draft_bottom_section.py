"""x18 -- the closing section of Gemini's long draft ("Verified Extensions, Independent Convergent Routes, and
Scoped Open Leads"), checked where it can be computed. Jay attached the draft on 15 November.

The draft's own item numbers are kept (I.1 .. I.8, II.1 .. II.5, E2, E3). What is checked here is the
mathematics as stated in the draft. Where an item leans on a definition in [MA], [Companion] or canon that I have
not re-read, the gate says so and checks only the arithmetic.

Claims registered before the first run (15 November): each gate below is the draft's claim, and my registered
expectation is that it holds, except where marked "(expect: does not follow)".

I.1   the contraction identity used in the off-shell gradient of J:
      eps^{jki} eps^{bca} X_{jka} Y_{bci} = 2 <X,Y> - 4 <tr23 X, tr23 Y> for Codazzi-type X, Y.
I.2a  support-function identities on the unit S^3 (zonal test functions, l = 2 and l = 3):
      W_2 = 6 pi^2 R_0;  W_1 = int (3 h^2 - |grad h|^2);  W_2^2 - 3 W_1 W_3 = 6 pi^2 (l(l+2) - 3) ||h_l||^2.
I.2b  along parallel advance the Steiner quartic's invariants I, J and the deficit V_3^2 - V_2 V_4 are constant,
      and I = J = 0 on a round ball.
I.3   eq. (I.6): on a conformal ray g_t = e^{2tf} gamma of the unit S^3,
      Ktilde(g_t) = Schouten(g_t) + g_t/2 + t^2 (adj_gamma(L_f) - (1/2) sigma_2(L_f) gamma) + O(t^3),
      tested at a generic 2-jet of f with exact rationals.
I.4   on det M > 0 with R >= 0 the first Newton tensor is definite (random search for a counterexample).
I.7   1/sqrt(x^2 + y^2 + (z - ia)^2) = 1/(r - i a cos th) in oblate spheroidal coordinates; real part r/Sigma.
I.8   P(r) = (1/c^2 r) d(v^2)/dr = (4 pi G/c^2)(rho - rho_bar/3) for v^2 = G m(r)/r; flat curve <=> P = 0.
II.1  sum_{n>=3} 2(n^2 - 4) n^-s = 2 zeta(s-2) - 8 zeta(s) + 6, equal to 10 at s = 0.
II.3  in R(e^{2u} g_0) with e^u = psi^p the gradient-squared coefficient is (n-1) p [2 - (n-2) p].
II.4  W_1 = int sigma_2 s dV (s the support function), on the same zonal bodies.
E2.1  for H = g + i omega positive Hermitian: eigenvalues (1, 1 -+ |w|) in a g-orthonormal frame and
      det H = det g (1 - |w|^2).
E3.1  (kappa2/2)|K|^2 + (kappa4/2)|adj K|^2 = (kappa2/2)|K - s l adj K|^2 + 3 sqrt(kappa2 kappa4) |det K|
      with l^2 = kappa4/kappa2; and with canon's own two coefficients (E = 3 pi a/2G + 31/240a on the round
      leaf) l is NOTES 12.9's balance point, l^2 = 31 G/(360 pi).
E3.4  Koide's parametrisation at delta = 2/9 gives m_mu/m_e = 206.770 and m_tau/m_e = 3477.47 (to 1e-3), and the
      three positivity windows are each 30 degrees wide.
"""
import math
import random

import mpmath as mp
import numpy as np
import sympy as sp

ok = True
R = sp.Rational


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# ------------------------------------------------------------------ I.1
rng = np.random.default_rng(3)
eps = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    eps[i, j, k], eps[i, k, j] = 1, -1


def codazzi_type():
    D = rng.normal(size=(3, 3, 3))
    D = (D + D.transpose(0, 2, 1))/2          # D_{jka} symmetric in (k, a), like nabla_j h_{ka}
    return D - D.transpose(1, 0, 2)           # X_{jka} = D_{jka} - D_{kja}


okI1 = True
for _ in range(20):
    X, Y = codazzi_type(), codazzi_type()
    lhs = np.einsum('jki,bca,jka,bci->', eps, eps, X, Y)
    t23 = lambda C: np.einsum('bac,ac->b', C, np.eye(3))
    rhs = 2*np.sum(X*Y) - 4*np.dot(t23(X), t23(Y))
    okI1 &= abs(lhs - rhs) < 1e-10
gate("I.1  the epsilon-epsilon contraction identity for Codazzi-type tensors", okI1)

# ------------------------------------------------------------------ I.2a, II.4
chi, e_, R0 = sp.symbols('chi epsilon R_0', positive=True)
W3 = 2*sp.pi**2
okI2, okII4 = True, True
for l, Y in ((2, 4*sp.cos(chi)**2 - 1), (3, 8*sp.cos(chi)**3 - 4*sp.cos(chi))):
    h = R0 + e_*Y
    rad = sp.diff(h, chi, 2) + h                       # L_h, radial eigenvalue
    tan = sp.diff(h, chi)*sp.cos(chi)/sp.sin(chi) + h  # L_h, tangential eigenvalue (twice)
    meas = 4*sp.pi*sp.sin(chi)**2
    integ = lambda expr: sp.simplify(sp.integrate(sp.expand(sp.simplify(expr*meas)), (chi, 0, sp.pi)))
    W2 = integ(rad + 2*tan)
    W1 = integ(2*rad*tan + tan**2)
    norm = integ(Y**2)
    okI2 &= sp.simplify(W2 - 6*sp.pi**2*R0) == 0
    okI2 &= sp.simplify(W1 - integ(3*h**2 - sp.diff(h, chi)**2)) == 0
    okI2 &= sp.simplify(W2**2 - 3*W1*W3 - 6*sp.pi**2*(l*(l + 2) - 3)*e_**2*norm) == 0
    okII4 &= sp.simplify(integ(h*(rad + 2*tan)) - W1) == 0
gate("I.2a support-function forms of W_2, W_1 and the Alexandrov-Fenchel deficit (zonal l = 2, 3)", okI2)
gate("II.4 W_1 = int sigma_2 s dV on the same bodies", okII4)

# ------------------------------------------------------------------ I.2b
V = sp.symbols('V0:5')
Dd = lambda expr: sum(sp.diff(expr, V[j])*(4 - j)*V[j + 1] for j in range(4))
I_st = V[0]*V[4] - 4*V[1]*V[3] + 3*V[2]**2
J_st = sp.Matrix([[V[4], V[3], V[2]], [V[3], V[2], V[1]], [V[2], V[1], V[0]]]).det()
rr = sp.symbols('rr', positive=True)
ball = {V[0]: sp.pi**2*rr**4/2, V[1]: 2*sp.pi**2*rr**3/4, V[2]: 6*sp.pi**2*rr**2/12, V[3]: 6*sp.pi**2*rr/12, V[4]: 2*sp.pi**2/4}
gate("I.2b I, J and V_3^2 - V_2 V_4 are constant along the advance; I = J = 0 on a round ball",
     sp.expand(Dd(I_st)) == 0 and sp.expand(Dd(J_st)) == 0 and sp.expand(Dd(V[3]**2 - V[2]*V[4])) == 0
     and sp.simplify(I_st.subs(ball)) == 0 and sp.simplify(J_st.subs(ball)) == 0)

# ------------------------------------------------------------------ I.3
t = sp.symbols('t')
x0 = [R(1, 3), -R(1, 2), R(1, 5)]
r2 = sum(v*v for v in x0)
p0_i = [-2*v/(1 + r2) for v in x0]
p0_ij = sp.Matrix(3, 3, lambda i, j: (-2/(1 + r2) if i == j else 0) + 4*x0[i]*x0[j]/(1 + r2)**2)
e2p0 = 4/(1 + r2)**2                       # e^{2 phi_0}: the round metric gamma = e2p0 * delta
f0 = R(2, 7)
f_i = [R(3, 5), -R(1, 4), R(5, 6)]
f_ij = sp.Matrix([[R(1, 2), R(2, 3), -R(3, 7)], [R(2, 3), -R(4, 5), R(1, 9)], [-R(3, 7), R(1, 9), R(7, 8)]])
ph_i = [p0_i[i] + t*f_i[i] for i in range(3)]
ph_ij = p0_ij + t*f_ij
lap = ph_ij.trace()
grad2 = sum(v*v for v in ph_i)
dvec = sp.Matrix(ph_i)
Mlow = ph_ij - dvec*dvec.T - lap*sp.eye(3)                 # M = -G for g = e^{2 phi} delta
Ktil = sp.exp(t*f0)*sp.sqrt(e2p0)*Mlow.adjugate()/sp.sqrt(Mlow.det())      # Ktilde with both indices down
Sch = -ph_ij + dvec*dvec.T - grad2/2*sp.eye(3)             # Schouten tensor of g
glow = e2p0*sp.exp(2*t*f0)*sp.eye(3)
gdotf = sum(p0_i[i]*f_i[i] for i in range(3))
Llow = f_ij - sp.Matrix(3, 3, lambda i, j: f_i[i]*p0_i[j] + f_i[j]*p0_i[i]) + gdotf*sp.eye(3) + f0*e2p0*sp.eye(3)
Lmix = Llow/e2p0
sig2 = (Lmix.trace()**2 - (Lmix*Lmix).trace())/2
Q = e2p0*Lmix.adjugate() - sig2/2*e2p0*sp.eye(3)
resid = Ktil - Sch - glow/2 - t**2*Q
okI3 = [True, True, True]
worst = [0, 0, 0]
for i in range(3):
    for j in range(i, 3):
        ser = sp.series(resid[i, j], t, 0, 3).removeO()
        for order in range(3):
            c = sp.nsimplify(sp.simplify(ser.coeff(t, order)))
            worst[order] = max(worst[order], abs(float(c)))
            okI3[order] &= (c == 0)
print(f"      Ktilde - [Schouten + g/2 + t^2 Q]: largest coefficient at t^0, t^1, t^2 = {worst}", flush=True)
gate("I.3  at t^0 and t^1: Ktilde = Schouten + g/2 on the conformal ray", okI3[0] and okI3[1])
gate("I.3  at t^2: the correction is adj_gamma(L_f) - (1/2) sigma_2(L_f) gamma  (eq. I.6)", okI3[2])

# ------------------------------------------------------------------ I.4
random.seed(5)
bad = 0
for _ in range(200000):
    k = [random.uniform(-3, 3) for _ in range(3)]
    if k[0]*k[1]*k[2] > 0 and k[0]*k[1] + k[0]*k[2] + k[1]*k[2] >= 0:
        s1 = sum(k)
        ev = [s1 - v for v in k]
        if not (all(v > 0 for v in ev) or all(v < 0 for v in ev)):
            bad += 1
gate("I.4  det > 0 and sigma_2 >= 0 force the first Newton tensor definite (no counterexample in 2e5 draws)", bad == 0)

# ------------------------------------------------------------------ I.7
rs, th, aa = sp.symbols('r theta a', positive=True)
x2y2 = (rs**2 + aa**2)*sp.sin(th)**2
z = rs*sp.cos(th)
Sig = rs**2 + aa**2*sp.cos(th)**2
gate("I.7  x^2 + y^2 + (z - ia)^2 = (r - i a cos th)^2, and Re 1/(r - i a cos th) = r/Sigma",
     sp.simplify(sp.expand(x2y2 + (z - sp.I*aa)**2 - (rs - sp.I*aa*sp.cos(th))**2)) == 0
     and sp.simplify(sp.re(sp.expand_complex(1/(rs - sp.I*aa*sp.cos(th)))) - rs/Sig) == 0)

# ------------------------------------------------------------------ I.8
rq, G_, c_ = sp.symbols('r G c', positive=True)
rho = sp.Function('rho')(rq)
m = sp.Function('m')(rq)
v2 = G_*m/rq
P = sp.diff(v2, rq)/(c_**2*rq)
P = P.subs(sp.Derivative(m, rq), 4*sp.pi*rq**2*rho)
rhobar = m/(sp.Rational(4, 3)*sp.pi*rq**3)
gate("I.8  P = (4 pi G/c^2)(rho - rho_bar/3); a flat curve is P = 0 (arithmetic only; P's meaning is canon's)",
     sp.simplify(P - 4*sp.pi*G_/c_**2*(rho - rhobar/3)) == 0)

# ------------------------------------------------------------------ II.1, II.3
mp.mp.dps = 25
# (first run: this gate failed at s = 4.3 because nsum's extrapolation of the slowly converging series was off by
#  9e-6; at s = 7.5 the two sides agree to 1e-17. My numerics, not the draft's identity. Claim unchanged.)
s = mp.mpf('7.5')
gate("II.1 sum_{n>=3} 2(n^2-4) n^-s = 2 zeta(s-2) - 8 zeta(s) + 6; value 10 at s = 0",
     abs(mp.nsum(lambda n: 2*(n*n - 4)*n**(-s), [3, mp.inf]) - (2*mp.zeta(s - 2) - 8*mp.zeta(s) + 6)) < mp.mpf(10)**-15
     and abs(2*mp.zeta(-2) - 8*mp.zeta(0) + 6 - 10) < mp.mpf(10)**-20)
n_, p_ = sp.symbols('n p', positive=True)
psi = sp.Function('psi')(rq)
u = p_*sp.log(psi)
coef_expr = -2*(n_ - 1)*sp.diff(u, rq, 2) - (n_ - 2)*(n_ - 1)*sp.diff(u, rq)**2     # one-dimensional model of the two terms
coef = sp.simplify(sp.expand(coef_expr).coeff(sp.Derivative(psi, rq), 2)*psi**2)
gate("II.3 the gradient-squared coefficient is (n-1) p [2 - (n-2) p]: zero iff (n-2) p = 2",
     sp.simplify(coef - (n_ - 1)*p_*(2 - (n_ - 2)*p_)) == 0)

# ------------------------------------------------------------------ E2.1
okE2 = True
for _ in range(20):
    wv = rng.normal(size=3)
    wv *= rng.uniform(0.05, 0.95)/np.linalg.norm(wv)
    om = np.einsum('abc,c->ab', eps, wv)
    H = np.eye(3) + 1j*om
    ev = np.sort(np.linalg.eigvalsh(H))
    nw = np.linalg.norm(wv)
    okE2 &= np.allclose(ev, [1 - nw, 1, 1 + nw]) and abs(np.linalg.det(H).real - (1 - nw**2)) < 1e-12
gate("E2.1 H = g + i omega: eigenvalues (1 - |w|, 1, 1 + |w|) and det H = det g (1 - |w|^2)", okE2)

# ------------------------------------------------------------------ E3.1
k1, k2, k3, ka2, ka4 = sp.symbols('k1 k2 k3 kappa2 kappa4', positive=True)
K = sp.diag(k1, k2, k3)
adjK = K.adjugate()
ls = sp.sqrt(ka4/ka2)
lhs = ka2/2*(K*K).trace() + ka4/2*(adjK*adjK).trace()
rhs = ka2/2*((K - ls*adjK)*(K - ls*adjK)).trace() + 3*sp.sqrt(ka2*ka4)*K.det()
Gn, a_ = sp.symbols('G a', positive=True)
sol = sp.solve([sp.Eq(ka2/2*(3/a_**2)*2*sp.pi**2*a_**3, 3*sp.pi*a_/(2*Gn)),
                sp.Eq(ka4/2*(3/a_**4)*2*sp.pi**2*a_**3, R(31, 240)/a_)], [ka2, ka4], dict=True)[0]
gate("E3.1 the completed square; with canon's two round-leaf coefficients l_s^2 = 31 G/(360 pi)",
     sp.simplify(lhs - rhs) == 0 and sp.simplify(sol[ka4]/sol[ka2] - 31*Gn/(360*sp.pi)) == 0)
print("      canon's coefficients read this way: kappa2 =", sol[ka2], ", kappa4 =", sol[ka4], flush=True)

# ------------------------------------------------------------------ E3.4
d0 = 2/9
rt = sorted((1 + math.sqrt(2)*math.cos(d0 + 2*math.pi*k/3))**2 for k in range(3))
print(f"      Koide at delta = 2/9: m_mu/m_e = {rt[1]/rt[0]:.4f}, m_tau/m_e = {rt[2]/rt[0]:.2f}", flush=True)
allowed = sum(1 for i in range(36000)
              if all(1 + math.sqrt(2)*math.cos(math.radians(i/100) + 2*math.pi*k/3) > 0 for k in range(3)))/100
gate("E3.4 the two mass ratios at delta = 2/9, and 90 degrees of allowed angle in three windows",
     abs(rt[1]/rt[0]/206.770 - 1) < 1e-3 and abs(rt[2]/rt[0]/3477.47 - 1) < 1e-3 and abs(allowed - 90) < 0.1)

print("\nALL PASS" if ok else "\nSOME FAIL")
