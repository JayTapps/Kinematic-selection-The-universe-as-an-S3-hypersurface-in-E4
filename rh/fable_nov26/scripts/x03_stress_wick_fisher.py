"""x03 -- leads 2.4 (Brown-York), 2.1 (Wick generator), 2.7 (Fisher along the advance).

Claims registered before the first run.

A. [E4] On a graph hypersurface x4 = f(x1,x2,x3) of flat E^4, the first Newton tensor
   T1 = (tr K) h - K is divergence-free (contracted Codazzi). Control: K itself is not.
B. [E4] With the leaf's rate of strain under unit normal advance, d h/dw = 2K (expansion theta = tr K,
   shear sigma = K - theta h/d), the Brown-York form K - (tr K) h equals sigma - ((d-1)/d) theta h.
   So, per unit advance, eta = 1/(16 pi G) in every dimension and zeta = -(d-1)/(8 pi G d):
   -1/(16 pi G) at d = 2 (Damour's horizon value) and -1/(12 pi G) on the 3-leaf.
   With the ladder's entropy density s = theta/(4G), eta*theta/s = 1/(4 pi) pointwise.
C. Ashtekar's W: K -> -iK on the round four-sphere and de Sitter. The latitude 3-spheres of S^4(l)
   have K_E = -tan(th)/l; the global slices of dS_4(l) have K_L = tanh(t)/l; and K_E(th = i t) = -i K_L(t).
   Gauss in the two ambients: R3 = 6/l^2 + (K^2 - K.K) and R3 = 6/l^2 - (K^2 - K.K): the K-quadratic term
   flips sign, the K-linear (Codazzi) equation does not.
   On the stack a(s)^2 (ds^2 + dOmega^2): int tr K dV = (dln a/ds) * W1, equal to the ladder's W1
   only on the rigid stack a = e^s.
D. [E4/M] Fisher information of a Gaussian with respect to ln(scale) is 2 per mode, and equals
   4 Var(D) for the dilation generator D = (xp+px)/2 in the oscillator ground state.
"""
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# ---------------------------------------------------------------- A
x = sp.symbols('x1:4', real=True)
f = (sp.Rational(1, 3)*x[0]**2 + sp.Rational(1, 2)*x[1]**2 - sp.Rational(1, 5)*x[2]**2
     + sp.Rational(1, 7)*x[0]*x[1]*x[2] + sp.Rational(1, 4)*x[0]**3 - sp.Rational(1, 6)*x[1]*x[2]**2)
df = [sp.diff(f, xi) for xi in x]
Wn = sp.sqrt(1 + sum(d**2 for d in df))
h = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) + df[i]*df[j])
hinv = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) - df[i]*df[j]/Wn**2)
K = sp.Matrix(3, 3, lambda i, j: sp.diff(f, x[i], x[j])/Wn)
Gam = [[[sum(hinv[k, l]*(sp.diff(h[l, i], x[j]) + sp.diff(h[l, j], x[i]) - sp.diff(h[i, j], x[l]))
             for l in range(3))/2 for j in range(3)] for i in range(3)] for k in range(3)]
trK = sum(hinv[i, j]*K[i, j] for i in range(3) for j in range(3))
T1 = trK*h - K


def div(T):
    out = []
    for b in range(3):
        e = 0
        for a_ in range(3):
            for c in range(3):
                cov = sp.diff(T[a_, b], x[c])
                cov -= sum(Gam[d][c][a_]*T[d, b] for d in range(3))
                cov -= sum(Gam[d][c][b]*T[a_, d] for d in range(3))
                e += hinv[a_, c]*cov
        out.append(e)
    return out


pt = {x[0]: sp.Rational(1, 3), x[1]: sp.Rational(-1, 2), x[2]: sp.Rational(2, 5)}
ev = lambda e: sp.N(e.subs(pt), 40)
gate("A  the metric check: hinv*h = 1 at the point",
     max(abs(ev((hinv*h)[i, j]) - (1 if i == j else 0)) for i in range(3) for j in range(3)) < 1e-30)
dT = [ev(e) for e in div(T1)]
dK = [ev(e) for e in div(K)]
print("      div T1 =", [sp.N(v, 3) for v in dT])
print("      div K  =", [sp.N(v, 6) for v in dK])
gate("A  div T1 = 0 on the graph hypersurface (to 1e-30)", max(abs(v) for v in dT) < 1e-30)
gate("A  control: div K is not zero", max(abs(v) for v in dK) > 1e-3)
gate("A  K is not umbilic at the point (the check is not trivial)",
     abs(ev(K[0, 1])) > 1e-3 or abs(ev(K[0, 0] - K[1, 1])) > 1e-3)

# ---------------------------------------------------------------- B
G = sp.symbols('G', positive=True)
for d in (2, 3):
    Ks = sp.Matrix(d, d, lambda i, j: sp.Symbol(f'k{min(i, j)}{max(i, j)}'))
    th = Ks.trace()
    sig = Ks - th/d*sp.eye(d)
    gate(f"B  K - (tr K) h = sigma - ((d-1)/d) theta h at d = {d}",
         sp.simplify(Ks - th*sp.eye(d) - (sig - sp.Rational(d - 1, d)*th*sp.eye(d))) == sp.zeros(d, d))
eta = 1/(16*sp.pi*G)
zeta = lambda d: -sp.Rational(d - 1, d)/(8*sp.pi*G)
gate("B  zeta(d=2) = -1/(16 pi G), Damour's horizon value", sp.simplify(zeta(2) + 1/(16*sp.pi*G)) == 0)
gate("B  zeta(d=3) = -1/(12 pi G) on the 3-leaf", sp.simplify(zeta(3) + 1/(12*sp.pi*G)) == 0)
theta = sp.symbols('theta', positive=True)
gate("B  eta*theta/s = 1/(4 pi) with s = theta/(4G)", sp.simplify(eta*theta/(theta/(4*G)) - 1/(4*sp.pi)) == 0)

# ---------------------------------------------------------------- C
th_, t, l, s = sp.symbols('vartheta t l s', real=True)
# S^4: l^2 (dth^2 + cos^2 th dOmega_3^2); K_ab = (1/2l) d/dth (l^2 cos^2 th) gamma = -(tan th / l) h
KE = sp.simplify(sp.diff(l**2*sp.cos(th_)**2, th_)/(2*l)/(l**2*sp.cos(th_)**2))
KL = sp.simplify(sp.diff(l**2*sp.cosh(t)**2, t)/(2*l)/(l**2*sp.cosh(t)**2))
gate("C  K_E = -tan(th)/l and K_L = tanh(t)/l",
     sp.simplify(KE + sp.tan(th_)/l) == 0 and sp.simplify(KL - sp.tanh(t)/l) == 0)
gate("C  K_E at th = i t equals -i K_L", sp.simplify((KE.subs(th_, sp.I*t) + sp.I*KL).rewrite(sp.exp)) == 0)
quad = lambda k: 9*k**2 - 3*k**2        # K^2 - K.K for K = k h in three dimensions
gate("C  Gauss on S^4: 6/(l cos th)^2 = 6/l^2 + (K^2 - K.K)",
     sp.simplify(6/(l*sp.cos(th_))**2 - 6/l**2 - quad(KE)) == 0)
gate("C  Gauss on dS_4: 6/(l cosh t)^2 = 6/l^2 - (K^2 - K.K)",
     sp.simplify((6/(l*sp.cosh(t))**2 - 6/l**2 + quad(KL)).rewrite(sp.exp)) == 0)
a = sp.Function('a')(s)
trK_stack = 3*sp.diff(a, s)/a**2          # K = a' gamma = (a'/a^2) h on a^2 (ds^2 + gamma)
W1_stack = sp.simplify(trK_stack*a**3*2*sp.pi**2)
W1_flat = 6*sp.pi**2*a**2
gate("C  on the stack, int tr K dV = (dln a/ds) * W1",
     sp.simplify(W1_stack - sp.diff(sp.log(a), s)*W1_flat) == 0)
gate("C  equal to W1 on the rigid stack a = e^s",
     sp.simplify((W1_stack - W1_flat).subs(a, sp.exp(s)).doit()) == 0)

# ---------------------------------------------------------------- D
X, eps = sp.symbols('X epsilon', real=True)
c = sp.symbols('c', positive=True)
var = c*sp.exp(-2*eps)
p = sp.exp(-X**2/(2*var))/sp.sqrt(2*sp.pi*var)
score = sp.diff(sp.log(p), eps)
I_scale = sp.simplify(sp.integrate(sp.simplify(p*score**2), (X, -sp.oo, sp.oo)))
gate("D  Fisher information of a Gaussian with respect to ln(scale) is 2", sp.simplify(I_scale - 2) == 0)
psi = sp.pi**sp.Rational(-1, 4)*sp.exp(-X**2/2)
Dpsi = -sp.I*(X*sp.diff(psi, X) + psi/2)
meanD = sp.integrate(sp.conjugate(psi)*Dpsi, (X, -sp.oo, sp.oo))
D2 = sp.integrate(sp.conjugate(Dpsi)*Dpsi, (X, -sp.oo, sp.oo))
gate("D  4 Var(D) = 2 for D = (xp+px)/2 in the oscillator ground state",
     sp.simplify(4*(D2 - meanD**2) - 2) == 0)

print("\nALL PASS" if ok else "\nSOME FAIL")
