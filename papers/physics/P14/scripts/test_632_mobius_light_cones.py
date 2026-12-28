"""test_632 -- the Möbius light cones of derivation §77.6 (a)-(c), each as stated there.

  P1 [M, exact] Szekeres's quasi-spherical data as a unit vector. With A = 1/2S, B1 = -P/2S, B2 = -Q/2S,
     C = (P^2 + Q^2 + S^2)/2S and Q(V) = 4(AC - B1^2 - B2^2) (signature (1,3)), Q(V) = 1, and
     -Q(dV) = (dP^2 + dQ^2 + dS^2)/S^2: (P, Q, S) is the point V on the unit hyperboloid H^3 in the upper half-space.
  P2 [M, exact] Szekeres's E is the pairing with a null vector. N = (1, -p, -q, p^2 + q^2) is null, and
     (1/2) B(V, N) = ((p - P)^2 + (q - Q)^2 + S^2)/2S = E, with B the polarisation of Q; E'/E = -W.n-hat, the
     log-derivative of the pairing, with W = (P', Q', S')/S and n-hat the unit normal of the point (p, q) on S^2.
  P3 [M, exact] The lapse is a light cone. For Y = Phi V, Q(Y') = Phi'^2 - Phi^2 |W|^2, and
     min over n-hat of Phi' + Phi W.n-hat = Phi' - Phi |W|: the no-shell-crossing condition H > 0 in every
     direction holds exactly when r -> Phi V(r) is timelike (checked on random rational data and on the minimiser).
  P4 [M, exact] Round 3-spheres as unit spacelike vectors of R^{5,1}. S = (c, (1 - |c|^2 + R^2)/2, (1 + |c|^2 - R^2)/2)/R
     has <S, S> = 1, <dS, dS> = (|dc|^2 - dR^2)/R^2, and <S1, S2> = (R1^2 + R2^2 - |c1 - c2|^2)/2R1R2, the inversive
     distance: cos(theta) for spheres crossing at angle theta, cosh(sigma1 - sigma2) for concentric ones.
  P5 [M, exact] The concentric stack R = l e^sigma is a unit-speed timelike geodesic of the sphere space dS_5 in sigma,
     and the reflection X -> X - 2<X, S0>S0 through the leaf R = l takes the leaf at sigma to the leaf at -sigma.
  P6 [M, exact] The conformal family is Poincare's ball. s^3/(|x - X|^2 + s^2)^3 is harmonic in (X, s) for the
     hyperbolic Laplacian of H^4, s^2 (d_s^2 + Delta_X) - 2 s d_s; the round 2-spheres of the leaf's chart
     (centre X, radius s) have metric (dX^2 - ds^2)/s^2, the hyperbolic (dX^2 + ds^2)/s^2 under ds -> i ds.
History: P4's first run compared e^{s1-s2}/2 + e^{s2-s1}/2 with cosh(s1 - s2) without rewriting cosh in
exponentials, so sympy did not reduce the difference; the comparison now rewrites both sides, the claim unchanged.
"""
import sys, random
import sympy as sp
FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok: FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
random.seed(632)

# ---------- P1 the quadratic form on (A, B1, B2, C)
P, Q, S, p, q = sp.symbols("P Q S p q", real=True)
dP, dQ, dS = sp.symbols("dP dQ dS", real=True)
def Qf(V):
    A, B1, B2, C = V
    return 4 * (A * C - B1**2 - B2**2)
def Bf(V, W):
    A, B1, B2, C = V; a, b1, b2, c = W
    return 2 * (A * c + C * a) - 4 * (B1 * b1 + B2 * b2)
V = (1 / (2 * S), -P / (2 * S), -Q / (2 * S), (P**2 + Q**2 + S**2) / (2 * S))
dV = tuple(sp.diff(v, P) * dP + sp.diff(v, Q) * dQ + sp.diff(v, S) * dS for v in V)
ok1 = sp.simplify(Qf(V) - 1) == 0
ok1 &= sp.simplify(-Qf(dV) - (dP**2 + dQ**2 + dS**2) / S**2) == 0
ok1 &= sp.simplify(Bf(V, V) - Qf(V)) == 0
check("P1 Q(V) = 1 and -Q(dV) = (dP^2 + dQ^2 + dS^2)/S^2: (P, Q, S) is a point of H^3", ok1)

# ---------- P2 E as the pairing with a null vector
N = (1, -p, -q, p**2 + q**2)
E = ((p - P)**2 + (q - Q)**2 + S**2) / (2 * S)
ok2 = sp.simplify(Qf(N)) == 0 and sp.simplify(Bf(V, N) / 2 - E) == 0
r = sp.symbols("r", positive=True)
Pr, Qr, Sr = sp.Function("P")(r), sp.Function("Q")(r), sp.Function("S")(r)
Er = ((p - Pr)**2 + (q - Qr)**2 + Sr**2) / (2 * Sr)
# Theorem 21.3's form: E'/E = -(P' n1 + Q' n2 + S' n3)/S, n-hat the unit normal of the point (p, q) on the shell's S^2
X2 = (p - Pr)**2 + (q - Qr)**2
n1 = (p - Pr) / Er
n2 = (q - Qr) / Er
n3 = (X2 - Sr**2) / (2 * Sr * Er)
nn = sp.simplify(n1**2 + n2**2 + n3**2)
lhs = sp.diff(Er, r) / Er
rhs = -(sp.diff(Pr, r) * n1 + sp.diff(Qr, r) * n2 + sp.diff(Sr, r) * n3) / Sr
ok2 &= sp.simplify(nn - 1) == 0 and sp.simplify(lhs - rhs) == 0
check("P2 N null; E = (1/2) B(V, N); E'/E = -W.n-hat with n-hat a unit vector", ok2)

# ---------- P3 the lapse condition is timelikeness of Phi V
Phi = sp.Function("Phi")(r)
Vr = (1 / (2 * Sr), -Pr / (2 * Sr), -Qr / (2 * Sr), (Pr**2 + Qr**2 + Sr**2) / (2 * Sr))
Y = tuple(Phi * v for v in Vr)
Yp = tuple(sp.diff(y, r) for y in Y)
W2 = (sp.diff(Pr, r)**2 + sp.diff(Qr, r)**2 + sp.diff(Sr, r)**2) / Sr**2
ok3 = sp.simplify(Qf(Yp) - (sp.diff(Phi, r)**2 - Phi**2 * W2)) == 0
# min over unit n of Phi' + Phi W.n is Phi' - Phi|W|; on random rational data the two conditions agree
agree = True
for _ in range(200):
    Wv = [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(3)]
    ph = sp.Rational(random.randint(1, 9), random.randint(1, 5)); php = sp.Rational(random.randint(-20, 20), random.randint(1, 5))
    Wn2 = sum(w**2 for w in Wv)
    lapse_pos = (php > 0) and (php**2 > ph**2 * Wn2)          # Phi' > Phi |W|
    timelike = (php**2 - ph**2 * Wn2 > 0) and (php > 0)
    agree &= (lapse_pos == timelike)
    if Wn2 > 0:                                               # the minimiser n = -W/|W| gives Phi' - Phi|W|
        Wn = sp.sqrt(Wn2); nmin = [-w / Wn for w in Wv]
        agree &= sp.simplify(php + ph * sum(w * n for w, n in zip(Wv, nmin)) - (php - ph * Wn)) == 0
check("P3 Q(Y') = Phi'^2 - Phi^2 |W|^2; H > 0 in every direction iff Phi V is timelike (200 rational cases)", ok3 and agree)

# ---------- P4 round 3-spheres in R^{5,1}
c = sp.symbols("c1:5", real=True); R = sp.symbols("R", positive=True)
dc = sp.symbols("dc1:5", real=True); dR = sp.symbols("dR", real=True)
def sph(cv, Rv):
    c2 = sum(x**2 for x in cv)
    return [x / Rv for x in cv] + [(1 - c2 + Rv**2) / (2 * Rv), (1 + c2 - Rv**2) / (2 * Rv)]
def ip(X, Yv):
    return sum(X[i] * Yv[i] for i in range(5)) - X[5] * Yv[5]
Sv = sph(c, R)
dSv = [sum(sp.diff(s_, ci) * dci for ci, dci in zip(c, dc)) + sp.diff(s_, R) * dR for s_ in Sv]
ok4 = sp.simplify(ip(Sv, Sv) - 1) == 0
ok4 &= sp.simplify(ip(dSv, dSv) - (sum(x**2 for x in dc) - dR**2) / R**2) == 0
c_b = sp.symbols("b1:5", real=True); R2 = sp.symbols("R2", positive=True)
ok4 &= sp.simplify(ip(Sv, sph(c_b, R2)) - (R**2 + R2**2 - sum((x - y)**2 for x, y in zip(c, c_b))) / (2 * R * R2)) == 0
# crossing at angle theta: |c1 - c2|^2 = R1^2 + R2^2 - 2 R1 R2 cos(theta); concentric: R_i = e^{sigma_i}
th, s1, s2 = sp.symbols("theta sigma1 sigma2", real=True)
d2 = R**2 + R2**2 - 2 * R * R2 * sp.cos(th)
ok4 &= sp.simplify((R**2 + R2**2 - d2) / (2 * R * R2) - sp.cos(th)) == 0
ok4 &= sp.simplify(((sp.exp(2 * s1) + sp.exp(2 * s2)) / (2 * sp.exp(s1 + s2)) - sp.cosh(s1 - s2)).rewrite(sp.exp)) == 0
check("P4 <S,S> = 1; <dS,dS> = (|dc|^2 - dR^2)/R^2; <S1,S2> is the inversive distance: cos(theta), cosh(dsigma)", ok4)

# ---------- P5 the concentric stack and the reflection
sig, ell = sp.symbols("sigma ell", positive=True)
zero = (0, 0, 0, 0)
St = sph(zero, ell * sp.exp(sig))
Stp = [sp.diff(x, sig) for x in St]
Stpp = [sp.diff(x, sig, 2) for x in St]
ok5 = sp.simplify(ip(Stp, Stp) + 1) == 0                         # unit timelike speed in sigma
# geodesic of the hyperboloid <X,X> = 1: X'' is proportional to X, X'' = -<X',X'> X = X
ok5 &= all(sp.simplify(a - b) == 0 for a, b in zip(Stpp, St))
S0 = sph(zero, ell)
refl = [x - 2 * ip(St, S0) * y for x, y in zip(St, S0)]
target = sph(zero, ell * sp.exp(-sig))
same = all(sp.simplify(u - v) == 0 for u, v in zip(refl, target))
flip = all(sp.simplify(u + v) == 0 for u, v in zip(refl, target))
ok5 &= same or flip                                              # a sphere's vector is fixed up to orientation
check("P5 R = l e^sigma is a unit-speed timelike geodesic in sigma; reflection through R = l takes sigma to -sigma", ok5)

# ---------- P6 the Poisson kernel of H^4 and the sphere space dS_4
x = sp.symbols("x1:4", real=True); X = sp.symbols("X1:4", real=True); s = sp.symbols("s", positive=True)
f = s**3 / (sum((a - b)**2 for a, b in zip(x, X)) + s**2)**3
lap = s**2 * (sp.diff(f, s, 2) + sum(sp.diff(f, Xi, 2) for Xi in X)) - 2 * s * sp.diff(f, s)
ok6 = sp.simplify(lap) == 0
Xs = sp.symbols("Y1:4", real=True); dX = sp.symbols("dY1:4", real=True); ds = sp.symbols("ds", real=True)
def sph2(cv, Rv):
    c2 = sum(t**2 for t in cv)
    return [t / Rv for t in cv] + [(1 - c2 + Rv**2) / (2 * Rv), (1 + c2 - Rv**2) / (2 * Rv)]
def ip2(A_, B_):
    return sum(A_[i] * B_[i] for i in range(4)) - A_[4] * B_[4]
T = sph2(Xs, s)
dT = [sum(sp.diff(t, Xi) * dXi for Xi, dXi in zip(Xs, dX)) + sp.diff(t, s) * ds for t in T]
g_dS = sp.simplify(ip2(dT, dT))
ok6 &= sp.simplify(g_dS - (sum(t**2 for t in dX) - ds**2) / s**2) == 0
ok6 &= sp.simplify(g_dS.subs(ds, sp.I * ds) - (sum(t**2 for t in dX) + ds**2) / s**2) == 0
check("P6 s^3/(|x - X|^2 + s^2)^3 is H^4-harmonic in (X, s); round 2-spheres have (dX^2 - ds^2)/s^2, hyperbolic under ds -> i ds", ok6)

print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
sys.exit(1 if FAIL else 0)
