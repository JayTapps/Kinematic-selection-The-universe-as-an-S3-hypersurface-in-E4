"""c02: an independent check of the RH folder's December claims (Claude, Opus 5.6, 23 December 2026). Goes with
rh/claude_dec26/REVIEW_rh_folder_23dec26.md. Not canon. Each check recomputes a claim of
RH_Archimedean_Geometry_S3_E4_2026-12-21.md (v2) by a route of its own, or tests what the claim's content rests on.

P1 [exact] Prop 2.2: ln det_zeta(B|S^(2m+1)) has top coefficient (-1)^(m-1)/(2 pi)^(2m) times zeta(2m+1), m = 1, 2, 3.
   The statement prints 1/(2^(2m-1) pi^(2m)); its own proof line and its A.1 values (H = -ln det/2) give 1/(2 pi)^(2m).
P2 [exact] Prop 2.3: 1/(240 a) + 1/(8 a) = 31/(240 a), and int v^3/(e^(2 pi v) - 1) = 1/240.
P3 [exact] Thm 2.5(2): W_p(f) = f(z^p) is congruent to f^p mod p on random Laurent polynomials (p = 2, 3, 5, 7); fails for
   the composite n = 4, 6.
P4 [numeric] Thm 3.1(3): pi u/sinh(pi u) = exp(-int (1 - cos uy) dy/(|y|(e^|y| - 1))).
P5 [numeric] Theorem A(1), unconditional: A(Phi) = int Phi(u) cosh(u/2) du = xi(1) = 1/2, and Phi's transform is
   xi(1/2 + i z), zero at the first zero, with canon's psi~ = e^(u/2) sum exp(-pi n^2 e^(2u)) (§69.4). The manuscript's
   psi~ carries an extra factor 2, which would make A(Phi) = 1: checked as C3.
P6 [numeric] Theorem F(3) does not need zeta: the O(2)xO(2) profile built from F(k) = 1/(1 + k^2) or e^(-k^2) in place of
   F_zeta also has A'^2 + B'^2 = 1, A'' < 0, B'' < 0, and J = 2 pi^2. And F_zeta is decreasing without RH: each quartet of
   zeros 1/2 +- delta +- i gamma with |gamma| > 1 adds a positive amount to xi'/xi(1/2 + k) for every k > 0.
P7 [numeric] Theorem F(2): five points of any Euclidean space lie in an affine R^4, so the '4-simplex in E^4' has no
   content of its own; 45 points on the zeta screw line span 44 dimensions (Gram rank 44), so the embedding is into
   Hilbert space, the von Neumann-Schoenberg screw line, as Suzuki's [13, Thm 1.2] states it.
P8 [exact] Theorem D(2): Heine's identity det T_N = (1/N!) sum over tuples of prod |z_j - z_k|^2 prod mu holds for an
   arbitrary positive measure on the circle (random 7-atom measure, N = 3); it is Haar U(N) only for the uniform measure.
P9 [exact] Theorem 8.2(1): on S^4 x S^4 the Gram determinant is -(p-1)^2 and the Lefschetz number is p + 1 exactly: Weil's
   bound |L - 1 - p| <= 2 g sqrt(p) with g = 0, so the computation has no room for zeros (S^4 and S^3 have no middle
   cohomology; the zeta of the degree-p map is 1/((1 - t)(1 - p t))).
P10 [exact] Theorem E.2's mechanism, without perturbation theory: for a measure with two conjugate atoms x+, x- of weight
   w/2, the Hankel determinant splits exactly into 0-, 1- and 2-site Heine sectors, and the 2-site sector carries
   (x+ - x-)^2 < 0. Checked on a random 9-atom measure at n = 4, against the direct determinant.
P11 [exact] Theorem 7.2: (1/L) int_0^(2L) (2L - w) G(w) dw = 4L m(0) - (2/L) sum (1 - cos 2 gamma L)/gamma^4 for
   G = sum 2(1 - cos gamma w)/gamma^2 (symbolic), and a_0 = 1/m(0) = 2/(ln xi)''(1/2) = 43.2807 (numeric).
P12 [exact] Sec 6.5: a zero of order r at the centre gives m(lambda) = r/(2 lambda) + regular: the 'BSD pole' is the order
   of vanishing (the analytic rank by definition).
C1 [control] An off-line quartet low down, gamma = 0.3 and delta = 0.45, makes the quartet
   contribution to xi'/xi(1/2 + k) negative near k = 0: P6's positivity uses that zeta's zeros lie above height 1.
C2 [control] With the printed top coefficient 1/(2^(2m-1) pi^(2m)) P1's m = 1 closed form fails.
C3 [control] The manuscript's psi~ (with the factor 2) gives A(Phi) = 1.
"""
import itertools, random, sys
import numpy as np
import sympy as sp
import mpmath as mp

ok = True
def gate(name, cond, info=""):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{info}]" if info else ""), flush=True)

# P1
s = sp.symbols('s'); N = sp.symbols('N')
def lndet(m):
    d = sp.expand(sp.Rational(2)/sp.factorial(2*m)*N**2*sp.prod([N**2 - k**2 for k in range(1, m)]))
    tot = 0
    for j in range(1, m + 1):
        c = d.coeff(N, 2*j)
        zp = (-1)**j*sp.factorial(2*j)/(2*(2*sp.pi)**(2*j))*sp.zeta(2*j + 1)       # zeta'(-2j)
        tot -= c*zp                                                                 # ln det = -zeta_B'(0)
    return sp.simplify(tot)
top = [sp.expand(lndet(m)).coeff(sp.zeta(2*m + 1)) for m in (1, 2, 3)]
want = [(-1)**(m - 1)/(2*sp.pi)**(2*m) for m in (1, 2, 3)]
num = abs(float(mp.mpf(-mp.zeta(-2, derivative=1))) - float(lndet(1)))
H5 = sp.simplify(-lndet(2)/2 - (sp.zeta(5)/(32*sp.pi**4) + sp.zeta(3)/(96*sp.pi**2)))
gate("P1 top coefficient of ln det_zeta B on S^(2m+1) is (-1)^(m-1)/(2 pi)^(2m) (not 1/(2^(2m-1) pi^(2m)))",
     all(sp.simplify(a - b) == 0 for a, b in zip(top, want)) and num < 1e-15 and H5 == 0, str(top))
gate("C2 control: the printed coefficient fails at m = 1",
     sp.simplify(top[0] - 1/(2**1*sp.pi**2)) != 0)

# P2
mp.mp.dps = 30
v = sp.symbols('v', positive=True)
gate("P2 1/240 + 1/8 = 31/240 and int v^3/(e^(2 pi v) - 1) dv = 1/240",
     sp.Rational(1, 240) + sp.Rational(1, 8) == sp.Rational(31, 240)
     and abs(mp.quad(lambda x: x**3/(mp.e**(2*mp.pi*x) - 1), [0, mp.inf]) - mp.mpf(1)/240) < 1e-25)

# P3
z = sp.symbols('z')
random.seed(3); good = True
for p in (2, 3, 5, 7):
    for _ in range(5):
        f = sum(random.randint(-9, 9)*z**k for k in range(-4, 5))
        diff = sp.expand(sp.expand(f.subs(z, z**p)) - sp.expand(f**p))
        good &= all(int(c) % p == 0 for c in sp.Poly(sp.expand(diff*z**(4*p)), z).coeffs())
bad = []
for n in (4, 6):
    f = 1 + z
    diff = sp.expand(f.subs(z, z**n) - f**n)
    bad.append(any(int(c) % n for c in sp.Poly(diff, z).coeffs()))
gate("P3 W_p(f) = f^p mod p for p = 2, 3, 5, 7; fails for n = 4, 6", good and all(bad))

# P4
mp.mp.dps = 30
u = mp.mpf('0.7')
lk = mp.exp(-2*mp.quad(lambda y: (1 - mp.cos(u*y))/(y*(mp.e**y - 1)), [0, 1, 10, mp.inf]))
gate("P4 pi u/sinh(pi u) is the Levy-Khintchine exponential of the pairs measure", abs(lk - mp.pi*u/mp.sinh(mp.pi*u)) < 1e-15)

# P5: Phi = (d^2/du^2 - 1/4) psi~ with canon's psi~ = e^(u/2) sum exp(-pi n^2 e^(2u)) (§69.4) is
# 2 sum (2 pi^2 n^4 e^(9u/2) - 3 pi n^2 e^(5u/2)) exp(-pi n^2 e^(2u)); it is even, so integrate over u >= 0.
mp.mp.dps = 25
def Phi(x):
    return 2*sum((2*mp.pi**2*n**4*mp.e**(9*x/2) - 3*mp.pi*n*n*mp.e**(5*x/2))*mp.e**(-mp.pi*n*n*mp.e**(2*x))
                 for n in range(1, 10))
def psit(x):
    return mp.e**(x/2)*sum(mp.e**(-mp.pi*n*n*mp.e**(2*x)) for n in range(1, 12))
x0 = mp.mpf('0.37')
same = abs(mp.diff(psit, x0, 2) - psit(x0)/4 - Phi(x0)) < 1e-15
xi = lambda ss: ss*(ss - 1)/2*mp.pi**(-ss/2)*mp.gamma(ss/2)*mp.zeta(ss)
A = 2*mp.quad(lambda x: Phi(x)*mp.cosh(x/2), [0, 0.5, 1, 2, 4])
g1 = mp.zetazero(1).imag
ct = 2*mp.quad(lambda x: Phi(x)*mp.cos(g1*x), [0, 0.25, 0.5, 1, 2, 4])
c5 = 2*mp.quad(lambda x: Phi(x)*mp.cos(5*x), [0, 0.5, 1, 2, 4])
gate("P5 A(Phi) = xi(1) = 1/2, Phi's transform is xi(1/2 + i z) and vanishes at gamma_1 (unconditional)",
     same and abs(A - mp.mpf(1)/2) < 1e-18 and abs(ct) < 1e-18 and abs(c5 - xi(mp.mpf(1)/2 + 5j).real) < 1e-18,
     f"A = {mp.nstr(A, 15)}, at gamma_1 {mp.nstr(ct, 3)}")
psit2 = lambda x: 2*psit(x)
A2 = 2*mp.quad(lambda x: (mp.diff(psit2, x, 2) - psit2(x)/4)*mp.cosh(x/2), [0, 0.5, 1, 2, 3])
gate("C3 control: with the manuscript's psi~ = 2 e^(u/2) sum ..., A(Phi) = 1, not 1/2", abs(A2 - 1) < 1e-10,
     mp.nstr(A2, 12))

# P6: the profile from any decreasing F with F(0) = 1, F(inf) = 0
def profile_check(F, dF, c=1.0):
    # profile with arclength theta: A' = -sqrt(1 - F^2), B' = F, k = c tan(theta); closes when F(0) = 1, F(inf) = 0.
    # J = (2 pi)^2 int sqrt(A'' B'' (-A' B')) dtheta (the warped product's three sectional curvatures times A B).
    th = np.linspace(1e-6, np.pi/2 - 1e-6, 400001)
    k = c*np.tan(th); dk = c/np.cos(th)**2
    Bp = F(k); Ap = -np.sqrt(1 - F(k)**2)
    Bpp = dF(k)*dk; App = F(k)*dF(k)*dk/np.sqrt(1 - F(k)**2)
    integrand = np.sqrt(App*Bpp*(-Ap*Bp))*(2*np.pi)**2
    J = np.sum((integrand[1:] + integrand[:-1])/2*np.diff(th))
    live = (F(k) > 1e-12) & (1 - F(k) > 1e-12)          # away from the two axes, where floats underflow
    return (np.max(np.abs(Ap**2 + Bp**2 - 1)) < 1e-12 and np.all(App[live] < 0) and np.all(Bpp[live] < 0)
            and np.all(-Ap[live]*Bp[live] > 0)), J/(2*np.pi**2)
r1 = profile_check(lambda k: 1/(1 + k**2), lambda k: -2*k/(1 + k**2)**2)
r2 = profile_check(lambda k: np.exp(-k**2), lambda k: -2*k*np.exp(-k**2))
def quartet(k, d, g):
    f = lambda x: x/(x*x + g*g)
    return 2*(f(k - d) + f(k + d))
ks = np.linspace(1e-6, 20, 4001); ds = np.linspace(0, 0.5, 51); gs = [1.0001, 2, 5, 14.13, 50]
pos = all(np.all(quartet(ks, d, g) > 0) for d in ds[1:] for g in gs)
mp.mp.dps = 25
xik = [mp.diff(lambda t: mp.log(xi(mp.mpf(1)/2 + t)), kk) for kk in (mp.mpf('0.01'), 1, 3)]
gate("P6 Theorem F(3)'s convex leaf exists for any decreasing F (1/(1+k^2), e^(-k^2): J/2pi^2 = 1); F_zeta decreases "
     "without RH (each quartet above height 1 adds a positive term)",
     r1[0] and r2[0] and abs(r1[1] - 1) < 2e-3 and abs(r2[1] - 1) < 2e-3 and pos and all(x > 0 for x in xik),
     f"J/2pi^2 = {r1[1]:.5f}, {r2[1]:.5f}")
gate("C1 control: a quartet at height 0.3 with delta = 0.45 makes the contribution negative near k = 0",
     quartet(0.05, 0.45, 0.3) < 0)

# P7
mp.mp.dps = 20
gam = np.array([float(mp.zetazero(n).imag) for n in range(1, 301)])
def G(w): return np.sum(2*(1 - np.cos(np.outer(np.atleast_1d(w), gam)))/gam**2, axis=1)
pts = np.linspace(-2, 2, 45)
D2 = 2*G(np.abs(pts[:, None] - pts[None, :]).ravel()).reshape(45, 45)
Gram = 0.5*(D2[0][:, None] + D2[0][None, :] - D2)[1:, 1:]
ev = np.linalg.eigvalsh(Gram)
rank = int(np.sum(ev > 1e-10*ev.max()))
rng = np.random.default_rng(7); X = rng.normal(size=(5, 9))           # 5 points in R^9
Gm5 = (X[1:] - X[0]) @ (X[1:] - X[0]).T
gate("P7 five points of any Euclidean space span at most R^4; 45 points on the screw line span 44 dimensions",
     np.linalg.matrix_rank(Gm5) == 4 and rank == 44 and ev.min() > 0, f"rank {rank}, min eig {ev.min():.2e}")

# P8
random.seed(8)
zs = [sp.exp(sp.I*sp.Rational(random.randint(1, 600), 97)) for _ in range(7)]
ws = [sp.Rational(random.randint(1, 9), 10) for _ in range(7)]
c = lambda k: sum(w*zz**k for w, zz in zip(ws, zs))
T = sp.Matrix(3, 3, lambda i, j: c(i - j))
heine = 0
for tup in itertools.combinations(range(7), 3):
    pr = 1
    for a, b in itertools.combinations(tup, 2):
        pr *= sp.Abs(zs[a] - zs[b])**2
    heine += pr*ws[tup[0]]*ws[tup[1]]*ws[tup[2]]
gate("P8 Heine's identity holds for an arbitrary measure (Haar only when the measure is uniform)",
     abs(sp.N(T.det() - heine, 30)) < 1e-20)

# P9
p = sp.symbols('p', positive=True)
Q = sp.Matrix([[0, 1], [1, 0]]); Dl = sp.Matrix([1, 1]); Gp = sp.Matrix([1, p])
gram = sp.Matrix([[(Dl.T*Q*Dl)[0], (Dl.T*Q*Gp)[0]], [(Gp.T*Q*Dl)[0], (Gp.T*Q*Gp)[0]]])
L = (Dl.T*Q*Gp)[0]
gate("P9 Gram -(p-1)^2, Lefschetz p + 1: Weil's bound with genus 0, nothing to bound",
     sp.factor(gram.det()) == -(p - 1)**2 and sp.simplify(L - (p + 1)) == 0 and sp.simplify(L - 1 - p) == 0)

# P10
mp.mp.dps = 50
random.seed(10)
xs = [mp.mpf(random.random()) for _ in range(7)]; wt = [mp.mpf(random.random()) for _ in range(7)]
xp, xm, w = mp.mpc('0.4', '0.01'), mp.mpc('0.4', '-0.01'), mp.mpf('0.7')
atoms = list(zip(xs, wt)) + [(xp, w/2), (xm, w/2)]
n = 4
H = mp.matrix(n, n)
for i in range(n):
    for j in range(n):
        H[i, j] = sum(ww*x**(i + j) for x, ww in atoms)
direct = mp.det(H)
def heine(at, n):
    tot = mp.mpc(0)
    for tup in itertools.combinations(range(len(at)), n):
        pr = mp.mpc(1)
        for a, b in itertools.combinations(tup, 2):
            pr *= (at[a][0] - at[b][0])**2
        for t in tup:
            pr *= at[t][1]
        tot += pr
    return tot
sec = {0: mp.mpc(0), 1: mp.mpc(0), 2: mp.mpc(0)}
for tup in itertools.combinations(range(9), n):
    k_ = sum(1 for t in tup if t >= 7)
    pr = mp.mpc(1)
    for a, b in itertools.combinations(tup, 2):
        pr *= (atoms[a][0] - atoms[b][0])**2
    for t in tup:
        pr *= atoms[t][1]
    sec[k_] += pr
two = sec[2]
fac = (w/2)**2*(xp - xm)**2
inner = mp.mpc(0)
for tup in itertools.combinations(range(7), n - 2):
    pr = mp.mpc(1)
    for a, b in itertools.combinations(tup, 2):
        pr *= (xs[a] - xs[b])**2
    for t in tup:
        pr *= wt[t]*(xs[t] - xp)**2*(xs[t] - xm)**2
    inner += pr
gate("P10 Hankel determinant = 0- + 1- + 2-site sectors exactly; the 2-site sector is (w/2)^2 (x+ - x-)^2 times a "
     "positive Hankel determinant, and (x+ - x-)^2 < 0",
     abs(direct - (sec[0] + sec[1] + sec[2])) < mp.mpf(10)**-40 and abs(two - fac*inner) < mp.mpf(10)**-40
     and mp.re((xp - xm)**2) < 0 and abs(mp.im((xp - xm)**2)) == 0 and mp.re(inner) > 0 and abs(mp.im(sec[1])) < mp.mpf(10)**-40)

# P11
Lg, gg, ww = sp.symbols('L gamma w', positive=True)
lhs = sp.integrate((2*Lg - ww)*2*(1 - sp.cos(gg*ww))/gg**2, (ww, 0, 2*Lg))/Lg
rhs = 4*Lg/gg**2 - 2/Lg*(1 - sp.cos(2*gg*Lg))/gg**4
mp.mp.dps = 30
a0 = 2/mp.diff(lambda t: mp.log(xi(t)), mp.mpf(1)/2, 2)
gate("P11 the trace law is Fubini on G; a_0 = 2/(ln xi)''(1/2) = 43.2807",
     sp.simplify(lhs - rhs) == 0 and abs(a0 - mp.mpf('43.28068807')) < 1e-6, mp.nstr(a0, 12))

# P12
k, r, lam = sp.symbols('k r lambda', positive=True)
f0 = k**r*(1 + k**2)          # even regular part times k^r (r even, or Lambda odd-symmetric times k^r)
m = sp.simplify(sp.diff(sp.log(f0), k)/(2*k))
gate("P12 a zero of order r at the centre gives r/(2 lambda): the order of vanishing", 
     sp.simplify(sp.limit(k**2*m, k, 0) - r/2) == 0)
print("OVERALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
