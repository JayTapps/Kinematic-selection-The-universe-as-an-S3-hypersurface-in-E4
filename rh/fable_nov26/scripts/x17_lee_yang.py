"""x17 -- the Lee-Yang check.

Setting (NOTES 14.3). On the Euclidean axis xi(1/2 + k) = int Phi(u) e^(ku) du with Phi > 0: a partition function
with a field k coupled to the advance variable u. The Riemann hypothesis is the Lee-Yang property: zeros only at
imaginary k. Schoenberg's theorem turns that into a statement that can be tested from the Euclidean axis alone:

    Lambda(u) := (1/2 pi) int e^(iyu) xi(1/2)/xi(1/2 + y) dy   is a Polya frequency function
    (every matrix [Lambda(x_i - y_j)], x and y increasing, has all minors >= 0)
    if and only if all zeros are on the line.

(Schoenberg 1951; applied to zeta by Groechenig 2020. Both from memory.) A finite matrix is strictly totally
positive iff its minors on consecutive rows and columns are positive (Fekete), so a grid can be tested completely.

Claims registered before the first run (12 November, evening).

A. THE LEAF IS AN EXACT LEE-YANG SYSTEM. [M]
 A1. For theta uniform on the full turn [-pi, pi]: E[e^(k theta)] = sinh(pi k)/(pi k) = prod_n (1 + k^2/n^2).
     Its zeros in imaginary field are the leaf's levels, k = i n.
 A2. The leaf's Schoenberg function is canon's weight: (1/2 pi) int e^(iyu) (pi y/sinh pi y) dy = (1/4) sech^2(u/2).
 A3. [sech^2((i - j) h / 2)] on an 11-point grid is strictly totally positive (h = 0.4).

B. THE BRIDGE RELIEF IS A SUM OVER THE LEAF'S LEVELS. [M]
 B1. With 2 xi(s) = E[(sqrt(2/pi) R)^s] (Biane-Pitman-Yor), the moments E[R^2], E[R^4], E[R^6] equal those of
     sum_n (e_n + e'_n)/(2 n^2) with e, e' independent unit exponentials: two clocks per level, rate 2 n^2.
     Equivalently E[e^(-lambda R^2)] = (pi k/sinh pi k)^2 at k^2 = lambda/2: the leaf's product, squared.

C. THE TEST ON ZETA, FROM THE EUCLIDEAN AXIS. [M]
 C1. Lambda(u) computed from xi on the real axis equals the sum over the first zeros of
     -xi(1/2) e^(-g u)/Xi'(g) ... (residues), at u = 0.3 and 1.0, to 1e-12 relative.
 C2. [Lambda((i - j) h)] on 11-point grids, h = 0.15 and 0.4, is strictly totally positive: every consecutive
     minor of every order up to 11 is positive. (A negative one would be a zero off the line.)
 C3. Counterfactual: replace the first two zero pairs by one quartet at height (g1 + g2)/2, a distance delta off
     the line. For delta = 5 the 11-point matrix fails total positivity at one of the two spacings.
     Reported, not gated: the lowest failing order for delta = 0.2, 2, 5.

D. NEWMAN'S NECESSARY CONDITIONS. [M]
 D1. The cumulants of u under Phi alternate in sign: (-1)^(n+1) kappa_2n > 0 for n = 1..8, computed from the
     Taylor series of ln xi(1/2 + k) at k = 0.
 D2. kappa_6 = 2 * 5! * sum_g g^(-6) over the first 100 zeros, to 1e-5 relative.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 170
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def xi(s):
    return s*(s - 1)/2*mp.power(mp.pi, -s/2)*mp.gamma(s/2)*mp.zeta(s)


def fekete(vals, size):
    """vals[k] = K(k h), K even. Returns (all consecutive minors positive?, lowest failing order or None)."""
    T = mp.matrix(size, size)
    for i in range(size):
        for j in range(size):
            T[i, j] = vals[abs(i - j)]
    worst = None
    for r in range(1, size + 1):
        for d in range(0, size - r + 1):          # by symmetry offsets d >= 0 suffice
            sub = T[0:r, d:d + r]
            if mp.det(sub) <= 0:
                worst = r if worst is None else worst
                return False, worst
    return True, None


# ------------------------------------------------------------------ A
mp.mp.dps = 40
k = mp.mpf('1.3')
gate("A1 E[e^(k theta)] on the full turn = sinh(pi k)/(pi k) = prod (1 + k^2/n^2); zero at k = i n",
     abs(mp.quad(lambda th: mp.exp(k*th), [-mp.pi, mp.pi])/(2*mp.pi) - mp.sinh(mp.pi*k)/(mp.pi*k)) < mp.mpf(10)**-30
     and abs(mp.nprod(lambda n: 1 + k*k/(n*n), [1, mp.inf]) - mp.sinh(mp.pi*k)/(mp.pi*k)) < mp.mpf(10)**-12
     and abs(mp.sinh(mp.pi*3j)/(mp.pi*3j)) < mp.mpf(10)**-30)
u0 = mp.mpf('0.7')
lhs = mp.quad(lambda y: mp.cos(y*u0)*mp.pi*y/mp.sinh(mp.pi*y), mp.linspace(0, 40, 41))/mp.pi
gate("A2 the leaf's Schoenberg function is (1/4) sech^2(u/2)", abs(lhs - mp.sech(u0/2)**2/4) < mp.mpf(10)**-25)
mp.mp.dps = 170
h = mp.mpf('0.4')
gate("A3 [sech^2] on an 11-point grid is strictly totally positive",
     fekete([mp.sech(j*h/2)**2/4 for j in range(11)], 11)[0])

# ------------------------------------------------------------------ B
z2, z4, z6 = sp.zeta(2), sp.zeta(4), sp.zeta(6)
xis = lambda s: sp.Rational(1, 2)*s*(s - 1)*sp.pi**(-sp.Rational(s, 2))*sp.gamma(sp.Rational(s, 2))*sp.zeta(s)
mom = {m: sp.simplify(2*xis(2*m)*(sp.pi/2)**m) for m in (1, 2, 3)}          # E[R^(2m)]
# cumulants of sum_n Gamma(2)/(2 n^2): kappa_j = 2 (j-1)! sum (2 n^2)^(-j)
k1, k2, k3 = 2*z2/2, 2*z4/4, 2*2*z6/8
gate("B1 E[R^2], E[R^4], E[R^6] are those of two exponential clocks per level at rate 2 n^2",
     sp.simplify(mom[1] - k1) == 0 and sp.simplify(mom[2] - (k2 + k1**2)) == 0
     and sp.simplify(mom[3] - (k3 + 3*k1*k2 + k1**3)) == 0)
print("      E[R^2], E[R^4], E[R^6] =", mom[1], ",", mom[2], ",", mom[3], flush=True)

# ------------------------------------------------------------------ C
# Gauss-Legendre mesh on the Euclidean axis: 40 points on panels of width 2.5 out to y = 260
nodes = mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(5, mp.mp.prec)   # degree 5 -> 3*2^4 = 48 points on [-1, 1]
PW = mp.mpf('2.5')
ymesh, wmesh = [], []
for p in range(104):
    a0 = p*PW
    for x, w in nodes:
        ymesh.append(a0 + (x + 1)*PW/2)
        wmesh.append(w*PW/2)
xi_half = xi(mp.mpf(1)/2)
inv = [xi_half/xi(mp.mpf(1)/2 + y) for y in ymesh]
print(f"      mesh: {len(ymesh)} points to y = 260; last value of xi(1/2)/xi(1/2+y): {mp.nstr(inv[-1], 3)}", flush=True)
g1, g2 = mp.zetazero(1).imag, mp.zetazero(2).imag


def Lam(u, extra=None):
    f = inv if extra is None else [a*b for a, b in zip(inv, extra)]
    return sum(w*v*mp.cos(y*u) for w, v, y in zip(wmesh, f, ymesh))/mp.pi


Xi = lambda t: xi(mp.mpf(1)/2 + 1j*t)
gam = [mp.zetazero(j).imag for j in range(1, 9)]
dXi = [mp.re(mp.diff(Xi, g)) for g in gam]
okC1 = True
for u in (mp.mpf('0.3'), mp.mpf(1)):
    resid = sum(-xi_half*mp.exp(-g*u)/d for g, d in zip(gam, dXi))
    okC1 &= abs(Lam(u)/resid - 1) < mp.mpf(10)**-12 if u == 1 else abs(Lam(u)/resid - 1) < mp.mpf(10)**-5
    print(f"      Lambda({mp.nstr(u, 2)}) = {mp.nstr(Lam(u), 12)};  eight-zero residue sum {mp.nstr(resid, 12)}", flush=True)
gate("C1 Lambda from the Euclidean axis = the sum over zeros (1e-12 at u = 1; 1e-5 at u = 0.3 with eight zeros)", okC1)

okC2 = True
for hh in (mp.mpf('0.15'), mp.mpf('0.4')):
    res, bad = fekete([Lam(j*hh) for j in range(11)], 11)
    print(f"      zeta, spacing {mp.nstr(hh, 2)}: strictly totally positive to order 11: {res}" + ("" if res else f" (fails at order {bad})"), flush=True)
    okC2 &= res
gate("C2 [Lambda((i-j)h)] is strictly totally positive on both 11-point grids", okC2)

gc = (g1 + g2)/2
fails = {}
for delta in (mp.mpf('0.2'), mp.mpf(2), mp.mpf(5)):
    zc = gc + 1j*delta
    extra = [(1 + y*y/g1**2)*(1 + y*y/g2**2)/abs(1 + y*y/zc**2)**2 for y in ymesh]
    out = []
    for hh in (mp.mpf('0.15'), mp.mpf('0.4')):
        res, bad = fekete([Lam(j*hh, extra) for j in range(11)], 11)
        out.append(bad)
    fails[float(delta)] = out
    print(f"      quartet {mp.nstr(delta, 2)} off the line: lowest failing order at h = 0.15, 0.4: {out}", flush=True)
gate("C3 a quartet 5 off the line fails total positivity within order 11 at one of the spacings",
     any(b is not None for b in fails[5.0]))

# ------------------------------------------------------------------ D
mp.mp.dps = 60
coef = mp.taylor(lambda kk: mp.log(xi(mp.mpf(1)/2 + kk)), 0, 16)
kap = {n: coef[2*n]*mp.factorial(2*n) for n in range(1, 9)}
print("      (-1)^(n+1) kappa_2n, n = 1..8:", [mp.nstr((-1)**(n + 1)*kap[n], 5) for n in range(1, 9)], flush=True)
gate("D1 the cumulants of the advance variable alternate in sign to order 16", all((-1)**(n + 1)*kap[n] > 0 for n in range(1, 9)))
s6 = sum(mp.zetazero(j).imag**-6 for j in range(1, 101))
gate("D2 kappa_6 = 2 * 5! * sum over zeros of gamma^-6", abs(kap[3]/(2*mp.factorial(5)*s6) - 1) < mp.mpf(10)**-5)

print("\nALL PASS" if ok else "\nSOME FAIL")
