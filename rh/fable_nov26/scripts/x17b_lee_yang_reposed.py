"""x17b -- gates re-posed after x17's first run, and two additions.

What x17's first run showed (its log is kept, with C1 failing):
 * C1 as registered was wrong. The sum over zeros for Lambda(u) does not converge at u = 0.3, and with eight zeros
   it is good to 2e-5 at u = 1, not 1e-12. Reason: 1/Xi'(gamma) grows like e^(pi gamma/4), so the residue series
   converges only for |u| > pi/4, and slowly just above it.
 * C3: a quartet 5 off the line fails at order 1 (Lambda itself goes negative) on both grids; 2 off the line fails
   only on the wider grid; 0.2 off the line is not seen at all on windows 1.5 and 4.

Claims registered before this run (12 November, late evening).

C1b. Lambda from the Euclidean axis equals the eight-zero residue sum to 1e-12 at u = 2 and u = 3.
     The residue terms grow along the series at u = 0.3 and shrink at u = 1.0, and ln|1/Xi'(gamma)| has slope
     pi/4 in gamma to 15% between the fifth and eighth zeros.
C2b. On an 11-point grid of spacing 1.2 (window 12 in ln a) the true Lambda is strictly totally positive.
C3b. On that grid a quartet 0.2 off the line fails total positivity. Reported: the order at which it fails, and
     the first sign change of Lambda_bad against pi/(2 delta) = 7.85.
B2.  One clock per level instead of two: with E e^(-lam S1) = sqrt(2 lam)/sinh sqrt(2 lam),
     E[((pi/2) S1)^(s/2)] = (2^(1-s) - 1)/(1 - s) * 2 xi(s) at s = 2, 4, 6. Its extra zeros, 2^(1-s) = 1, are on
     Re s = 1: off the critical line. (Biane-Pitman-Yor's table, checked here by moments.)
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 140
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def xi(s):
    return s*(s - 1)/2*mp.power(mp.pi, -s/2)*mp.gamma(s/2)*mp.zeta(s)


def fekete(vals, size):
    T = mp.matrix(size, size)
    for i in range(size):
        for j in range(size):
            T[i, j] = vals[abs(i - j)]
    for r in range(1, size + 1):
        for d in range(0, size - r + 1):
            if mp.det(T[0:r, d:d + r]) <= 0:
                return False, r
    return True, None


# ------------------------------------------------------------------ B2 (cheap; first)
z2, z4, z6 = sp.zeta(2), sp.zeta(4), sp.zeta(6)
xis = lambda s: sp.Rational(1, 2)*s*(s - 1)*sp.pi**(-sp.Rational(s, 2))*sp.gamma(sp.Rational(s, 2))*sp.zeta(s)
# S1 = sum_n e_n/(pi^2 n^2/2): cumulants kappa_j = (j-1)! sum (2/(pi^2 n^2))^j
c1, c2, c3 = 2*z2/sp.pi**2, 4*z4/sp.pi**4, 2*8*z6/sp.pi**6
m1, m2, m3 = c1, c2 + c1**2, c3 + 3*c1*c2 + c1**3
rhs = lambda s: (sp.Integer(2)**(1 - s) - 1)/(1 - s)*2*xis(s)
gate("B2 one clock per level: E[((pi/2) S1)^(s/2)] = (2^(1-s) - 1)/(1 - s) 2 xi(s) at s = 2, 4, 6",
     sp.simplify(sp.pi/2*m1 - rhs(2)) == 0 and sp.simplify((sp.pi/2)**2*m2 - rhs(4)) == 0
     and sp.simplify((sp.pi/2)**3*m3 - rhs(6)) == 0)

# ------------------------------------------------------------------ mesh, refined where the cosine needs it
nodes = mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(5, mp.mp.prec)      # 48 points on [-1, 1]
ymesh, wmesh = [], []


def add_panels(a0, a1, width):
    n = int(round((a1 - a0)/width))
    for p in range(n):
        lo = a0 + p*mp.mpf(width)
        for x, w in nodes:
            ymesh.append(lo + (x + 1)*mp.mpf(width)/2)
            wmesh.append(w*mp.mpf(width)/2)


add_panels(0, 80, 0.3125)
add_panels(80, 160, 1.25)
add_panels(160, 230, 2.5)
xi_half = xi(mp.mpf(1)/2)
inv = [xi_half/xi(mp.mpf(1)/2 + y) for y in ymesh]
print(f"      mesh: {len(ymesh)} points to y = 230; last value {mp.nstr(inv[-1], 3)}", flush=True)


def Lam(u, extra=None):
    f = inv if extra is None else [a*b for a, b in zip(inv, extra)]
    return sum(w*v*mp.cos(y*u) for w, v, y in zip(wmesh, f, ymesh))/mp.pi


# ------------------------------------------------------------------ C1b
Xi = lambda t: xi(mp.mpf(1)/2 + 1j*t)
gam = [mp.zetazero(j).imag for j in range(1, 9)]
dXi = [mp.re(mp.diff(Xi, g)) for g in gam]
term = lambda u: [-xi_half*mp.exp(-g*u)/d for g, d in zip(gam, dXi)]
okC = True
for u in (mp.mpf(2), mp.mpf(3)):
    okC &= abs(Lam(u)/sum(term(u)) - 1) < mp.mpf(10)**-12
    print(f"      Lambda({mp.nstr(u, 2)}) = {mp.nstr(Lam(u), 15)};  residue sum {mp.nstr(sum(term(u)), 15)}", flush=True)
t03, t10 = term(mp.mpf('0.3')), term(mp.mpf(1))
slope = (mp.log(abs(1/dXi[7])) - mp.log(abs(1/dXi[4])))/(gam[7] - gam[4])
print(f"      |term_8/term_1| at u = 0.3: {mp.nstr(abs(t03[7]/t03[0]), 3)}; at u = 1.0: {mp.nstr(abs(t10[7]/t10[0]), 3)}; "
      f"slope of ln|1/Xi'|: {mp.nstr(slope, 4)} (pi/4 = {mp.nstr(mp.pi/4, 4)})", flush=True)
gate("C1b residue sum matches at u = 2, 3; it diverges below pi/4 and the growth rate is pi/4",
     okC and abs(t03[7]/t03[0]) > 1 and abs(t10[7]/t10[0]) < 1 and abs(slope/(mp.pi/4) - 1) < 0.15)

# ------------------------------------------------------------------ C2b, C3b
hh = mp.mpf('1.2')
true_vals = [Lam(j*hh) for j in range(11)]
res, bad = fekete(true_vals, 11)
print(f"      zeta, spacing 1.2 (window 12): strictly totally positive to order 11: {res}; "
      f"Lambda(12) = {mp.nstr(true_vals[10], 5)}", flush=True)
gate("C2b the true Lambda is strictly totally positive on the window of 12", res)
g1, g2 = gam[0], gam[1]
delta = mp.mpf('0.2')
zc = (g1 + g2)/2 + 1j*delta
extra = [(1 + y*y/g1**2)*(1 + y*y/g2**2)/abs(1 + y*y/zc**2)**2 for y in ymesh]
bad_vals = [Lam(j*hh, extra) for j in range(11)]
resb, badb = fekete(bad_vals, 11)
first_neg = next((float(j*hh) for j, v in enumerate(bad_vals) if v < 0), None)
print(f"      quartet 0.2 off the line, spacing 1.2: totally positive: {resb}; fails at order {badb}; "
      f"first negative value at u = {first_neg}", flush=True)
gate("C3b a quartet 0.2 off the line fails total positivity on the window of 12", not resb)

print("\nALL PASS" if ok else "\nSOME FAIL")
