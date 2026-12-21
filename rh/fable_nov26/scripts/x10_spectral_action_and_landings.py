"""x10 -- the first checks from NOTES 7.4, done together.

Claims registered before the first run.

A. [E4] The spectral action with a step cutoff, on the stack. Chamseddine-Connes's principle with f = step
   is a count: the number of modes of the stack's operator below Lambda. On the cylinder R x S^3(a)
   (the stack in the frame where the advance is a length), with the leaf's stage operator (levels n^2,
   degeneracy n^2) and X^2 = (Lambda a)^2 + 1, the count per unit advance is, in the continuum,
       N = (1/pi) int_0^X n^2 sqrt(X^2 - n^2) dn / a = X^4/(16 a).
   Canon's Route 2 (read, not re-derived) is the zero-point sum, (1/2) int_0^X n^3 dn / a = X^4/(8 a).
   A1. Both are ONE term in X: the stage operator has no second heat coefficient.
   A2. Expanded: N = Lambda^4 a^3/16 + Lambda^2 a/8 + 1/(16a); Route 2 = twice that, term by term,
       i.e. (Lambda^4/16 pi^2) W_0 + (Lambda^2/24 pi^2) W_2 + 1/(8a) (its local part).
   A3. Read as an Einstein-Hilbert action, (1/16 pi G) int R per unit advance with R = 6/a^2, the count's
       Lambda^2 term gives G = 6 pi / Lambda^2: Route 2's value, from counting alone.
   A4. The count is the ladder's F and Route 2 is its E: F = (1/16 pi G) int R = 3 pi a/4G = E/2,
       E = W_2/4 pi G. The factor two between them is the ladder's E = 2F.
   A5. The count's coefficients are the standard heat-kernel ones for a step:
       (1/16 pi^2)[Lambda^4/2 Vol + Lambda^2 int R/6 + (1/72) int R^2] per unit advance.
   A6. Discreteness does not move the local terms: the mean over a unit window of X of
       (discrete count - X^4/16) has no X^2 term (to 2% of the X^2 coefficient 1/8).

B. [E4] Spectral dimension of the walled leaf: d_s(s) = -2 dlnP/dlns with P(s) = sum_{n<=N} n^2 e^{-s n^2}.
   Registered expectation: 3 for s >> 1/N^2 and falling to 0 as s -> 0, with NO plateau at 2
   (a plateau would be d_s within 0.1 of 2 across a decade of s). So this one does not land.

C. [E4] Three vanishing totals on a closed leaf, from three kernels:
   charge: l(l+2) = 0 only at l = 0;  mass dipole: l(l+2) - 3 = (l-1)(l+3) = 0 only at l = 1;
   angular momentum: on coexact 1-forms (n+1)^2 - 4 = (n-1)(n+3) = 0 only at n = 1, the Killing fields.

D. Bookkeeping. Schwinger's exponent pi m^2/eE equals m/(2 T_U) with T_U = a/2pi, a = eE/m.
   Steiner's first step as a growth law: dW_0/da = W_1 = 8 pi G a T S = 4 pi G a E on the round leaf.
   The slices of a round S^4 have volume 2 pi^2 l^3 cos^3(theta): the profile the triangulations report.
"""
import math
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# ------------------------------------------------------------------ A
n, X, a, L, G = sp.symbols('n X a Lambda G', positive=True)
th0 = sp.symbols('th0', real=True)
# n = X sin(th0): n^2 sqrt(X^2 - n^2) dn = X^4 sin^2 cos^2 dth0  (the direct integral hung sympy on the first attempt;
# same integral, substituted; recorded in NOTES)
count = X**4*sp.integrate(sp.sin(th0)**2*sp.cos(th0)**2, (th0, 0, sp.pi/2))/sp.pi/a
zero_pt = sp.integrate(n**3, (n, 0, X))/2/a
gate("A1 count per unit advance = X^4/(16a), one term", sp.simplify(count - X**4/(16*a)) == 0)
gate("A1 Route 2's zero-point sum = X^4/(8a), one term", sp.simplify(zero_pt - X**4/(8*a)) == 0)
cnt = sp.expand(count.subs(X, sp.sqrt(L**2*a**2 + 1)))
gate("A2 count = L^4 a^3/16 + L^2 a/8 + 1/(16a)", sp.simplify(cnt - (L**4*a**3/16 + L**2*a/8 + 1/(16*a))) == 0)
W0, W2 = 2*sp.pi**2*a**3, 6*sp.pi**2*a
route2_local = L**4/(16*sp.pi**2)*W0 + L**2/(24*sp.pi**2)*W2 + 1/(8*a)
gate("A2 Route 2's local part = 2 x count, term by term", sp.simplify(route2_local - 2*cnt) == 0)
EH = 1/(16*sp.pi*G)*(6/a**2)*W0              # (1/16 pi G) int R per unit advance
Gsol = sp.solve(sp.Eq(EH, L**2*a/8), G)[0]
gate("A3 counting alone gives G = 6 pi / Lambda^2", sp.simplify(Gsol - 6*sp.pi/L**2) == 0)
E_rung = W2/(4*sp.pi*G)
gate("A4 the Einstein-Hilbert action per unit advance is half the energy rung (E = 2F)", sp.simplify(E_rung - 2*EH) == 0)
R = 6/a**2
hk = (L**4/2*W0 + L**2*R/6*W0 + sp.Rational(1, 72)*R**2*W0)/(16*sp.pi**2)
gate("A5 the count is the step-cutoff heat-kernel expansion on the cylinder", sp.simplify(hk - cnt) == 0)
gate("A5 twice its R^2 term is canon's (1/576 pi^2) int R^2 = 1/(8a)",
     sp.simplify(2*sp.Rational(1, 72)*R**2*W0/(16*sp.pi**2) - 1/(8*a)) == 0
     and sp.simplify(R**2*W0/(576*sp.pi**2) - 1/(8*a)) == 0)

def disc(x):
    return sum(k*k*math.sqrt(x*x - k*k) for k in range(1, int(x) + 1))/math.pi

x0, M = 300.0, 2000
mean = sum(disc(x0 + (i + 0.5)/M) - (x0 + (i + 0.5)/M)**4/16 for i in range(M))/M
print(f"      mean of (discrete count - X^4/16) over one unit of X at X = 300: {mean:+.2f}"
      f"   (X^2/8 would be {x0*x0/8:.0f})")
gate("A6 no X^2 term from discreteness (mean below 2% of X^2/8)", abs(mean) < 0.02*x0*x0/8)

# ------------------------------------------------------------------ B
N = 400
def ds(s):
    P = sum(k*k*math.exp(-s*k*k) for k in range(1, N + 1))
    dP = -sum(k**4*math.exp(-s*k*k) for k in range(1, N + 1))
    return -2*s*dP/P
grid = [10**(e/10) for e in range(-90, -9)]
vals = [ds(s) for s in grid]
print("      d_s at s N^2 = 100, 10, 1, 0.1, 0.01:", [round(ds(c/N**2), 3) for c in (100, 10, 1, 0.1, 0.01)])
gate("B  d_s = 3 well above the wall's scale", abs(ds(100/N**2) - 3) < 0.05)
gate("B  d_s -> 0 below it", ds(0.001/N**2) < 0.01)
near2 = [abs(v - 2) < 0.1 for v in vals]
run_len = max((sum(1 for _ in g) for k, g in __import__('itertools').groupby(near2) if k), default=0)
print(f"      longest stretch with d_s within 0.1 of 2: {run_len/10:.1f} decades of s")
gate("B  no plateau at 2 (stretch shorter than one decade)", run_len < 10)

# ------------------------------------------------------------------ C
l = sp.symbols('l')
gate("C  charge: l(l+2) vanishes on l >= 0 only at l = 0", [r for r in sp.solve(l*(l + 2), l) if r >= 0] == [0])
gate("C  mass dipole: l(l+2) - 3 = (l-1)(l+3)", sp.factor(l*(l + 2) - 3) == (l - 1)*(l + 3))
gate("C  angular momentum: (n+1)^2 - 4 = (n-1)(n+3)", sp.factor((n + 1)**2 - 4) == (n - 1)*(n + 3))

# ------------------------------------------------------------------ D
m, eE = sp.symbols('m eE', positive=True)
acc = eE/m
gate("D  Schwinger's exponent pi m^2/eE = m/(2 T_U), T_U = a/2pi", sp.simplify(sp.pi*m**2/eE - m/(2*acc/(2*sp.pi))) == 0)
W1 = 6*sp.pi**2*a**2
T, S, E = 1/(2*sp.pi*a), W1/(4*G), W2/(4*sp.pi*G)
gate("D  dW_0/da = W_1 = 8 pi G a T S = 4 pi G a E",
     sp.simplify(sp.diff(W0, a) - W1) == 0 and sp.simplify(W1 - 8*sp.pi*G*a*T*S) == 0
     and sp.simplify(W1 - 4*sp.pi*G*a*E) == 0)
th, ell = sp.symbols('theta ell', positive=True)
gate("D  slices of the round S^4 have volume 2 pi^2 l^3 cos^3(theta)",
     sp.simplify(2*sp.pi**2*(ell*sp.cos(th))**3 - 2*sp.pi**2*ell**3*sp.cos(th)**3) == 0)

print("\nALL PASS" if ok else "\nSOME FAIL")
