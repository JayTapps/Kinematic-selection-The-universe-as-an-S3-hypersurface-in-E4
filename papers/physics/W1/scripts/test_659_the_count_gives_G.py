"""test_659 -- the step-cutoff spectral action is the count of modes under the wall, and the count gives G = 6 pi/Lambda^2.

Derivation §34j, Remark 34j.11; ledger row 165. From Fable's x10 A and x14 B (rh/fable_nov26, 11-12 November),
rewritten. Exact (sympy) except where a number is printed.

Chamseddine and Connes's spectral action with a step cutoff is a count: the number of modes of the operator below
Lambda^2. Take the stack in the frame where the advance is a length, the cylinder R x S^3(a), with the scalar's
modes n^2 - 1 + (a omega)^2 <= (Lambda a)^2 (degeneracy n^2), and write X^2 = (Lambda a)^2 + 1.

Claims registered before the run:
 P1. The count per unit advance is (1/pi a) int_0^X n^2 sqrt(X^2 - n^2) dn = X^4/(16 a): one term in X.
     Route 2's zero-point sum (§34j, read not re-derived) is (1/2a) int_0^X n^3 dn = X^4/(8 a).
 P2. Expanded, count = Lambda^4 a^3/16 + Lambda^2 a/8 + 1/(16 a), and Route 2's local part
     (Lambda^4/16 pi^2) W_0 + (Lambda^2/24 pi^2) W_2 + 1/(8a) is twice it, term by term (W_0 = 2 pi^2 a^3, W_2 = 6 pi^2 a).
 P3. Read as the Einstein-Hilbert action per unit advance, (1/16 pi G) int R with R = 6/a^2, the count's Lambda^2 term
     gives G = 6 pi/Lambda^2: counting the modes under the wall gives Route 2's G.
 P4. That action is the ladder's F and Route 2 is its energy rung E = W_2/4 pi G: E = 2F.
 P5. The count is the step-cutoff heat-kernel expansion on the cylinder,
     (1/16 pi^2)[(Lambda^4/2) Vol + Lambda^2 int R/6 + (1/72) int R^2], and twice its R^2 term is Remark 34j.9's
     (1/576 pi^2) int R^2 = 1/(8a).
 P6. Discreteness adds no X^2 term: over one unit of X at X = 300, the mean of (discrete count - X^4/16) is below 2%
     of X^2/8.
 P7. On a leaf of dimension d (degeneracy n^(d-1), frequency n/a) the ratio of zero-point sum to count is
     pi/((d+1) B(d/2, 3/2)) = 1, pi/2, 2, 3 pi/4 at d = 1..4; direct sums at X = 400 give 2 (d = 3) and pi/2 (d = 2)
     to 2%.
 P8. A ladder with E ~ a^(d-2) (the Einstein-Hilbert rung), S ~ a^(d-1) (the area law), T ~ 1/a and dE = T dS has
     E/F = d - 1; the two ratios agree at d = 3 and at no other d from 2 to 12.

Exits 0 if every check passes, 1 otherwise.
"""
import math
import sys

import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


n, X, a, L, G = sp.symbols('n X a Lambda G', positive=True)
th = sp.symbols('th', real=True)

# P1 (n = X sin th turns the integral into X^4 int sin^2 cos^2)
count = X**4*sp.integrate(sp.sin(th)**2*sp.cos(th)**2, (th, 0, sp.pi/2))/sp.pi/a
zero_pt = sp.integrate(n**3, (n, 0, X))/2/a
gate("P1 count per unit advance = X^4/(16a), one term", sp.simplify(count - X**4/(16*a)) == 0)
gate("P1 Route 2's zero-point sum = X^4/(8a), one term", sp.simplify(zero_pt - X**4/(8*a)) == 0)

# P2
cnt = sp.expand(count.subs(X, sp.sqrt(L**2*a**2 + 1)))
gate("P2 count = Lambda^4 a^3/16 + Lambda^2 a/8 + 1/(16a)",
     sp.simplify(cnt - (L**4*a**3/16 + L**2*a/8 + 1/(16*a))) == 0)
W0, W2 = 2*sp.pi**2*a**3, 6*sp.pi**2*a
route2 = L**4/(16*sp.pi**2)*W0 + L**2/(24*sp.pi**2)*W2 + 1/(8*a)
gate("P2 Route 2's local part = 2 x count, term by term", sp.simplify(route2 - 2*cnt) == 0)

# P3, P4
EH = 1/(16*sp.pi*G)*(6/a**2)*W0
Gsol = sp.solve(sp.Eq(EH, L**2*a/8), G)[0]
gate("P3 counting the modes under the wall gives G = 6 pi/Lambda^2", sp.simplify(Gsol - 6*sp.pi/L**2) == 0)
gate("P4 the Einstein-Hilbert action per unit advance is half the energy rung: E = 2F",
     sp.simplify(W2/(4*sp.pi*G) - 2*EH) == 0)

# P5
R = 6/a**2
hk = (L**4/2*W0 + L**2*R/6*W0 + sp.Rational(1, 72)*R**2*W0)/(16*sp.pi**2)
gate("P5 the count is the step-cutoff heat-kernel expansion on the cylinder", sp.simplify(hk - cnt) == 0)
gate("P5 twice its R^2 term is (1/576 pi^2) int R^2 = 1/(8a)",
     sp.simplify(2*sp.Rational(1, 72)*R**2*W0/(16*sp.pi**2) - 1/(8*a)) == 0
     and sp.simplify(R**2*W0/(576*sp.pi**2) - 1/(8*a)) == 0)


# P6
def disc(x):
    return sum(k*k*math.sqrt(x*x - k*k) for k in range(1, int(x) + 1))/math.pi


x0, M = 300.0, 2000
mean = sum(disc(x0 + (i + 0.5)/M) - (x0 + (i + 0.5)/M)**4/16 for i in range(M))/M
print(f"      mean of (discrete count - X^4/16) over one unit of X at X = 300: {mean:+.2f}  (X^2/8 = {x0*x0/8:.0f})")
gate("P6 discreteness adds no X^2 term", abs(mean) < 0.02*x0*x0/8)


# P7
def ratio(dd):
    h = sp.Rational(dd, 2)
    return sp.simplify(sp.pi*sp.gamma(h + sp.Rational(3, 2))/((dd + 1)*sp.gamma(h)*sp.gamma(sp.Rational(3, 2))))


vals = [ratio(dd) for dd in (1, 2, 3, 4)]
print("      zero-point sum/count at d = 1..4:", vals)
gate("P7 the ratio is pi/((d+1) B(d/2, 3/2)) = 1, pi/2, 2, 3 pi/4", vals == [1, sp.pi/2, 2, 3*sp.pi/4])
okd = True
for dd, target in ((3, 2.0), (2, math.pi/2)):
    Xn = 400.0
    c = sum(k**(dd - 1)*math.sqrt(Xn*Xn - k*k)/math.pi for k in range(1, 400))
    z = sum(k**(dd - 1)*k/2 for k in range(1, 401))
    print(f"      direct sums, d = {dd}, X = 400: {z/c:.4f}")
    okd &= abs(z/c - target) < 0.02*target
gate("P7 direct sums at X = 400 give 2 (d = 3) and pi/2 (d = 2)", okd)

# P8
d, s0, t0 = sp.symbols('d s0 t0', positive=True)
E_d, S_d, T_d = a**(d - 2), s0*a**(d - 1), t0/a
sol = sp.solve(sp.Eq(sp.diff(E_d, a), T_d*sp.diff(S_d, a)), s0)[0]
EF = sp.simplify(E_d/(E_d - T_d*S_d.subs(s0, sol)))
gate("P8 the d-dimensional ladder has E/F = d - 1", sp.simplify(EF - (d - 1)) == 0)
agree = [dd for dd in range(2, 13) if sp.simplify(ratio(dd) - (dd - 1)) == 0]
gate("P8 the two ratios agree at d = 3 only (d = 2..12)", agree == [3])

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
