"""test_623 -- two Alexandrov-Fenchel checks for M3: concavity along the parallel family, and the bound
W_2^3/W_0 >= 108 pi^4 (proposed by Gemini, 12 November 2026; checked here).

Serves: M3 (see its Appendix V: P4 and P7). This bundle copy keeps the two checks M3 uses, with their labels.

  P4 [exact + numeric] Alexandrov-Fenchel as concavity along the parallel family. With W_0' = W_1, W_1' = 2W_2,
     W_2' = 3W_3: (W_0^(1/3))'' = (2/9) W_0^(-5/3) (3 W_0 W_2 - W_1^2), (W_1^(1/2))'' = W_1^(-3/2)(3 W_1 W_3 - W_2^2),
     (ln W_0)'' = (2 W_0 W_2 - W_1^2)/W_0^2 <= -(1/3)((ln W_0)')^2. On the parallel bodies of the box with sides
     (1, 2, 3, 4) both inequalities hold strictly and all three concavities follow; on the ball they are equalities.
  P7 [exact + numeric] With E = W_2/4 pi G (G > 0 a constant) and V = W_0, the two Alexandrov-Fenchel inequalities give
     E^3/V >= 27 pi/16 G^3, that is W_2^3/W_0 >= 108 pi^4, with equality on the ball; it holds strictly on the box's
     parallel bodies.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp

FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok: FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

# ---------------------------------------------------------------- helpers: Ricci of a diagonal 3-metric

# ---------------------------------------------------------------- P4
print("P4  Alexandrov-Fenchel as concavity along the parallel family")
d = sp.Symbol('d')
W0f, W1f, W2f, W3f = [sp.Function(f'W{k}')(d) for k in range(4)]
subs = {sp.Derivative(W0f, d): W1f, sp.Derivative(W1f, d): 2*W2f, sp.Derivative(W2f, d): 3*W3f}
def dd(e):
    return sp.diff(e, d).subs(subs)
e1 = sp.simplify(dd(dd(W0f**sp.Rational(1, 3))) - sp.Rational(2, 9)*W0f**sp.Rational(-5, 3)*(3*W0f*W2f - W1f**2))
e2 = sp.simplify(dd(dd(sp.sqrt(W1f))) - W1f**sp.Rational(-3, 2)*(3*W1f*W3f - W2f**2))
e3 = sp.simplify(dd(dd(sp.log(W0f))) - (2*W0f*W2f - W1f**2)/W0f**2)
sides = [1, 2, 3, 4]
kappa = [1, 2, mp.pi, 4*mp.pi/3, mp.pi**2/2]
esym = [1, sum(sides), sum(sides[i]*sides[j] for i in range(4) for j in range(i+1, 4)),
        sum(sides[i]*sides[j]*sides[k] for i in range(4) for j in range(i+1, 4) for k in range(j+1, 4)), 24]
Vol = lambda t: mp.fsum(esym[j]*kappa[4 - j]*t**(4 - j) for j in range(5))
ok4 = True
for t0 in [mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(2)]:
    W0 = mp.diff(Vol, t0, 1); W1 = mp.diff(Vol, t0, 2); W2 = mp.diff(Vol, t0, 3)/2; W3 = mp.diff(Vol, t0, 4)/6
    ok4 &= abs(W3 - 2*mp.pi**2) < mp.mpf('1e-15')
    ok4 &= (W1**2 > 3*W0*W2) and (W2**2 > 3*W1*W3)
    Hp = W1/W0; Hpp = (2*W0*W2 - W1**2)/W0**2
    ok4 &= Hpp < -Hp**2/3
ok4b = True
a = sp.Symbol('a', positive=True)
B = [2*sp.pi**2*a**3, 6*sp.pi**2*a**2, 6*sp.pi**2*a, 2*sp.pi**2]
ok4b = sp.simplify(B[1]**2 - 3*B[0]*B[2]) == 0 and sp.simplify(B[2]**2 - 3*B[1]*B[3]) == 0
check("P4 the three concavity identities; strict on the box's parallel bodies (W_3 = 2 pi^2), equalities on the ball",
      e1 == 0 and e2 == 0 and e3 == 0 and ok4 and ok4b)


Gs = sp.Symbol('G', positive=True)

print("P7  the bound W_2^3/W_0 >= 108 pi^4")
E_b = B[2]/(4*sp.pi*Gs); V_b = B[0]
ok7 = sp.simplify(E_b**3/V_b - 27*sp.pi/(16*Gs**3)) == 0
okbox = True
for t0 in [mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(2)]:
    W0 = mp.diff(Vol, t0, 1); W2 = mp.diff(Vol, t0, 3)/2
    okbox &= (W2/(4*mp.pi))**3/W0 > 27*mp.pi/16
check("P7 E^3/V >= 27 pi/16 G^3 (W_2^3/W_0 >= 108 pi^4): equality on the ball, strict on the box's parallel bodies", ok7 and okbox)

print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
sys.exit(1 if FAIL else 0)
