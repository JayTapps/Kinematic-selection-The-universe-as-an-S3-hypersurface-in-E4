#!/usr/bin/env python3
"""test_705 -- three readings for the matrix: Fock's hydrogen and Huygens' principle on the stage operator (row 26),
and one generation as the exterior algebra of the leaf and the advance (row 10).

Derivation §61, cells 26.4, 26.2 and 10.3. From AI Studio's audit of 24 December 2026 (Part II.3 and II.4, in
working docs/current/ai_studio_audit_24dec26/); each is an established result of its field (Fock 1935; Huygens'
principle for the conformal wave equation on R x S^3; Baez and Huerta, Bull. AMS 47 (2010) 483, for the exterior
algebra of the 16), recomputed here in the leaf's own variables. The identification with the Standard Model stays a
lead (§40.6, row 42).

Claims registered before the run:
 F1 the single layer of E^4's Green function on the unit S^3, (1/4 pi^2) Int Y(xi')/|xi - xi'|^2, has eigenvalue
    1/(2n) on level n (n = l + 1), i.e. it is (2 sqrt(D_0))^(-1) with D_0 = -Delta + 1 (levels n^2); checked by
    quadrature for n = 1..8. With Fock's stereographic map this is the Coulomb kernel in momentum space, so hydrogen's
    levels E_n = -1/2n^2 carry the degeneracy n^2 of level n (2n^2 with spin: 2, 8, 18, 32).
 F2 Huygens: the retarded kernel of d_t^2 + D_0 on R x S^3, sum_n sin(nt)/n * n sin(n theta)/(2 pi^2 sin theta), is
    zero off the light cone t = theta (mod 2 pi): with a Gaussian regulator e^(-eps n^2), eps = 1e-3 to 1e-5, its value
    off the cone is below 1e-6. With -Delta = D_0 - 1 (frequencies sqrt(n^2 - 1)) a tail stays.
 F3 Lambda(C^3_leaf + C_advance), with leaf degree p and advance degree q, gives the 16 of one generation with
    Q = q - p/3 and B - L = 1 - 2p/3: the multiset of (Q, B - L, colour) equals the Standard Model's; the Hodge map
    (p, q) -> (3 - p, 1 - q) negates Q and B - L; Lambda^2 C^3 is the anti-triplet; with T3 = q - 1/2 acting as T3L on
    odd p and Y = Q - T3L, sum Y = sum Y^3 = 0 over the 16.

Exits 0 if every check passes, 1 otherwise. Runs in a few seconds.
"""
import sys
from itertools import combinations
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp

ok = True


def gate(name, cond, info=""):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{info}]" if info else ""), flush=True)


# F1 ---------------------------------------------------------------- Fock: the single layer is (2 sqrt(D_0))^-1
mp.mp.dps = 30
errs = []
for n in range(1, 9):
    # zonal harmonic sin(n chi)/sin chi, value n at the pole; |xi - xi'|^2 = 2 - 2 cos chi; dOmega = 4 pi sin^2 chi dchi
    # sin(n chi)/sin(chi) / (2 - 2 cos chi) * 4 pi sin^2 chi = 2 pi sin(n chi) cot(chi/2), finite at chi = 0 (-> 4 pi n)
    f = lambda ch: 4*mp.pi*n if ch == 0 else 2*mp.pi*mp.sin(n*ch)*mp.cos(ch/2)/mp.sin(ch/2)
    val = mp.quad(f, [0, mp.pi/4, mp.pi])
    lam = val/(4*mp.pi**2)/n
    errs.append(abs(lam - mp.mpf(1)/(2*n)))
deg = [n*n for n in range(1, 5)]
gate("F1 single layer on S^3 = 1/(2n) on level n, n = 1..8; hydrogen's shells 2n^2 = 2, 8, 18, 32",
     max(errs) < 1e-20 and [2*d for d in deg] == [2, 8, 18, 32], f"max err {mp.nstr(max(errs), 3)}")

# F2 ---------------------------------------------------------------- Huygens
def kernel(t, th, eps, freq):
    n = np.arange(1, 4000, dtype=float)
    w = freq(n)
    return np.sum(np.sin(w*t)/w*n*np.sin(n*th)*np.exp(-eps*n*n))/(2*np.pi**2*np.sin(th))

conf = lambda n: n
bare = lambda n: np.sqrt(np.maximum(n*n - 1, 1e-30))
t0, th0 = 1.4, 0.5                     # inside the cone, away from it
offB = [abs(kernel(t0, th0, e, conf)) for e in (1e-3, 1e-4, 1e-5)]
offD = [abs(kernel(t0, th0, e, bare)) for e in (1e-3, 1e-4, 1e-5)]
gate("F2 D_0's kernel vanishes off the cone (below 1e-6 at every regulator); -Delta's keeps a tail",
     max(offB) < 1e-6 and min(offD) > 1e-2,
     f"D_0: {max(offB):.1e}; -Delta: {min(offD):.3f}")

# F3 ---------------------------------------------------------------- the 16 as Lambda(C^3 + C)
states = []
for p in range(4):
    for S in combinations(range(3), p):
        for q in (0, 1):
            states.append((p, q, S))
Q = lambda p, q: Fr(q) - Fr(p, 3)
BL = lambda p: 1 - Fr(2*p, 3)
ks = sorted((Q(p, q), BL(p), p) for p, q, S in states)
# Standard Model, one generation, left-handed Weyl fields: (Q, B - L, colour class) with colour class 1 = triplet,
# 2 = anti-triplet, 0/3 = singlet (labelled by p to compare)
sm = ([(Fr(-1, 3), Fr(1, 3), 1)]*3 + [(Fr(2, 3), Fr(1, 3), 1)]*3            # d, u
      + [(Fr(-2, 3), Fr(-1, 3), 2)]*3 + [(Fr(1, 3), Fr(-1, 3), 2)]*3         # u^c, d^c
      + [(Fr(-1), Fr(-1), 3), (Fr(0), Fr(-1), 3)]                           # e, nu
      + [(Fr(0), Fr(1), 0), (Fr(1), Fr(1), 0)])                             # nu^c, e^c
hodge = all(Q(3 - p, 1 - q) == -Q(p, q) and BL(3 - p) == -BL(p) for p, q, S in states)
# colour: weights of Lambda^2 C^3 are minus the weights of C^3 (det trivial for SU(3))
al = np.array([0.31, -0.77, 0.46])                                            # a traceless diagonal element
w1 = sorted(al); w2 = sorted(al[i] + al[j] for i, j in combinations(range(3), 2))
anti = np.allclose(sorted(-al), w2)
T3 = lambda q: Fr(q) - Fr(1, 2)
Y = [Q(p, q) - (T3(q) if p % 2 else 0) for p, q, S in states]
gate("F3 Lambda(C^3 + C) is one generation: Q = q - p/3, B - L = 1 - 2p/3; Hodge negates both; Lambda^2 C^3 = anti-triplet;"
     " sum Y = sum Y^3 = 0",
     len(states) == 16 and ks == sorted(sm) and hodge and anti and sum(Y) == 0 and sum(y**3 for y in Y) == 0,
     f"16 states, sum Y = {sum(Y)}, sum Y^3 = {sum(y**3 for y in Y)}")

print("OVERALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
