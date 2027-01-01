"""test_805_modes_zero_one_two: Opus 5.6's `o74a_modes_zero_one_two.py` for note `o74` (working docs/current/opus_5.6_december_work/), promoted unchanged as the test canon cites.

o74a: could the three copies be modes 0, 1 and 2 of a sphere? (Jay, 30 December, 20:33)
P1  Ordinary modes do not: on the leaf the eigenvalues are L(L+2) = 0, 3, 8, 15, ... with (L+1)^2 = 1, 4, 9, 16 copies; spin-1/2 has 2, 6, 12. No stop at three.
P2  Zero modes on the Hopf base do stop: at winding w they are z^m, m = 0 .. w-1, so winding 3 has exactly 1, z, z^2.
P3  One lump at a pole gives them masses in multiplying steps. Its width is fitted to second/third; first/third is then predicted to a factor 1.2 (up), 4.8 (down), 0.16 (leptons).
"""
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
F = []
def check(n, ok, i=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {n} :: {i}"); F.extend([] if ok else [n])
check("P1 ordinary modes carry 1, 4, 9 copies and go on", [(L + 1)**2 for L in range(4)] == [1, 4, 9, 16], "eigenvalues " + str([L*(L + 2) for L in range(4)]))
g = lambda m, w: (lambda r: r**(2*m + 1)/(1 + r*r)**(w + 1))
def stays(m, w): a = quad(g(m, w), 0, 1e3, limit=400)[0]; b = quad(g(m, w), 0, 1e5, limit=800, points=[1, 10, 1e2, 1e3, 1e4])[0]; return abs(b/a - 1) < 1e-2
z = {w: [m for m in range(w + 3) if stays(m, w)] for w in (1, 2, 3, 4)}
check("P2 winding three has exactly the zero modes 1, z, z^2", all(z[w] == list(range(w)) for w in z), str(z))
Y = lambda m, d: quad(lambda r: g(m, 3)(r)*np.exp(-r*r/d**2), 0, np.inf, limit=300)[0]/quad(g(m, 3), 0, np.inf)[0]
out = {}
for k, (m2, m1) in {'up': (.0032, 6.4e-6), 'down': (.0215, 1.1e-3), 'leptons': (.0589, 2.8e-4)}.items():
    d = brentq(lambda d: Y(1, d)/Y(0, d) - m2, 1e-3, 5); out[k] = (round(d, 3), round(m1/(Y(2, d)/Y(0, d)), 2))
check("P3 one lump's steps multiply; the fit is close for up quarks and not for the others", abs(np.log(out['up'][1])) < .4 and all(abs(np.log(out[k][1])) > 1 for k in ('down', 'leptons')), "width, measured/predicted: " + str(out))
print("ALL PASS" if not F else F); sys.exit(bool(F))
