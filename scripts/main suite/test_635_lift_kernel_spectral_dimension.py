"""test_635 -- the spectral dimension of the lift's kernel on the stack is 2 at short scales.

Derivation §96. From Fable's exploration of 11-12 November (rh/, x10 B, x15 G), rewritten.
Claims registered before the run:
 P1. The lift's own kernel on the cylinder R x S^3 is fourth order (Prop 4a.2d: (w^2 + (n-1)^2)(w^2 + (n+1)^2) at
     level n, degeneracy n^2). Its return probability P(s) = sum_n n^2 int dw/pi exp(-s symbol) gives
     d_s = -2 dln P/dln s = 2 (to 0.05) at s = 1e-6 and 1e-7.
 P2. Control: the second-order stage operator on one walled leaf (levels n^2, degeneracy n^2, n <= 400) gives
     d_s = 3 above the wall's scale and 0 below it, with no plateau at 2. The 2 belongs to the fourth-order kernel.
"""
import math
import numpy as np

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


def retprob(s):
    nmax = int(8*s**-0.25) + 5
    n = np.arange(1, nmax + 1, dtype=float)[:, None]
    w = np.linspace(0, 8*s**-0.25, 4001)[None, :]
    f = n**2*np.exp(-s*(w**2 + (n - 1)**2)*(w**2 + (n + 1)**2))
    return float(np.trapezoid(f.sum(axis=0), w[0])/math.pi)


d1 = -2*math.log(retprob(2e-6)/retprob(1e-6))/math.log(2)
d2 = -2*math.log(retprob(2e-7)/retprob(1e-7))/math.log(2)
print(f"      fourth-order kernel: d_s = {d1:.3f} at 1e-6, {d2:.3f} at 1e-7")
gate("P1 the lift's fourth-order kernel has spectral dimension 2", abs(d1 - 2) < 0.05 and abs(d2 - 2) < 0.05)

N = 400
k = np.arange(1, N + 1, dtype=float)


def ds(s):
    P = np.sum(k*k*np.exp(-s*k*k))
    return 2*s*np.sum(k**4*np.exp(-s*k*k))/P


vals = [ds(10**(e/10)) for e in range(-90, -9)]
near2 = [abs(v - 2) < 0.1 for v in vals]
run = max((sum(1 for _ in g) for key, g in __import__('itertools').groupby(near2) if key), default=0)
gate("P2 control: the stage operator gives 3 above the wall, 0 below, no plateau at 2",
     abs(ds(100/N**2) - 3) < 0.05 and ds(0.001/N**2) < 0.01 and run < 10)
print("\nALL PASS" if ok else "\nSOME FAIL")
raise SystemExit(0 if ok else 1)
