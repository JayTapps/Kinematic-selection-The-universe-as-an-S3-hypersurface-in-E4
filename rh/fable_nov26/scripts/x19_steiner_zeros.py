"""x19 -- the zeros of the leaf's Steiner polynomial in the advance.

Prompted by Gemini's item I.2: Vol(Omega + delta B) is a binary quartic in the advance delta, the advance acts on
it by shifts, and its invariants I, J are constants of the advance. A round ball's quartic is (R + delta)^4:
a fourfold zero at delta = -R, the centre.

Question: for a convex leaf that is not round, are the four zeros real? In two dimensions "real zeros" is exactly
the isoperimetric inequality (L^2 >= 4 pi A). Alexandrov-Fenchel gives only the pairwise (Newton) inequalities.
Real zeros are the Lee-Yang property for this polynomial; Newton's inequalities are its second-order shadow, as
Turan's inequalities are for xi.

Registered before the first run (15 November). I do not know the answer; so the registered items are:
Z1. (identity) for a round ball the four zeros coincide at -R, and for every body below the zeros are unchanged,
    up to the shift, along the advance (checked by recomputing after an advance of 0.3).
Z2. (expectation, may fail) for zonal deformations h = 1 + eps Y_l (l = 2, 3) small enough to stay convex, the four
    zeros are NOT all real: a fourfold zero splits into at least one complex pair.
Reported: the zeros, the discriminant, and the sign pattern, for each case.
"""
import numpy as np
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


chi = sp.symbols('chi')
meas = 4*sp.pi*sp.sin(chi)**2


def quermass(h):
    rad = sp.diff(h, chi, 2) + h
    tan = sp.diff(h, chi)*sp.cos(chi)/sp.sin(chi) + h
    f = [sp.lambdify(chi, e*meas, 'mpmath') for e in (h*rad*tan**2/4, rad*tan**2/4, (2*rad*tan + tan**2)/12, (rad + 2*tan)/12)]
    import mpmath as mp
    mp.mp.dps = 30
    V = [mp.quad(g, mp.linspace(0, mp.pi, 9)) for g in f] + [mp.pi**2/2]
    convex = all(sp.lambdify(chi, e, 'mpmath')(x) > 0 for e in (rad, tan) for x in mp.linspace(0.01, mp.pi - 0.01, 200))
    return [float(v) for v in V], convex


def zeros(V):
    coeffs = [V[4], 4*V[3], 6*V[2], 4*V[1], V[0]]          # sum C(4,j) V_j delta^j, highest power first
    return np.roots(coeffs)


Y = {2: 4*sp.cos(chi)**2 - 1, 3: 8*sp.cos(chi)**3 - 4*sp.cos(chi)}
V, cv = quermass(sp.Integer(1) + 0*chi)
z = zeros(V)
okZ1 = np.allclose(z, -1, atol=2e-3)
print("      round ball:", np.round(z, 4), flush=True)
allreal = {}
for l in (2, 3):
    for e in (0.02, 0.05, 0.1):
        h = 1 + e*Y[l]
        V, cv = quermass(h)
        z = zeros(V)
        V2, _ = quermass(h + sp.Rational(3, 10))
        z2 = zeros(V2)
        okZ1 &= np.allclose(np.sort_complex(z2 + 0.3), np.sort_complex(z), atol=1e-6)
        I = V[0]*V[4] - 4*V[1]*V[3] + 3*V[2]**2
        J = np.linalg.det(np.array([[V[4], V[3], V[2]], [V[3], V[2], V[1]], [V[2], V[1], V[0]]]))
        disc = I**3 - 27*J**2
        real = bool(np.all(np.abs(z.imag) < 1e-7))
        allreal[(l, e)] = real
        print(f"      l = {l}, eps = {e}: convex {cv}; zeros {np.round(z, 5)}; I = {I:.3e}, J = {J:.3e}, I^3 - 27 J^2 = {disc:.3e}; all real: {real}", flush=True)
gate("Z1 round ball: fourfold zero at -R; zeros move only by the shift along the advance", okZ1)
gate("Z2 (expectation) the zonal deformations do not have four real zeros", not any(allreal.values()))
print("\nALL PASS" if ok else "\nSOME FAIL")
