"""test_667 -- the rotation curve reads the static leaf's curvature: rising is convex, falling is a funnel, and every
peak is Proposition 39.6's seam.

Derivation §39.4; ledger row 173. From Gemini's independent-route draft, Part I.8 item 1 (rh/gemini_nov26,
17 November), gated by Fable's x18 I.8 as arithmetic; here the metric, the embedding and the profiles are computed.
G = c = 1. Cold matter (p << rho), so the Newtonian circular speed is v^2 = m(r)/r.

Claims registered before the run:
 P1. For the static spherical leaf g = dr^2/(1 - 2m/r) + r^2 dOmega^2, the intrinsic Einstein tensor gives
     M = -G = diag(Q, P, P) with Q = 2m/r^3 and P = m'/r^2 - m/r^3 (computed from the metric's curvature), and
     R = 2Q + 4P = 4m'/r^2 (Remark 28.4, Proposition 39.6).
 P2. With v^2 = m/r: Q = 2v^2/r^2 and P = (v^2)'/r = 4 pi (rho - rho_bar/3).
 P3. det M = Q P^2. Where v^2 rises, P > 0 and M > 0 (the convex chamber); where it falls, P < 0 and M has signature
     (+, -, -) with det M > 0 (a funnel, as the Flamm exterior); where it is stationary, P = 0 and M has rank one, the
     degenerate locus.
 P4. Every seam of Proposition 39.6 is the peak of its lump's rotation curve: Plummer's v^2 peaks at r = sqrt(2) in
     its scale length, a Gaussian's at r/w = 1.51122..., a uniform ball's at its surface.

[3 December 2026: a fifth check of the first version, on exactly flat curves, was removed (Jay); the four above are
unchanged and were run as written.]

Exits 0 if every check passes, 1 otherwise.
"""
import sys

import mpmath as mp
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


r, th, ph = sp.symbols('r theta phi', positive=True)
m = sp.Function('m')(r)
x = [r, th, ph]
g = sp.diag(1/(1 - 2*m/r), r**2, r**2*sp.sin(th)**2)
gi = g.inv()
n = 3
Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(n))/2
         for c in range(n)] for b in range(n)] for a in range(n)]
Ric = sp.zeros(n)
for b in range(n):
    for c in range(n):
        Ric[b, c] = sp.simplify(sum(sp.diff(Gam[a][b][c], x[a]) - sp.diff(Gam[a][b][a], x[c])
                                    + sum(Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a] for d in range(n))
                                    for a in range(n)))
Rs = sp.simplify(sum(gi[a, b]*Ric[a, b] for a in range(n) for b in range(n)))
Gmix = sp.simplify(gi*Ric - Rs/2*sp.eye(n))          # G^a_b
Mmix = -Gmix
Q = 2*m/r**3
P = sp.diff(m, r)/r**2 - m/r**3
okP1 = (sp.simplify(Mmix[0, 0] - Q) == 0 and sp.simplify(Mmix[1, 1] - P) == 0 and sp.simplify(Mmix[2, 2] - P) == 0
        and all(sp.simplify(Mmix[i, j]) == 0 for i in range(3) for j in range(3) if i != j)
        and sp.simplify(Rs - 4*sp.diff(m, r)/r**2) == 0 and sp.simplify(Rs - (2*Q + 4*P)) == 0)
gate("P1 M = -G = diag(Q, P, P), Q = 2m/r^3, P = m'/r^2 - m/r^3, R = 2Q + 4P = 4m'/r^2 (from the metric)", okP1)

rho = sp.Function('rho')(r)
v2 = m/r
rhobar = m/(sp.Rational(4, 3)*sp.pi*r**3)
okP2 = sp.simplify(Q - 2*v2/r**2) == 0 and sp.simplify(P - sp.diff(v2, r)/r) == 0
okP2 &= sp.simplify((P - 4*sp.pi*(rho - rhobar/3)).subs(sp.Derivative(m, r), 4*sp.pi*r**2*rho)) == 0
gate("P2 Q = 2v^2/r^2, P = (v^2)'/r = 4 pi (rho - rho_bar/3)", okP2)

# P3: signature by the sign of (v^2)'
Qs, Ps = sp.symbols('Q P', real=True)
Mq = sp.diag(Qs, Ps, Ps)
okP3 = sp.simplify(Mq.det() - Qs*Ps**2) == 0
for Pv in (sp.Rational(1, 3), -sp.Rational(1, 3)):
    ev = list(Mq.subs({Qs: 1, Ps: Pv}).eigenvals().keys())
    if Pv > 0:
        okP3 &= all(e > 0 for e in ev)
    else:
        okP3 &= sorted(sp.sign(e) for e in ev) == [-1, 1] and Mq.subs({Qs: 1, Ps: Pv}).det() > 0
okP3 &= Mq.subs({Qs: 1, Ps: 0}).rank() == 1
gate("P3 rising: M > 0; falling: signature (+,-,-), det M > 0; stationary: rank one", okP3)

# P4: seams are the rotation curves' peaks
mp.mp.dps = 30
vpl = lambda rv: rv**2/(rv**2 + 1)**1.5                      # Plummer m(r)/r up to a constant
rpk = mp.findroot(lambda rv: mp.diff(vpl, rv), 1.4)
mgau = lambda rv: mp.sqrt(mp.pi)/2*mp.erf(rv) - rv*mp.exp(-rv**2)   # Gaussian enclosed mass up to a constant
rgk = mp.findroot(lambda rv: mp.diff(lambda t: mgau(t)/t, rv), 1.5)
seam_g = mp.findroot(lambda t: t**3*mp.exp(-t**2) + t/2*mp.exp(-t**2) - mp.sqrt(mp.pi)/4*mp.erf(t), 1.5)
vball = lambda rv: rv**2 if rv < 1 else 1/rv
okP4 = abs(rpk - mp.sqrt(2)) < mp.mpf(10)**-20 and abs(rgk - seam_g) < mp.mpf(10)**-20
okP4 &= abs(seam_g - mp.mpf('1.51122')) < 1e-5 and vball(0.999) < vball(1.0) and vball(1.001) < vball(1.0)
print(f"      Plummer peak {mp.nstr(rpk, 15)} (sqrt 2); Gaussian peak {mp.nstr(rgk, 15)}, seam {mp.nstr(seam_g, 15)}")
gate("P4 each seam of Proposition 39.6 is its lump's rotation-curve peak", okP4)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
