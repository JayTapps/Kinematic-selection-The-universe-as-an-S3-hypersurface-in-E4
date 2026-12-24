#!/usr/bin/env python3
"""test_706 -- the infalling Kerr leaf toward a = M on a curved base: the twisted block and the pointwise floor.

Derivation Remark 32.10 (a lead), ledger row 80. From AI Studio's Exploration 5 of 24 December 2026 (in
working docs/current/ai_studio_audit_24dec26/), every identity recomputed here. What is checked is the algebra; the
base it needs (the (r, theta) metric less dR^2 flat) is the step left, and the script says so.

Setting: Proposition 112.1's shear form of Doran's leaf, h = (e1 - beta e3)^2 + e2^2 + e3^2, in the flat oblate
coframe e1 = sqrt(Sigma/(r^2 + a^2)) dr, e2 = sqrt(Sigma) dtheta, e3 = sqrt(r^2 + a^2) sin(theta) dphi, with
beta = a sin(theta) sqrt(2 M r)/sqrt((r^2 + a^2) Sigma).

Claims registered before the run:
 D1 (exact) beta*e1 / (e3/dphi) = a sqrt(2 M r) (r^2 + a^2)^(-3/2) dr, independent of theta, so
    dphi_hat = dphi - (1/2) a sqrt(2 M r) (r^2 + a^2)^(-3/2) dr is a coordinate and e3 = e3_hat + (beta/2) e1.
 D2 (exact) in (e1, e3_hat) the block is H(beta) = [[1 - 3b^2/4 + b^4/4, b(b^2 - 1)/2], [b(b^2 - 1)/2, 1 + b^2]],
    det H = 1, unsheared at beta = 1 where H = diag(1/2, 2).
 D3 (exact) Smarr's horizon at a = M: (R'_Smarr)^2/Sigma_+ = 16 cos^2/(1 + cos^2)^4, largest 27/16 at cos^2 = 1/3, so
    c^2 = 16/27 is the largest azimuthal scale whose meridian fits.
 D4 (exact) with base diag(x, c^2 (1 + u)) on the block, u = beta^2, the rank-one deficit has
    x_max = H11 - H12^2/((1 - c^2)(1 + u)) and D(u) = c^2 (1 + u) x_max = (16/27)(1 - (4/11) u (1 - u)^2) > 0;
    the stretch 1/D is largest at u = 1/3: 8019/4496, slope sqrt(3523/4496) = 0.8852 < 1.
 D5 (exact) at the horizon's equator (u = 1) the stretch is 27/16 and the deficit is purely azimuthal.
 C1 (control) over the flat base (Proposition 32.8) the slope at a = M on the equator is 1, the ceiling.
 NOTE the base itself is not built here: matching theta and the lower direction exactly needs the (r, theta) metric
    x_max Sigma/(r^2 + a^2) dr^2 + Sigma dtheta^2 - dR^2 to be flat, one more equation (Remark 32.10).

Exits 0 if every check passes, 1 otherwise. Runs in a few seconds.
"""
import sys
import sympy as sp

ok = True


def gate(name, cond, info=""):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{info}]" if info else ""), flush=True)


r, a, M, th = sp.symbols('r a M theta', positive=True)
Sig = r**2 + a**2*sp.cos(th)**2
beta = a*sp.sin(th)*sp.sqrt(2*M*r)/sp.sqrt((r**2 + a**2)*Sig)
e1 = sp.sqrt(Sig/(r**2 + a**2))                     # coefficient of dr
e3 = sp.sqrt(r**2 + a**2)*sp.sin(th)                # coefficient of dphi
ratio = sp.simplify(beta*e1/e3)
gate("D1 beta e1/(e3/dphi) = a sqrt(2Mr)(r^2+a^2)^(-3/2), independent of theta",
     sp.simplify(ratio - a*sp.sqrt(2*M*r)/(r**2 + a**2)**sp.Rational(3, 2)) == 0 and sp.diff(ratio, th) == 0, str(ratio))

b = sp.symbols('b', real=True)
# h = (e1 - b e3)^2 + e3^2 with e3 = E + (b/2) e1: coefficients in (e1, E)
E1, E3 = sp.symbols('E1 E3')
e3x = E3 + b/2*E1
hq = sp.expand((E1 - b*e3x)**2 + e3x**2)
H = sp.Matrix([[hq.coeff(E1, 2), hq.coeff(E1, 1).coeff(E3, 1)/2], [hq.coeff(E1, 1).coeff(E3, 1)/2, hq.coeff(E3, 2)]])
Ht = sp.Matrix([[1 - sp.Rational(3, 4)*b**2 + b**4/4, b*(b**2 - 1)/2], [b*(b**2 - 1)/2, 1 + b**2]])
gate("D2 H(beta) as stated, det 1, diag(1/2, 2) at beta = 1",
     sp.simplify(H - Ht) == sp.zeros(2, 2) and sp.simplify(H.det()) == 1
     and H.subs(b, 1) == sp.Matrix([[sp.Rational(1, 2), 0], [0, 2]]))

C = sp.symbols('C', positive=True)        # cos(theta)
Rs = 2*M*sp.sqrt(1 - C**2)/sp.sqrt(1 + C**2)
dR_dth = sp.diff(Rs, C)*(-sp.sqrt(1 - C**2))                  # dR/dtheta = dR/dC * dC/dtheta
q = sp.simplify(dR_dth**2/(M**2*(1 + C**2)))
y = sp.symbols('y', positive=True)
qy = sp.simplify(q.subs(C, sp.sqrt(y)))
crit = sp.solve(sp.diff(qy, y), y)
gate("D3 (R'_Smarr)^2/Sigma_+ = 16 cos^2/(1+cos^2)^4, largest 27/16 at cos^2 = 1/3",
     sp.simplify(qy - 16*y/(1 + y)**4) == 0 and crit == [sp.Rational(1, 3)] and qy.subs(y, sp.Rational(1, 3)) == sp.Rational(27, 16))

u = sp.symbols('u', nonnegative=True)
c2 = sp.Rational(16, 27)
Hu = Ht.subs(b, sp.sqrt(u))
xmax = sp.simplify(Hu[0, 0] - Hu[0, 1]**2/((1 - c2)*(1 + u)))
D = sp.simplify(c2*(1 + u)*xmax)
Dmin = D.subs(u, sp.Rational(1, 3))
lam = 1/Dmin
gate("D4 D(u) = (16/27)(1 - 4u(1-u)^2/11); stretch at most 8019/4496, slope 0.8852",
     sp.simplify(D - c2*(1 - sp.Rational(4, 11)*u*(1 - u)**2)) == 0 and lam == sp.Rational(8019, 4496)
     and abs(float(sp.sqrt(lam - 1)) - 0.8852) < 1e-4 and all(float(D.subs(u, v/100)) >= float(Dmin) - 1e-15 for v in range(101)),
     f"slope {float(sp.sqrt(lam - 1)):.4f}")

defect = Hu.subs(u, 1) - sp.diag(xmax.subs(u, 1), c2*2)
gate("D5 at the equator (u = 1) the stretch is 27/16 and the deficit is azimuthal",
     1/D.subs(u, 1) == sp.Rational(27, 16) and defect[0, 0] == 0 and defect[0, 1] == 0 and defect[1, 1] > 0)

# C1: Proposition 32.8's flat-base slope a/r_+ at a = M, r_+ = M
gate("C1 control: over the flat base the slope at a = M is a/r_+ = 1", sp.simplify((a/(M + sp.sqrt(M**2 - a**2))).subs(a, M)) == 1)

print("NOTE  the base needs the (r, theta) metric less dR^2 to be flat; that step is open (Remark 32.10)")
print("OVERALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
