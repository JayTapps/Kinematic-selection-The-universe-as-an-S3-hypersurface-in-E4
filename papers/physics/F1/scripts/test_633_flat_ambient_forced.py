"""test_633 -- the flat ambient is forced: only in E^4 is the advance a change of scale.

Derivation §94. From Fable's exploration of 12 November (rh/, x14 A), rewritten here.
Claims registered before the run:
 P1. In a space form of curvature c, under unit normal advance (kappa_i' = -(kappa_i^2 + c), dV' = sigma_1 dV),
     d(sigma_k dV)/dr = [(k+1) sigma_{k+1} - c (4-k) sigma_{k-1}] dV, pointwise, for any principal curvatures.
 P2. Geodesic spheres of S^4, H^4, E^4 (rungs W_k = C(3,k) 2 pi^2 s^(3-k) s'^k, s = sin r, sinh r, r) obey P1.
 P3. The top rung W_3 is constant only for c = 0: elsewhere every rung also feeds the one below.
 P4. (principal curvature) x (intrinsic radius) = cos r, cosh r, 1: concentric leaves are similar only for c = 0.
 P5. With E = W_2/(4 pi G), S = W_1/(4 G), the first-law temperature (dE/dr)/(dS/dr) is 1/(2 pi a) for c = 0;
     on S^4 it is neither cot(r)/2 pi nor 1/(2 pi sin r), and changes sign at tan^2 r = 1/2.
"""
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


k1, k2, k3, c = sp.symbols('kappa1 kappa2 kappa3 c', real=True)
ks = (k1, k2, k3)
sig = {-1: 0, 0: 1, 1: k1 + k2 + k3, 2: k1*k2 + k1*k3 + k2*k3, 3: k1*k2*k3, 4: 0}
allk = True
for k in range(4):
    lhs = sum(sp.diff(sig[k], ki)*(-(ki**2 + c)) for ki in ks) + sig[1]*sig[k]
    rhs = (k + 1)*sig[k + 1] - c*(4 - k)*sig[k - 1]
    allk &= sp.expand(lhs - rhs) == 0
gate("P1 space-form Steiner chain, pointwise, k = 0..3", allk)

r = sp.symbols('r', positive=True)
fam = {1: (sp.sin(r), sp.cos(r)), -1: (sp.sinh(r), sp.cosh(r)), 0: (r, sp.Integer(1))}
W = {cc: [sp.binomial(3, k)*2*sp.pi**2*s**(3 - k)*ds**k for k in range(4)] + [0] for cc, (s, ds) in fam.items()}
okP2 = all(sp.simplify(sp.diff(W[cc][k], r) - ((k + 1)*W[cc][k + 1] - cc*(4 - k)*(W[cc][k - 1] if k else 0))) == 0
           for cc in fam for k in range(4))
gate("P2 geodesic spheres of S^4, H^4 and E^4 obey the chain", okP2)
gate("P3 W_3 constant for c = 0 only",
     sp.diff(W[0][3], r) == 0 and sp.simplify(sp.diff(W[1][3], r)) != 0 and sp.simplify(sp.diff(W[-1][3], r)) != 0)
gate("P4 curvature x intrinsic radius = cos r, cosh r, 1",
     [sp.simplify(ds) for (s, ds) in (fam[1], fam[-1], fam[0])] == [sp.cos(r), sp.cosh(r), 1])
G = sp.symbols('G', positive=True)
T = {cc: sp.simplify(sp.diff(W[cc][2]/(4*sp.pi*G), r)/sp.diff(W[cc][1]/(4*G), r)) for cc in fam}
r0 = sp.atan(1/sp.sqrt(2))
gate("P5 flat: first-law temperature = 1/(2 pi a)", sp.simplify(T[0] - 1/(2*sp.pi*r)) == 0)
gate("P5 S^4: not cot r/2pi, not 1/(2 pi sin r); zero at tan^2 r = 1/2",
     sp.simplify(T[1] - sp.cot(r)/(2*sp.pi)) != 0 and sp.simplify(T[1] - 1/(2*sp.pi*sp.sin(r))) != 0
     and abs(sp.N(T[1].subs(r, r0))) < 1e-12 and sp.N(T[1].subs(r, 0.3)) > 0 > sp.N(T[1].subs(r, 0.8)))
print("      S^4 first-law temperature:", sp.simplify(T[1]))
print("\nALL PASS" if ok else "\nSOME FAIL")
raise SystemExit(0 if ok else 1)
