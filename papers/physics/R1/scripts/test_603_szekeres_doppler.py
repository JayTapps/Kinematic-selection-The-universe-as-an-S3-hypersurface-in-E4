#!/usr/bin/env python3
"""
test_603 -- SZEKERES'S E IS A DOPPLER FACTOR: EACH QUASI-SPHERICAL SHELL IS AN OBSERVER OF AN AUXILIARY MINKOWSKI
            SPACE, ITS ANGULAR METRIC IS THAT OBSERVER'S CELESTIAL SPHERE, E'/E IS THE DOPPLER DIPOLE OF THE BOOST FROM
            SHELL TO SHELL, AND NO SHELL CROSSING IS A RAPIDITY BOUND

For R1 (the note on quasi-spherical Szekeres shells), Propositions 1-2, Corollary 3 and Remarks 4-5.

Conventions. Szekeres's quasi-spherical function E = ((p - P)^2 + (q - Q)^2 + S^2)/(2S), S > 0, direction cosines
n = ((p - P)/E, (q - Q)/E, 1 - S/E), chart drift W = (P', Q', S')/S (' = d/dr). Light-cone vectors as in MA Prop 7.6:
V = (1/2S)(1, -P, -Q, P^2 + Q^2 + S^2), N = (1, -p, -q, p^2 + q^2), Q(X) = 4(X0 X3 - X1^2 - X2^2), B its polarisation
(B(X, X) = Q(X)). Minkowski components of a light-cone vector: T = X0 + X3, (X^1, X^2, X^3) = (2 X1, 2 X2, X0 - X3), so
Q = T^2 - |X|^2 and B(X, Y) = T_X T_Y - X_X . X_Y. Hermitian form: X <-> [[X0, X1 + i X2], [X1 - i X2, X3]],
det = Q/4; SL(2, C) acts by A M A^dagger. This Minkowski space is auxiliary (the light-cone model of each shell's S^2).
All arithmetic is exact symbolic.

PRE-REGISTERED:
  P1 [M] (background) For every P, Q, S the metric (dp^2 + dq^2)/E^2 has Gauss curvature +1; at P = Q = 0, S = 1 it is
     the standard stereographic unit sphere 4(dp^2 + dq^2)/(1 + p^2 + q^2)^2.
  P2 [M] (light-cone model, re-gated from MA Prop 7.6) Q(V) = 1, Q(N) = 0, E = B(V, N)/2, and
     -Q(dV) = (dP^2 + dQ^2 + dS^2)/S^2.
  P3 [M] (Proposition 1(i), Doppler) With gamma = T_V and v = X_V/T_V: |v| < 1, and E/E0 = gamma (1 - v . k),
     where E0 = B(V_ref, N)/2 = (1 + p^2 + q^2)/2, V_ref = V(0, 0, 1) = Minkowski (1, 0, 0, 0), and k = X_N/T_N is the
     unit propagation direction of N in the reference frame.
  P4 [M] (Proposition 1(ii)-(iii), aberration) A = [[sqrt S, 0], [conj(c)/sqrt S, 1/sqrt S]], c = P + iQ, has det 1 and
     maps V to V_ref (A M_V A^dagger = I/2) and N(p, q) to S N(u, v), (u, v) = ((p - P)/S, (q - Q)/S). In that frame
     (V's rest frame) N propagates along k' = X_N(u,v)/T_N(u,v), and the direction cosines satisfy n = -k': n is the
     direction on V's celestial sphere at which the photon is seen. The shell metric (dp^2 + dq^2)/E^2 equals
     4(du^2 + dv^2)/(1 + u^2 + v^2)^2 (V's own celestial sphere) and equals (E0/E)^2 times the reference sky metric
     4(dp^2 + dq^2)/(1 + p^2 + q^2)^2 (solid angles scale as the inverse square of the Doppler factor).
  P5 [M] (Proposition 2, the dipole) For a curve (P, Q, S)(r): E'/E = -W . n (re-gated, MA Lemma 7.3); the Lorentz
     map A(r) sends V'(r) to Minkowski (0, -W): the velocity of shell r + dr relative to shell r, in shell r's rest frame
     with the axes of P4, is -W dr. Its rapidity rate is |W| = sqrt(-Q(V')), and for the explicit curve P = Q = 0,
     S = e^(w r), the rapidity between shells r1 < r2 is w (r2 - r1) exactly (cosh eta = B(V1, V2)).
  P6 [M] (Corollary 3) H := Phi' - Phi E'/E = Phi' + Phi W . n has minimum over the sphere Phi' - Phi |W|, attained at
     n = -W/|W|; so H > 0 in every direction iff Phi' > Phi |W|, i.e. d(eta)/d(ln Phi) < 1. Example: Phi = r,
     S = e^(w r): H = 1 + w r n3 > 0 for all n iff w r < 1. Control: W = 0 (Lemaitre-Tolman) gives E' = 0 and H = Phi'.
  P7 [M] (Remark 4, relabelling) For A = [[1, 1], [i, 1 + i]] (det 1) and the Moebius map z' = ((1 - i) z + i)/(1 - z)
     it induces on the labels z = p + iq: A M_N(z) A^dagger = |1 - z|^2 M_N(z'), and for every (P, Q, S),
     |dz'/dz|^2 / E(V; z')^2 = 1 / E(V^; z)^2 (checked as |1 - z|^2 E(V; z') = E(V^; z), both sides positive)
     with V^ = A^-1 M_V A^-dagger, which is again of the form V(P^, Q^, S^) with
     S^ > 0: relabelling the sky is a change of reference observer, and it leaves every shell metric unchanged.

Re-posed checks (first run, 2 November 2026): three checks failed for reasons in the script, not the mathematics.
  P3, P4: the helper z0 compared a sympy Matrix with 0, which is always False; it now tests every entry.
  P5: the functions P(r), Q(r), S(r) were undeclared, so sympy kept conjugate(P(r)) and conjugate(sqrt(S(r))) in the
      Hermitian action; they are now declared real (P, Q) and positive (S). No claim changed.
  P7 was added after P1-P6 ran, and registered here before its own run.
"""
import sys
import time
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def z0(e):
    if isinstance(e, sp.MatrixBase):
        return all(z0(x) for x in e)
    return sp.simplify(sp.expand(e)) == 0


p, q, u, v = sp.symbols("p q u v", real=True)
P, Q = sp.symbols("P Q", real=True)
S = sp.Symbol("S", positive=True)
E = ((p - P) ** 2 + (q - Q) ** 2 + S ** 2) / (2 * S)


def lc_V(P_, Q_, S_):
    return sp.Matrix([1, -P_, -Q_, P_ ** 2 + Q_ ** 2 + S_ ** 2]) / (2 * S_)


def lc_N(p_, q_):
    return sp.Matrix([1, -p_, -q_, p_ ** 2 + q_ ** 2])


def Qf(X):
    return 4 * (X[0] * X[3] - X[1] ** 2 - X[2] ** 2)


def Bf(X, Y):
    return sp.expand((Qf(X + Y) - Qf(X) - Qf(Y)) / 2)


def mink(X):
    return sp.Matrix([X[0] + X[3], 2 * X[1], 2 * X[2], X[0] - X[3]])


def herm(X):
    return sp.Matrix([[X[0], X[1] + sp.I * X[2]], [X[1] - sp.I * X[2], X[3]]])


def unherm(M):
    return sp.Matrix([M[0, 0], sp.re(M[0, 1]), sp.im(M[0, 1]), M[1, 1]]).applyfunc(sp.simplify)


def gauss_curv_conformal(f, x, y):
    """Gauss curvature of f^2 (dx^2 + dy^2): K = -(1/f^2) Laplacian(ln f)."""
    return sp.simplify(-(sp.diff(sp.log(f), x, 2) + sp.diff(sp.log(f), y, 2)) / f ** 2)


# ------------------------------------------------------------------------------------------------- P1 background
print("P1  [M] background: (dp^2 + dq^2)/E^2 is a unit sphere")
K1 = gauss_curv_conformal(1 / E, p, q)
E00 = E.subs({P: 0, Q: 0, S: 1})
ok_ctrl = sp.simplify(1 / E00 ** 2 - 4 / (1 + p ** 2 + q ** 2) ** 2) == 0
check("Gauss curvature 1 for all (P, Q, S); control: standard stereographic sphere", sp.simplify(K1 - 1) == 0 and ok_ctrl)

# ------------------------------------------------------------------------------------------------- P2 light-cone model
print("P2  [M] the light-cone model (MA Prop 7.6)")
V = lc_V(P, Q, S)
N = lc_N(p, q)
dP, dQ, dS = sp.symbols("dP dQ dS", real=True)
dV = sum((sp.diff(V, s_) * d_ for s_, d_ in ((P, dP), (Q, dQ), (S, dS))), sp.zeros(4, 1))
ok2 = (sp.simplify(Qf(V) - 1) == 0 and sp.simplify(Qf(N)) == 0 and z0(Bf(V, N) / 2 - E)
       and z0(-Qf(dV) - (dP ** 2 + dQ ** 2 + dS ** 2) / S ** 2))
ok2 &= z0(Bf(V, N) - (mink(V)[0] * mink(N)[0] - sum(mink(V)[i] * mink(N)[i] for i in (1, 2, 3))))
check("Q(V) = 1, Q(N) = 0, E = B(V, N)/2, -Q(dV) = hyperbolic metric; Minkowski form of B", ok2)

# ------------------------------------------------------------------------------------------------- P3 Doppler
print("P3  [M] E/E0 is the Doppler factor gamma (1 - v.k)")
mV, mN = mink(V), mink(N)
gam = mV[0]
vv = sp.Matrix([mV[1], mV[2], mV[3]]) / gam
kk = sp.Matrix([mN[1], mN[2], mN[3]]) / mN[0]
E0 = sp.Rational(1, 2) * Bf(lc_V(0, 0, 1), N)
ok3 = (z0(E0 - (1 + p ** 2 + q ** 2) / 2) and z0(sp.Matrix(mink(lc_V(0, 0, 1))) - sp.Matrix([1, 0, 0, 0]))
       and z0(kk.dot(kk) - 1) and z0(E / E0 - gam * (1 - vv.dot(kk))))
ok3 &= z0((1 - vv.dot(vv)) - 1 / gam ** 2)        # |v| < 1: 1 - |v|^2 = 1/gamma^2 > 0
check("|v| < 1 (1 - v^2 = 1/gamma^2); E0 = (1 + p^2 + q^2)/2; E/E0 = gamma (1 - v.k)", ok3)

# ------------------------------------------------------------------------------------------------- P4 aberration
print("P4  [M] V's rest frame: aberration, the sky direction, the celestial sphere")
c = P + sp.I * Q
A = sp.Matrix([[sp.sqrt(S), 0], [sp.conjugate(c) / sp.sqrt(S), 1 / sp.sqrt(S)]])
Ad = A.H
ok_det = sp.simplify(A.det() - 1) == 0
ok_V = sp.simplify(A * herm(V) * Ad - sp.eye(2) / 2) == sp.zeros(2)
uu, vv_ = (p - P) / S, (q - Q) / S
ok_N = sp.simplify(A * herm(N) * Ad - S * herm(lc_N(uu, vv_))) == sp.zeros(2)
mNu = mink(lc_N(uu, vv_))
kprime = sp.Matrix([mNu[1], mNu[2], mNu[3]]) / mNu[0]
nhat = sp.Matrix([(p - P) / E, (q - Q) / E, 1 - S / E])
ok_n = z0(nhat + kprime) and z0(nhat.dot(nhat) - 1)
# shell metric in V's sky coordinates (u, v): p = P + S u, q = Q + S v
Euv = E.subs({p: P + S * u, q: Q + S * v})
ok_cs = sp.simplify((S ** 2 / Euv ** 2) - 4 / (1 + u ** 2 + v ** 2) ** 2) == 0
ok_sa = sp.simplify(1 / E ** 2 - (E0 / E) ** 2 * 4 / (1 + p ** 2 + q ** 2) ** 2) == 0
check("A in SL(2,C) maps V to the reference observer and N(p,q) to S N(u,v)", ok_det and ok_V and ok_N)
check("n = -k': the direction cosines are the sky direction seen by V", ok_n)
check("shell metric = V's celestial sphere in (u,v) = (E0/E)^2 x reference sky metric", ok_cs and ok_sa)

# ------------------------------------------------------------------------------------------------- P5 the dipole
print("P5  [M] E'/E is the Doppler dipole of the boost from shell to shell")
r = sp.Symbol("r", real=True)
Pf, Qf_ = sp.Function("P", real=True)(r), sp.Function("Q", real=True)(r)
Sf = sp.Function("S", positive=True)(r)
subsf = {P: Pf, Q: Qf_, S: Sf}
Er = E.subs(subsf)
Wv = sp.Matrix([sp.diff(Pf, r), sp.diff(Qf_, r), sp.diff(Sf, r)]) / Sf
nr = nhat.subs(subsf)
ok_dip = z0(sp.diff(Er, r) / Er + Wv.dot(nr))
Vr = lc_V(Pf, Qf_, Sf)
Vp = sp.diff(Vr, r)
Ar = A.subs(subsf)
Ard = sp.Matrix([[sp.conjugate(Ar[j, i]) for j in range(2)] for i in range(2)])
img = Ar * herm(Vp) * Ard
img = img.applyfunc(lambda e: sp.simplify(sp.expand(e)))
Vimg = sp.Matrix([img[0, 0], sp.simplify((img[0, 1] + img[1, 0]) / 2), sp.simplify((img[0, 1] - img[1, 0]) / (2 * sp.I)),
                  img[1, 1]])
mimg = mink(Vimg).applyfunc(sp.simplify)
ok_boost = z0(mimg[0]) and all(z0(mimg[i + 1] + Wv[i]) for i in range(3))
ok_rap = z0(-Qf(Vp) - Wv.dot(Wv))
w = sp.Symbol("w", positive=True)
r1, r2 = sp.symbols("r1 r2", real=True)
V1, V2 = lc_V(0, 0, sp.exp(w * r1)), lc_V(0, 0, sp.exp(w * r2))
ok_eta = sp.simplify(Bf(V1, V2) - sp.cosh(w * (r2 - r1)).rewrite(sp.exp)) == 0
check("E'/E = -W.n for an arbitrary curve (P, Q, S)(r)", ok_dip)
check("A(r) V'(r) = Minkowski (0, -W): relative velocity -W dr in shell r's frame", ok_boost, f"image = {list(mimg)}")
check("rapidity rate |W| = sqrt(-Q(V')); S = e^(wr): cosh eta = B(V1, V2) = cosh w(r2 - r1)", ok_rap and ok_eta)

# ------------------------------------------------------------------------------------------------- P6 no crossing
print("P6  [M] no shell crossing as a rapidity bound")
Phi = sp.Function("Phi")(r)
Hr = sp.diff(Phi, r) - Phi * sp.diff(Er, r) / Er
ok_H = z0(Hr - (sp.diff(Phi, r) + Phi * Wv.dot(nr)))
# minimum over the unit sphere of W.n is -|W| at n = -W/|W| (Cauchy-Schwarz; checked on a generic numeric W)
Wn = sp.Matrix([sp.Rational(3, 7), sp.Rational(-2, 5), sp.Rational(6, 11)])
th, ph = sp.symbols("theta phi", real=True)
nn = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
f = Wn.dot(nn)
nmin = -Wn / sp.sqrt(Wn.dot(Wn))
ok_min = sp.simplify(Wn.dot(nmin) + sp.sqrt(Wn.dot(Wn))) == 0
ok_min &= sp.simplify(sp.sqrt(Wn.dot(Wn)) ** 2 - (f ** 2 + (sp.diff(f, th)) ** 2 + (sp.diff(f, ph) / sp.sin(th)) ** 2)) == 0
# example Phi = r, S = e^(wr)
Hex = Hr.subs({Phi: r}).doit().subs({Pf: 0, Qf_: 0, Sf: sp.exp(w * r)}).doit()
n3 = nr[2].subs({Pf: 0, Qf_: 0, Sf: sp.exp(w * r)}).doit()
ok_ex = z0(Hex - (1 + w * r * n3))
# control: W = 0
Hc = Hr.subs({Pf: P, Qf_: Q, Sf: S}).doit()
ok_ctrl = z0(Hc - sp.diff(Phi, r))
check("H = Phi' + Phi W.n; min over the sphere is Phi' - Phi|W| at n = -W/|W|", ok_H and ok_min)
check("example Phi = r, S = e^(wr): H = 1 + w r n3; control W = 0: H = Phi'", ok_ex and ok_ctrl)

# ------------------------------------------------------------------------------------------------- P7 relabelling
print("P7  [M] a Moebius relabelling of the sky is a change of reference observer")


def ratz(e):
    """Exact zero test for rational functions of real symbols, after splitting complex parts."""
    e = sp.expand_complex(sp.expand(e))
    return sp.cancel(sp.together(sp.re(e))) == 0 and sp.cancel(sp.together(sp.im(e))) == 0


A7 = sp.Matrix([[1, 1], [sp.I, 1 + sp.I]])
ok_d7 = sp.expand(A7.det()) == 1
den = (1 - p) ** 2 + q ** 2                                  # |1 - z|^2
numz = sp.expand(((1 - sp.I) * (p + sp.I * q) + sp.I) * (1 - p + sp.I * q))   # z' = numz / den
pp_, qq_ = sp.re(numz) / den, sp.im(numz) / den
lhsN = A7 * herm(N) * A7.H
ok_N7 = all(ratz(x) for x in (lhsN - den * herm(lc_N(pp_, qq_))))
Ainv = A7.inv()
Mhat = Ainv * herm(V) * Ainv.H
Vh = sp.Matrix([sp.re(sp.expand_complex(Mhat[0, 0])), sp.re(sp.expand_complex(Mhat[0, 1])),
                sp.im(sp.expand_complex(Mhat[0, 1])), sp.re(sp.expand_complex(Mhat[1, 1]))]).applyfunc(sp.cancel)
Sh = sp.cancel(1 / (2 * Vh[0]))
Ph, Qh = sp.cancel(-Vh[1] * 2 * Sh), sp.cancel(-Vh[2] * 2 * Sh)
ok_form = all(sp.cancel(x) == 0 for x in (Vh - lc_V(Ph, Qh, Sh))) and sp.cancel(Qf(Vh) - 1) == 0
# |dz'/dz|^2 with z' = ((1 - i) z + i)/(1 - z): dz'/dz = 1/(1 - z)^2, so |dz'/dz|^2 = 1/den^2
dzdz = sp.diff(((1 - sp.I) * sp.Symbol("Z") + sp.I) / (1 - sp.Symbol("Z")), sp.Symbol("Z"))
ok_jac = sp.simplify(dzdz - 1 / (1 - sp.Symbol("Z")) ** 2) == 0
Ezp = sp.cancel(E.subs({p: pp_, q: qq_}, simultaneous=True))
Ehat = ((p - Ph) ** 2 + (q - Qh) ** 2 + Sh ** 2) / (2 * Sh)
ok_inv = sp.cancel(den * Ezp - Ehat) == 0           # both positive, so equivalent to the squared statement
ok_pos7 = all(Vh[0].subs({P: Pv, Q: Qv, S: Sv}) > 0 for Pv, Qv, Sv in ((0, 0, 1), (2, -1, sp.Rational(1, 3)), (-3, 5, 7)))
check("A in SL(2,C) induces z' on the labels; A M_N A^dagger = |1 - z|^2 M_N(z')", ok_d7 and ok_N7)
check("V^ = A^-1 V A^-dagger is a shell vector V(P^, Q^, S^) (S^ > 0 sampled); shell metric invariant",
      ok_form and ok_jac and ok_inv and ok_pos7)

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_603: FAILURES:", FAILURES)
    sys.exit(1)
print("test_603: ALL PASS")
