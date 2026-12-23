#!/usr/bin/env python3
"""test_698 (numbered 23 December 2026 when its results went into canon; first written as o05 in working docs/current/opus_5.6_december_work). o05. Can an uneven slip link, and can the link swap a fermion's hands? (Exploration, 23 December 2026; not canon.)

Question (Jay, 23 Dec): is the source of the electron's small mass a corrugation shape, or the slip (GEM)?
Mass is the unique left-right coupling (Prop 4b.2), so a source of mass has to swap hands.

P1  A corrugation is always contractible: f -> s f keeps |grad f| < 1 for 0 <= s <= 1 (one line; checked on a sample).
P2  Any slip has a leaf. In flat E^4 let the threads spiral, X = e^s phi_s(x), phi_s the flow of a tangent field v on
    the unit S^3. Every leaf stays round, the ambient stays flat, and the slip in 40a.6's form is
    A = v/(1 + |v|^2), so |A| <= 1/2. Checked: the metric identity, on a non-homogeneous v.
P3  For the even Hopf field v = W alpha the helicity is 4 pi^2 W^2/(1 + W^2)^2 <= pi^2, a quarter of a unit. It moves
    continuously, so a slip by itself does not link in whole numbers.
P4  Carried by a spin-1/2 field it does: a unit spinor on the leaf is a map S^3 -> S^3, its slip is the pull-back of
    alpha, and the helicity is 4 pi^2 times the degree (Volovik-Mineev; Kuznetsov-Mikhailov). Checked for N = 1, 2, 3.
P5  Gravity's twist over a closed history. For ds^2 = dr^2 + a^2(s1^2 + s2^2) + c^2 s3^2 closing to S^4, the two halves
    of the frame connection carry charges -1 and +1 whatever a and c do (2 chi +- 3 tau with chi = 2, tau = 0), and the
    Dirac index is -tau/8 = 0. The density is not zero locally; the sum is.
P5b Every lump on its own is empty too: a squashed lump in flat space, with trivial topology, carries 0 of each hand,
    where a gauge field's lump carries a whole number. So no gas of gravity lumps can swap hands either.
P6  Up to the reflection leaf the two charges differ by exactly 1 (the ball's Euler number); on the round history they
    are -1/2 and +1/2. A squashed reflection leaf shifts both by the same amount.
P7  A field in one half sees one whole twist (the BPST instanton is that half: Atiyah-Hitchin-Singer), and its cost 8 pi^2/g^2 does not depend on its size: at the wall 314 (weak)
    and 343 (strong), from ledger row 50's couplings.
Reading. No twist of gravity, slip included, swaps hands on balance, so its twists give a chiral fermion no mass. That lets
a mass sit far below the wall: a gravity that swapped hands would put every fermion near it. Eichhorn and Gies
(arXiv:1104.5366) find chiral symmetry intact under metric fluctuations by the renormalization group.
The numbers 40 to 53 (ln of the reach in wall lengths) are not found here.
C1  Control: a history that does not close (a cone tip, a'(0) = 0.8) must NOT give whole charges.
"""
import numpy as np, sympy as sp
from math import pi
ok = []
def check(name, cond, info=""):
    ok.append(bool(cond)); print(("PASS " if cond else "FAIL ") + name + ("  " + info if info else ""))

# P1
rng = np.random.default_rng(1); g = rng.uniform(-1, 1, 1000)*0.999
check("P1 a corrugation shrinks to flat below the wall", all(np.max(abs(s*g)) < 1 for s in np.linspace(0, 1, 11)))

# P2: S^3 in E^4, tangent field v(x) = W(x) * (Hopf field) + U(x) * (another Killing field)
x = sp.symbols('x1:5', real=True); X = sp.Matrix(x)
I = sp.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]); J = sp.Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
v = (sp.Rational(3,10) + x[0]**2)*(I*X) + sp.Rational(1,2)*x[1]*x[2]*(J*X)
worst = 0; amax = 0
for _ in range(200):
    p = rng.normal(size=4); p /= np.linalg.norm(p); vv = np.array(v.subs(dict(zip(x, p))), float).ravel()
    t = rng.normal(size=4); t -= p*(p@t); ds = rng.normal()          # leaf displacement t, advance ds
    flat = np.sum((ds*(p + vv) + t)**2)                               # |dX|^2 / e^{2s}
    n2 = 1 + vv@vv; A = vv/n2; gam = t@t - (vv@t)**2/n2
    worst = max(worst, abs(flat - (n2*(ds + A@t)**2 + gam)), abs(gam + n2*(A@t)**2 - t@t), abs(vv@p)); amax = max(amax, np.linalg.norm(A))
check("P2 flat ambient, round leaf, uneven slip A = v/(1+v^2)", worst < 1e-12 and amax <= 0.5, f"residual {worst:.1e}, max|A| {amax:.3f}")

# P3
W = sp.symbols('W', positive=True); H = 4*sp.pi**2*W**2/(1 + W**2)**2
crit = sp.solve(sp.diff(H, W), W)
check("P3 the even slip's helicity is at most pi^2", crit == [1] and sp.simplify(H.subs(W, 1) - sp.pi**2) == 0)

# P4: chi_N(z1,z2) = (|z1| e^{iN a}, |z2| e^{i b}); z1 = cos t e^{ia}, z2 = sin t e^{ib}; A = -i chi^dag d chi
t, a_, b_ = sp.symbols('t a b', real=True)
for N in (1, 2, 3):
    F1, F2 = sp.cos(t)*sp.exp(sp.I*N*a_), sp.sin(t)*sp.exp(sp.I*b_)
    comp = [sp.simplify(-sp.I*(sp.conjugate(F1)*sp.diff(F1, q) + sp.conjugate(F2)*sp.diff(F2, q))) for q in (t, a_, b_)]
    curl = [sp.diff(comp[2], a_) - sp.diff(comp[1], b_), sp.diff(comp[0], b_) - sp.diff(comp[2], t), sp.diff(comp[1], t) - sp.diff(comp[0], a_)]
    dens = sp.simplify(sum(p*q for p, q in zip(comp, curl)))
    val = sp.integrate(dens, (t, 0, sp.pi/2))*(2*sp.pi)**2
    check(f"P4 spin-1/2 slip links in whole numbers, N = {N}", sp.simplify(abs(val) - 4*sp.pi**2*N) == 0)

# P5, P6: h_i^+- = (q_i +- a_i')/2, charge = change of h1^2 + h2^2 + h3^2 - 2 h1 h2 h3; integrate the density, not the ends
def charges(a, c, r0, r1, n=400001):
    r = np.linspace(r0, r1, n); A, C = a(r), c(r); dA, dC = np.gradient(A, r, edge_order=2), np.gradient(C, r, edge_order=2)
    q12 = C/A; q3 = 2 - C**2/A**2                                     # (a2^2+a3^2-a1^2)/(a2 a3) with a1 = a2 = a, a3 = c
    out = []
    for s in (1, -1):
        h, k = (q12 + s*dA)/2, (q3 + s*dC)/2
        dh, dk = np.gradient(h, r, edge_order=2), np.gradient(k, r, edge_order=2)
        d = 4*h*dh + 2*k*dk - 4*h*k*dh - 2*h**2*dk
        out.append((np.trapezoid(d, r) if hasattr(np, "trapezoid") else np.trapz(d, r), np.max(abs(d))))
    return out
e = 1e-3
shapes = {"round": (np.sin, np.sin), "Hopf-squashed": (np.sin, lambda r: np.sin(r)*(1 + .5*np.sin(r)**2)),
          "lopsided": (lambda r: np.sin(r)*(1 + .3*np.sin(r)**2*np.cos(r)), lambda r: np.sin(r)*(1 - .4*np.sin(r)**4*(1 + .5*np.cos(r))))}
for k, (a, c) in shapes.items():
    (p, dp), (m, dm) = charges(a, c, e, pi - e)
    check(f"P5 {k}: charges -1 and +1, net zero", abs(p + 1) < 1e-4 and abs(m - 1) < 1e-4 and abs(p + m) < 1e-4, f"{p:+.5f} {m:+.5f}, largest local density {dp:.2f}")
bump = lambda r: np.exp(-((r - 3)/.8)**2)
(p, dp), (m, dm) = charges(lambda r: r*(1 + .3*bump(r)), lambda r: r*(1 - .4*bump(r)), e, 12.)
check("P5b a lump in flat space carries 0 of each hand", abs(p) < 1e-4 and abs(m) < 1e-4 and dp > .1, f"{p:+.5f} {m:+.5f}, largest local density {dp:.2f}")
for k in ("round", "Hopf-squashed"):
    (p, _), (m, _) = charges(*shapes[k], e, pi/2)
    check(f"P6 {k}, up to the reflection leaf: the charges differ by 1", abs(m - p - 1) < 1e-4, f"{p:+.5f} {m:+.5f}")
(p, _), (m, _) = charges(np.sin, np.sin, e, pi/2)
check("P6 round history: half a twist of each hand up to the reflection leaf", abs(p + .5) < 1e-4 and abs(m - .5) < 1e-4)
S2, S3 = 8*pi**2*3.974, 8*pi**2*4.344
check("P7 cost of one whole twist at the wall", abs(S2 - 313.8) < .1 and abs(S3 - 343.0) < .1, f"weak {S2:.1f}, strong {S3:.1f}")
(p, _), (m, _) = charges(lambda r: .8*np.sin(r), lambda r: .8*np.sin(r), e, pi - e)
(p1, _), _ = charges(lambda r: .8*np.sin(r)*(1 + .25*np.exp(-(r/.2)**2)), lambda r: .8*np.sin(r)*(1 + .25*np.exp(-(r/.2)**2)), e, pi - e)
check("C1 a history with a cone tip does not give whole charges", abs(p + 1) > .05, f"{p:+.4f}; tip smoothed on one side only {p1:+.4f}")
print(f"{sum(ok)}/{len(ok)} pass")
