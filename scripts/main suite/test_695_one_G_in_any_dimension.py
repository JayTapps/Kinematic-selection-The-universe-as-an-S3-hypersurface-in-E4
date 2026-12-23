"""test_695 (numbered 23 December 2026 when its results went into canon; first written as o03 in working docs/current/opus_5.6_december_work). o03: does the leaf's gravity close in any dimension? Working script for NOTE_one_G_in_any_dimension.md (Claude,
Opus 5.6, 22-23 December 2026).

Replace E^4 by E^(d+1) in the postulate and keep every rule: a round leaf S^d(a), advance along the normal, one
corrugation field, the step wall lambda <= (Lambda a)^2, the turn's temperature T = 1/2 pi a, the area law S = W_1/4G, the
first law, zero total energy on a closed leaf. W_k = int sigma_k dV. Put
   A  = (1/16 pi G) int R dV = W_2/8 pi G         the Einstein-Hilbert term per unit advance,
   E, TS, F = E - TS                               the ladder's energy, heat, free energy,
   r(d) = sqrt(pi) Gamma((d+1)/2)/Gamma(d/2)       (M5 Theorem 4.2).
P1 [exact] A : TS = C(d,2) : d (turns : tilts) = (d-1)/2;  TS : F = d-2;  A : F = C(d-1,2) (planes across a direction);
   E : A = 2/(d-2). TE goes as a^(d-3). All the first three are 1 only at d = 3.
P2 [exact] TS : F = d-2 needs only the first law and the scalings: any area coefficient, any T = tau/a.
P3 [exact] TS is the Gibbons-Hawking-York term (1/8 pi G) int H dV times the curvature 1/a, so A = TS says bulk = boundary.
P4 [exact + direct sums] The wall's curvature terms per unit advance, in units of W_2 Lambda^(d-1): Route 2's zero-point sum
   Z = (2d-3)(d+1)/(12 d (d-1)(d-1)! S_d), the count N = 1/(3 (4 pi)^((d+1)/2) Gamma((d+1)/2)); Z/N =
   (2d-3)(d+1) r(d)/(2d(d-1)). Direct mode sums under a smooth wall agree for d = 2..6.
P5 [exact] The entropy per mode in the curvature term is (d+1)/(2(d-1)) nats: one nat only at d = 3, because the weight
   x^((d-3)/2) is flat only there.
P6 [exact] G from the action (A = entropy term) against G from the energy (E = Z): G_act/G_en = (d-2)(2d-3) r(d)/(2d).
   It is 1 at d = 3 and strictly increasing, so at no other d.
P7 [exact + bounds] The answer does not hang on one choice: count in place of entropy, F = A in place of the area law, or the
   area coefficient left free (fixed by zero total energy) each give d = 3 and nothing else.
P8 [exact] The reason for r(3) = 2: r(d) = 1/<|cos theta|> over the directions in the leaf, the sphere S^(d-1); its height
   has density (1-x^2)^((d-3)/2), flat only at d = 3 (Archimedes), so the mean is 1/2.
C1 [control, must differ] ln Z alone as the action gives one G in no dimension: the ratio is 0 at d = 2, 2 at d = 3.
C2 [control, must differ] At d = 4 the ladder's three ratios are 3/2, 2, 3 and G_act/G_en = 2.945.
"""
import sys
import numpy as np
import sympy as sp

ok = True
def gate(name, cond, info=""):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{info}]" if info else ""), flush=True)

pi = sp.pi
a, G, al, tau = sp.symbols('a G alpha tau', positive=True)
Sd = lambda d: 2*pi**sp.Rational(d + 1, 2)/sp.gamma(sp.Rational(d + 1, 2))
W = lambda k, d: sp.binomial(d, k)*Sd(d)*a**(d - k)
r = lambda d: sp.sqrt(pi)*sp.gamma(sp.Rational(d + 1, 2))/sp.gamma(sp.Rational(d, 2))
z0 = lambda e: sp.simplify(e) == 0

# ---- the ladder in dimension d
def ladder(d, coeff, T):
    S = coeff*W(1, d)
    E = sp.integrate(sp.simplify(T*sp.diff(S, a)), a)      # d >= 3: no log, no constant (E -> 0 with a)
    return S, E, sp.simplify(T*S), sp.simplify(E - T*S)
fine = True
for d in range(3, 13):
    A = W(2, d)/(8*pi*G)
    S, E, TS, F = ladder(d, 1/(4*G), 1/(2*pi*a))
    fine &= z0(sp.diff(W(1, d), a) - 2*W(2, d)) and z0(E - W(2, d)/(4*pi*G*(d - 2)))
    fine &= z0(A/TS - sp.binomial(d, 2)/sp.Integer(d)) and z0(TS/F - (d - 2)) and z0(A/F - sp.binomial(d - 1, 2))
    fine &= z0(E/A - sp.Rational(2, d - 2)) and z0(sp.diff(sp.simplify(E/(2*pi*a)/a**(d - 3)), a))
q = sp.symbols('q', positive=True)
only = [sp.solve((q - 1)/2 - 1), sp.solve(q - 2 - 1), sp.solve((q - 1)*(q - 2)/2 - 1)]
gate("P1 A : TS = turns : tilts, TS : F = d-2, A : F = planes across a direction; each 1 only at d = 3",
     fine and only == [[3], [3], [3]], "checked d = 3..12")
gate("P2 TS : F = d-2 for any area coefficient and any T = tau/a",
     all(z0(ladder(d, al, tau/a)[2]/ladder(d, al, tau/a)[3] - (d - 2)) for d in range(3, 13)))
gate("P3 TS = (Gibbons-Hawking-York term)/a in every d",
     all(z0(ladder(d, 1/(4*G), 1/(2*pi*a))[2] - W(1, d)/(8*pi*G)/a) for d in range(3, 13)))

# ---- the wall in dimension d (unit leaf, per W_2 Lambda^(d-1))
ZR = lambda d: sp.Rational((2*d - 3)*(d + 1), 12*d*(d - 1))/sp.factorial(d - 1)/Sd(d)
NR = lambda d: 1/(3*(4*pi)**sp.Rational(d + 1, 2)*sp.gamma(sp.Rational(d + 1, 2)))
exactZN = all(z0(ZR(d)/NR(d) - sp.Rational((2*d - 3)*(d + 1), 2*d*(d - 1))*r(d)) for d in range(2, 30))

def modes(d, top):
    nu = np.arange(0, top, dtype=np.longdouble) + np.longdouble(d - 1)/2
    m = 2*nu/np.longdouble(int(sp.factorial(d - 1)))
    for j in range(1, d - 1):
        m = m*(nu + np.longdouble(d - 1)/2 - j)
    return nu, m
h = lambda y: np.exp(-y*y)                                 # smooth wall; moments int y^s h dy = Gamma((s+1)/2)/2
mom = lambda s: sp.gamma(sp.Rational(s + 1)/2)/2
def fit(vals, Ls, powers):
    M = np.array([[float(L)**p for p in powers] for L in Ls]); sc = np.abs(M).max(0)
    return np.linalg.lstsq(M/sc, np.array(vals, float), rcond=None)[0]/sc
worst = 0; shown = []
for d in range(2, 7):
    Ls = np.linspace(12, 40, 15); zv, nv = [], []
    w2 = float(sp.binomial(d, 2)*Sd(d))
    for L in Ls:
        nu, m = modes(d, int(3.2*L) + 5)
        lam = nu**2 - np.longdouble((d - 1)**2)/4
        zv.append(float((m*nu*h(lam/L**2)).sum()/2))
        w = np.linspace(-3.2*L, 3.2*L, 1201, dtype=np.longdouble)
        nv.append(float((m[:, None]*h((lam[:, None] + w[None, :]**2)/L**2)).sum()*(w[1] - w[0])/(2*np.pi)))
    pw = [d + 1 - 2*j for j in range(5)] + ([0] if d % 2 == 0 else [])
    cz, cn = fit(zv, Ls, pw)[1]/w2, fit(nv, Ls, pw)[1]/w2
    step = sp.Rational(2, d - 1)                            # int_0^1 x^((d-3)/2) dx, inside ZR and NR
    ez = float(ZR(d)*mom(sp.Rational(d - 3, 2))/step); en = float(NR(d)*mom(sp.Rational(d - 3, 2))/step)
    worst = max(worst, abs(cz/ez - 1), abs(cn/en - 1)); shown.append(f"d={d}: {cz/ez:.5f}, {cn/en:.5f}")
gate("P4 the wall's zero-point and count curvature terms, exact ratio and direct sums", exactZN and worst < 2e-3,
     "direct/exact " + "; ".join(shown))

x = sp.symbols('x', positive=True)
nat = [sp.simplify(sp.integrate((sp.Rational(1, 2) - sp.log(x)/2)*sp.Rational(d - 1, 2)*x**sp.Rational(d - 3, 2), (x, 0, 1)))
       for d in range(2, 9)]
wS = lambda d: sp.Rational(d + 1, 2*(d - 1))
gate("P5 entropy per mode in the curvature term is (d+1)/(2(d-1)) nats, one nat only at d = 3",
     nat == [wS(d) for d in range(2, 9)] and sp.solve((q + 1)/(2*(q - 1)) - 1) == [3], str(nat))

# ---- one G
def ratio(d, w=wS):                                        # G_act/G_en, with 1/8 pi G_act = w N, 1/(4 pi (d-2) G_en) = Z
    return (d - 2)*ZR(d)/(2*w(d)*NR(d))
rat = [sp.simplify(ratio(d)) for d in range(2, 12)]
closed = all(z0(ratio(d) - sp.Rational((d - 2)*(2*d - 3), 2*d)*r(d)) for d in range(2, 30))
prod = all(z0(r(d)*r(d + 1) - pi*d/2) for d in range(1, 30))
val = [float(v) for v in rat]
gate("P6 G_act/G_en = (d-2)(2d-3) r(d)/(2d): 1 at d = 3, increasing, so only there",
     closed and prod and rat[1] == 1 and all(u < v for u, v in zip(val, val[1:])),
     "d=2..8: " + ", ".join(f"{v:.4g}" for v in val[:7]))
one = lambda d: sp.Integer(1)
def hits(f):
    return [d for d in range(3, 60) if abs(float(f(d))) < 1e-12]
alt = {"count": hits(lambda d: ratio(d, one) - 1),
       "F = A": hits(lambda d: ZR(d)/(wS(d)*NR(d)) - (d - 1)), "F = A, count": hits(lambda d: ZR(d)/NR(d) - (d - 1)),
       "area coefficient free": hits(lambda d: ZR(d)/(wS(d)*NR(d)) - sp.Rational(d - 1, d - 2)),
       "free, count": hits(lambda d: ZR(d)/NR(d) - sp.Rational(d - 1, d - 2))}
# tails: r < sqrt(pi d/2); (2d-3)/d < 2 and 2 sqrt(pi d/2) < d-1 from d = 9; for the free case r >= r(4) > 3/2 >= (d-1)/(d-2)
tail = float(2*sp.sqrt(pi*9/2)) < 8 and float(r(4)) > 1.5 and sp.Rational((2*4 - 3), 4) > 1
gate("P7 every other reading also gives d = 3 and nothing else", all(v == [3] for v in alt.values()) and tail, str(alt))

t = sp.symbols('t', real=True)
def mean_abs(d):                                           # <|x|> on S^(d-1), density (1-x^2)^((d-3)/2)
    e = sp.Rational(d - 3, 2)
    return sp.simplify(sp.integrate(t*(1 - t**2)**e, (t, 0, 1))/(sp.sqrt(pi)*sp.gamma(e + 1)/(2*sp.gamma(e + sp.Rational(3, 2)))))
gate("P8 r(d) = 1/<|cos|> over the leaf's directions; the density is flat only at d = 3, so r(3) = 2",
     all(z0(r(d)*mean_abs(d) - 1) for d in range(2, 12)) and mean_abs(3) == sp.Rational(1, 2))

lnZ = lambda d: sp.Rational(1, d - 1)
c1 = [sp.simplify(ratio(d, lnZ)) for d in (2, 3, 4)]
gate("C1 control: ln Z alone closes in no dimension", c1[:2] == [0, 2] and float(c1[2]) > 2
     and not hits(lambda d: ratio(d, lnZ) - 1), str([float(v) for v in c1]))
S4, E4, TS4, F4 = ladder(4, 1/(4*G), 1/(2*pi*a)); A4 = W(2, 4)/(8*pi*G)
gate("C2 control: d = 4 fails every one", (sp.simplify(A4/TS4), sp.simplify(TS4/F4), sp.simplify(A4/F4)) ==
     (sp.Rational(3, 2), 2, 3) and abs(val[2] - 2.945) < 1e-3)
print("OVERALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
