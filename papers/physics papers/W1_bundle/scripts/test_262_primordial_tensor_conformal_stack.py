#!/usr/bin/env python3
"""
test_262 -- THE PRIMORDIAL TENSOR SECTOR ON THE S^3 STACK: THE CORRUGATION IS CONFORMAL,
            SO THE COMPOSITE IS NOT AMPLIFIED

THE QUESTION. TODO 1.1, quoted verbatim: "The flip of the composite <hh> has never been
attempted", with route "S^3 mode functions at l~1 . the Clebsch-Gordan convolution of the
composite . what OS does to a composite correlator". The premise of the earlier chain,
test_242, quoted verbatim: "the tension action expands to exactly the standard massless
scalar action in conformal time: a^2[(f')^2 + |grad f|^2]", then "On de Sitter the massless
scalar has the usual P_f ~ k^{-3}". And TODO 1.3, verbatim: "the corrugation is exactly
that field -- massless, xi = 0".

THE SETTING. Round S^3 leaves nested by radius a in flat E^4, the advance radial, one
corrugation field f with test_258's measure: between leaves
G_l(a,a') = exp(-n |ln a - ln a'|) / (2 sigma n a a'),  n = l + 1,  lambda_l = l(l+2).
The tensor content is second order: the trace-free part of df (x) df (test_243 P1).

LABELS. [E4] computed on the Euclidean side. [OS] ln a -> i t, the reflection being
inversion through a leaf. [M] the Lorentzian reading; FRW and GR inputs are inherited.
The slope wall lambda <= (Lambda a)^2 moves with a and switches modes on at the Planck end
as the leaf grows; every check here is mode by mode below the wall.

PRE-REGISTERED:
  P0 [E4] background (ks_speclib): Vol(S^3) = 2 pi^2; Rayleigh quotients 3, 8, 15.
  P1 [E4] THE STACK IS A CONFORMAL FRAME. With eta = ln a and f = ft/a, the flat-E^4 radial
          operator -d_a(a^3 d_a f) + lambda a f is exactly -ft'' + (lambda + 1) ft, and
          G_l = Gt_l/(a a') with Gt_l = exp(-n|d eta|)/(2 sigma n), the Green function of
          sigma(-d^2 + n^2). The +1 is the conformal term R/6 of R x S^3, the same +1 that gave
          the EH rung in test_258. For a general radius profile b(eta) the term is b''/b; flat
          E^4 is b = e^eta, b''/b = 1. Minimal coupling on flat E^4 IS conformal coupling on
          the stack, and nothing is chosen.
  P2 [E4] THE S^3 CLEBSCH-GORDAN OF THE COMPOSITE. On S^3 = SU(2), scalars are (l/2, l/2),
          transverse vectors ((L+-1)/2, (L-+1)/2), TT tensors ((L+-2)/2, (L-+2)/2): the
          Casimir 2[jL(jL+1) + jR(jR+1)] - s(s+1) gives the known spectra l(l+2), L(L+2) - 1,
          L(L+2) - 2, and the TT count 2(L+3)(L-1). So df (x) df from levels l1, l2 reaches TT
          level L only if l1 + l2 >= L + 2, |l1 - l2| <= L - 2, l1 + l2 + L even. Positive
          control: two l = 1 gradients give Hess(x_a x_b) + 2 x_a x_b gamma, scalar-derived
          with no TT part -- the S^3 form of test_243 P3.
  P3 [OS] each pair enters as exp(-(n1 + n2)|d eta|) with a nonnegative weight, so the
          composite is reflection positive, and through OS it becomes the frequencies
          n1 + n2 >= L + 4: a two-corrugon continuum. A free graviton at level L sits at
          sqrt(L(L+2)) < L + 1 (closed-FRW tensor equation, inherited), so the composite never
          contains a one-graviton level: Remark 34k.4 on S^3.
  P4 [M]  NO AMPLIFICATION. The conformal equation ft'' + n^2 ft = 0 holds on any FRW scale
          factor a(t). The minimal equation, ft'' + (n^2 - 1 - a''/a) ft = 0, on closed de
          Sitter a = sec(t)/H is solved by (i n + tan t) e^{int}: f freezes at |f| -> H, the
          inflationary amplification; the conformal f = e^{int}/a -> 0. And a displaced leaf
          r = a + f has induced metric (a + f)^2 gamma + df (x) df exactly, so its tensor strain
          is (df (x) df)^TF/a^2 = (dft (x) dft)^TF/a^4: per mode pair it falls as a^-4.
  P5 [M]  so the composite is negligible at CMB scales (white-noise tail, estimate
          (16 pi^2)^2 (L/(Lambda a))^3 < 1e-160 at recombination), and what remains is the
          second-order sourcing by the scalar perturbations (inherited GR), down by a further
          factor of the scalar amplitude. Starobinsky's r = 12/N^2 lies in 0.0028-0.0048 for
          N in [50, 65], above 1e-3 and within reach of planned B-mode experiments.
"""
import os
import sys
import math
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'libraries'))
import ks_speclib as LB                                  # noqa: E402

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P0 background
LB.set_grid(30)
vol = LB.I(np.ones(LB.CC.shape))
c = sp.cos(LB.chi)
harm = [(1, LB.x4), (2, LB.x1 * LB.x2), (3, 8 * c**3 - 4 * c)]
rq = [LB.I(LB.grad2(Y)) / LB.I(LB.ev(Y)**2) for _, Y in harm]
ok0 = abs(vol - 2 * math.pi**2) < 1e-8 and all(abs(r - l * (l + 2)) < 1e-8 for (l, _), r in zip(harm, rq))
print(f"  [E4] Vol(S^3) = {vol:.10f};  Rayleigh quotients l=1,2,3: {', '.join(f'{r:.8f}' for r in rq)}")
check("P0 [E4] round-S^3 background (ks_speclib)", ok0)

# ---------------------------------------------------------------- P1 the stack is a conformal frame
eta, ep, sig, lam = sp.symbols('eta eta_p sigma lambda', positive=True)
ft = sp.Function('ft')(eta)
a_ = sp.exp(eta)
f = ft / a_
da = lambda e: sp.exp(-eta) * sp.diff(e, eta)                       # d/da at a = e^eta
radial = -da(a_**3 * da(f)) + lam * a_ * f
ok1a = sp.simplify(radial - (-sp.diff(ft, eta, 2) + (lam + 1) * ft)) == 0

b = sp.Function('b')(eta)                                            # general radius profile
fb = ft / b
minimal_b = -sp.diff(b**2 * sp.diff(fb, eta), eta) + lam * b**2 * fb  # EL of Int b^2[(f')^2 + |grad f|^2]
ok1b = sp.simplify(minimal_b / b - (-sp.diff(ft, eta, 2) + (lam + sp.diff(b, eta, 2) / b) * ft)) == 0
ok1b &= sp.simplify(sp.diff(a_, eta, 2) / a_ - 1) == 0

l = sp.symbols('l', positive=True, integer=True)
n = l + 1
ok1c = sp.simplify(n**2 - (l * (l + 2) + 1)) == 0
Gt_up = sp.exp(-n * (eta - ep)) / (2 * sig * n)                     # eta > eta'
Gt_dn = sp.exp(-n * (ep - eta)) / (2 * sig * n)                     # eta < eta'
jump = sp.simplify(-sig * (sp.diff(Gt_up, eta) - sp.diff(Gt_dn, eta)).subs(eta, ep))
homog = all(sp.simplify(-sp.diff(g_, eta, 2) + n**2 * g_) == 0 for g_ in (Gt_up, Gt_dn))
A, Ap = sp.symbols('a a_p', positive=True)
G258 = Ap**l / (2 * sig * n * A**(l + 2))                           # test_258, a > a'
ok1c &= jump == 1 and homog and \
    sp.simplify(Gt_up.subs({eta: sp.log(A), ep: sp.log(Ap)}) / (A * Ap) - G258) == 0
print("  [E4] -d_a(a^3 d_a f) + lambda a f = -ft'' + (lambda + 1) ft;  general b(eta): + b''/b;  e^eta: b''/b = 1")
print("  [E4] G_l = exp(-n|d eta|)/(2 sigma n a a') = test_258's a'^l/(2 sigma n a^(l+2)),  n^2 = lambda + 1")
check("P1 [E4] the stack is a conformal frame: minimal coupling on flat E^4 is conformal coupling on it",
      ok1a and ok1b and ok1c)

# ---------------------------------------------------------------- P2 the S^3 Clebsch-Gordan of the composite
Lv = sp.symbols('L', positive=True)
cas = lambda jl, jr, s: 2 * (jl * (jl + 1) + jr * (jr + 1)) - s * (s + 1)
ok2a = (sp.simplify(cas(l / 2, l / 2, 0) - l * (l + 2)) == 0
        and all(sp.simplify(cas(p, q, 1) - (Lv * (Lv + 2) - 1)) == 0
                for p, q in (((Lv + 1) / 2, (Lv - 1) / 2), ((Lv - 1) / 2, (Lv + 1) / 2)))
        and all(sp.simplify(cas(p, q, 2) - (Lv * (Lv + 2) - 2)) == 0
                for p, q in (((Lv + 2) / 2, (Lv - 2) / 2), ((Lv - 2) / 2, (Lv + 2) / 2)))
        and sp.expand(2 * (2 * (Lv + 2) / 2 + 1) * (2 * (Lv - 2) / 2 + 1) - 2 * (Lv + 3) * (Lv - 1)) == 0)


def in_coupling(j1, j2, J):                                          # J in j1 (x) j2 for SU(2)
    lo, hi = abs(j1 - j2), j1 + j2
    return lo <= J <= hi and float(J - lo).is_integer()


def tt_allowed(l1, l2, L):
    j1, j2 = l1 / 2, l2 / 2
    return in_coupling(j1, j2, (L + 2) / 2) and in_coupling(j1, j2, (L - 2) / 2)


rule = lambda l1, l2, L: l1 + l2 >= L + 2 and abs(l1 - l2) <= L - 2 and (l1 + l2 + L) % 2 == 0
ok2b = all(tt_allowed(l1, l2, L) == rule(l1, l2, L)
           for l1 in range(1, 31) for l2 in range(1, 31) for L in range(2, 31))
low = {L: sorted({(min(p), max(p)) for p in ((l1, l2) for l1 in range(1, 9) for l2 in range(1, 9))
                  if rule(*p, L)})[:3] for L in (2, 3, 4)}
print(f"  [E4] TT at level L: SO(4) reps ((L+-2)/2, (L-+2)/2), -Laplacian L(L+2) - 2, count 2(L+3)(L-1)")
print(f"  [E4] lowest pairs (l1, l2) feeding TT level L:  {low}")

# positive control: two l = 1 gradients carry no TT part
chi, th, ph = LB.chi, LB.th, LB.ph
X = [chi, th, ph]
gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2 * sp.sin(th)**2)
gi = gam.inv()
Gam = [[[sum(gi[i, m] * (sp.diff(gam[m, j], X[k]) + sp.diff(gam[m, k], X[j]) - sp.diff(gam[j, k], X[m]))
             for m in range(3)) / 2 for k in range(3)] for j in range(3)] for i in range(3)]
hess = lambda u: sp.Matrix(3, 3, lambda j, k: sp.diff(u, X[j], X[k])
                           - sum(Gam[i][j][k] * sp.diff(u, X[i]) for i in range(3)))
xs = [LB.x1, LB.x2, LB.x3, LB.x4]
rng = np.random.default_rng(262)
pts = [(rng.uniform(0.3, 2.8), rng.uniform(0.3, 2.8), rng.uniform(0, 6.2)) for _ in range(6)]
num = lambda M: max(abs(complex(M[j, k].subs({chi: p[0], th: p[1], ph: p[2]}).evalf())) for p in pts
                    for j in range(3) for k in range(3))
ok2c = all(num(hess(xa) + xa * gam) < 1e-12 for xa in xs)              # Hess x_a = -x_a gamma
for xa, xb in ((LB.x1, LB.x4), (LB.x2, LB.x3), (LB.x4, LB.x4)):
    dxa = [sp.diff(xa, v) for v in X]
    dxb = [sp.diff(xb, v) for v in X]
    S = sp.Matrix(3, 3, lambda j, k: dxa[j] * dxb[k] + dxa[k] * dxb[j])
    ok2c &= num(S - hess(xa * xb) - 2 * xa * xb * gam) < 1e-12
print("  [E4] l = 1 control: dx_a (x) dx_b + dx_b (x) dx_a = Hess(x_a x_b) + 2 x_a x_b gamma  (no TT)")
check("P2 [E4] TT content of df (x) df needs l1 + l2 >= L + 2 and |l1 - l2| <= L - 2", ok2a and ok2b and ok2c,
      "lowest pair (2, 2) at L = 2")

# ---------------------------------------------------------------- P3 the composite through OS
ok3 = True
for L in range(2, 61):
    rates = [l1 + l2 + 2 for l1 in range(1, 80) for l2 in range(1, 80) if rule(l1, l2, L)]
    ok3 &= min(rates) == L + 4 and L + 4 > math.sqrt(L * (L + 2)) and math.sqrt(L * (L + 2)) < L + 1
pairs2 = [(l1, l2) for l1 in range(1, 41) for l2 in range(1, 41) if rule(l1, l2, 2)]
Cd = lambda d: sum(math.exp(-(l1 + l2 + 2) * abs(d)) / ((l1 + 1) * (l2 + 1)) for l1, l2 in pairs2)
etas = np.linspace(0.05, 1.5, 12)
gram = np.array([[Cd(x + y) for y in etas] for x in etas])           # <theta(F) F> for reflected points
ok3 &= np.linalg.eigvalsh(gram).min() > -1e-12 * np.abs(gram).max()
print(f"  [OS] TT level L composite: frequencies n1 + n2 >= L+4 (steps of 2);  free graviton at sqrt(L(L+2)) < L+1")
print(f"  [OS] L = 2 composite Gram matrix at reflected leaves: min eigenvalue {np.linalg.eigvalsh(gram).min():.3e} (>= 0)")
check("P3 [OS] the composite is reflection positive and continues to a two-corrugon continuum from L + 4 up",
      ok3, "no one-graviton level")

# ---------------------------------------------------------------- P4 no amplification
t, H = sp.symbols('t H', positive=True)
nn = sp.symbols('n', positive=True)
af = sp.Function('a')(t)
u = sp.Function('u')(t)
fu = u / af
box_part = sp.diff(af**2 * sp.diff(fu, t), t) + (nn**2 - 1) * af**2 * fu  # times -a^4 of Box f, mode lambda = n^2 - 1
conf = box_part + (sp.diff(af, t, 2) + af) * af * fu                  # + xi R a^4 f, xi = 1/6, K = 1
ok4a = sp.simplify(conf / af - (sp.diff(u, t, 2) + nn**2 * u)) == 0
ok4a &= sp.simplify(box_part / af - (sp.diff(u, t, 2) + (nn**2 - 1 - sp.diff(af, t, 2) / af) * u)) == 0

ads = 1 / (H * sp.cos(t))                                            # closed de Sitter, conformal time
um = (sp.I * nn + sp.tan(t)) * sp.exp(sp.I * nn * t)
ode_min = sp.diff(um, t, 2) + (nn**2 - 1 - sp.diff(ads, t, 2) / ads) * um
ok4b = sp.simplify(sp.expand(ode_min * sp.cos(t)**2)) == 0
fmin2 = sp.simplify(sp.expand(sp.Abs(um / ads)**2, complex=True))
fcon2 = sp.simplify(sp.expand(sp.Abs(sp.exp(sp.I * nn * t) / ads)**2, complex=True))
lim_min = sp.limit(fmin2, t, sp.pi / 2, '-')
lim_con = sp.limit(fcon2, t, sp.pi / 2, '-')
ok4b &= sp.simplify(lim_min - H**2) == 0 and lim_con == 0
print(f"  [M]  conformal: u'' + n^2 u = 0 for ANY a(t).  minimal on closed dS: |f|^2 -> {lim_min}, conformal |f|^2 -> {lim_con}")

aa = sp.symbols('a0', positive=True)
fpert = sp.Rational(1, 10) * LB.x1 * LB.x2 + sp.Rational(1, 20) * LB.x4**3 - sp.Rational(1, 30) * LB.x3
Xemb = [(aa + fpert) * xv for xv in xs]
g_ind = sp.Matrix(3, 3, lambda j, k: sum(sp.diff(Xc, X[j]) * sp.diff(Xc, X[k]) for Xc in Xemb))
g_pred = (aa + fpert)**2 * gam + sp.Matrix(3, 3, lambda j, k: sp.diff(fpert, X[j]) * sp.diff(fpert, X[k]))
ok4c = num((g_ind - g_pred).subs(aa, sp.Rational(7, 5))) < 1e-12
print("  [E4] radial graph r = a + f over S^3: induced metric = (a + f)^2 gamma + df (x) df exactly;"
      " TF strain = (dft (x) dft)^TF / a^4")
check("P4 [M] no amplification: conformal on any FRW; the strain of a displaced leaf falls as a^-4 per pair",
      ok4a and ok4b and ok4c, "minimal coupling would freeze at H")

# ---------------------------------------------------------------- P5 numbers
lp, c_light, Mpc = 1.616255e-35, 2.99792458e8, 3.0857e22
H0 = 67.4e3 / Mpc                                                    # s^-1
Rcurv0 = (c_light / H0) / math.sqrt(0.002)                           # lower bound from |Omega_k| < 0.002
a_rec = Rcurv0 / (1 + 1090) / lp                                     # leaf radius at recombination, Planck lengths
Lam_a = math.sqrt(6 * math.pi) * a_rec                               # Lambda = sqrt(6 pi)/l_p from G = 6 pi/Lambda^2
est = (16 * math.pi**2)**2 * (1e4 / Lam_a)**3                        # generous: L = 1e4, prefactor (Lambda^4/sigma)^2
r_star = {N: 12 / N**2 for N in (50, 60, 65)}
ok5 = est < 1e-160 and all(v > 1e-3 for v in r_star.values())
print(f"  [M]  leaf radius at recombination >= {a_rec:.1e} l_p;  Lambda a >= {Lam_a:.1e}")
print(f"  [M]  composite tensor power at L <= 1e4 (estimate): < {est:.1e}")
print(f"  [M]  Starobinsky r = 12/N^2: " + ", ".join(f"N={N}: {v:.4f}" for N, v in r_star.items()))
print("  [M]  second-order scalar sourcing (inherited GR): down by a further factor ~ Delta_zeta^2 ~ 2e-9")
check("P5 [M] the composite is negligible at CMB scales; Starobinsky's r sits above 1e-3", ok5)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. On the S^3 stack the corrugation is conformally coupled, because flat E^4 written
in ln a is a conformal frame: the +1 that gave the EH rung is the conformal term, and
nothing chooses it. Its tensor composite reaches TT level L only from pairs with
l1 + l2 >= L + 2, so through OS it is a reflection-positive two-corrugon continuum starting
at frequency L + 4, never at a one-graviton level. Conformal fields are not amplified by
expansion, so the composite never freezes out: the strain of each mode pair falls as a^-4.

So the earlier chain's amplified, minimally coupled de Sitter spectrum (test_242 P3-P5) put
a Lorentzian scale factor into a Euclidean action, and TODO 1.3's "xi = 0" premise rests on the same step.
The corrugation gives no primordial tensor spectrum at CMB scales; what remains is the
second-order sourcing by the scalar perturbations. Starobinsky's r = 12/N^2 ~ 0.003 is in
reach of planned experiments, and a detection at that level would falsify this sector.
The scalar spectrum must come from a non-conformal field; this test does not touch it.
""")
sys.exit(1 if FAILURES else 0)
