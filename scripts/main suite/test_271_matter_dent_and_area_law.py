#!/usr/bin/env python3
"""
test_271 -- HOW MATTER DENTS THE LEAF, WHY A DENT CARRIES NO FIRST-ORDER TENSOR, AND WHY AN AREA
LAW IS NOT A FLAT SPECTRUM

THE QUESTION. Option 1 agreed with Jay (6 October): in KS the CMB's lumpiness should be the leaf
dented by matter, not free ripples. How does matter dent the leaf? What pattern of matter gives a
flat dent? And, for the B-mode condition, what tensors does a dent carry? Quoted:
  test_261 P4, verbatim: "the static reading R'^2 = 1 - 2Gm/R, m = 4 pi Int rho R^2 dR (GR's
  constraint at a time-symmetric slice) gives Q = 8 pi G rhobar/3 and P = 4 pi G (rho - rhobar/3)".
  Remark 37.2's two inputs, verbatim: "that the first-order tensor sector is the corrugation
  composite alone, and that whatever sources the scalar spectrum adds no first-order tensors."
  test_264 P4, verbatim: "so through Phi_R = G dE_R / R, R the areal radius of the cap's boundary,
  the vacuum gives a flat lift spectrum and heat a red one". Its caps have edges one wall scale
  wide (d = 2/Lmax).

THE SETTING, [E4]. A dented leaf r = a e^zeta, zeta = eps Y_l (zonal, Int Y^2 = 1, lambda = l(l+2),
n = l + 1); shell form as in test_255 and test_270. [M] reading: the static constraint R = 16 pi G rho.

PRE-REGISTERED:
  P0 [E4] A DENT'S CURVATURE: R = 6/a^2 + 4 (lambda - 3) eps Y/a^2 + O(eps^2), checked for l = 0..4.
  P1 [E4] the branch map's variables carry the whole curvature: R = 2Q + 4P on any spherical
          leaf (Q, P from test_255's shell formulas). So the static constraint R = 16 pi G rho is
          test_261 P4: P = 4 pi G (rho - rhobar/3) with Q = 8 pi G rhobar/3.
  P2 [M]  THE DENT. With R = 16 pi G rho, a density lump in mode l dents the leaf by
          zeta_l = 4 pi G a^2 drho_l/(lambda - 3). l = 1 needs drho_1 = 0 (a closed leaf holds no
          density dipole); l = 0 gives da/a = -(4 pi G a^2/3) drho_0, the round leaf's own
          response; for lambda >> 3 it is Poisson's equation with zeta = -Phi. The operator
          lambda - 3 is test_265 B1's Jacobi operator.
  P3 [E4] THE TENSOR FACT behind both inputs: a dent changes the induced metric by a pure
          rescaling at first order (trace-free part zero); the first trace-free part is second
          order, a^2 (dzeta (x) dzeta)^TF, nonzero for l = 2.
  P4 [E4] AN AREA LAW IS NOT A FLAT DENT. Three density spectra on S^3 under the same wall
          (K = 400): Harrison-Zel'dovich P = (lambda - 3)^2/n^3, vacuum-like P = n^4, white noise.
          On caps with sharp edges, as in test_264, their variances grow against the areal
          radius with exponents near 2, 2 and 3. But their dent spectra have n_s - 1 = 0, +3 and
          -1. With a cap smooth on its own scale, HZ stays near area and white noise at volume.
          The vacuum-like variance drops by about 1e4 and falls with size: its area law was the
          cap's edge.
  P5 [E4] THE VACUUM'S LARGE-SCALE LUMPS ARE BLUE. A conformal field's energy density
          correlates as 1/r^8 (C_T/r^8, Osborn-Petkou). The 3D spectrum of (r^2 + eps^2)^-4 is
          analytic in k^2 (cutoff-dependent) plus the eps-independent tail -(pi^2/360) k^5.
          The k^0 term is excluded by the vacuum's Ward identity (test_264 P1: Var(H) = 0).
          So the vacuum's dent spectrum starts at n_s - 1 >= +1. test_264 P4's flat vacuum,
          and P5's amplitude, both read through Phi_R = G dE_R/R on sharp caps, do not stand.
          Its heat result (volume law, n_s = 0) does.
"""
import math
import numpy as np
import sympy as sp
from scipy.special import erfc

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


chi, eps = sp.symbols('chi epsilon', real=True)


def shell(r):
    Phi = r * sp.sin(chi)
    A = sp.sqrt(r**2 + sp.diff(r, chi)**2)
    Pp = sp.diff(Phi, chi)
    R = -4 / (A * Phi) * sp.diff(Pp / A, chi) + 2 / Phi**2 * (1 - (Pp / A)**2)
    Q = (A**2 - Pp**2) / (A**2 * Phi**2)
    P = (sp.diff(A, chi) * Pp - A * sp.diff(Pp, chi)) / (A**3 * Phi)
    return R, Q, P


Y = lambda l: sp.sin((l + 1) * chi) / sp.sin(chi) / sp.sqrt(2 * sp.pi**2)
pts = [0.3, 0.7, 1.1, 1.6, 2.2, 2.8]

# ---------------------------------------------------------------- P0 a dent's curvature
ok0 = True
for l in range(5):
    lam = l * (l + 2)
    R, _, _ = shell(sp.exp(eps * Y(l)))
    dR = sp.lambdify(chi, sp.diff(R, eps).subs(eps, 0), 'numpy')
    pred = sp.lambdify(chi, 4 * (lam - 3) * Y(l), 'numpy')
    ok0 &= max(abs(dR(c) - pred(c)) for c in pts) < 1e-9
print("  [E4] dR/deps at eps = 0 equals 4 (lambda - 3) Y for l = 0..4 (a = 1): -12, 0, 20, 48, 84 times Y")
check("P0 [E4] a dent changes the leaf's curvature by 4 (lambda - 3) zeta/a^2", ok0)

# ---------------------------------------------------------------- P1 R = 2Q + 4P
ok1 = True
for rr in (1 + sp.Rational(3, 10) * sp.cos(2 * chi), sp.exp(sp.Rational(1, 5) * Y(3)), 2 + sp.sin(chi)**2 / 3):
    R, Q, P = shell(rr)
    f = sp.lambdify(chi, R - 2 * Q - 4 * P, 'numpy')
    ok1 &= max(abs(f(c)) for c in pts) < 1e-10
check("P1 [E4] R = 2Q + 4P on every spherical leaf: R = 16 pi G rho is test_261 P4's P = 4 pi G (rho - rhobar/3)", ok1)

# ---------------------------------------------------------------- P2 the dent
G, a, d0, k = sp.symbols('G a drho0 k', positive=True)
lam = sp.symbols('lambda', positive=True)
dent = lambda lv: 4 * sp.pi * G * a**2 / (lv - 3)                          # zeta per unit drho
ok2 = sp.simplify(4 * (lam - 3) / a**2 * dent(lam) - 16 * sp.pi * G) == 0  # 4(lambda-3)zeta/a^2 = 16 pi G drho
xs = sp.symbols('x', real=True)
rho0 = 3 / (8 * sp.pi * G * a**2)                                          # 6/a^2 = 16 pi G rho0
a_of = sp.sqrt(6 / (16 * sp.pi * G * (rho0 + xs)))                         # the round leaf's radius at rho0 + x
da = sp.diff(a_of, xs).subs(xs, 0)
ok2 = ok2 and sp.simplify(a_of.subs(xs, 0) - a) == 0
ok2 &= sp.simplify(da / a - dent(0)) == 0                                  # l = 0: -(4 pi G a^2/3)
ok2 &= sp.limit(dent(lam) * (lam / a**2), lam, sp.oo) == 4 * sp.pi * G     # Poisson: zeta k^2 -> 4 pi G drho
print(f"  [M]  zeta_l = {dent(lam)} drho_l;  l = 0: da/a = {sp.simplify(da / a)} drho0;  l = 1: lambda - 3 = 0, so drho_1 = 0;"
      f"  lambda >> 3: zeta = 4 pi G drho/k^2 = -Phi")
check("P2 [M] a density lump dents the leaf by 4 pi G a^2 drho/(lambda - 3): Poisson on small scales, no dipole", ok2,
      "the operator lambda - 3 is test_265 B1's Jacobi operator")

# ---------------------------------------------------------------- P3 the tensor fact
th, ph = sp.symbols('theta phi', real=True)
zeta = eps * Y(2)
gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2 * sp.sin(th)**2)
dz = sp.Matrix([sp.diff(zeta, chi), 0, 0])
g = sp.exp(2 * zeta) * (gam + dz * dz.T)                                  # induced metric / a^2
delta = g - gam
ginv = gam.inv()


def tracefree(M):
    tr = sum((ginv * M)[i, i] for i in range(3))
    return M - tr / 3 * gam


first = tracefree(sp.diff(delta, eps).subs(eps, 0))
second = tracefree(sp.diff(delta, eps, 2).subs(eps, 0) / 2)
ok3 = all(sp.simplify(e_) == 0 for e_ in first)
f2 = sp.lambdify((chi, th), second[0, 0], 'numpy')
ok3 &= abs(f2(0.7, 0.4)) > 1e-3
ok3 &= sp.simplify(second[0, 0] - (sp.diff(Y(2), chi)**2) * sp.Rational(2, 3)) == 0
print(f"  [E4] first-order trace-free change: zero;  second order, chi-chi component: {sp.simplify(second[0, 0])}")
check("P3 [E4] a dent rescales the metric at first order; its tensor part starts at second order, (dzeta dzeta)^TF", ok3,
      "Remark 37.2's two inputs reduce to this")

# ---------------------------------------------------------------- P4 an area law is not a flat dent
K = 400.0
wall = lambda x: 0.5 * erfc((x - 1) / 0.05)
n = np.arange(3, int(2.2 * K), dtype=float)
lam3 = n**2 - 4
spectra = {'Harrison-Zel\'dovich': lam3**2 / n**3 * wall(n**2 / K**2),
           'vacuum-like n^4': n**4 * wall(n**2 / K**2),
           'white noise': wall(n**2 / K**2)}
norm = 4 * math.pi / math.sqrt(2 * math.pi**2)
c_sharp = lambda t: norm * 0.5 * (np.sin((n - 1) * t) / (n - 1) - np.sin((n + 1) * t) / (n + 1))
chig = np.linspace(0, math.pi, 12001)
S_basis = np.sin(np.outer(n, chig)) * np.sin(chig)
c_smooth = lambda t: norm * np.trapezoid(S_basis * np.exp(-chig**2 / (2 * t * t)), chig, axis=1)
ths = np.array([0.05, 0.08, 0.12, 0.16, 0.2])
CS = [c_sharp(t) for t in ths]
CM = [c_smooth(t) for t in ths]
res = {}
for name, P in spectra.items():
    Vs = np.array([np.sum(P * c**2) for c in CS])
    Vm = np.array([np.sum(P * c**2) for c in CM])
    e_sharp = np.polyfit(np.log(np.sin(ths)), np.log(Vs), 1)[0]
    e_smooth = np.polyfit(np.log(ths), np.log(Vm), 1)[0]
    sel = (n > 20) & (n < 100)
    tilt = np.polyfit(np.log(n[sel]), np.log(n[sel]**3 * P[sel] / lam3[sel]**2), 1)[0]
    res[name] = (e_sharp, e_smooth, Vm[2] / Vs[2], tilt)
print("   spectrum              sharp-cap exponent   smooth-cap exponent   smooth/sharp (th=0.12)   dent n_s - 1")
for name, (es, em, rat, t) in res.items():
    print(f"   {name:20s}  {es:12.3f}         {em:12.3f}          {rat:12.2e}          {t:+.3f}")
hz, vac, wn = res['Harrison-Zel\'dovich'], res['vacuum-like n^4'], res['white noise']
ok4 = 1.8 < hz[0] < 2.4 and 1.8 < vac[0] < 2.2 and 2.8 < wn[0] < 3.2                # sharp caps: area, area, volume
ok4 &= abs(hz[3]) < 0.01 and abs(vac[3] - 3) < 0.05 and abs(wn[3] + 1) < 0.05        # dents: flat, blue, red
ok4 &= vac[2] < 1e-3 and vac[1] < 0 and 1.5 < hz[1] < 2.2 and 2.7 < wn[1] < 3.2      # smooth caps expose the edge
check("P4 [E4] sharp caps give an area law for HZ and for vacuum-like lumps alike, but only HZ dents flat", ok4,
      "a smooth cap removes the vacuum-like area law: it was the edge")

# ---------------------------------------------------------------- P5 the vacuum's large-scale lumps
r, kk, e = sp.symbols('r k epsilon', positive=True)
FT = sp.simplify(sp.integrate(4 * sp.pi * r * sp.sin(kk * r) / (kk * (r**2 + e**2)**4), (r, 0, sp.oo)))
ser = sp.series(FT, kk, 0, 7).removeO()
coef = {p: sp.simplify(ser.coeff(kk, p)) for p in range(7)}
ok5 = coef[1] == 0 and coef[3] == 0 and sp.simplify(coef[5] + sp.pi**2 / 360) == 0
ok5 &= all(sp.diff(coef[p], e) != 0 for p in (0, 2, 4))                    # analytic terms depend on the cutoff
blue = [p - 1 for p in (2, 4, 5)]                                           # Delta^2 ~ P/k: n_s - 1 = p - 1
print(f"  [E4] spectrum of (r^2+eps^2)^-4: k^0 {coef[0]}, k^2 {coef[2]}, k^4 {coef[4]}, k^5 {coef[5]} (eps-free);"
      f"  odd below k^5: none")
print(f"  [E4] with k^0 removed by the Ward identity, the vacuum's dent starts at n_s - 1 = {min(blue)} (k^2), {blue[1]} (k^4), {blue[2]} (tail)")
check("P5 [E4] the vacuum's large-scale energy lumps are blue: test_264's flat vacuum and its amplitude do not stand", ok5,
      "its heat result (white noise, n_s = 0) does")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. Matter dents the leaf through its curvature: a density lump in mode l dents it by
4 pi G a^2 drho/(lambda - 3). That is Poisson's equation on small scales, with no dipole on a
closed leaf, and its operator is the round leaf's Jacobi operator. A dent only rescales the
metric at first order; tensors start at second order, which is the content of both of Remark
37.2's inputs. A flat dent needs Harrison-Zel'dovich lumps. An area law in caps does not show
them: sharp-edged caps give one for vacuum-like lumps too, and those dent the leaf with a
strongly blue spectrum. So test_264's flat vacuum was the caps' edges, and its amplitude goes
with it; its red heat result stands.
""")
import sys                                                               # noqa: E402
sys.exit(1 if FAILURES else 0)
