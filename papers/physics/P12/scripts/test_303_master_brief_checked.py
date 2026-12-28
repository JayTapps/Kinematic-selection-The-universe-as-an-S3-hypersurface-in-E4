#!/usr/bin/env python3
"""
test_303 -- THE 17 OCTOBER MASTER BRIEF, CHECKED: THE GAUGE SECTOR LEAVES G ALONE, A MINIMAL
SCALAR'S WELL IS EINSTEIN-HILBERT SHAPED, THE CASIMIR TERM BY EULER-MACLAURIN, AND THE SHORTCUTS

Write-up: KS_extensions_writeup_oct26.md, Part L (L2, L4-L7). Source: Gemini's "Master Handoff
Brief & Verification Ledger", 17 October 2026 (saved in working docs/current/intake_17oct26/).
Canon used: Theorem 15.1(a'), Prop 4a.2d, Prop 4b.2, Prop 4b.6, §34j Route 2, Remark 34j.9,
Prop 40.1, Prop 40.3, Corollary 34k.2, Prop 42.1, Remark 5.6.

PRE-REGISTERED:
  P1 [E4] Theorem 15.1(a')'s exceptional set is real. At lambda = (1, 4, 9), where sqrt 9 =
          sqrt 1 + sqrt 4, the constant diagonal K = diag(-2, 1, 0) satisfies all three Codazzi
          equations of the Levi-Civita connection (a non-umbilic constant Codazzi tensor). There
          M = (12, 24, -36), det M = -10368 = -8 s^4 t^4 (s+t)^4 at (s, t) = (1, 2). The brief's
          minors mu_i (lambda_1 + lambda_2 + lambda_3) are non-zero there, so its "rank 2
          everywhere" fails; canon's (a') stands.
  P2 [E4] Remark 34j.9's 31/(240a) by Euler-Maclaurin, for any wall (brief II.3). With
          F(n) = n^3 w(n^2 - 1): the boundary term -B_4/4! F'''(0) = 1/120, giving 1/(240a); on
          [1, oo) the substitution u^2 = n^2 - 1 gives exactly (u^2 + 1) u w(u^2) du, the W_0 and
          W_2 rungs and nothing at order 1/a; the interval [0, 1] below the lowest mode gives
          1/4, i.e. 1/(8a) = (1/576 pi^2) int R^2 dV on S^3(a). Numerically, a Gaussian wall
          leaves 31/240 after the two rungs.
  P3 [E4/OS] the gauge bosons leave G alone (brief III.1, corrected reason). Transverse
          1-forms on S^3 (Prop 40.1) at frequency m have multiplicity 2(m^2 - 1) = 2 lambda_m,
          twice the leaf's slope eigenvalue at level m. Under the one wall on the leaf's level,
          lambda_m <= (Lambda a)^2, the photon's zero-point sum has no Einstein-Hilbert (N^2)
          term and finite part -19/120. A wall on frequency gives -N^2/2, on the rough Laplacian
          +N^2/2: the wall's variable decides, and canon's one wall gives zero.
  P4 [E4] a minimally coupled scalar's well on the de Sitter stack (brief III.2, reread). The
          depth-2 Poschl-Teller Green function on the reflection leaf exceeds the conformal one
          by 1/(2n(n^2 - 1)) (and by sech^2 sigma times that off it). With Route 2's
          normalisation, (sigma/2) Delta<|grad f|^2> = (1/8 pi^2 l^4) sum n -> Lambda^2/(16 pi^2
          l^2) = 3/(8 pi G l^2), independent of sigma; the corrugation's Einstein-Hilbert rung
          density on the same leaf is Lambda^2/(8 pi^2 l^2): ratio 1/2, the same Lambda^2 x
          curvature shape. An Einstein-Hilbert-shaped term, not a cosmological constant.
  P5 [E4] Prop 42.1's Green function by partial fractions (brief II.6): the closed form
          (pi - chi)/2 cos 2chi + sin(chi)/3 - sin(2chi)/8 has sine coefficients n/(n^2 - 4) for
          n >= 3 and 0 for n = 1, 2, and divided by 2 pi^2 sin chi it is canon's G(chi).
  P6 [E4] Prop 4a.2d (brief II.2): Identities 2 and 3 hold, and h = sech(sigma) f carries
          Identity 3 into Identity 2 in one line (cosh^3 . 2 sech^2 . sech = 2).
  P7 [E4] the collar's slots (brief III.3, point 2, corrected). In the Euclidean chiral basis
          gamma_4 gamma_a is chirality-diagonal and gamma_4 is off-diagonal, so in
          gamma^n(D + m) = d_n + Dslash_Y + K/2 + gamma^n m the mean curvature sits in a
          diagonal slot and the mass in the off-diagonal one (Prop 4b.2's m gamma_4). On the round
          leaf B = Dslash + 3/(2a) has the lopsided spectrum {(k+3)/a, -k/a}: K/2 is a
          three-dimensional Dirac mass for the leaf's operator (Prop 4b.6's bias), not the
          four-dimensional one.
  P8 [E4] three generations from K (brief III.3, point 4): for real symmetric 3x3 matrices the
          commutator is antisymmetric and its determinant vanishes, so mass matrices built from
          the real shape operator have Jarlskog invariant zero; generic Hermitian ones do not.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


mp.mp.dps = 30

# ---------------------------------------------------------------- P1
print("P1  Theorem 15.1(a'): the exceptional set is real")
lam = [1, 4, 9]


def c(i, j, k):
    return sp.LeviCivita(i, j, k) * lam[k]


G = [[[sp.Rational(1, 2) * (c(i, j, k) - c(j, k, i) + c(k, i, j)) for k in range(3)] for j in range(3)] for i in range(3)]


def codazzi(kap):
    return [G[i][j][k] * (kap[j] - kap[k]) - G[j][i][k] * (kap[i] - kap[k])
            for i in range(3) for j in range(i + 1, 3) for k in range(3)]


check("K = diag(-2, 1, 0) satisfies all three Codazzi equations at lambda = (1, 4, 9)",
      set(codazzi([-2, 1, 0])) == {0})
check("and is not umbilic, while a generic diagonal K fails there", set(codazzi([1, 2, 7])) != {0})
mu = [sp.Rational(sum(lam), 2) - x for x in lam]
Ric = [2 * mu[1] * mu[2], 2 * mu[0] * mu[2], 2 * mu[0] * mu[1]]
R = sum(Ric)
M = [-(r - sp.Rational(R, 2)) for r in Ric]
check("R = 0, M = (12, 24, -36), det M = -10368 = -8 s^4 t^4 (s+t)^4 at (1, 2)",
      R == 0 and M == [12, 24, -36] and M[0] * M[1] * M[2] == -10368 == -8 * 1 * 16 * 81, str(M))
mup = [sum(lam) - 2 * x for x in lam]
check("the brief's minors mu_i (sum lambda) are all non-zero there, so its rank claim fails",
      all(m * sum(lam) != 0 for m in mup), str([m * sum(lam) for m in mup]))

# ---------------------------------------------------------------- P2
print("P2  Remark 34j.9's 31/240 by Euler-Maclaurin")
n, u, N, x = sp.symbols('n u N x', positive=True)
F = n**3
check("boundary term -B_4/4! F'''(0) = 1/120 (so 1/(240a) after the 1/(2a))",
      sp.simplify(-sp.bernoulli(4) / sp.factorial(4) * sp.diff(F, n, 3).subs(n, 0)) == sp.Rational(1, 120))
Wf = sp.exp(-x / N**2)
lhs_integrand = (n**3 * Wf.subs(x, n**2 - 1))
sub = sp.simplify((lhs_integrand / n).subs(n, sp.sqrt(u**2 + 1)) * u)     # n dn = u du
check("on [1, oo): n^3 w(n^2-1) dn = (u^2 + 1) u w(u^2) du exactly",
      sp.simplify(sub - (u**2 + 1) * u * Wf.subs(x, u**2)) == 0)
rungs = sp.integrate((u**2 + 1) * u * Wf.subs(x, u**2), (u, 0, sp.oo))
check("which gives only N^4 and N^2 terms (the W_0 and W_2 rungs)", sp.simplify(rungs - (N**4 / 2 + N**2 / 2)) == 0, str(rungs))
a = sp.symbols('a', positive=True)
check("[0, 1] gives 1/4, and 1/(8a) = (1/576 pi^2) int R^2 dV on S^3(a)",
      sp.integrate(n**3, (n, 0, 1)) == sp.Rational(1, 4)
      and sp.simplify((36 / a**4) * 2 * sp.pi**2 * a**3 / (576 * sp.pi**2) - 1 / (8 * a)) == 0)


def walled(f, Nv, top=12):
    return mp.fsum(f(mp.mpf(k), Nv) for k in range(1, int(top * Nv)))


fin = [walled(lambda k, Nv: k**3 * mp.e**(-(k * k - 1) / Nv**2) / 2, Nv) - mp.mpf(Nv)**4 / 4 - mp.mpf(Nv)**2 / 4 for Nv in (100, 200)]
check("Gaussian wall: the action per unit advance leaves 31/240 after the two rungs",
      all(abs(f_ - mp.mpf(31) / 240) < 2e-5 for f_ in fin), ", ".join(mp.nstr(f_, 8) for f_ in fin))

# ---------------------------------------------------------------- P3
print("P3  the gauge bosons leave G alone")
m = sp.symbols('m', positive=True, integer=True)
mult = 2 * (m - 1) * (m + 1)          # Prop 40.1: n(n+2) per sign at frequency n+1 = m
check("transverse 1-form multiplicity at frequency m is 2(m^2 - 1) = 2 lambda_m",
      sp.expand(mult - 2 * (m**2 - 1)) == 0 and all(2 * (k - 1) * (k + 1) == 2 * ((k - 1) * (k + 1)) for k in range(2, 9)))
res = {}
for Nv in (100, 200):
    leaf = walled(lambda k, Nv: (k**3 - k) * mp.e**(-(k * k - 1) / Nv**2), Nv) - mp.mpf(Nv)**4 / 2
    freq = walled(lambda k, Nv: (k**3 - k) * mp.e**(-(k * k) / Nv**2), Nv) - mp.mpf(Nv)**4 / 2
    rough = walled(lambda k, Nv: (k**3 - k) * mp.e**(-(k * k - 2) / Nv**2), Nv) - mp.mpf(Nv)**4 / 2
    res[Nv] = (leaf, freq / Nv**2, rough / Nv**2)
check("one wall on the leaf's level: no N^2 term, finite part -19/120",
      all(abs(res[Nv][0] + mp.mpf(19) / 120) < 1e-4 for Nv in res), ", ".join(mp.nstr(res[Nv][0], 8) for Nv in res))
check("a frequency wall gives -N^2/2 and a rough-Laplacian wall +N^2/2",
      all(abs(res[Nv][1] + 0.5) < 1e-4 and abs(res[Nv][2] - 0.5) < 1e-4 for Nv in res),
      ", ".join(f"{mp.nstr(res[Nv][1],7)}/{mp.nstr(res[Nv][2],7)}" for Nv in res))

# ---------------------------------------------------------------- P4
print("P4  a minimally coupled scalar's well on the de Sitter stack")
s_, nn = sp.symbols('sigma n', positive=True)
fp = sp.exp(-nn * s_) * (nn + sp.tanh(s_))
fm = sp.exp(nn * s_) * (nn - sp.tanh(s_))
op = lambda h: -sp.diff(h, s_, 2) + nn**2 * h - 2 * sp.sech(s_)**2 * h
check("the Jost solutions e^(-+n sigma)(n +- tanh sigma) solve the depth-2 Poschl-Teller operator",
      sp.simplify(op(fp).rewrite(sp.exp)) == 0 and sp.simplify(op(fm).rewrite(sp.exp)) == 0)
W = sp.simplify((fp * sp.diff(fm, s_) - sp.diff(fp, s_) * fm).subs(s_, 0))
Gmin = sp.simplify(fp * fm / W)
check("G_min(sigma, sigma) - G_conf = sech^2(sigma)/(2n(n^2 - 1)); at the reflection leaf 1/(2n(n^2-1))",
      sp.simplify((Gmin - 1 / (2 * nn) - sp.sech(s_)**2 / (2 * nn * (nn**2 - 1))).rewrite(sp.exp)) == 0
      and sp.simplify(Gmin.subs(s_, 0) - nn / (2 * (nn**2 - 1))) == 0)
# Route 2: covariance 1/(2 sigma n l^2) per unit-normalised harmonic, sum_m |Y|^2 = n^2/2 pi^2, |grad Y|^2 -> lambda/l^2
Lam, ell, sig = mp.mpf(1), mp.mpf(1), mp.mpf(1)
ratios = []
for Nv in (400, 1600):
    Nl = Nv
    dgrad = mp.fsum(mp.mpf(k)**2 * (k * k - 1) / (2 * mp.pi**2 * ell**2) / (2 * k * (k * k - 1) * sig * ell**2) for k in range(2, Nl + 1))
    rho = sig / 2 * dgrad
    ratios.append(rho / (mp.mpf(Nl)**2 / (16 * mp.pi**2 * ell**4)))
check("(sigma/2) Delta<|grad f|^2> = (1/8 pi^2 l^4) sum n -> Lambda^2/(16 pi^2 l^2), with sigma cancelling",
      all(abs(r_ - 1) < 4 / 400 for r_ in ratios), ", ".join(mp.nstr(r_, 8) for r_ in ratios))
Lsym, Gs, ls = sp.symbols('Lambda G l', positive=True)
well = Lsym**2 / (16 * sp.pi**2 * ls**2)
rung = (Lsym**2 / (24 * sp.pi**2)) * (6 * sp.pi**2 * ls) / (2 * sp.pi**2 * ls**3)
check("= 3/(8 pi G l^2) with G = 6 pi/Lambda^2; the Einstein-Hilbert rung density is Lambda^2/(8 pi^2 l^2); ratio 1/2",
      sp.simplify(well.subs(Lsym, sp.sqrt(6 * sp.pi / Gs)) - 3 / (8 * sp.pi * Gs * ls**2)) == 0
      and sp.simplify(well / rung) == sp.Rational(1, 2))

# ---------------------------------------------------------------- P5
print("P5  Prop 42.1's Green function by partial fractions")
closed = lambda ch: (mp.pi - ch) / 2 * mp.cos(2 * ch) + mp.sin(ch) / 3 - mp.sin(2 * ch) / 8
coef = [2 / mp.pi * mp.quad(lambda ch: closed(ch) * mp.sin(k * ch), [0, mp.pi / 2, mp.pi]) for k in range(1, 9)]
target = [0, 0] + [mp.mpf(k) / (k * k - 4) for k in range(3, 9)]
check("sine coefficients are n/(n^2 - 4) for n >= 3 and 0 for n = 1, 2",
      max(abs(cf - tg) for cf, tg in zip(coef, target)) < 1e-20)
canon = lambda ch: (mp.pi - ch) * mp.cos(2 * ch) / (4 * mp.pi**2 * mp.sin(ch)) + 1 / (6 * mp.pi**2) - mp.cos(ch) / (8 * mp.pi**2)
check("divided by 2 pi^2 sin chi it is canon's G(chi)",
      all(abs(closed(ch) / (2 * mp.pi**2 * mp.sin(ch)) - canon(ch)) < 1e-25 for ch in (mp.mpf('0.3'), mp.mpf('1.7'), mp.mpf('2.9'))))

# ---------------------------------------------------------------- P6
print("P6  Prop 4a.2d's identities")
nq = sp.symbols('n', positive=True)
h = sp.Function('h')(s_)
f = sp.Function('f')(s_)
D = lambda y: sp.cosh(s_)**2 * (-sp.diff(y, s_, 2) + 2 * sp.tanh(s_) * sp.diff(y, s_) + (nq**2 - 1) * y)
id3 = D(sp.cosh(s_) * h) - sp.cosh(s_)**3 * (-sp.diff(h, s_, 2) + nq**2 * h - 2 * sp.sech(s_)**2 * h)
id2 = D(f) + 2 * f - sp.cosh(s_)**3 * (-sp.diff(sp.sech(s_) * f, s_, 2) + nq**2 * sp.sech(s_) * f)
check("Identity 3 and Identity 2 hold", sp.simplify(id3.rewrite(sp.exp)) == 0 and sp.simplify(id2.rewrite(sp.exp)) == 0)
check("h = sech f turns Identity 3 into Identity 2: cosh^3 . 2 sech^2 . sech = 2",
      sp.simplify(sp.cosh(s_)**3 * 2 * sp.sech(s_)**2 * sp.sech(s_) - 2) == 0)

# ---------------------------------------------------------------- P7
print("P7  the collar's slots")
I2, Z2 = np.eye(2), np.zeros((2, 2))
pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
gam = [np.block([[Z2, -1j * p], [1j * p, Z2]]) for p in pauli] + [np.block([[Z2, I2], [I2, Z2]])]
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
ok_cl = all(np.allclose(gam[a_] @ gam[b_] + gam[b_] @ gam[a_], 2 * (a_ == b_) * np.eye(4)) for a_ in range(4) for b_ in range(4))
diag = lambda A: np.allclose(A @ g5, g5 @ A)
offd = lambda A: np.allclose(A @ g5, -g5 @ A)
check("Euclidean Clifford algebra; gamma_5 diagonal", ok_cl and np.allclose(g5, np.diag(np.diag(g5))))
check("gamma_4 gamma_a is chirality-diagonal (Dslash_Y and K/2 slots); gamma_4 is off-diagonal (the mass slot)",
      all(diag(gam[3] @ gam[a_]) for a_ in range(3)) and diag(np.eye(4)) and offd(gam[3]))
spec = sorted({k + 3 for k in range(6)} | {-k for k in range(6)})
check("on S^3(a), B = Dslash + 3/(2a) has spectrum {(k+3)/a, -k/a}: lopsided, a 3D mass",
      sorted({k + 1.5 + 1.5 for k in range(6)} | {-(k + 1.5) + 1.5 for k in range(6)}) == spec)

# ---------------------------------------------------------------- P8
print("P8  a real shape operator carries no CP phase")
rng = np.random.default_rng(303)
dets_real, dets_herm = [], []
for _ in range(20):
    A_ = rng.normal(size=(3, 3)); A_ = A_ + A_.T
    B_ = rng.normal(size=(3, 3)); B_ = B_ + B_.T
    dets_real.append(abs(np.linalg.det(A_ @ B_ - B_ @ A_)))
    H1 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); H1 = H1 + H1.conj().T
    H2 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); H2 = H2 + H2.conj().T
    dets_herm.append(abs(np.linalg.det(H1 @ H2 - H2 @ H1)))
check("real symmetric: det[A, B] = 0 (Jarlskog zero); generic Hermitian: non-zero",
      max(dets_real) < 1e-9 and min(dets_herm) > 1e-6, f"max real {max(dets_real):.1e}, min Hermitian {min(dets_herm):.2e}")

print()
print(f"test_303: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
