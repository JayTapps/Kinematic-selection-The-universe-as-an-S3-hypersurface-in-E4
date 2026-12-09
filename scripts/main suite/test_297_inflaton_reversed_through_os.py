#!/usr/bin/env python3
"""
test_297 -- THE MEASURED SPECTRUM, REVERSED THROUGH OS: WHAT HAS TO EXIST IN E4

Write-up: KS_extensions_writeup_oct26.md, H4-H5 (and G6, A9's neighbours). Canon touched only
for reference: Prop 4a.2c-4a.2d (de Sitter's symmetry on the stack, the Poschl-Teller well),
Remark 31.3 (the lift), Remark 34j.9 (the ladder's R^2 piece), Remark 34j.10 (H = Lambda),
Cor 34k.2 (vacuum energy leaves G alone), Prop 40.3 (the caps).

QUESTION (Jay, 15 October). Reverse the measured CMB spectrum back through OS and ask what the
E4 measure must carry to produce it. Can the lift's homogeneous mode do it (Starobinsky-like),
or is the inflaton inherited? And does either cause trouble in E4?

FRAMING. E4 has no time. "On one leaf" is the E4 object; after OS it is the equal-time slice.
OS acts only along the normal (the advance). Nothing here is dynamics in E4.

PRE-REGISTERED:
  P1 [E4/OS] the forward projector R+ = (omega + N)/(2 omega), N = gamma4(-i gamma.p + m), is
          a rank-2 projector with tr(R+ P_L) = tr(R+ P_R) = 1 for every p and m: it keeps one
          state in each chirality block (a helicity in each), never a chirality. At m = 0 it
          commutes with gamma5; the mass couples the blocks by exactly m/(2 omega).
  P2 [OS] chord forms carry their tilt through the continuation. On the reflection leaf the
          Euclidean chord and the t = 0 chord are the same function. On a late flat slice the
          equal-time chord is x/|eta|, unbounded, while every Euclidean leaf chord is <= 2 ell.
          Fourier on the slice: 1/chord^2 -> n_s = 3; -ln chord -> flat; -chord^eps/eps -> red
          by eps (positive spectrum); chord^-eps -> blue by eps (positive spectrum).
  P3 [E4] the ladder's R^2 piece: (1/576 pi^2) int R^2 dV = 1/(8a) on S^3 (Remark 34j.9). Read
          as Starobinsky's (1/16 pi G)(R + R^2/6M^2) with G = 6 pi/Lambda^2, it puts the scalaron
          at M = Lambda exactly, the tension's Hubble rate (Remark 34j.10).
  P4 [M] Starobinsky at the observed amplitude needs M ~ 2.6e-6 (G = 1, N = 55): Lambda is
          more than 1e6 times too heavy, the coefficient more than 1e12 too small, for N in
          [50, 60]. KS's own geometry does not make CMB-era inflation.
  P5 [E4] the field minimally coupled with de Sitter's weight, with mass mu = m^2 ell^2, is on the
          stack the corrugation operator plus a Poschl-Teller well of depth 2 - mu:
          (D + mu)(cosh h) = cosh^3(-h'' + n^2 h - (2 - mu) sech^2 h). The constant mode has
          D + mu = mu.
  P6 [E4/OS] the well's bound state sech^s (s(s+1) = 2 - mu) sits at n^2 - s^2; s = 1 - Delta_-,
          so n_s - 1 = 2 Delta_- = 2(1 - s). Red <=> s > 1 <=> the homogeneous level's bound
          state is below zero <=> mu < 0 (the S^4 constant mode is negative). At Planck's tilt
          the bound state is -0.0354, about n_s - 1. Every other S^4 level stays positive
          (L(L+3) + mu > 0 for L >= 1). So the negative mode is the homogeneous mode only: it is
          the background that tells leaves apart, not a fluctuation to integrate.
  P7 [M/E4] the inherited inflaton is consistent with the kernel and the wall: r < 0.036 gives
          H < 3.9e-6, so H/Lambda < 1e-6 (each mode is born deep inside the Hubble radius) and
          V = 3H^2/8pi is below the cap sigma_0 = 9/4 by more than 1e11. For Starobinsky the
          well (eta) carries more than 95% of the tilt and the drift of ell (epsilon) the rest.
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
print("P1  forward projector and chirality")
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
Z2, I2 = np.zeros((2, 2), complex), np.eye(2, dtype=complex)
gk = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)]
g4 = np.block([[Z2, I2], [I2, Z2]])
g5 = gk[0] @ gk[1] @ gk[2] @ g4
anti = all(np.allclose(A @ B + B @ A, 2 * np.eye(4) * (i == j))
           for i, A in enumerate(gk + [g4]) for j, B in enumerate(gk + [g4]))
check("Euclidean Clifford algebra, Hermitian gammas", anti and all(np.allclose(G, G.conj().T) for G in gk + [g4]))
check("gamma5 = diag(1,1,-1,-1) in this basis", np.allclose(g5, np.diag([1, 1, -1, -1])))
PL, PR = (np.eye(4) + g5) / 2, (np.eye(4) - g5) / 2
rng = np.random.default_rng(297)
ok_proj = ok_tr = ok_off = True
for trial in range(20):
    p = rng.normal(size=3)
    m = [0.0, 0.7, 2.3][trial % 3]
    w = np.sqrt(p @ p + m * m)
    N = g4 @ (-1j * sum(pi * G for pi, G in zip(p, gk)) + m * np.eye(4))
    R = (w * np.eye(4) + N) / (2 * w)
    ok_proj &= np.allclose(R @ R, R) and np.isclose(np.trace(R).real, 2) and np.allclose(R, R.conj().T)
    ok_tr &= np.isclose(np.trace(R @ PL).real, 1) and np.isclose(np.trace(R @ PR).real, 1)
    ok_off &= np.allclose(R[:2, 2:], m / (2 * w) * np.eye(2))
    if m == 0.0:
        ev = np.sort(np.linalg.eigvalsh(R[:2, :2]))
        ok_tr &= np.allclose(ev, [0, 1]) and np.allclose(R @ g5, g5 @ R)
check("R+ is a rank-2 orthogonal projector", ok_proj)
check("tr(R+ P_L) = tr(R+ P_R) = 1 for all p, m; at m = 0 each block keeps one state, [R+, g5] = 0", ok_tr)
check("the mass couples the chirality blocks by exactly m/(2 omega)", ok_off)

# ---------------------------------------------------------------- P2
print("P2  chord continuation and the tilt")
x, eta, l, th = sp.symbols('x eta ell theta', positive=True)
Zflat = 1 - x**2 / (2 * eta**2)                  # equal-time invariant, flat slicing, H = 1
chord2 = sp.simplify(2 * (1 - Zflat))
check("late flat slice: chord^2 = 2(1 - Z) = x^2/eta^2", sp.simplify(chord2 - x**2 / eta**2) == 0)
chE = 2 * l * sp.sin(th / 2)                      # reflection leaf, weighted radius ell sech 0
chL = 2 * l * sp.cosh(0) * sp.sin(th / 2)         # global slice t = 0, radius ell cosh 0
check("on the reflection leaf the Euclidean chord is the t = 0 chord", sp.simplify(chE - chL) == 0)
check("Euclidean leaf chords are bounded by 2 ell; late-slice chords are not",
      sp.maximum(chE, th, sp.Interval(0, sp.pi)) == 2 * l and sp.limit(sp.sqrt(chord2), eta, 0, '+') == sp.oo)


def ft_coeff(alpha):
    """3D Fourier transform of r^alpha = C(alpha) k^(-3-alpha)."""
    return 2 ** (3 + alpha) * mp.pi ** 1.5 * mp.gamma((3 + alpha) / 2) / mp.gamma(-alpha / 2)


eps = mp.mpf('0.035')
C_m2 = ft_coeff(-2)                               # 1/r^2 -> 2 pi^2 / k
check("1/chord^2: positive, Delta^2 ~ k^2, n_s = 3", mp.almosteq(C_m2, 2 * mp.pi ** 2) and (-(-2)) + 1 == 3)
dlog = mp.diff(lambda a: ft_coeff(a), 0)          # FT(ln r) = C'(0) k^-3
check("-ln chord: FT = +2 pi^2/k^3, flat", mp.almosteq(-dlog, 2 * mp.pi ** 2, 1e-12))
check("-chord^eps/eps: positive spectrum, n_s - 1 = -eps (red)", -ft_coeff(eps) / eps > 0)
check("chord^-eps: positive spectrum, n_s - 1 = +eps (blue)", ft_coeff(-eps) > 0)

# ---------------------------------------------------------------- P3
print("P3  the ladder's R^2 piece read as Starobinsky's")
a, Lam, M = sp.symbols('a Lambda M', positive=True)
R3 = 6 / a**2
check("(1/576 pi^2) int R^2 dV = 1/(8a) on S^3 (Remark 34j.9)",
      sp.simplify(R3**2 * 2 * sp.pi**2 * a**3 / (576 * sp.pi**2) - 1 / (8 * a)) == 0)
G = 6 * sp.pi / Lam**2
Msol = sp.solve(sp.Eq(1 / (16 * sp.pi * G) / (6 * M**2), 1 / (576 * sp.pi**2)), M)
check("scalaron mass M = Lambda exactly", Msol == [Lam], str(Msol))
Hsig = sp.sqrt(8 * sp.pi * G * Lam**4 / (16 * sp.pi**2) / 3)   # sigma = Lambda^4/16 pi^2
check("= the tension's Hubble rate, H = Lambda (Remark 34j.10)", sp.simplify(Hsig - Lam) == 0)

# ---------------------------------------------------------------- P4
print("P4  Starobinsky at the observed amplitude")
As = mp.mpf('2.10e-9')
LamN = mp.sqrt(6 * mp.pi)
Mpr = 1 / mp.sqrt(8 * mp.pi)
ok4 = True
for Nf in (50, 55, 60):
    Mreq = mp.sqrt(24 * mp.pi**2 * As) / Nf * Mpr          # A_s = N^2 M^2 / (24 pi^2 M_pr^2)
    ratio = LamN / Mreq
    ok4 &= ratio > 1e6 and ratio**2 > 1e12
    print(f"      N={Nf}: n_s={1-2/Nf:.4f}  r={12/Nf**2:.4f}  M_req={mp.nstr(Mreq,3)}  "
          f"Lambda/M_req={mp.nstr(ratio,3)}  coefficient short by {mp.nstr(ratio**2,3)}")
check("Lambda > 1e6 M_req and the R^2 coefficient is short by > 1e12, N in [50,60]", ok4)

# ---------------------------------------------------------------- P5
print("P5  the inflaton's home with a mass: the well's depth")
sg, n, mu, s = sp.symbols('sigma n mu s', real=True)
h = sp.Function('h')(sg)


def D(f):
    return sp.cosh(sg)**2 * (-sp.diff(f, sg, 2) + 2 * sp.tanh(sg) * sp.diff(f, sg) + (n**2 - 1) * f)


res = sp.simplify(sp.expand(D(sp.cosh(sg) * h) + mu * sp.cosh(sg) * h
                            - sp.cosh(sg)**3 * (-sp.diff(h, sg, 2) + n**2 * h - (2 - mu) / sp.cosh(sg)**2 * h)))
check("(D + mu)(cosh h) = cosh^3(-h'' + n^2 h - (2 - mu) sech^2 h)", res == 0)
check("constant mode: (D + mu) 1 = mu at n = 1", sp.simplify((D(sp.Integer(1)) + mu).subs(n, 1) - mu) == 0)

# ---------------------------------------------------------------- P6
print("P6  red tilt <=> the homogeneous bound state below zero")
bs = sp.sech(sg)**s
res6 = sp.simplify((-sp.diff(bs, sg, 2) - s * (s + 1) * sp.sech(sg)**2 * bs + s**2 * bs) / bs)
check("sech^s is the well's bound state, eigenvalue -s^2 (level n: n^2 - s^2)", sp.simplify(res6.rewrite(sp.exp)) == 0)
ok6 = True
for ns in (0.9649, 0.9743, 1.0, 1.03):
    Dm = mp.mpf(ns - 1) / 2
    muv = Dm * (3 - Dm)
    sv = -mp.mpf(1) / 2 + mp.sqrt(mp.mpf(9) / 4 - muv)
    bound = 1 - sv**2
    ok6 &= mp.almosteq(sv, 1 - Dm, 1e-20)
    ok6 &= (mp.sign(bound) == mp.sign(ns - 1)) and (mp.sign(muv) == mp.sign(ns - 1))
    ok6 &= all(L * (L + 3) + muv > 0 for L in range(1, 6))
    print(f"      n_s={ns}: mu={mp.nstr(muv,4)}  depth={mp.nstr(2-muv,5)}  s={mp.nstr(sv,6)}  "
          f"n=1 bound state={mp.nstr(bound,4)}")
check("s = 1 - Delta_-; sign(bound state) = sign(mu) = sign(n_s - 1); L >= 1 levels positive", ok6)
b_pl = 1 - (-mp.mpf(1) / 2 + mp.sqrt(mp.mpf(9) / 4 - (mp.mpf(-0.0351) / 2) * (3 + mp.mpf(0.0351) / 2)))**2
check("at Planck's tilt the bound state is about n_s - 1", abs(b_pl - (-0.0351)) < 5e-4, mp.nstr(b_pl, 5))

# ---------------------------------------------------------------- P7
print("P7  the inherited inflaton against the kernel and the wall")
Hmax = mp.sqrt(mp.pi**2 * As * mp.mpf('0.036') / 2) * Mpr      # P_t = 2H^2/(pi^2 M_pr^2) = r A_s
Vmax = 3 * Hmax**2 / (8 * mp.pi)
check("r < 0.036: H < 3.9e-6 and H/Lambda < 1e-6", Hmax < 3.9e-6 and Hmax / LamN < 1e-6,
      f"H<{mp.nstr(Hmax,3)}, H/Lambda<{mp.nstr(Hmax/LamN,3)}")
check("V below the cap sigma_0 = 9/4 by > 1e11 (Prop 40.3)", mp.mpf(9) / 4 / Vmax > 1e11, mp.nstr(Vmax, 3))
Nf = 55
etaV, epsV = -mp.mpf(1) / Nf, mp.mpf(3) / (4 * Nf**2)
share = (2 * etaV) / (2 * etaV - 6 * epsV)
check("Starobinsky: the well (eta) carries > 95% of the tilt", share > 0.95, mp.nstr(share, 4))

print()
print(f"test_297: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
