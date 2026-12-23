#!/usr/bin/env python3
"""
test_304 -- THE EXPLICIT FORMULA ON THE STACK: THE ZEROS SEE THE IGNITIONS, THE GAUSSIAN WALL IS
RIEMANN'S THETA, AND WHICH POSITIVITY RH NEEDS

Write-up: KS_extensions_writeup_oct26.md, Part L (L10). Canon used: §44 (Props 44.1-44.4,
§44.5), §42.1 (the lift is the Liouville field), Remark 34j.10 (the cutoff leaf), §34g
(Alexandrov-Fenchel), test_301's smooth wall.

FRAMING. [E4] sigma = ln a is the advance; s is the Mellin variable conjugate to it (Prop 44.1,
half-densities). s - 1/2 = delta + i gamma acts along the advance as e^(delta sigma) e^(i gamma
sigma): gamma is turning, delta is stretching. Statements are labelled [E4], [OS] or [M].

PRE-REGISTERED:
  P1 [E4] the zeros see the ignitions (Landau 1911). With the first 200 zeros, sum over
          gamma <= T of cos(gamma ln x) = -(T/2 pi) Lambda(x)/sqrt(x) + O(log T): within 15% at
          every prime power x <= 13 and small at x = 6, 10, 12. Read on the stack: the zeros, as
          turning rates along the advance, interfere at exactly the ignition steps ln n of Prop
          44.3, with the von Mangoldt weight of Prop 44.3 and the half-density 1/sqrt n of Prop
          44.1. A scan in sigma finds the deepest dips at ln 2, 3, 4, 5, 7, 8, 9, 11, 13.
  P2 [E4] the Gaussian wall is Riemann's theta. The walled level count theta(a) = sum over
          integers n of exp(-pi (n/(Lambda a))^2), taken as the half-density theta(a)/a, is fixed
          by Prop 44.1's unitary reflection through the leaf a = 1/Lambda, Remark 34j.10's leaf.
  P3 [E4] its Mellin transform across the stack is the completed zeta function, gamma factor
          included: int a^(s-2) (theta(a) - 1) da = pi^(-w/2) Gamma(w/2) zeta(w) at w = 1 - s,
          equal to its value at s (the functional equation), for s = -1, -2.5, -3.5.
  P4 [E4] the mode count (multiplicity n^2) gives the completed zeta at 2u - 2 times (u-1)/pi.
          The wall on the slope spectrum instead, exp(-pi (n^2 - 1) y), differs by the
          level-independent factor e^(pi y) and its Mellin transform is not the completed zeta:
          exactness needs the conformal levels n, the condition Prop 44.3 already names.
  P5 [E4] Riemann's integral is one side of the reflection leaf plus its mirror:
          Lambda(s) = -1/s - 1/(1-s) + int_1^oo omega(x)(x^(s/2) + x^((1-s)/2)) dx/x, at s = 2, 3,
          on the line at s = 1/2 + 10i (where it is real) and at the first zero (where it vanishes).
  P6 [E4] xi'/xi is the mean advance. For real s, d/ds ln M(s) = <ln a> under the tilted weight
          (checked at s = -1.5); xi'(1/2) = 0 (the reflection); Re xi'/xi > 0 at sample points
          right of the line and < 0 at the mirror points left of it (Lagarias's criterion, here
          consistent with the low zeros).
  P7 [E4] which positivity. Lambda(n) >= 0 at every ignition and -zeta'/zeta(3) = sum
          Lambda(n) n^(-3): the free positivity, which reaches only Re s = 1. After the
          continuum is subtracted the weights are Lambda(n) - 1, negative at n = 6 and at most n.
          Polya's kernel Phi(u), the walled count along the advance, falls faster than any
          exponential (Phi(u+1/4)/Phi(u) -> 0), so it is not a positive mixture of decaying modes
          and reflection positivity cannot act on it directly.
"""
import sys
import math
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


mp.mp.dps = 25


def vm(k):
    for p in range(2, k + 1):
        if k % p == 0:
            q = k
            while q % p == 0:
                q //= p
            return math.log(p) if q == 1 else 0.0
    return 0.0


# ---------------------------------------------------------------- P1
print("P1  the zeros see the ignitions (Landau)")
NZ = 200
g = [float(mp.zetazero(k).imag) for k in range(1, NZ + 1)]
T = g[-1]
S = lambda xv: sum(math.cos(gg * math.log(xv)) for gg in g)
pp = [2, 3, 4, 5, 7, 8, 9, 11, 13]
rel = {xv: S(xv) / (-(T / (2 * math.pi)) * vm(xv) / math.sqrt(xv)) for xv in pp}
check("prime powers: sum cos(gamma ln x) within 15% of -(T/2pi) Lambda(x)/sqrt x",
      all(abs(r - 1) < 0.15 for r in rel.values()), ", ".join(f"{xv}:{rel[xv]:.3f}" for xv in pp))
depth2 = (T / (2 * math.pi)) * math.log(2) / math.sqrt(2)
check("non-prime-powers 6, 10, 12: under 15% of the depth at 2",
      all(abs(S(xv)) < 0.15 * depth2 for xv in (6, 10, 12)), ", ".join(f"{xv}:{S(xv):.2f}" for xv in (6, 10, 12)))
grid = [0.3 + 0.0005 * k for k in range(int((2.65 - 0.3) / 0.0005))]
Fv = [S(math.exp(sv)) for sv in grid]
thr = -0.25 * max(abs(v) for v in Fv)
dips = [grid[k] for k in range(1, len(Fv) - 1) if Fv[k] < Fv[k - 1] and Fv[k] < Fv[k + 1] and Fv[k] < thr]
check("the deepest dips along the advance sit at ln 2, 3, 4, 5, 7, 8, 9, 11, 13",
      len(dips) == len(pp) and all(abs(d - math.log(xv)) < 0.006 for d, xv in zip(dips, pp)),
      ", ".join(f"{d:.3f}" for d in dips))

# ---------------------------------------------------------------- P2
print("P2  the Gaussian wall is Riemann's theta")
th = lambda y: mp.jtheta(3, 0, mp.e**(-mp.pi * y)) if y >= 1 else mp.jtheta(3, 0, mp.e**(-mp.pi / y)) / mp.sqrt(y)
theta_a = lambda aa: mp.nsum(lambda k: mp.e**(-mp.pi * k**2 / aa**2), [-mp.inf, mp.inf])     # Lambda = 1: cutoff leaf a = 1
phi = lambda aa: theta_a(aa) / aa
Uphi = lambda aa: phi(1 / aa) / aa
check("the half-density theta(a)/a is fixed by Prop 44.1's reflection through a = 1/Lambda",
      all(abs(phi(aa) - Uphi(aa)) < 1e-20 for aa in (mp.mpf('0.37'), mp.mpf('0.8'), mp.mpf('2.6'))))

# ---------------------------------------------------------------- P3
print("P3  its Mellin transform across the stack is the completed zeta")
Xi = lambda w: mp.pi**(-w / 2) * mp.gamma(w / 2) * mp.zeta(w)
lev = lambda y: (th(y) - 1) / 2          # sum_{n>=1} exp(-pi n^2 y), y = 1/(Lambda a)^2
ok3 = True
det3 = []
for s in (mp.mpf(-1), mp.mpf('-2.5'), mp.mpf('-3.5')):
    Mv = mp.quad(lambda y: y**((1 - s) / 2 - 1) * lev(y), [0, mp.mpf('0.001'), mp.mpf('0.01'), mp.mpf('0.1'), 1, mp.inf])
    ok3 &= abs(Mv - Xi(1 - s)) < 1e-15 and abs(Xi(1 - s) - Xi(s)) < 1e-15
    det3.append(f"s={mp.nstr(s,3)}: {mp.nstr(Mv,12)}")
check("int a^(s-2)(theta - 1) da = pi^(-w/2) Gamma(w/2) zeta(w) at w = 1 - s, = its value at s", ok3, "; ".join(det3))

# ---------------------------------------------------------------- P4
print("P4  the mode count, and the slope wall")
modes = lambda y: -mp.diff(lev, y) / mp.pi
ok4 = True
for uu in (mp.mpf(3), mp.mpf('4.5')):
    Mv = mp.quad(lambda y: y**(uu - 1) * modes(y), [0, mp.mpf('0.01'), mp.mpf('0.1'), 1, 10, mp.inf])
    ok4 &= abs(Mv - (uu - 1) / mp.pi * Xi(2 * uu - 2)) < 1e-15
check("multiplicity n^2: (u-1)/pi times the completed zeta at 2u - 2", ok4)
s0 = mp.mpf(3)
slope = mp.quad(lambda y: y**(s0 / 2 - 1) * mp.e**(mp.pi * y) * lev(y), [0, mp.mpf('0.01'), mp.mpf('0.1'), 1, 10, mp.inf])
check("the slope-spectrum wall carries e^(pi y) and its Mellin transform is not the completed zeta",
      abs(slope - Xi(s0)) > 1e-2, f"{mp.nstr(slope,10)} vs {mp.nstr(Xi(s0),10)}")

# ---------------------------------------------------------------- P5
print("P5  Riemann's integral: one side of the reflection leaf plus its mirror")
omega = lambda xx: lev(xx)
one_sided = lambda s: -1 / s - 1 / (1 - s) + mp.quad(lambda xx: omega(xx) * (xx**(s / 2) + xx**((1 - s) / 2)) / xx, [1, 4, mp.inf])
ok5 = all(abs(one_sided(s) - Xi(s)) < 1e-15 for s in (mp.mpf(2), mp.mpf(3)))
v_line = one_sided(mp.mpf('0.5') + 10j)
rho1 = mp.zetazero(1)
check("Lambda(s) at s = 2, 3 from the one-sided integral", ok5)
check("on the line it is real (s = 1/2 + 10i), and it vanishes at the first zero",
      abs(mp.im(v_line)) < 1e-15 and abs(v_line - Xi(mp.mpf('0.5') + 10j)) < 1e-15 and abs(one_sided(rho1)) < 1e-12,
      f"{mp.nstr(v_line,10)}; |Lambda(rho_1)| = {mp.nstr(abs(one_sided(rho1)),3)}")

# ---------------------------------------------------------------- P6
print("P6  xi'/xi is the mean advance")
s1 = mp.mpf('-1.5')
pts = [0, mp.mpf('0.001'), mp.mpf('0.01'), mp.mpf('0.1'), 1, mp.inf]
Mof = lambda s: mp.quad(lambda y: y**((1 - s) / 2 - 1) * lev(y), pts)          # y = 1/(Lambda a)^2, so ln a = -ln(y)/2
mean_adv = mp.quad(lambda y: -mp.log(y) / 2 * y**((1 - s1) / 2 - 1) * lev(y), pts) / Mof(s1)
hh = mp.mpf('1e-6')
dlog = (mp.log(Mof(s1 + hh)) - mp.log(Mof(s1 - hh))) / (2 * hh)
check("d/ds ln M(s) = <ln a> under the tilted weight (s = -1.5)", abs(dlog - mean_adv) < 1e-8,
      f"{mp.nstr(dlog,12)} vs {mp.nstr(mean_adv,12)}")
xi = lambda s: s * (s - 1) / 2 * Xi(s)
lr = lambda s: mp.diff(xi, s) / xi(s)
check("xi'(1/2) = 0: at the reflection's fixed line the mean advance vanishes", abs(mp.diff(xi, mp.mpf('0.5'))) < 1e-18)
right = [mp.mpc('0.6', '14.13'), mp.mpc('0.75', '21.02'), mp.mpc('0.55', '25.01'), mp.mpc('1.5', '30')]
check("Re xi'/xi > 0 right of the line, < 0 at the mirror points (Lagarias's criterion; low zeros)",
      all(mp.re(lr(s)) > 0 for s in right) and all(mp.re(lr(1 - mp.conj(s))) < 0 for s in right),
      ", ".join(mp.nstr(mp.re(lr(s)), 4) for s in right))

# ---------------------------------------------------------------- P7
print("P7  which positivity")
part = mp.fsum(vm(k) * mp.mpf(k)**-3 for k in range(2, 200001))
check("Lambda(n) >= 0 at every ignition, and -zeta'/zeta(3) = sum Lambda(n) n^-3 (the free positivity)",
      all(vm(k) >= 0 for k in range(2, 2000)) and abs(part + mp.diff(mp.zeta, 3) / mp.zeta(3)) < 1e-9)
neg = sum(1 for k in range(2, 2001) if vm(k) - 1 < 0)
check("after the continuum subtraction the weights Lambda(n) - 1 are negative at n = 6 and at most n",
      vm(6) - 1 < 0 and neg > 1000, f"{neg} of 1999 negative")
Phi = lambda uu: mp.fsum((2 * mp.pi**2 * k**4 * mp.e**(9 * uu) - 3 * mp.pi * k**2 * mp.e**(5 * uu)) * mp.e**(-mp.pi * k**2 * mp.e**(4 * uu)) for k in range(1, 40))
rat = [Phi(uu + mp.mpf('0.25')) / Phi(uu) for uu in (mp.mpf('0.5'), mp.mpf(1), mp.mpf('1.5'))]
check("Polya's kernel falls faster than any exponential (ratios over a fixed step -> 0): not a reflection-positive correlator",
      Phi(0) > 0 and rat[0] > rat[1] > rat[2] and rat[2] < 1e-10, ", ".join(mp.nstr(r_, 3) for r_ in rat))

print()
print(f"test_304: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
