#!/usr/bin/env python3
"""test_734 -- two side-note results of the Gemini web app (12 December), checked independently: the Mobius-bubble entropy
ceiling is one nat exactly on S^3, and on S^5 the zeta count of every higher-spin TT field is a conformal Killing count.

Pre-registered checks:

  P1  On S^n with the uniform probability measure, the Mobius factor u_b = (1 - b^2)/(1 - 2b cos chi + b^2) and the density
      u_b^p / int u_b^p: as b -> 1 its entropy tends to the Beta(n/2 - p, n/2) || Beta(n/2, n/2) divergence for p < n/2,
      by direct quadrature at b = 1 - 10^-5 against the closed form (n, p) = (3, 1), (4, 1), (5, 1), (5, 3/2), (6, 2).
  P2  At p = 1 the closed form is ln((n - 2)/(2(n - 1))) + psi(n - 1) - psi(n/2 - 1): exactly 1 nat at n = 3, and
      3/2 - ln 3 at n = 4, ln(3/2) - 1/6 at n = 5; of n = 3..12 only n = 3 gives 1.
  P3  The Yamabe density u_b^{n-2}: subcritical (finite ceiling, 1 nat) only at n = 3. At n = 4 it is critical (p = n/2):
      with L = ln(1/(1-b)) the mass spreads evenly in ln(chi) between 1 - b and 1, so the entropy is (n/2) L - ln L + O(1),
      not L - ln L as the side note has it; at n = 5 (p > n/2) it concentrates, n L + O(1). By quadrature at
      b = 1 - 10^-3, 10^-5, 10^-7: the increments match (n/2) dL - d(ln L) at n = 4 and n dL at n = 5, to 3%.
  P4  On S^5 the TT_s harmonics are the SO(6) irreps (l, s, 0), l >= s, with B = N = l + 2. Their Weyl dimension equals
      (s + 1)^2/12 * N^2 (N^2 - (s + 1)^2) for s = 0..8 and N up to 30 (s = 0: the scalar harmonics).
  P5  zeta_{B|TT_s}(0) = sum_{N=1}^{s} (s+1)^2 N^2 ((s+1)^2 - N^2)/12, since the polynomial part sum of c_k zeta(-k) vanishes
      (zeta(-2) = zeta(-4) = 0); it equals s (s+1)^3 (s+2)(2s+1)(2s+3)/360 = 1, 21, 168, ... and equals the dimension of the
      so(7) irrep with highest weight (s-1, s-1, 0), the rank-(s-1) conformal Killing tensors of S^5, for s = 1..8. At s = 2
      this is 21 = dim SO(6,1), canon's count in every odd dimension (row 191).
  P6  The same on S^3: TT_s (s >= 1) is the SO(4) irreps (l, +-s), dimension 2(N^2 - s^2) together with N = l + 1, so
      zeta(0) = s^2 + 2 sum_{N=1}^{s} (s^2 - N^2), which is the dimension of the so(5) irrep (s-1, s-1), the rank-(s-1)
      conformal Killing tensors of S^3, s(4s^2 - 1)/3, for s = 1..12 (cubics, so for every s): 1, 10, 35, ... At s = 2 it is canon's count of ten (dim SO(4,1)).
  C1  Control: a wrong B (N = l + 3) moves zeta(0) off the conformal Killing count (to 62/45, 231/10, ... ).
  C2  Control: the Yamabe density at n = 3 with b closer to 1 stays at 1 nat (no hidden growth).

Run under python3 -I; exits 0 iff every check passes.
"""
import sys
import mpmath as mp
mp.mp.dps = 30
fails = 0
def check(name, ok, detail=""):
    global fails
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    fails += (not ok)

def entropy(n, p, b):
    w = lambda c: mp.sin(c) ** (n - 1)
    Z0 = mp.quad(w, [0, mp.pi])
    u = lambda c: (1 - b * b) / (1 - 2 * b * mp.cos(c) + b * b)
    pts = [0, 1e-4, 1e-3, 1e-2, 0.1, mp.pi]
    Zp = mp.quad(lambda c: u(c) ** p * w(c), pts) / Z0
    f = lambda c: (u(c) ** p / Zp) * mp.log(u(c) ** p / Zp) * w(c)
    return mp.quad(f, pts) / Z0

def beta_kl(a1, b1, a2, b2):   # KL(Beta(a1,b1) || Beta(a2,b2))
    B = mp.beta
    return (mp.log(B(a2, b2) / B(a1, b1)) + (a1 - a2) * mp.digamma(a1) + (b1 - b2) * mp.digamma(b1)
            + (a2 - a1 + b2 - b1) * mp.digamma(a1 + b1))

cases = [(3, 1), (4, 1), (5, 1), (5, mp.mpf(3) / 2), (6, 2)]
errs = []
for n, p in cases:
    E = entropy(n, p, 1 - mp.mpf(10) ** -5); K = beta_kl(mp.mpf(n) / 2 - p, mp.mpf(n) / 2, mp.mpf(n) / 2, mp.mpf(n) / 2); errs.append(abs(E - K))
check("P1 the ceiling is the Beta divergence for p < n/2", max(errs) < 2e-3, "largest gap at b = 1 - 1e-5: %.1e" % max(errs))
cf = lambda n: mp.log(mp.mpf(n - 2) / (2 * (n - 1))) + mp.digamma(n - 1) - mp.digamma(mp.mpf(n) / 2 - 1)
vals = {n: cf(n) for n in range(3, 13)}
ok2 = (abs(vals[3] - 1) < 1e-25 and abs(vals[4] - (mp.mpf(3) / 2 - mp.log(3))) < 1e-25 and abs(vals[5] - (mp.log(mp.mpf(3) / 2) - mp.mpf(1) / 6)) < 1e-25
       and all(abs(vals[n] - 1) > 0.3 for n in range(4, 13)) and all(abs(vals[n] - beta_kl(mp.mpf(n) / 2 - 1, mp.mpf(n) / 2, mp.mpf(n) / 2, mp.mpf(n) / 2)) < 1e-25 for n in range(3, 13)))
check("P2 at p = 1 the ceiling is exactly one nat on S^3 and on no other sphere", ok2, "n = 3: %s; n = 4: %.5f; n = 5: %.5f" % (mp.nstr(vals[3], 20), vals[4], vals[5]))
e3 = [entropy(3, 1, 1 - mp.mpf(10) ** -k) for k in (3, 5, 7)]; e4 = [entropy(4, 2, 1 - mp.mpf(10) ** -k) for k in (3, 5, 7)]; e5 = [entropy(5, 3, 1 - mp.mpf(10) ** -k) for k in (3, 5, 7)]
Ls = [mp.log(mp.mpf(10) ** k) for k in (3, 5, 7)]
pred4 = [2 * (Ls[i + 1] - Ls[i]) - (mp.log(Ls[i + 1]) - mp.log(Ls[i])) for i in (0, 1)]; pred5 = [5 * (Ls[i + 1] - Ls[i]) for i in (0, 1)]
ok3 = (abs(e3[-1] - 1) < 1e-3 and all(abs((e4[i + 1] - e4[i]) / pred4[i] - 1) < .03 for i in (0, 1))
       and all(abs((e5[i + 1] - e5[i]) / pred5[i] - 1) < .03 for i in (0, 1))
       and all(abs((e4[i + 1] - e4[i]) / ((Ls[i + 1] - Ls[i]) - (mp.log(Ls[i + 1]) - mp.log(Ls[i]))) - 1) > .5 for i in (0, 1)))
check("P3 the Yamabe density: one nat on S^3; on S^4 (n/2) L - ln L, not L - ln L; on S^5 n L", ok3,
      "S^3: %s; S^4: %s; S^5: %s" % tuple(" ".join("%.3f" % float(x) for x in e) for e in (e3, e4, e5)))

def weyl_D3(l1, l2, l3):   # dimension of the SO(6) irrep with highest weight (l1, l2, l3)
    L = [l1 + 2, l2 + 1, l3]; R = [2, 1, 0]; num = den = mp.mpf(1)
    for i in range(3):
        for j in range(i + 1, 3): num *= (L[i] ** 2 - L[j] ** 2); den *= (R[i] ** 2 - R[j] ** 2)
    return num / den
def weyl_B3(l1, l2, l3):   # dimension of the so(7) irrep with highest weight (l1, l2, l3)
    L = [l1 + mp.mpf(5) / 2, l2 + mp.mpf(3) / 2, l3 + mp.mpf(1) / 2]; R = [mp.mpf(5) / 2, mp.mpf(3) / 2, mp.mpf(1) / 2]; num = den = mp.mpf(1)
    for i in range(3):
        num *= L[i]; den *= R[i]
        for j in range(i + 1, 3): num *= (L[i] ** 2 - L[j] ** 2); den *= (R[i] ** 2 - R[j] ** 2)
    return num / den
ok4 = all(abs(weyl_D3(N - 2, s, 0) - mp.mpf((s + 1) ** 2) / 12 * N ** 2 * (N ** 2 - (s + 1) ** 2)) < 1e-20 for s in range(0, 9) for N in range(s + 2, 31))
check("P4 the TT_s multiplicities on S^5 are (s+1)^2 N^2 (N^2 - (s+1)^2)/12", ok4)
def zeta0(s, shift=2):
    # zeta(0) of B on TT_s with multiplicity polynomial d(N) = g N^2 (N^2 - (s+1)^2), sum from N = s + shift (shift 2: the true one)
    g = mp.mpf((s + 1) ** 2) / 12
    if shift == 2: return g * sum(N ** 2 * ((s + 1) ** 2 - N ** 2) for N in range(1, s + 1)) - g * 0   # N = s + 1 is a root
    # wrong B: N' = N + 1 relabels the same multiplicities; d as a polynomial in N' is no longer even, so odd zetas enter
    import sympy as sp
    x = sp.symbols('x'); d = sp.expand(sp.Rational((s + 1) ** 2, 12) * (x - 1) ** 2 * ((x - 1) ** 2 - (s + 1) ** 2))
    poly = sp.Poly(d, x); tot = sum(c * sp.zeta(-k) for (k,), c in poly.terms())
    return mp.mpf(sp.N(tot - sum(d.subs(x, Np) for Np in range(1, s + 3)), 30))
rows = []
for s in range(1, 13):
    z = zeta0(s); f = mp.mpf(s * (s + 1) ** 3 * (s + 2) * (2 * s + 1) * (2 * s + 3)) / 360; k = weyl_B3(s - 1, s - 1, 0); rows.append((s, z, f, k))
check("P5 zeta(0) on TT_s(S^5) is the rank-(s-1) conformal Killing count, the so(7) irrep (s-1, s-1, 0)",
      all(abs(z - f) < 1e-20 and abs(z - k) < 1e-20 for s, z, f, k in rows) and rows[1][1] == 21,
      " ".join("s=%d:%d" % (s, int(z)) for s, z, f, k in rows))
def weyl_B2(a, b): return mp.mpf((2 * a + 3) * (2 * b + 1) * (a - b + 1) * (a + b + 2)) / 6
r3 = [(s_, s_ ** 2 + 2 * sum(s_ ** 2 - N ** 2 for N in range(1, s_ + 1)), weyl_B2(s_ - 1, s_ - 1)) for s_ in range(1, 13)]
check("P6 on S^3 too: zeta(0) on TT_s is the rank-(s-1) conformal Killing count, the so(5) irrep (s-1, s-1); s = 2 gives ten",
      all(abs(z - k) < 1e-20 and z == a * (4 * a * a - 1) / 3 for a, z, k in r3) and r3[1][1] == 10, " ".join("s=%d:%d" % (a, z) for a, z, _ in r3))
check("C1 control: B = l + 3 moves zeta(0) off the count", all(abs(zeta0(s, 3) - weyl_B3(s - 1, s - 1, 0)) > 0.1 for s in range(1, 5)))
check("C2 control: S^3's Yamabe ceiling stays at one nat closer to b = 1", abs(entropy(3, 1, 1 - mp.mpf(10) ** -9) - 1) < 1e-4)
sys.exit(1 if fails else 0)
