"""x20b -- three small checks behind NOTES 17.3, registered after re-reading my own draft of that section.

The draft said the leaf's sech^2 is "a one-sided profile convolved with its own reflection". The convolution is
right; "one-sided" was not checked. Claims registered before the first run (15 November, late evening).

 W1. |Gamma(1 + ik)|^2 = pi k/sinh(pi k)                                   (k = 1.3)
 W2. With g(u) = exp(u - e^u), the law of ln e for a unit exponential clock e,
        int g(u + v) g(v) dv = (1/4) sech^2(u/2)                           (u = 0.7)
     so the leaf's Schoenberg function is the law of ln(e/e'): two clocks, a profile against its reflection.
 W3. g is NOT one-sided: its mass on u < 0 is 1 - 1/e. (So the draft's word was wrong; the factor Gamma(1 + k)
     is zero-free, but its profile is not causal in the advance variable.)
 W4. The same law, level by level: prod_n (1 + k^2/n^2)^(-1) = pi k/sinh(pi k) is the characteristic function of
     sum_n (e_n - e'_n)/n: one pair of clocks per level, rate n.         (k = 1.3)
 W5. The trivial zeros are where the turn acts trivially: in zeta(s) = 2 sin(pi s/2) int w^(-s)/(e^(2 pi w) - 1) dw
     (x16) the factor sin(pi s/2) = ((-1)^(s/2) - (-1)^(-s/2))/2i vanishes iff the half turn e^(i pi s) = 1, i.e.
     at even s; and zeta(-2), zeta(-4), zeta(-6) = 0 while zeta(-1), zeta(-3) are not.
"""
import mpmath as mp

mp.mp.dps = 30
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


k = mp.mpf('1.3')
gate("W1 |Gamma(1 + ik)|^2 = pi k/sinh(pi k)", abs(abs(mp.gamma(1 + 1j*k))**2 - mp.pi*k/mp.sinh(mp.pi*k)) < mp.mpf(10)**-25)
g = lambda u: mp.exp(u - mp.exp(u))
u0 = mp.mpf('0.7')
conv = mp.quad(lambda v: g(u0 + v)*g(v), mp.linspace(-60, 6, 34))
gate("W2 the law of ln(e/e') is (1/4) sech^2(u/2)", abs(conv - mp.sech(u0/2)**2/4) < mp.mpf(10)**-20)
left = mp.quad(g, mp.linspace(-80, 0, 21))
print(f"      mass of g on u < 0: {mp.nstr(left, 10)};  1 - 1/e = {mp.nstr(1 - mp.exp(-1), 10)}", flush=True)
gate("W3 the one-clock profile is two-sided: mass 1 - 1/e on u < 0", abs(left - (1 - mp.exp(-1))) < mp.mpf(10)**-20)
gate("W4 one pair of clocks per level at rate n gives the same law",
     abs(1/mp.nprod(lambda n: 1 + k*k/(n*n), [1, mp.inf]) - mp.pi*k/mp.sinh(mp.pi*k)) < mp.mpf(10)**-12)
gate("W5 the trivial zeros are the even exponents, where the half turn is trivial",
     all(abs(mp.zeta(-2*n)) < mp.mpf(10)**-25 and abs(mp.exp(1j*mp.pi*(-2*n)) - 1) < mp.mpf(10)**-25 for n in (1, 2, 3))
     and all(abs(mp.zeta(-m)) > mp.mpf(10)**-3 for m in (1, 3)))

print("\nALL PASS" if ok else "\nSOME FAIL")
