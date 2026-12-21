"""x13 -- three attempts at the positivity, as Jay asked: the wall's complement, Alexandrov-Fenchel, and
the Dyson-gas / Paneitz language. Each claim is stated before the run, including what is expected NOT to work.

PART A. THE WALL'S COMPLEMENT  [E4]
  A1. In the zonal sector with canon's conjugation (psi = sin(chi) * profile, operator -d^2/dchi^2), the
      map chi -> n chi sends level m to level n m: sin(m chi) -> sin(n m chi). It is the n-th power map
      g -> g^n of the leaf S^3 = SU(2) on class angles. These maps compose: (g^n)^m = g^(nm).
  A2. Mode m is under the wall on leaf u = ln(Lambda a) iff its age v = u - ln m >= 0. The move
      "wind n times AND advance by ln n" sends (u, m) to (u + ln n, n m) and leaves the age unchanged.
      So it commutes with the wall's projection, while the advance alone does not.
  Not computed, registered as such: whether Weil's functional is the trace against the wall's complement.
  (That statement is Connes's 1998 criterion in other words; see NOTES.)

PART B. ALEXANDROV-FENCHEL  [M]
  Test functions g_i(x) = x^(-1/2) exp(-(ln x - c_i)^2 / 2 sigma^2), sigma = 0.1, c_i = 0, 0.25, ..., 2.75.
  F_ij = g_i * (g_j)~* is x^(-1/2) Phi(ln x) with Phi(u) = sigma sqrt(pi) exp(-(u - d)^2/4 sigma^2), d = c_i - c_j.
  B1. Bombieri's form of the explicit formula (written from memory, so this gate is its validation):
        sum_rho Fhat(rho) = Fhat(0) + Fhat(1) - sum_n Lambda(n) n^(-1/2) [Phi(ln n) + Phi(-ln n)]
                            - (ln 4pi + gamma) Phi(0)
                            - int_0^inf [e^(-u/2)(Phi(u) + Phi(-u)) - 2 e^(-u) Phi(0)] du / (1 - e^(-2u)),
      against the sum over the first 80 zeros, for all 12 separations d, to 1e-9.
  B2. Computed from the primes and the wall only (no zeros), the 12 x 12 matrix W_ij is positive
      semidefinite: Weil's positivity on this test space.
  B3. The pole part is a hyperbolic plane: Fhat(0) + Fhat(1) = a_i b_j + b_i a_j has exactly one positive and
      one negative eigenvalue.
  B4. So the comb-plus-wall form P = (pole part) - W has exactly ONE positive eigenvalue and the rest
      negative: Lorentzian signature, the shape of a mixed-volume (Alexandrov-Fenchel) form.
  B5. For comparison the leaf's own Alexandrov-Fenchel form at the round S^3, 4 - n^2 on level n
      (degeneracy n^2): one positive direction (n = 1), a four-dimensional kernel (n = 2), the rest negative.
  Registered expectation: the shapes match; NO identity between the two forms is claimed or found, because the
  leaf's form is diagonal with integer weights and cannot see the heights of the zeros.

PART C. THE DYSON GAS  [M]
  The wall is a band limit. Compress it to a stretch of the advance of length T: K = P_T P_band P_T, the
  sine kernel sin(Omega(x-y)/2)/(pi(x-y)) on [0, T]: Dyson's beta = 2 gas.
  C1. 0 <= K <= 1 (all eigenvalues in [0, 1]), so 1 - K, the wall's complement on the stretch, is positive.
  C2. tr K = Omega T / 2 pi exactly: the count is the Weyl term with no correction.
  C3. tr K(1 - K) = (1/pi^2)(ln(2 pi L) + gamma + 1) + O(1/L) with L = Omega T/2 pi: the number variance of the
      gas, logarithmic. Gate at L = 20 and L = 40 to 1%.
"""
import math
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 25
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# ================================================================= A
chi = sp.symbols('chi', real=True)
gate("A1 chi -> n chi sends sin(m chi) to sin(n m chi) (m = 3, n = 5)",
     sp.simplify(sp.sin(3*chi).subs(chi, 5*chi) - sp.sin(15*chi)) == 0)
u, lnm, lnn = sp.symbols('u lnm lnn', real=True)
gate("A2 'wind n times and advance by ln n' leaves the age u - ln m unchanged",
     sp.simplify(((u + lnn) - (lnm + lnn)) - (u - lnm)) == 0)
gate("A2 the advance alone changes the age", sp.simplify(((u + lnn) - lnm) - (u - lnm)) != 0)

# ================================================================= B
sig = mp.mpf('0.1')
cs = [mp.mpf(i)/4 for i in range(12)]
Phi = lambda uu, d: sig*mp.sqrt(mp.pi)*mp.exp(-(uu - d)**2/(4*sig**2))
NP = 400
lam = [mp.mpf(0)]*(NP + 1)
for p in range(2, NP + 1):
    if all(p % q for q in range(2, int(p**0.5) + 1)):
        pk = p
        while pk <= NP:
            lam[pk] = mp.log(p)
            pk *= p
gam = [mp.im(mp.zetazero(j)) for j in range(1, 81)]

def Fhat(k, d):                    # int Phi(u) e^{k u} du, k = s - 1/2
    return 2*mp.pi*sig**2*mp.exp(k*d + k*k*sig**2)
def W_zero(d):
    return 2*mp.fsum(2*mp.pi*sig**2*mp.exp(-sig**2*g*g)*mp.cos(g*d) for g in gam)
def W_geo(d):
    comb = mp.fsum(lam[n]/mp.sqrt(n)*(Phi(mp.log(n), d) + Phi(-mp.log(n), d)) for n in range(2, NP + 1))
    P0 = Phi(0, d)
    # FIRST RUN (kept in x13_three_languages.firstrun.log): B1, B2 and B4 failed together. The two sides of B1
    # agreed only to 2.2e-6, and B2/B4 showed eigenvalues of that same size with the wrong sign. Cause: this
    # integral was taken on fixed breakpoints that did not resolve the Gaussian of width 0.14 at u = d.
    # Repair: breakpoints placed around u = d and near 0. The formula and the claims were not changed.
    cand = [mp.mpf(v) for v in (0, '0.001', '0.02', '0.1', '0.2', '0.35', 10, 20, 40)]
    cand += [d + mp.mpf(t) for t in ('-0.6', '-0.3', '-0.15', '0', '0.15', '0.3', '0.6', '1.2', '3')]
    brk = sorted({v for v in cand if v >= 0})
    arch = mp.quad(lambda uu: (mp.exp(-uu/2)*(Phi(uu, d) + Phi(-uu, d)) - 2*mp.exp(-uu)*P0)/(-mp.expm1(-2*uu)),
                   brk, maxdegree=9)
    return Fhat(-mp.mpf(1)/2, d) + Fhat(mp.mpf(1)/2, d) - comb - (mp.log(4*mp.pi) + mp.euler)*P0 - arch
ds = [mp.mpf(i)/4 for i in range(12)]
wz = [W_zero(d) for d in ds]
wg = [W_geo(d) for d in ds]
err = max(abs(a_ - b_) for a_, b_ in zip(wz, wg))
print("      W(d) from zeros :", [mp.nstr(v, 6) for v in wz[:5]], "...")
print("      W(d) from primes:", [mp.nstr(v, 6) for v in wg[:5]], "...   max difference", mp.nstr(err, 3), flush=True)
gate("B1 Bombieri's explicit formula reproduces the sum over zeros at all 12 separations", err < mp.mpf(10)**-9)

N = len(cs)
Wm = np.array([[float(wg[abs(i - j)]) for j in range(N)] for i in range(N)])
ev_W = np.linalg.eigvalsh(Wm)
Wz = np.array([[float(wz[abs(i - j)]) for j in range(N)] for i in range(N)])
print("      smallest eigenvalue of W from the zeros' side, for scale: %.3e" % np.linalg.eigvalsh(Wz).min())
print("      eigenvalues of W (primes and wall only): min %.3e, max %.3e" % (ev_W.min(), ev_W.max()))
gate("B2 Weil's form is positive semidefinite on the test space", ev_W.min() > -1e-10)
a_ = np.array([float(mp.sqrt(2*mp.pi)*sig*mp.exp(-c/2 + sig**2/8)) for c in cs])
b_ = np.array([float(mp.sqrt(2*mp.pi)*sig*mp.exp(c/2 + sig**2/8)) for c in cs])
pole = np.outer(a_, b_) + np.outer(b_, a_)
pole_direct = np.array([[float(Fhat(-mp.mpf(1)/2, cs[i] - cs[j]) + Fhat(mp.mpf(1)/2, cs[i] - cs[j])) for j in range(N)] for i in range(N)])
ev_p = np.linalg.eigvalsh(pole)
gate("B3 the pole part is a b^T + b a^T: one positive, one negative eigenvalue, the rest zero",
     np.allclose(pole, pole_direct, rtol=1e-10) and (ev_p > 1e-9).sum() == 1 and (ev_p < -1e-9).sum() == 1)
ev_P = np.linalg.eigvalsh(pole - Wm)
print("      comb-plus-wall form P: %d positive, %d negative eigenvalues" % ((ev_P > 1e-12).sum(), (ev_P < -1e-12).sum()))
print("      eigenvalues of P:", np.array2string(ev_P, precision=4))
gate("B4 the comb-plus-wall form has exactly one positive eigenvalue (Lorentzian)",
     (ev_P > 1e-12).sum() == 1 and (ev_P < -1e-12).sum() == N - 1)
af = [(4 - n*n, n*n) for n in range(1, 8)]
gate("B5 the leaf's Alexandrov-Fenchel form 4 - n^2: one positive direction, four null, the rest negative",
     sum(m for v, m in af if v > 0) == 1 and sum(m for v, m in af if v == 0) == 4 and all(v < 0 for v, m in af[2:]))

# ================================================================= C
def sine_compression(L, n=600):
    Om, T = 2*math.pi, L                     # mean density Omega/2pi = 1, length T = L
    x, w = np.polynomial.legendre.leggauss(n)
    x = (x + 1)*T/2
    w = w*T/2
    X, Y = np.meshgrid(x, x, indexing='ij')
    D = X - Y
    K = np.where(np.abs(D) < 1e-14, Om/(2*math.pi), np.sin(Om*D/2)/(math.pi*np.where(D == 0, 1, D)))
    S = np.sqrt(w)[:, None]*K*np.sqrt(w)[None, :]
    return np.linalg.eigvalsh(S)
for L in (20, 40):
    ev = sine_compression(L)
    tr, var = ev.sum(), (ev*(1 - ev)).sum()
    pred = (math.log(2*math.pi*L) + 0.5772156649 + 1)/math.pi**2
    print(f"      L = {L}: eigenvalues in [{ev.min():.2e}, {ev.max():.10f}], tr K = {tr:.10f}, "
          f"tr K(1-K) = {var:.5f} (formula {pred:.5f})", flush=True)
    gate(f"C1 0 <= K <= 1 at L = {L}", ev.min() > -1e-10 and ev.max() < 1 + 1e-10)
    gate(f"C2 tr K = L exactly at L = {L}", abs(tr - L) < 1e-8)
    gate(f"C3 number variance = (ln(2 pi L) + gamma + 1)/pi^2 at L = {L} (1%)", abs(var/pred - 1) < 0.01)

print("\nALL PASS" if ok else "\nSOME FAIL")
