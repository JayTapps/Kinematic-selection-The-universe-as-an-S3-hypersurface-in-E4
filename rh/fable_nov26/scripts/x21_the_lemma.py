"""x21 -- "what an ignition does to a boost mode", and the sawtooth's own classical theorems.

Setting. Canon's section 54.3 gives an ignition at Lambda a = n the step ln n and the half-density amplitude
1/sqrt(n). Put u = ln(Lambda a). A boost mode is a wave e^{+-iEu} along the advance. Model of this script
(a model, registered as such): each ignition is a lossless beam splitter whose reflectivity is the newborn
level's equal share of the count, |r_n|^2 = 1/n. Then n = 1 is a perfect mirror (the first leaf), and nothing
is tuned. Sierra's model (arXiv:1601.01797, introduction read from Jay's screenshot) is the same picture in the
limit of vanishing reflectivity, with one parameter tuned per zero.

Claims registered before the first run (15 November, night).

R. THE SAWTOOTH'S CLASSICAL THEOREMS (what Jay half-remembered)
 R1. Riemann 1854: f(x) = sum_n ((nx))/n^2, ((y)) = y - nearest integer, jumps by -pi^2/(8 q^2) at x = p/(2q)
     (lowest terms) and has no jump at x = 1/3. Checked at 1/2, 1/4, 1/6 with 4000 terms, to 2e-3.
 R2. Davenport 1937: sum_n mu(n)/n {nx} = -sin(2 pi x)/pi. Checked at x = 0.3 and 0.123 with 10^6 terms, to 1e-2.
 R3. Unwinding the count: sum_{n <= x} mu(n) floor(x/n) = 1 for every integer x from 1 to 2000 (exact).

S. EQUAL-SHARE MIRRORS
 S1. Transmitted intensity through ignitions 2..N is exactly 1/N; with multiplicity n^2 it is exactly
     1/(1 + 4 + ... + N^2). (Intensity = 1/count: the half-density; with multiplicity, about 3/N^3.)
 S2. The chain of transfer matrices with free propagation between ignitions is, in a = A/sqrt(n), b = B/sqrt(n)
     referred to the origin,   a_n = a_{n-1} + i n^(-s) b_{n-1},   b_n = b_{n-1} - i n^(-conj s) a_{n-1},
     s = 1/2 + 2iE; and |A|^2 - |B|^2 is conserved. (N = 60, E = 1.7, to 1e-11.)
 S3. With the first leaf a perfect mirror, b_n = i conj(a_n) for all n and a_n = a_{n-1} - n^(-s) conj(a_{n-1}).
 S4. The chain's first-order term with canon's counterterm is zeta: sum_{n<=N} n^(-s) - N^(1-s)/(1-s) - N^(-s)/2
     -> zeta(s); at the first zero its modulus is below 1e-6 at N = 10^5.
 S5. The smooth part of the chain is a Dirac particle in the advance with mass e^(u/2) (squared: the Morse
     potentials e^u -+ e^(u/2)/2). Its decaying solution is psi1 = sqrt(x) conj K_{1/2+2iE}(x),
     psi2 = i sqrt(x) K_{1/2+2iE}(x), x = 2 e^(u/2): checked in the first-order system at u = 0.8, E = 1.3 to 1e-12.
 S6. The full-strength chain has a discrete real spectrum that is NOT the zeros: counting sign changes of the
     growing component at N = 40000, there are between 6 and 13 levels with E <= 8, the same count and positions
     (to 2e-3) at N = 80000, and more than three of them below gamma_1/2 = 7.07, where zeta has none.
     Reported: the levels, and the zeros of Im K_{1/2+2iE}(2) (the smooth wall alone).

T. THE MIRRORS THE SAWTOOTH ITSELF DETERMINES (Gram-Schmidt on the wound sawtooths, in order)
 T0. Cholesky on x20's Gram matrix reproduces x20's d_N^2 ln N at N = 10, 30, 60, 120 to 1e-4.
 T1. Shares r_n^2 = (d_{n-1}^2 - d_n^2)/d_{n-1}^2. Prediction: for 10 <= n <= 120 the median share at
     non-squarefree n is less than a third of the median share at squarefree n.
     Reported: the shares for n <= 16, and sum of shares against ln ln N.
 T2. The unwinding weights with a ramp linear in the advance, c_n = -mu(n)(1 - ln n/ln N), N = 120, reach
     d^2 < 3 x the optimum, and beat the same weights without the ramp.

P. JAY'S SCREENSHOT (Berry-Keating's count, eq. 2.2 of Sierra's review)
 P1. The smooth count's 7/8: theta(E)/pi + 1 - [(E/2pi) ln(E/2pi) - E/2pi] -> 7/8 (E = 2000, to 1e-4), and the
     1/8 is the phase of canon's Gamma factor at the half-density:
     Im ln Gamma(1/4 + iE/2) - [(E/2) ln(E/2) - E/2] -> -pi/8.
 P2. On the critical strip zeta is the boost-mode amplitude of "Planck minus Rayleigh-Jeans" at the turn's
     temperature:  zeta(s) = 2 sin(pi s/2) int_0^oo w^(-s) [1/(e^(2 pi w) - 1) - 1/(2 pi w)] dw,  0 < Re s < 1.
     Checked at s = 1/2 + 3i (1e-8 relative); at the first zero the integral is below 1e-8.
"""
import math
from fractions import Fraction

import mpmath as mp
import numpy as np

mp.mp.dps = 25
ok = True
EG = float(mp.euler)


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# ------------------------------------------------------------------ mu
NMU = 10**6
mu = np.ones(NMU + 1, dtype=np.int64)
mu[0] = 0
sieve = np.ones(NMU + 1, dtype=bool)
for p in range(2, NMU + 1):
    if sieve[p]:
        sieve[2*p::p] = False
        mu[p::p] *= -1
        if p*p <= NMU:
            mu[p*p::p*p] = 0

# ------------------------------------------------------------------ R
nn = np.arange(1, 4001, dtype=float)
saw = lambda y: y - np.round(y)
fR = lambda x: float(np.sum(saw(nn*x)/nn**2))
eps = 1e-9
okR = True
for p, q in ((1, 1), (1, 2), (1, 3)):
    x0 = p/(2*q)
    j = fR(x0 + eps) - fR(x0 - eps)
    print(f"      Riemann's function at {p}/{2*q}: jump {j:.6f};  -pi^2/(8 q^2) = {-math.pi**2/(8*q*q):.6f}", flush=True)
    okR &= abs(j + math.pi**2/(8*q*q)) < 2e-3
j3 = fR(1/3 + eps) - fR(1/3 - eps)
gate("R1 Riemann's sawtooth series: jumps -pi^2/(8 q^2) at p/2q, none at 1/3", okR and abs(j3) < 1e-6)
n = np.arange(1, NMU + 1, dtype=float)
okD = True
for x in (0.3, 0.123):
    sD = float(np.sum(mu[1:]/n*np.mod(n*x, 1.0)))
    print(f"      Davenport at x = {x}: {sD:.5f};  -sin(2 pi x)/pi = {-math.sin(2*math.pi*x)/math.pi:.5f}", flush=True)
    okD &= abs(sD + math.sin(2*math.pi*x)/math.pi) < 1e-2
gate("R2 Davenport: the Moebius-weighted wound sawtooths sum to one sine", okD)
gate("R3 unwinding the count: sum mu(n) floor(x/n) = 1 for x = 1..2000",
     all(int(np.sum(mu[1:x + 1]*(x//np.arange(1, x + 1)))) == 1 for x in range(1, 2001)))

# ------------------------------------------------------------------ S1
T1, T2, cum = Fraction(1), Fraction(1), 1
for k in range(2, 201):
    T1 *= 1 - Fraction(1, k)
    cum += k*k
    T2 *= 1 - Fraction(k*k, cum)
gate("S1 equal shares: transmitted intensity = 1/count exactly (1/N; 1/sum k^2 with multiplicity)",
     T1 == Fraction(1, 200) and T2 == Fraction(1, cum))

# ------------------------------------------------------------------ S2, S3
E = 1.7
s = 0.5 + 2j*E
al, be = 1.0 + 0j, 0.3 - 0.8j              # generic start: amplitudes referred to the origin, right of n = 1
a, b = al, be
flux0 = abs(al)**2 - abs(be)**2
okS2 = True
for k in range(2, 61):
    r, t = 1j/math.sqrt(k), math.sqrt(1 - 1/k)
    M = np.array([[1, r], [-r, 1]])/t
    U = np.diag([np.exp(1j*E*math.log(k)), np.exp(-1j*E*math.log(k))])
    al, be = np.linalg.inv(U) @ M @ U @ np.array([al, be])
    a, b = a + 1j*k**(-s)*b, b - 1j*k**(-np.conj(s))*a
    # (first run: these were absolute tolerances, and the generic solution grows like e^(2 sqrt n), so both S2 and
    #  S3 failed on rounding. Now relative to the amplitude. Claims unchanged.)
    okS2 &= abs(al/math.sqrt(k) - a) < 1e-11*abs(a) and abs(be/math.sqrt(k) - b) < 1e-11*abs(a)
    okS2 &= abs(abs(al)**2 - abs(be)**2 - flux0) < 1e-11*abs(al)**2
gate("S2 the chain is the recurrence a_n = a_{n-1} + i n^-s b_{n-1}, b_n = b_{n-1} - i n^-conj(s) a_{n-1}; flux conserved",
     okS2)
a, b, a1 = 1.0 + 0j, 1j, 1.0 + 0j
okS3 = True
for k in range(2, 61):
    a, b = a + 1j*k**(-s)*b, b - 1j*k**(-np.conj(s))*a
    a1 = a1 - k**(-s)*np.conj(a1)
    okS3 &= abs(b - 1j*np.conj(a)) < 1e-11*abs(a) and abs(a - a1) < 1e-11*abs(a)
gate("S3 with the first leaf a perfect mirror: b_n = i conj(a_n), a_n = a_{n-1} - n^-s conj(a_{n-1})", okS3)

# ------------------------------------------------------------------ S4
g1 = mp.zetazero(1).imag
def born(sv, N):
    k = np.arange(1, N + 1, dtype=float)
    return complex(np.sum(k**(-complex(sv)))) - N**(1 - complex(sv))/(1 - complex(sv)) - N**(-complex(sv))/2
v0, v1 = born(0.5 + 1j*float(g1), 10**5), born(0.5 + 10j, 10**5)
print(f"      first-order term with the counterterm: |.| at the first zero {abs(v0):.2e};  at 1/2 + 10i: {v1:.8f}, "
      f"zeta = {complex(mp.zeta(0.5 + 10j)):.8f}", flush=True)
gate("S4 first order with canon's counterterm is zeta; it vanishes at the first zero",
     abs(v0) < 1e-6 and abs(v1 - complex(mp.zeta(0.5 + 10j))) < 1e-6)

# ------------------------------------------------------------------ S5
Em = mp.mpf('1.3')
K = lambda u: mp.besselk(mp.mpf(1)/2 + 2j*Em, 2*mp.exp(u/2))
p1 = lambda u: mp.sqrt(2*mp.exp(u/2))*mp.conj(K(u))
p2 = lambda u: 1j*mp.sqrt(2*mp.exp(u/2))*K(u)
u0 = mp.mpf('0.8')
m0 = mp.exp(u0/2)
res1 = mp.diff(p1, u0) - (1j*Em*p1(u0) + 1j*m0*p2(u0))
res2 = mp.diff(p2, u0) - (-1j*Em*p2(u0) - 1j*m0*p1(u0))
gate("S5 the smooth part is a Dirac particle with mass e^(u/2); decaying solution in Bessel K_{1/2+2iE}",
     abs(res1) < mp.mpf(10)**-12*abs(p1(u0)) and abs(res2) < mp.mpf(10)**-12*abs(p1(u0)))

# ------------------------------------------------------------------ S6
Eg = np.arange(0.05, 8.0, 0.002)
def levels(N):
    av = np.ones_like(Eg, dtype=complex)
    for k in range(2, N + 1):
        av = av - k**-0.5*np.exp(-2j*Eg*math.log(k))*np.conj(av)
    G = np.imag(av*np.exp(1j*Eg*math.log(N)))
    idx = np.where(np.sign(G[:-1])*np.sign(G[1:]) < 0)[0]
    return np.array([Eg[i] - G[i]*(Eg[i + 1] - Eg[i])/(G[i + 1] - G[i]) for i in idx])
L1, L2 = levels(40000), levels(80000)
print(f"      chain levels E <= 8 (N = 40000): {np.round(L1, 3)}", flush=True)
print(f"      chain levels E <= 8 (N = 80000): {np.round(L2, 3)}", flush=True)
fK = lambda w: mp.im(mp.besselk(mp.mpf(1)/2 + 2j*w, 2)*mp.exp(mp.pi*w))
ws = np.arange(0.05, 8.0, 0.02)
vals = [float(fK(w)) for w in ws]
wall = [float(mp.findroot(fK, (ws[i], ws[i + 1]), solver='anderson')) for i in range(len(ws) - 1) if vals[i]*vals[i + 1] < 0]
print(f"      smooth wall alone, zeros of Im K_(1/2+2iE)(2): {np.round(wall, 3)}", flush=True)
print(f"      zeta's first zero as a chain energy, gamma_1/2 = {float(g1)/2:.3f}", flush=True)
gate("S6 the full-strength chain: discrete, stable, and not the zeros",
     6 <= len(L1) <= 13 and len(L1) == len(L2) and np.allclose(L1, L2, atol=2e-3) and np.sum(L1 < float(g1)/2) > 3)

# ------------------------------------------------------------------ T
LC = math.log(2*math.pi) - EG
def V(p, q):
    a_ = np.arange(1, q)
    return float(np.sum(((a_*p) % q)/q/np.tan(np.pi*a_/q))) if q > 1 else 0.0
def A_formula(p, q):
    return (p - q)/(2*q)*math.log(q/p) + (p + q)/(2*q)*LC - math.pi/(2*q)*(V(p, q) + V(q, p))
NT = 120
Gm = np.zeros((NT, NT))
for j in range(1, NT + 1):
    for k in range(j, NT + 1):
        g = math.gcd(j, k)
        Gm[j - 1, k - 1] = Gm[k - 1, j - 1] = A_formula(j//g, k//g)/j
bv = np.array([(math.log(k) + 1 - EG)/k for k in range(1, NT + 1)])
Lc = np.linalg.cholesky(Gm)
y = np.linalg.solve(Lc, bv)
d2 = 1 - np.cumsum(y**2)                         # d2[n-1] = d_n^2
x20vals = {10: 0.05474, 30: 0.04942, 60: 0.04697, 120: 0.04656}
print("      d_N^2 ln N:", {N: round(d2[N - 1]*math.log(N), 5) for N in x20vals}, f"  (cond = {np.linalg.cond(Gm):.1e})", flush=True)
gate("T0 Cholesky reproduces x20's distances", all(abs(d2[N - 1]*math.log(N) - v) < 1e-4 for N, v in x20vals.items()))
prev = np.concatenate(([1.0], d2[:-1]))
share = y**2/prev
print("      shares r_n^2, n = 1..16:", [f"{v:.4f}" for v in share[:16]], flush=True)
sq = np.array([mu[k] != 0 for k in range(1, NT + 1)])
rng = np.arange(1, NT + 1) >= 10
med_sq, med_non = np.median(share[rng & sq]), np.median(share[rng & ~sq])
print(f"      median share, 10 <= n <= 120: squarefree {med_sq:.2e}, non-squarefree {med_non:.2e};  "
      f"sum of shares n = 2..120: {np.sum(share[1:]):.4f};  ln ln 120 = {math.log(math.log(120)):.4f}", flush=True)
gate("T1 non-squarefree ignitions take less than a third of the share squarefree ones take (medians)", med_non < med_sq/3)
kk = np.arange(1, NT + 1)
c_ramp = -mu[1:NT + 1]*(1 - np.log(kk)/math.log(NT))
c_flat = -mu[1:NT + 1].astype(float)
dist = lambda c: 1 - 2*c @ bv + c @ Gm @ c
print(f"      N = 120: optimum {d2[-1]:.5f};  Moebius with the linear ramp {dist(c_ramp):.5f};  Moebius without {dist(c_flat):.5f}", flush=True)
gate("T2 the unwinding weights with a ramp linear in the advance come within 3x of the optimum and beat no ramp",
     dist(c_ramp) < 3*d2[-1] and dist(c_ramp) < dist(c_flat))

# ------------------------------------------------------------------ P
Eb = mp.mpf(2000)
c78 = mp.siegeltheta(Eb)/mp.pi + 1 - (Eb/(2*mp.pi)*mp.log(Eb/(2*mp.pi)) - Eb/(2*mp.pi))
ph = mp.im(mp.loggamma(mp.mpf(1)/4 + 1j*Eb/2)) - (Eb/2*mp.log(Eb/2) - Eb/2)
print(f"      smooth count's constant at E = 2000: {mp.nstr(c78, 8)} (7/8);  Gamma factor's phase constant: {mp.nstr(ph, 8)} (-pi/8 = {mp.nstr(-mp.pi/8, 8)})", flush=True)
gate("P1 the 7/8 is 1 - 1/8, the 1/8 from the Gamma factor at the half-density", abs(c78 - mp.mpf(7)/8) < 1e-4 and abs(ph + mp.pi/8) < 1e-3)
def strip_integral(sv):
    f = lambda x: mp.exp((1 - sv)*x)*(1/mp.expm1(2*mp.pi*mp.exp(x)) - 1/(2*mp.pi*mp.exp(x)))
    return mp.quad(f, mp.linspace(-80, 80, 641))
sA = mp.mpf(1)/2 + 3j
zA = 2*mp.sin(mp.pi*sA/2)*strip_integral(sA)
iB = strip_integral(mp.mpf(1)/2 + 1j*g1)
# (first run: the gate tested the integral TIMES the turn factor 2 sin(pi s/2), which is 4e9 at the first zero, and
#  got 3e-8. The registered claim is about the integral. Now gated as registered.)
print(f"      strip formula at 1/2 + 3i: {mp.nstr(zA, 12)};  zeta: {mp.nstr(mp.zeta(sA), 12)};  the integral at the first zero: {mp.nstr(abs(iB), 3)}", flush=True)
gate("P2 on the strip zeta is the boost-mode amplitude of Planck minus Rayleigh-Jeans at the turn's temperature",
     abs(zA/mp.zeta(sA) - 1) < mp.mpf(10)**-8 and abs(iB) < mp.mpf(10)**-8)

print("\nALL PASS" if ok else "\nSOME FAIL")
