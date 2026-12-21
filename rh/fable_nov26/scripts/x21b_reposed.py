"""x21b -- re-posed after x21's first run (its first-run log is kept; T1 and T2 stay failing there).

What x21 showed:
 * T1 was wrong. Squarefree against non-squarefree does not separate the Gram-Schmidt shares (medians 3.1e-3
   against 2.1e-3). The first sixteen shares suggest primes against composites instead.
 * T2 was wrong at N = 120: the Moebius weights with the linear ramp give d^2 = 0.164, without it 0.049, and the
   optimum is 0.0097. The theorem I was quoting (Bettin-Conrey-Farmer, from memory) is asymptotic.

Claims registered before this run (15 November, night).

 U1. Shares by arithmetic type, 10 <= n <= 120: the median share at primes is more than three times the median
     share at composites. Reported: medians for primes, prime powers, other composites.
 U2. The optimal weights at N = 120 have the sign of -mu(n) at every squarefree n <= 15.
     Reported: optimal weights against -mu(n)(1 - ln n/ln N) for n <= 16.
 U3. The ramp is asymptotic, not wrong: d^2_ramp ln N decreases from N = 120 to 400 to 1200.
     Reported: d^2 ln N for the optimum, the ramp and the flat weights at each N, against 0.04619.
"""
import math

import numpy as np

EG = 0.5772156649015329
LC = math.log(2*math.pi) - EG
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


NT = 1200
mu = np.ones(NT + 1, dtype=np.int64); mu[0] = 0
npf = np.zeros(NT + 1, dtype=int)                 # number of distinct prime factors
for p in range(2, NT + 1):
    if npf[p] == 0:
        npf[p::p] += 1
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
isprime = np.array([False, False] + [npf[k] == 1 and all(k % q for q in range(2, int(k**0.5) + 1)) for k in range(2, NT + 1)])


def V(p, q):
    a_ = np.arange(1, q)
    return float(np.sum(((a_*p) % q)/q/np.tan(np.pi*a_/q))) if q > 1 else 0.0


Vc = {}
def Vm(p, q):
    if (p, q) not in Vc:
        Vc[(p, q)] = V(p, q)
    return Vc[(p, q)]


def A_formula(p, q):
    return (p - q)/(2*q)*math.log(q/p) + (p + q)/(2*q)*LC - math.pi/(2*q)*(Vm(p, q) + Vm(q, p))


Gm = np.zeros((NT, NT))
for j in range(1, NT + 1):
    for k in range(j, NT + 1):
        g = math.gcd(j, k)
        Gm[j - 1, k - 1] = Gm[k - 1, j - 1] = A_formula(j//g, k//g)/j
bv = np.array([(math.log(k) + 1 - EG)/k for k in range(1, NT + 1)])
Lc = np.linalg.cholesky(Gm)
y = np.linalg.solve(Lc, bv)
d2 = 1 - np.cumsum(y**2)
share = y**2/np.concatenate(([1.0], d2[:-1]))

# ------------------------------------------------------------------ U1
idx = np.arange(1, NT + 1)
rng = (idx >= 10) & (idx <= 120)
pr = isprime[1:]
pp = (npf[1:] == 1) & ~pr
oc = npf[1:] >= 2
m_pr, m_pp, m_oc = np.median(share[rng & pr]), np.median(share[rng & pp]), np.median(share[rng & oc])
m_comp = np.median(share[rng & ~pr])
print(f"      median share, 10 <= n <= 120: primes {m_pr:.2e}; prime powers {m_pp:.2e}; other composites {m_oc:.2e}", flush=True)
print(f"      total share taken, n = 2..120: primes {np.sum(share[(idx >= 2) & (idx <= 120) & pr]):.3f}, "
      f"prime powers {np.sum(share[(idx <= 120) & pp]):.3f}, other composites {np.sum(share[(idx <= 120) & oc]):.3f}", flush=True)
gate("U1 primes take more than three times the share composites take (medians, 10 <= n <= 120)", m_pr > 3*m_comp)

# ------------------------------------------------------------------ U2
N = 120
copt = np.linalg.solve(Gm[:N, :N], bv[:N])
ramp = -mu[1:N + 1]*(1 - np.log(idx[:N])/math.log(N))
print("      n:        ", " ".join(f"{k:7d}" for k in range(1, 17)), flush=True)
print("      optimum:  ", " ".join(f"{v:7.3f}" for v in copt[:16]), flush=True)
print("      -mu x ramp:", " ".join(f"{v:7.3f}" for v in ramp[:16]), flush=True)
gate("U2 the optimal weights have the sign of -mu(n) at every squarefree n <= 15",
     all(np.sign(copt[k - 1]) == -mu[k] for k in range(1, 16) if mu[k] != 0))

# ------------------------------------------------------------------ U3
dist = lambda c, n: 1 - 2*c @ bv[:n] + c @ Gm[:n, :n] @ c
out = {}
for n in (120, 400, 1200):
    r = -mu[1:n + 1]*(1 - np.log(idx[:n])/math.log(n))
    f = -mu[1:n + 1].astype(float)
    out[n] = (d2[n - 1]*math.log(n), dist(r, n)*math.log(n), dist(f, n)*math.log(n))
    print(f"      N = {n}: d^2 ln N -- optimum {out[n][0]:.5f}; ramp {out[n][1]:.5f}; flat {out[n][2]:.5f}   (0.04619)", flush=True)
print(f"      cond of the Gram matrix at 1200: {np.linalg.cond(Gm):.1e}", flush=True)
gate("U3 the ramp's d^2 ln N decreases from 120 to 400 to 1200", out[120][1] > out[400][1] > out[1200][1])

print("\nALL PASS" if ok else "\nSOME FAIL")
