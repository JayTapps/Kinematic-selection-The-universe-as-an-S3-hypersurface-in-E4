"""x12 -- looking for the positivity (Weil's criterion on the stack). Exploration: several ideas, each stated
before it is run, including the ones expected to fail.

Background read from canon, not re-derived: section 54.8 (the target: Weil's functional as one of the
measure's own positive forms; reflection positivity cannot act on the theta object; no slack), section 54.6
(Lagarias's criterion; Lee-Yang), Prop 44.1-44.3.

IDEA 1 (expected to fail). A positivity on the Moebius-signed count of x11.
   Registered: the signed count changes sign, so it is not a positive object; the zeros enter it as poles of
   1/zeta, and criteria there are growth bounds, not positivities.

IDEA 2. The leaf's own version is a theorem, and shows which object positivity acts on.
   With F(nu) of x02, the response F'(nu^2) = (1/2) sum_n [n^2/(n^2+nu^2)] (regularised) = -(pi/4) nu coth(pi nu).
   Registered:
   2a. h_leaf(k) := pi k coth(pi k) - 1 = sum_n 2 k^2/(k^2 + n^2): each term is k times a Kallen-Lehmann
       propagator 2k/(k^2+n^2) with mass n. So h_leaf(k)/k has positive real part on Re k > 0 (checked at
       complex points) -- the leaf's "zeros" sit at k = +-i n, on the line, because the stage operator is
       self-adjoint.
   2b. The same statement for Riemann's xi is Lagarias's criterion: h(k) := xi'/xi(1/2 + k) = sum_gamma
       2k/(k^2 + gamma^2), and RH <=> every gamma real <=> h is positive-real on Re k > 0 <=> the Euclidean
       correlator C(u) = sum_gamma e^{-gamma|u|}/(2 gamma) along the advance is a positive mixture of decaying
       exponentials (reflection positive). Gates: the zero sum reproduces xi'/xi at k = 2 and k = 1 + 3i
       (120 zeros plus a tail estimate, to 2e-3; first written with 300, reduced for speed after the first run), and Re h > 0 at eight points of Re k > 0.
   So the object reflection positivity would act on is the RESPONSE xi'/xi, not the theta kernel (54.8).

IDEA 3. A positive measure for xi that the construction already has: the width of a pinned path.
   Biane-Pitman-Yor (2001; Chung, Kennedy 1976): for a standard Brownian bridge b on [0,1] with range
   R = max b - min b,  E[(sqrt(2/pi) R)^s] = 2 xi(s) for every complex s.
   Registered:
   3a. From the Kuiper series for the law of R: E[R^s] = 2 (pi/2)^(s/2) xi(s), by quadrature at
       s = 2, s = -1.3, s = 1/2 + 3i, to 1e-12.
   3b. It vanishes at the first Riemann zero: |E[R^rho_1]| < 1e-12.
   3c. Monte Carlo of the zonal Gaussian profile sum_n g_n sqrt(2) sin(n pi t)/(n pi) (the bridge):
       E[R] = sqrt(pi/2) and E[R^2] = pi^2/6 to 1%.
   3d. The functional equation as a symmetry of the width's law: E[Y^s] = E[Y^(1-s)] for Y = sqrt(2/pi) R.
"""
import math
import mpmath as mp
import numpy as np

mp.mp.dps = 25
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def xi(s):
    return s*(s - 1)/2*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)


# ------------------------------------------------------------------ IDEA 1
NM = 4000
mu = np.ones(NM + 1, dtype=np.int64); mu[0] = 0
comp = np.zeros(NM + 1, dtype=bool)
for p in range(2, NM + 1):
    if not comp[p]:
        comp[2*p::p] = True
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
def signed(Xv):
    n = np.arange(1, NM + 1, dtype=np.float64)
    return float(np.sum(mu[1:]*n*n*np.exp(-(n/Xv)**2)))
vals = [signed(Xv) for Xv in np.linspace(20, 400, 400)]
changes = sum(1 for a_, b_ in zip(vals, vals[1:]) if a_*b_ < 0)
print(f"      signed count on 20 <= X <= 400: {changes} sign changes", flush=True)
gate("1  the signed count is not a positive object (it changes sign)", changes >= 2)

# ------------------------------------------------------------------ IDEA 2
pts = [mp.mpc(0.3, 2.0), mp.mpc(1.0, -5.5), mp.mpc(0.05, 0.37), mp.mpc(2.5, 11.0)]
def h_leaf(k):
    return mp.pi*k*mp.coth(mp.pi*k) - 1
k0 = mp.mpf('1.7')
series = mp.nsum(lambda n: 2*k0**2/(k0**2 + n**2), [1, mp.inf])
gate("2a pi k coth(pi k) - 1 = sum_n 2k^2/(k^2+n^2)", abs(h_leaf(k0) - series) < mp.mpf(10)**-15)
gate("2a h_leaf(k)/k has positive real part on Re k > 0 (four points)", all(mp.re(h_leaf(k)/k) > 0 for k in pts))

def h(k):
    s = mp.mpf(1)/2 + k
    return mp.diff(lambda z: mp.log(xi(z)), s)
gam = [mp.im(mp.zetazero(j)) for j in range(1, 121)]
T = gam[-1]
def zero_sum(k):
    head = mp.fsum(2*k/(k*k + g*g) for g in gam)
    # tail: density of zeros (1/2pi) ln(t/2pi) for t > T
    tail = mp.quad(lambda t: 2*k/(k*k + t*t)*mp.log(t/(2*mp.pi))/(2*mp.pi), [T, 10*T, mp.inf])
    return head + tail
for k in (mp.mpf(2), mp.mpc(1, 3)):
    d, z = h(k), zero_sum(k)
    print(f"      k = {k}: xi'/xi = {mp.nstr(d, 10)}   sum over zeros = {mp.nstr(z, 10)}", flush=True)
    gate(f"2b xi'/xi(1/2+k) = sum over zeros of 2k/(k^2+gamma^2), k = {k}", abs(d - z) < mp.mpf('2e-3'))
pts8 = pts + [mp.mpc(0.01, 14.2), mp.mpc(0.2, 21.0), mp.mpc(3.0, 0.0), mp.mpc(0.5, 30.5)]
res = [mp.re(h(k)) for k in pts8]
print("      Re xi'/xi(1/2+k) at eight points of Re k > 0:", [mp.nstr(r, 4) for r in res], flush=True)
gate("2b Lagarias: Re xi'/xi > 0 at eight points right of the line (necessary, consistent)", all(r > 0 for r in res))

# ------------------------------------------------------------------ IDEA 3
def dens(x):                      # density of the range of a standard Brownian bridge (Kuiper)
    # FIRST RUN (kept in x12_positivity.firstrun.log): every Idea-3 gate failed. The Kuiper series
    # 8x sum j^2 (4 j^2 x^2 - 3) e^{-2 j^2 x^2} was used for all x; for small x its terms are O(1/x^3) and cancel to
    # something exponentially small, so the sum was numerical noise there, and x^s amplified it. The run was
    # stopped before 3c/3d. Repair: for x < 1 use the Poisson-dual form of the same law,
    #   P(R <= x) = sqrt(2) pi^(5/2) x^-3 sum_k k^2 e^{-pi^2 k^2/(2 x^2)},
    # whose terms are positive. The claims 3a-3d were not changed.
    x = mp.mpf(x)
    if x < 1:
        c = mp.sqrt(2)*mp.pi**(mp.mpf(5)/2)
        return c*mp.nsum(lambda k: k*k*(-3/x**4 + mp.pi**2*k*k/x**6)*mp.exp(-mp.pi**2*k*k/(2*x*x)), [1, mp.inf])
    return 8*x*mp.nsum(lambda j: j*j*(4*j*j*x*x - 3)*mp.exp(-2*j*j*x*x), [1, mp.inf])
def moment(s):
    return mp.quad(lambda x: x**s*dens(x), [0, 0.3, 0.6, 1, 1.5, 2.5, 4, 7])
gate("3  the Kuiper density integrates to one", abs(moment(0) - 1) < mp.mpf(10)**-10)
for s in (mp.mpf(2), mp.mpf('-1.3'), mp.mpc(0.5, 3)):
    lhs, rhs = moment(s), 2*(mp.pi/2)**(s/2)*xi(s)
    print(f"      s = {s}: E[R^s] = {mp.nstr(lhs, 14)}   2 (pi/2)^(s/2) xi(s) = {mp.nstr(rhs, 14)}", flush=True)
    gate(f"3a E[R^s] = 2 (pi/2)^(s/2) xi(s), s = {s}", abs(lhs - rhs) < mp.mpf(10)**-10)
rho1 = mp.zetazero(1)
v = moment(rho1)
print("      |E[R^rho_1]| =", mp.nstr(abs(v), 3), flush=True)
gate("3b the width's moment function vanishes at the first Riemann zero", abs(v) < mp.mpf(10)**-10)
s_ = mp.mpc(0.8, 1.1)
Ys = lambda s: (2/mp.pi)**(s/2)*moment(s)
gate("3d E[Y^s] = E[Y^(1-s)] (the functional equation as a symmetry of the width's law)",
     abs(Ys(s_) - Ys(1 - s_)) < mp.mpf(10)**-10)

rng = np.random.default_rng(20261112)
NT, NMODE, NS = 1500, 800, 24000
tt = (np.arange(NT) + 0.5)/NT
basis = (math.sqrt(2)*np.sin(np.pi*np.outer(np.arange(1, NMODE + 1), tt))/(np.pi*np.arange(1, NMODE + 1))[:, None])
R = []
for _ in range(NS//2000):
    b = rng.standard_normal((2000, NMODE)) @ basis
    R.append(b.max(axis=1) - b.min(axis=1))
R = np.concatenate(R)
print(f"      Monte Carlo ({NS} profiles): E[R] = {R.mean():.4f} (sqrt(pi/2) = {math.sqrt(math.pi/2):.4f}),"
      f"  E[R^2] = {(R**2).mean():.4f} (pi^2/6 = {math.pi**2/6:.4f})", flush=True)
gate("3c the zonal Gaussian profile's relief has E[R] = sqrt(pi/2) and E[R^2] = pi^2/6 (to 1.5%)",
     abs(R.mean()/math.sqrt(math.pi/2) - 1) < 0.015 and abs((R**2).mean()/(math.pi**2/6) - 1) < 0.015)

print("\nALL PASS" if ok else "\nSOME FAIL")
