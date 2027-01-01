#!/usr/bin/env python3
"""test_755. W8 Proposition 2.2 and derivation §108.5a: the pair potential comes from the measure.

In the Euclidean measure the lift is a Gaussian field coupled linearly to the mass density of each configuration of
the hosted fields. Integrating it out leaves, configuration by configuration, the quadratic form of the sources, whose
cross term is the pair potential; the reconstruction (Feynman-Kac) turns a term of the Euclidean action that depends on
the configuration into the same function acting on configuration space in the Hamiltonian. So the full pair potential
acts on every joint configuration, and the branch phases of two superposed masses entangle them.

Registered checks (each prints PASS or FAIL from the computed value):
P1  the Gaussian integral over a field with action (1/2) phi K phi - J phi is exp((1/2) J K^-1 J), by quadrature
P2  for two point sources the exponent is self-energies plus m_A m_B K^-1(x_A, x_B), and that cross term is not
    additively separable in (x_A, x_B): its mixed difference over two places each is nonzero (a million times the
    rounding floor)
P3  reconstruction: the Trotter product of path weights exp(-eps T) exp(-eps V(config)) converges to exp(-beta(T + V)),
    with V the multiplication operator on configuration space
P4  two masses each in two places: the entangling phase Phi_LL + Phi_RR - Phi_LR - Phi_RL is minus G times the mixed
    Coulomb energy of the two density differences, and the concurrence of the evolved state is |sin(dphi/2)|
P5  the Diosi-Penrose energy of one difference, (G/2) int int d rho d rho / |x - y|, is positive for every difference,
    while the mixed energy of two differences takes both signs
C1  control: a potential that is additively separable (each mass sourcing from its own place alone, or the mean
    density) gives zero entangling phase and zero concurrence
C2  control: keeping only the self-energies (dropping the cross term of P2) entangles nothing

Written by Claude (Opus 5.5), 29 December 2026, for W8's answer to Hexagon's note of that day.
"""
import numpy as np
from scipy.integrate import dblquad
from scipy.linalg import expm

res = []


def check(name, ok, info=""):
    res.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))


rng = np.random.default_rng(755)

# P1: two-mode Gaussian integral against the closed form
K = np.array([[2.0, -0.7], [-0.7, 1.5]]); J = np.array([0.6, -0.4])
f = lambda y, x: np.exp(-0.5*np.array([x, y]) @ K @ np.array([x, y]) + J @ np.array([x, y]))
num = dblquad(f, -12, 12, -12, 12, epsabs=1e-12)[0]
den = dblquad(lambda y, x: np.exp(-0.5*np.array([x, y]) @ K @ np.array([x, y])), -12, 12, -12, 12, epsabs=1e-12)[0]
exact = np.exp(0.5*J @ np.linalg.solve(K, J))
check("P1 the Gaussian integral over the lift is exp((1/2) J K^-1 J)", abs(num/den/exact - 1) < 1e-8, f"{num/den:.10f} against {exact:.10f}")

# P2: a lattice lift (Dirichlet Laplacian on an n^3 box) with two point sources
n = 14; N = n**3
idx = lambda i, j, k: (i*n + j)*n + k
L = np.zeros((N, N))
for i in range(n):
    for j in range(n):
        for k in range(n):
            a = idx(i, j, k); L[a, a] = 6.0
            for di, dj, dk in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                ii, jj, kk = i + di, j + dj, k + dk
                if 0 <= ii < n and 0 <= jj < n and 0 <= kk < n:
                    L[a, idx(ii, jj, kk)] = -1.0
Gm = np.linalg.inv(L)                       # the lift's covariance, the lattice Green function
mA, mB = 1.3, 0.8
def src(pa, pb):
    s = np.zeros(N); s[idx(*pa)] += mA; s[idx(*pb)] += mB; return s
pa_, pb_ = (5, 6, 7), (8, 7, 6)
q = 0.5*src(pa_, pb_) @ Gm @ src(pa_, pb_)
split = 0.5*mA**2*Gm[idx(*pa_), idx(*pa_)] + 0.5*mB**2*Gm[idx(*pb_), idx(*pb_)] + mA*mB*Gm[idx(*pa_), idx(*pb_)]
LA, RA, LB, RB = (5, 7, 7), (6, 5, 7), (7, 7, 7), (8, 9, 8)
cross = lambda a, b: mA*mB*Gm[idx(*a), idx(*b)]
mixed = cross(LA, LB) + cross(RA, RB) - cross(LA, RB) - cross(RA, LB)
check("P2 the exponent is self-energies plus m_A m_B G(x_A, x_B), and the cross term is not separable",
      abs(q - split) < 1e-12 and abs(mixed) > 1e6*max(abs(q - split), 1e-16), f"split {abs(q - split):.1e}; mixed difference {mixed:.5f}, against a rounding floor of 1e-16")

# P3: Feynman-Kac on a configuration space of two particles on a ring of m sites
m = 6; I = np.eye(m)
hop = -(np.roll(I, 1, 0) + np.roll(I, -1, 0) - 2*I)            # ring Laplacian, kinetic term
T = np.kron(hop, I) + np.kron(I, hop)
d = lambda a, b: min(abs(a - b), m - abs(a - b)) + 0.5
V = np.diag([-1.0/d(a, b) for a in range(m) for b in range(m)])  # a pair potential on configurations
beta = 2.0; target = expm(-beta*(T + V))
def trotter(steps):
    e = beta/steps; S = expm(-e*T/2) @ expm(-e*V) @ expm(-e*T/2); return np.linalg.matrix_power(S, steps)
errs = [np.abs(trotter(s) - target).max() for s in (20, 80, 320)]
check("P3 the path weights with the action's V(config) reconstruct exp(-beta(T + V)), V acting on configurations",
      errs[2] < 1e-5 and errs[0]/errs[2] > 100, [f"{x:.1e}" for x in errs])

# P4: two masses each in two places, continuum Newton kernel, G = hbar = 1
G = 1.0
xA = {"L": np.array([0.0, 0.0, 0.0]), "R": np.array([1.0, 0.0, 0.0])}
xB = {"L": np.array([0.0, 2.0, 0.0]), "R": np.array([1.0, 2.6, 0.0])}
Phi = {(a, b): -G*mA*mB/np.linalg.norm(xA[a] - xB[b]) for a in "LR" for b in "LR"}
dphi_rate = Phi["L", "L"] + Phi["R", "R"] - Phi["L", "R"] - Phi["R", "L"]
E12 = G*mA*mB*sum(sa*sb/np.linalg.norm(xA[a] - xB[b]) for a, sa in (("L", 1), ("R", -1)) for b, sb in (("L", 1), ("R", -1)))
t = 3.7
amp = {k: 0.5*np.exp(-1j*Phi[k]*t) for k in Phi}
conc = 2*abs(amp["L", "L"]*amp["R", "R"] - amp["L", "R"]*amp["R", "L"])
check("P4 the entangling phase is minus G times the mixed energy of the two differences; concurrence |sin(dphi/2)|",
      abs(dphi_rate + E12) < 1e-12 and abs(conc - abs(np.sin(dphi_rate*t/2))) < 1e-12, f"dphi/t = {dphi_rate:.6f}, concurrence {conc:.6f}")

# P5: one difference is positive, two differences have either sign
def coul(ra, qa, rb, qb):
    tot = 0.0
    for x, p in zip(ra, qa):
        for y, w in zip(rb, qb):
            r = np.linalg.norm(x - y)
            tot += p*w/r if r > 0 else 0.0
    return tot
def smeared_EG(pts, w, s=0.3, M=4000):
    # Gaussian-smeared point masses: Coulomb energy of a neutral difference, by Fourier sum (positive by construction)
    k = rng.normal(size=(M, 3))*2.0; kk = (k**2).sum(1)
    rhohat = (w[None, :]*np.exp(-1j*k @ pts.T)).sum(1)*np.exp(-kk*s*s/2)
    dens = np.exp(-kk/8.0)/(2*np.pi*4.0)**1.5            # importance density of k, N(0, 4 I)
    return (2*np.pi*G*np.mean(np.abs(rhohat)**2/kk/dens))/(2*np.pi)**3
EGs = [smeared_EG(rng.normal(size=(4, 3)), np.array([1.0, -1.0, 0.7, -0.7])) for _ in range(6)]
signs = set()
for _ in range(200):
    P = rng.normal(size=(4, 3))*1.5
    e = coul([P[0], P[1]], [1, -1], [P[2], P[3]], [1, -1]); signs.add(np.sign(e))
check("P5 the Diosi-Penrose energy of one difference is positive; the mixed energy of two takes both signs",
      min(EGs) > 0 and signs >= {1.0, -1.0}, f"min E_G {min(EGs):.4f}; mixed signs {sorted(signs)}")

# C1: separable potentials entangle nothing
f_ = {"L": -0.4, "R": -0.9}; g_ = {"L": -0.2, "R": -0.7}
Phs = {(a, b): f_[a] + g_[b] for a in "LR" for b in "LR"}
amp = {k: 0.5*np.exp(-1j*Phs[k]*t) for k in Phs}
c1 = 2*abs(amp["L", "L"]*amp["R", "R"] - amp["L", "R"]*amp["R", "L"])
check("C1 control: an additively separable potential gives no entangling phase and no concurrence", c1 < 1e-14, f"{c1:.1e}")

# C2: self-energies only
self_only = {(a, b): -0.5*G*(mA**2 + mB**2)/0.3 for a in "LR" for b in "LR"}
amp = {k: 0.5*np.exp(-1j*self_only[k]*t) for k in self_only}
c2 = 2*abs(amp["L", "L"]*amp["R", "R"] - amp["L", "R"]*amp["R", "L"])
check("C2 control: the self-energies alone, without the cross term, entangle nothing", c2 < 1e-14, f"{c2:.1e}")

print(f"\n{sum(res)}/{len(res)} checks pass")
raise SystemExit(0 if all(res) else 1)
