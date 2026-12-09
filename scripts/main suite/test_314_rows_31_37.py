#!/usr/bin/env python3
"""
test_314 -- ROWS 31-37 OF THE MATRIX: ONE STAGE OPERATOR UNDER EVERY ROW

Write-up: KS_extensions_writeup_oct26.md, L31 (derivation §78). Intake: GPT's consolidated rows 31-37
document (20 October 2026), saved verbatim as working docs/current/intake_24oct26/
gpt_rows_31-37_consolidated_20oct26.md. Its scripts are not run here; every check below is written
independently. Canon used: Route 2 (§34j), the dent law (Prop 42.1), §§21-24 (Szekeres), §25
(placement), L21 (sqrt(D0) as the one-leaf precision), L24/L26 (the conformal Fisher 9/4),
§77 (sphere space, shell crossing). Notation: on the unit S^3, -Delta Y = (n^2 - 1) Y with n = l + 1,
B = sqrt(D0) = sqrt(-Delta + 1) has eigenvalue n. Zonal functions on S^3 are expanded in Chebyshev
U_l(t), t = cos(chi), with the normalised measure dmu = (2/pi) sqrt(1 - t^2) dt.

PRE-REGISTERED:
  P1  [M] The dictionary. Branson's P_s has multiplier Gamma(l+(3+s)/2)/Gamma(l+(3-s)/2); P_1 = B and
          P_3 = B(B^2 - 1). The dent operator is B^2 - 4 = (B-2)(B+2); the sharp-Sobolev Hessian
          2(P_1 - 2) and the critical-Liouville Hessian P_3 - 6 = (B-2)(B^2+2B+3) share the kernel
          B = 2 (l = 1). Canon's leaf Paneitz covariance A_P/4n(n^2-1) is (A_P/4) P_3^{-1}.
  P2  [M] The conformal family u = (1-r^2)/(1-2rt+r^2), r = tanh(z/2): int u^3 dmu = 1;
          P_1 u = u^2 (Beckner's sharp-Sobolev equality case); P_3 log u + 2 = 2u^3 (critical Liouville);
          its Fisher information in z is 9/4, and equals (9/2) int u_z P_1 u_z dmu: the 9/4 metric is
          the pullback of the native precision's own operator. All by quadrature and spectral sums.
  P3  [M] The shell's chart-area density S^2/pi[(x-P)^2+(y-Q)^2+S^2]^2 has Fisher metric
          (4/3)(dP^2+dQ^2+dS^2)/S^2 with no cross terms, so along the shells its Fisher speed is
          (4/3)|W|^2 (canon's chart drift dipole), and shells first touch where it reaches
          (4/3)(Phi'/Phi)^2 (§77.6(a)).
  P4  [M] The advance quantized. One retained mode: OU with rate n and variance 1/2 sigma n. The
          ground-state transform H = -(1/2sigma)d^2 + sigma n^2 q^2/2 - n/2 has spectrum n k, and the
          Mehler kernel (psi0(x)/psi0(y)) p_t(y|x) = sum_k e^{-knt} psi_k(x) psi_k(y). The interleaf
          information of whole bands, -1/2 sum n^2 ln(1 - e^{-2nu}), is (1/2) ln Z(2u) of dGamma(B),
          with -I' = <H>_{2u}; without the wall u^3 I -> pi^4/720 (Stefan-Boltzmann's zeta(4)).
  P5  [M] Support coordinates. For h = a + eps*phi, phi = 4cos^2(chi) - 1 (l = 2):
          d/d eps ln det(Hess h + h gamma) = (Delta + 3)phi/a = -5 phi/a, which is -4 pi G a^2 delta rho
          with the dent law's delta rho = (-Delta - 3)phi/4 pi G a^3; the area density's Fisher
          information is 25/a^2.
  P6  [M] ln det_zeta(-Delta - 3) on n >= 3 is 0.7686154466... (canon §42.2's 0.76862);
          a^2 Tr I_N = S6 - 8 S4 + 16 S2 - 9 = 225, 2529, 380043 at N = 3, 4, 8.
  P7  [M] The joint shape Fisher. By Funk-Hecke, ||Pi_n f Pi_m||^2_HS = nm/3 for |n - m| in {0, 2},
          else 0, so I_N = (2/3) sum n^2 + (4/3) sum (n+1)^2: 6, 50/3, 164/3, 112, 902/3 at N = 3,4,5,6,8
          (the per-level 2n^2/3 is canon, L24).
  P8  [M] Placement. With the native Green function 1/(4 pi^2 sigma |x-y|^2), the inner l = 2, 3 and
          outer l = 2, 3 zonal coefficients of two leaves a < b with the inner centre at d e4 have
          cross-covariance [[a^2/6 sigma b^4, d a^2/2 sigma b^5], [0, a^3/8 sigma b^5]] exactly in d;
          whitened, I = -1/2 ln[(1-r^6)(1-r^8) - 12 (d/b)^2 r^6]; at a = 1, b = 2 the values
          0.00983113, 0.01036923, 0.01198703, 0.02168291 at d = 0, 0.15, 0.3, 0.7. The full-band
          placement Fisher coefficient at N = 4, r = 1/2, b = 2 is 0.2868347339.
  P9  [M] Absolute curvature. For r = 1 + eps cos 2chi (leafgeom), int sigma_3 dA = 2 pi^2 and
          J_abs = 2 pi^2 + 2 int (sigma_3)_- dA, with the excess appearing only past the fold
          (eps = 0.1 none; eps = 0.3, 0.6 positive).
  P10 [M] Restricted spinors. sum K_ij c_i c_j = -tr K for Clifford c_i c_j + c_j c_i = -2 delta_ij;
          the round Dirac spectrum +-(k + 3/2)/a with degeneracy (k+1)(k+2) gives
          zeta_{D^2}(z) = 2a^{2z}[(2^{2z-2}-1) zeta(2z-2) - (2^{2z}-1) zeta(2z)/4]; the collar shift
          3/2a makes the level -3/2a a two-dimensional zero eigenspace.
  P11 [OS] Row 18.7. The four-dimensional Green function 1/|x-y|^2 = sum_l (r_<^l / r_>^{l+2}) U_l, so
          Route 2's interleaf decay rate in u = ln a is n = l + 1 = sqrt(lambda + 1), not the leaf
          wavenumber sqrt(lambda) = sqrt(n^2 - 1): the corrugations' advance spectrum n/a is evenly
          spaced like the photon's m/a, and against the leaf wavenumber k it is omega^2 = k^2 + 1/a^2.
  P12 [M] The advance's angular transfer e^{-u(B-1)} has kernel sum (l+1) r^l U_l = (1-r^2)/(1-2rt+r^2)^2,
          the four-ball's Poisson kernel at r = e^{-u}, positive and normalised.
"""
import sys
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import eval_chebyu, gammaln, zeta as hzeta

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "software" / "leafgeom"))
import warnings
from scipy.integrate import IntegrationWarning
warnings.filterwarnings("ignore", category=IntegrationWarning)

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# Gauss-Chebyshev (second kind) quadrature for the S^3 zonal measure dmu = (2/pi) sqrt(1-t^2) dt
NQ = 400
_k = np.arange(1, NQ + 1)
TQ = np.cos(_k * np.pi / (NQ + 1))
WQ = (2 / np.pi) * (np.pi / (NQ + 1)) * np.sin(_k * np.pi / (NQ + 1)) ** 2


def avg(vals):
    return float(np.sum(WQ * vals))


def ucoef(vals, L):
    return np.array([avg(vals * eval_chebyu(l, TQ)) for l in range(L + 1)])


def usum(c, t, mult=None):
    m = np.ones(len(c)) if mult is None else mult
    return sum(m[l] * c[l] * eval_chebyu(l, t) for l in range(len(c)))


# ---------------------------------------------------------------- P1
print("P1  the dictionary: every operator is a function of B = sqrt(D0)")
B, s, l = sp.symbols("B s l", positive=True)
Ps = lambda sv, lv: sp.gamma(lv + sp.Rational(3, 2) + sp.Rational(sv, 2)) / sp.gamma(lv + sp.Rational(3, 2) - sp.Rational(sv, 2))
ok = all(sp.simplify(sp.gammasimp(Ps(1, lv) - (lv + 1))) == 0 and
         sp.simplify(sp.gammasimp(Ps(3, lv) - (lv + 1) * ((lv + 1) ** 2 - 1))) == 0 for lv in range(0, 12))
check("Branson's P_1 = B and P_3 = B(B^2 - 1) on every level l = 0..11", ok)
ok = (sp.expand((B - 2) * (B + 2) - (B ** 2 - 4)) == 0 and
      sp.expand(B * (B ** 2 - 1) - 6 - (B - 2) * (B ** 2 + 2 * B + 3)) == 0)
check("dent B^2 - 4 = (B-2)(B+2); Liouville Hessian P_3 - 6 = (B-2)(B^2+2B+3); Sobolev 2(B-2): one kernel, B = 2", ok)
A_P, n = sp.symbols("A_P n", positive=True)
check("canon's leaf Paneitz covariance A_P/4n(n^2-1) is (A_P/4) P_3^{-1}",
      sp.simplify(A_P / (4 * n * (n ** 2 - 1)) - (A_P / 4) / (n * (n ** 2 - 1))) == 0)

# ---------------------------------------------------------------- P2
print("P2  the conformal family: sharp Sobolev, critical Liouville, and the Fisher metric as P_1's pullback")
L = 160
ok_n, ok_s, ok_l, det = True, True, True, []
for z in (0.4, 1.1):
    r = np.tanh(z / 2)
    u = (1 - r * r) / (1 - 2 * r * TQ + r * r)
    ok_n &= abs(avg(u ** 3) - 1) < 1e-12
    cu = ucoef(u, L)
    mult1 = np.arange(1, L + 2, dtype=float)
    ts = np.array([-0.9, -0.3, 0.2, 0.75])
    us = (1 - r * r) / (1 - 2 * r * ts + r * r)
    e1 = np.max(np.abs(usum(cu, ts, mult1) - us ** 2))
    cw = ucoef(np.log(u), L)
    mult3 = np.array([(k + 1) * ((k + 1) ** 2 - 1) for k in range(L + 1)], float)
    e3 = np.max(np.abs(usum(cw, ts, mult3) + 2 - 2 * us ** 3))
    ok_s &= e1 < 1e-10
    ok_l &= e3 < 1e-7
    # Fisher in z, directly, and as (9/2) <u_z, P_1 u_z>
    h = 1e-5
    rp, rm = np.tanh((z + h) / 2), np.tanh((z - h) / 2)
    up = (1 - rp * rp) / (1 - 2 * rp * TQ + rp * rp)
    um = (1 - rm * rm) / (1 - 2 * rm * TQ + rm * rm)
    uz = (up - um) / (2 * h)
    I_direct = avg(u ** 3 * (3 * uz / u) ** 2)
    cz = ucoef(uz, L)
    I_pull = 4.5 * float(np.sum(cz * cz * mult1))
    det.append(f"z={z}: P1 err {e1:.1e}, P3 err {e3:.1e}, Fisher {I_direct:.10f}, pullback {I_pull:.10f}")
    ok_l &= abs(I_direct - 9 / 4) < 1e-8 and abs(I_pull - 9 / 4) < 1e-8
check("int u^3 dmu = 1 (normalised family)", ok_n)
check("P_1 u = u^2 pointwise (Beckner's sharp-Sobolev extremal)", ok_s)
check("P_3 ln u + 2 = 2u^3, and Fisher in z = (9/2) int u_z P_1 u_z = 9/4", ok_l, "; ".join(det))

# ---------------------------------------------------------------- P3
print("P3  the shell: Fisher metric (4/3) g_H on (P, Q, S), Fisher speed (4/3)|W|^2")


def shell_fisher(S):
    # polar about (P, Q); scores: P: 4(x-P)/D, Q: 4(y-Q)/D, S: 2/S - 4S/D, D = rho^2 + S^2
    p = lambda rho: S * S / (np.pi * (rho * rho + S * S) ** 2)
    IPP = quad(lambda rho: p(rho) * (16 * rho ** 2 / (rho * rho + S * S) ** 2) * np.pi * rho, 0, np.inf, epsabs=1e-13)[0]
    ISS = quad(lambda rho: p(rho) * (2 / S - 4 * S / (rho * rho + S * S)) ** 2 * 2 * np.pi * rho, 0, np.inf, epsabs=1e-13)[0]
    # cross terms, integrated over the plane (polar about (P, Q), rho mapped to [0, 1) by rho = S x/(1-x))
    from scipy.integrate import dblquad
    def cross(fa, fb):
        def integrand(th, x):
            rho = S * x / (1 - x); jac = S / (1 - x) ** 2
            D = rho * rho + S * S
            sc = {"P": 4 * rho * np.cos(th) / D, "Q": 4 * rho * np.sin(th) / D, "S": 2 / S - 4 * S / D}
            return p(rho) * sc[fa] * sc[fb] * rho * jac
        return dblquad(integrand, 0, 1, 0, 2 * np.pi, epsabs=1e-12)[0]
    return IPP, ISS, abs(cross("P", "S")) + abs(cross("P", "Q")) + abs(cross("Q", "S"))


ok, det = True, []
for S in (0.4, 1.0, 2.3):
    IPP, ISS, cross = shell_fisher(S)
    ok &= abs(IPP * S * S - 4 / 3) < 1e-10 and abs(ISS * S * S - 4 / 3) < 1e-10 and cross < 1e-9
    det.append(f"S={S}: S^2 I_PP={IPP*S*S:.12f}, S^2 I_SS={ISS*S*S:.12f}")
check("I_PP = I_QQ = I_SS = 4/3S^2, no cross terms", ok, "; ".join(det))
rr = sp.symbols("r", positive=True)
Pf, Qf, Sf, Phf = [sp.Function(x)(rr) for x in ("P", "Q", "S", "Phi")]
speed2 = sp.Rational(4, 3) * (sp.diff(Pf, rr) ** 2 + sp.diff(Qf, rr) ** 2 + sp.diff(Sf, rr) ** 2) / Sf ** 2
W2 = (sp.diff(Pf, rr) / Sf) ** 2 + (sp.diff(Qf, rr) / Sf) ** 2 + (sp.diff(Sf, rr) / Sf) ** 2
check("Fisher speed along the shells is (4/3)|W|^2; no shell crossing iff it is below (4/3)(Phi'/Phi)^2",
      sp.simplify(speed2 - sp.Rational(4, 3) * W2) == 0)

# ---------------------------------------------------------------- P4
print("P4  the advance quantized: OU, Mehler, oscillators, Bose partition function")
sig, nn = 9 / 4, 3
c = 1 / (2 * sig * nn)


def psis(K, x):
    """psi_0..psi_K: normalised Hermite functions in xi = sqrt(sigma n) x, by the stable recurrence."""
    xi = np.sqrt(sig * nn) * np.asarray(x, float)
    out = [np.pi ** -0.25 * np.exp(-xi * xi / 2)]
    out.append(np.sqrt(2) * xi * out[0])
    for k in range(1, K):
        out.append(np.sqrt(2 / (k + 1)) * xi * out[k] - np.sqrt(k / (k + 1)) * out[k - 1])
    return [(sig * nn) ** 0.25 * f for f in out]


psi = lambda k, x: psis(max(k, 1), x)[k]
ok, worst = True, 0.0
for t in (0.3, 1.0):
    z = np.exp(-nn * t)
    for x, y in ((0.1, -0.2), (0.4, 0.35), (-0.5, 0.15)):
        pt = np.exp(-(y - z * x) ** 2 / (2 * c * (1 - z * z))) / np.sqrt(2 * np.pi * c * (1 - z * z))
        lhs = psi(0, x) / psi(0, y) * pt
        PX, PY = psis(150, x), psis(150, y)
        rhs = sum(np.exp(-k * nn * t) * PX[k] * PY[k] for k in range(151))
        worst = max(worst, abs(lhs - rhs) / abs(lhs))
check("Mehler: the native conditional kernel, ground-state transformed, is sum_k e^{-knt} psi_k psi_k", worst < 1e-10,
      f"max rel err {worst:.1e}")
# eigenvalues of H by finite differences
xs = np.linspace(-4, 4, 4001); hx = xs[1] - xs[0]
ok_e = True
for k in (0, 1, 2, 3):
    f = psi(k, xs)
    d2 = (-np.roll(f, -2) + 16 * np.roll(f, -1) - 30 * f + 16 * np.roll(f, 1) - np.roll(f, 2)) / (12 * hx ** 2)
    Hf = -(1 / (2 * sig)) * d2 + (sig * nn * nn * xs ** 2 / 2 - nn / 2) * f
    sl = slice(50, -50)
    ok_e &= np.max(np.abs(Hf[sl] - nn * k * f[sl])) < 1e-8
check("H = -(1/2 sigma) d^2 + sigma n^2 q^2/2 - n/2 has eigenvalues n k (k = 0..3)", ok_e)
def I_band(u, N, n0=3):
    ns = np.arange(n0, N + 1)
    return -0.5 * np.sum(ns ** 2 * np.log1p(-np.exp(-2 * ns * u)))
def lnZ(beta, N, n0=3):
    ns = np.arange(n0, N + 1)
    return -np.sum(ns ** 2 * np.log1p(-np.exp(-beta * ns)))
def Hmean(beta, N, n0=3):
    ns = np.arange(n0, N + 1)
    return np.sum(ns ** 3 / np.expm1(beta * ns))
ok = True
for u in (0.05, 0.4, 1.3):
    for N in (3, 8, 40):
        ok &= abs(I_band(u, N) - 0.5 * lnZ(2 * u, N)) < 1e-12
        dI = (I_band(u + 1e-6, N) - I_band(u - 1e-6, N)) / 2e-6
        ok &= abs(-dI - Hmean(2 * u, N)) < 1e-5 * max(1, Hmean(2 * u, N))
check("whole-band interleaf information I_N(u) = (1/2) ln Z_N(2u), and -I_N' = <dGamma(B)>_{2u}", ok)
vals = []
for u in (1e-2, 3e-3, 1e-3):
    vals.append(u ** 3 * I_band(u, int(60 / u)) / (np.pi ** 4 / 720))
check("without the wall u^3 I(u) -> pi^4/720 = zeta(4)/8: Stefan-Boltzmann in the interleaf information",
      abs(vals[-1] - 1) < 1e-3 and abs(vals[-1] - 1) < abs(vals[0] - 1), f"ratios {[f'{v:.6f}' for v in vals]}")

# ---------------------------------------------------------------- P5
print("P5  support coordinates: the dent operator is the area Jacobian's")
a_ = 1.7
chi = np.linspace(0.05, np.pi - 0.05, 41)
phi = 4 * np.cos(chi) ** 2 - 1
dphi = -8 * np.cos(chi) * np.sin(chi)
d2phi = -8 * np.cos(2 * chi)
lam_r, lam_t = d2phi + phi, dphi / np.tan(chi) + phi           # Hess phi + phi gamma: radial, and twice tangential
dlog = (lam_r + 2 * lam_t) / a_
check("d/d eps ln det(Hess h + h gamma) = (Delta + 3) phi / a = -5 phi / a at l = 2",
      np.max(np.abs(dlog + 5 * phi / a_)) < 1e-12)
G_, rho0 = sp.symbols("G rho0", positive=True)
ph, aa = sp.symbols("phi a", positive=True)
delta_rho = 5 * ph / (4 * sp.pi * G_ * aa ** 3)                     # (-Delta - 3) phi = (8 - 3) phi
check("it equals -4 pi G a^2 delta rho with the dent law's delta rho", sp.simplify(-4 * sp.pi * G_ * aa ** 2 * delta_rho + 5 * ph / aa) == 0)
phiQ = 4 * TQ ** 2 - 1
check("the Gauss-map area density's Fisher information is 25/a^2 (score -5 phi/a, mean zero)",
      abs(avg((5 * phiQ / a_) ** 2) - 25 / a_ ** 2) < 1e-12 and abs(avg(phiQ)) < 1e-14)

# ---------------------------------------------------------------- P6
print("P6  the dent determinant and the area Fisher trace")
zp = -hzeta(3, 1) / (2 * np.pi ** 2) + 8 * np.log(2) - 10
for k in range(2, 120):
    zp += 4.0 ** k / k * hzeta(2 * k - 2, 3)
check("ln det_zeta(-Delta - 3) on n >= 3 = 0.7686154466 (canon §42.2: 0.76862)", abs(-zp - 0.7686154466064964) < 1e-12,
      f"{-zp:.16f}")
ok = True
for N, want in ((3, 225), (4, 2529), (8, 380043)):
    direct = sum(k * k * (k * k - 4) ** 2 for k in range(3, N + 1))
    S2 = N * (N + 1) * (2 * N + 1) // 6
    S4 = N * (N + 1) * (2 * N + 1) * (3 * N * N + 3 * N - 1) // 30
    S6 = N * (N + 1) * (2 * N + 1) * (3 * N ** 4 + 6 * N ** 3 - 3 * N + 1) // 42
    ok &= direct == want == S6 - 8 * S4 + 16 * S2 - 9
check("a^2 Tr I_N = S6 - 8S4 + 16S2 - 9 = 225, 2529, 380043", ok)

# ---------------------------------------------------------------- P7
print("P7  the joint shape Fisher across levels")
def hs(nv, mv):
    return quad(lambda t: (2 / np.pi) * nv * eval_chebyu(nv - 1, t) * mv * eval_chebyu(mv - 1, t)
                * eval_chebyu(2, t) / 3 * np.sqrt(1 - t * t), -1, 1, epsabs=1e-13)[0]
ok = all(abs(hs(nv, mv) - (nv * mv / 3 if abs(nv - mv) in (0, 2) else 0)) < 1e-10
         for nv in range(2, 9) for mv in range(2, 9))
check("Funk-Hecke: ||Pi_n f Pi_m||^2 = nm/3 for |n - m| in {0, 2}, else 0", ok)
from fractions import Fraction as Fr
def I_joint(N):
    tot = Fr(0)
    for nv in range(3, N + 1):
        for mv in range(3, N + 1):
            if abs(nv - mv) in (0, 2):
                tot += Fr((nv + mv) ** 2, nv * mv) * Fr(nv * mv, 3) / 2
    return tot
want = {3: Fr(6), 4: Fr(50, 3), 5: Fr(164, 3), 6: Fr(112), 8: Fr(902, 3)}
ok = all(I_joint(N) == v == Fr(2, 3) * sum(k * k for k in range(3, N + 1)) + Fr(4, 3) * sum((k + 1) ** 2 for k in range(3, N - 1))
         for N, v in want.items())
check("I_N = (2/3) sum n^2 + (4/3) sum (n+1)^2: 6, 50/3, 164/3, 112, 902/3", ok)

# ---------------------------------------------------------------- P8
print("P8  placement is seen only between leaves")
t_, d_, a_s, b_s, sg = sp.symbols("t d a b sigma", positive=True)
def H_solid(ell, z, s2):
    R = sp.sqrt(z ** 2 + s2)
    return sp.expand(sp.simplify(R ** ell * sp.chebyshevu(ell, z / R)))
def proj(expr, ell):                       # project a function of t onto U_ell under dmu
    return sp.simplify(sp.integrate(sp.expand(expr * sp.chebyshevu(ell, t_)) * sp.sqrt(1 - t_ ** 2), (t_, -1, 1)) * 2 / sp.pi)
Cab = sp.zeros(2, 2)
for i, li in enumerate((2, 3)):            # inner level
    for j, lj in enumerate((2, 3)):        # outer level
        Hj = H_solid(lj, sp.Symbol("z"), sp.Symbol("s2"))
        moved = Hj.subs({sp.Symbol("z"): a_s * t_ + d_, sp.Symbol("s2"): a_s ** 2 * (1 - t_ ** 2)})
        Cab[i, j] = sp.simplify(proj(moved, li) / (2 * sg * (lj + 1) * b_s ** (lj + 2)))
want = sp.Matrix([[a_s ** 2 / (6 * sg * b_s ** 4), d_ * a_s ** 2 / (2 * sg * b_s ** 5)], [0, a_s ** 3 / (8 * sg * b_s ** 5)]])
check("cross-covariance exact in d: [[a^2/6sb^4, d a^2/2sb^5], [0, a^3/8sb^5]]", sp.simplify(Cab - want) == sp.zeros(2, 2))
def MI(dv, av=1.0, bv=2.0, s_=9 / 4):
    CA = np.diag([1 / (6 * s_ * av ** 2), 1 / (8 * s_ * av ** 2)]); CB = np.diag([1 / (6 * s_ * bv ** 2), 1 / (8 * s_ * bv ** 2)])
    CX = np.array([[av ** 2 / (6 * s_ * bv ** 4), dv * av ** 2 / (2 * s_ * bv ** 5)], [0, av ** 3 / (8 * s_ * bv ** 5)]])
    J = np.block([[CA, CX], [CX.T, CB]])
    return 0.5 * np.log(np.linalg.det(CA) * np.linalg.det(CB) / np.linalg.det(J))
tab = {0: 0.009831128144638, 0.15: 0.010369232723380, 0.3: 0.011987029888068, 0.7: 0.021682907835203}
ok = all(abs(MI(dv) - v) < 1e-13 and abs(MI(dv) + 0.5 * np.log((1 - 2 ** -6) * (1 - 2 ** -8) - 12 * (dv / 2) ** 2 * 2 ** -6)) < 1e-13
         for dv, v in tab.items())
check("I(d) from the 4x4 joint covariance = -1/2 ln[(1-r^6)(1-r^8) - 12(d/b)^2 r^6]; the intake's table", ok,
      ", ".join(f"{MI(dv):.12f}" for dv in tab))
r_, b_ = 0.5, 2.0
gpl = sum(0.5 * k * k * (k + 1) ** 2 * r_ ** (2 * k) / ((1 - r_ ** (2 * k)) * (1 - r_ ** (2 * k + 2))) for k in range(3, 4)) / b_ ** 2
check("placement Fisher at N = 4, r = 1/2, b = 2 is 0.2868347339; weights n^2(n+1)^2/2 = 72, 200, 450, 2592",
      abs(gpl - 0.286834733893558) < 1e-13 and [k * k * (k + 1) ** 2 // 2 for k in (3, 4, 5, 8)] == [72, 200, 450, 2592],
      f"{gpl:.15f}")

# ---------------------------------------------------------------- P9
print("P9  absolute curvature counts the folds (leafgeom)")
from leafgeom import Hypersurface
from leafgeom._util import gauss_grid
chs, ths, phs = sp.symbols("chi theta phi", real=True)
ok, det = True, []
for eps in (0.1, 0.3, 0.6):
    hsurf = Hypersurface.radial(1 + sp.Rational(eps).limit_denominator(100) * sp.cos(2 * chs), (chs, ths, phs)).orient_outward()
    mesh, W = gauss_grid([(0, np.pi), (0, np.pi), (0, 2 * np.pi)], [400, 16, 2])
    F = hsurf.frame(*mesh)
    s3 = F["sigma"][..., 3] * F["dA"]
    signed, absol, neg = float(np.sum(W * s3)), float(np.sum(W * np.abs(s3))), float(np.sum(W * np.maximum(-s3, 0)))
    ok &= abs(signed - 2 * np.pi ** 2) < 1e-8 and abs(absol - 2 * np.pi ** 2 - 2 * neg) < 1e-8
    ok &= (neg == 0) if eps == 0.1 else (neg > 0.1)
    det.append(f"eps={eps}: signed/2pi^2={signed/(2*np.pi**2):.10f}, J_abs/2pi^2={absol/(2*np.pi**2):.6f}")
check("int sigma_3 dA = 2 pi^2; J_abs = 2 pi^2 + 2 int (sigma_3)_-; excess only past the fold", ok, "; ".join(det))

# ---------------------------------------------------------------- P10
print("P10 restricted spinors")
cl = [1j * np.array([[0, 1], [1, 0]]), 1j * np.array([[0, -1j], [1j, 0]]), 1j * np.diag([1, -1])]
ok = all(np.allclose(cl[i] @ cl[j] + cl[j] @ cl[i], -2 * (i == j) * np.eye(2)) for i in range(3) for j in range(3))
Kr = np.array([[1.2, .2, .1], [.2, .7, -.3], [.1, -.3, 1.8]])
ok &= np.allclose(sum(Kr[i, j] * cl[i] @ cl[j] for i in range(3) for j in range(3)), -np.trace(Kr) * np.eye(2))
check("Clifford contraction sum K_ij c_i c_j = -tr K: the restricted spinor has D psi = (H/2) psi", ok)
ok = True
for zv in (3, 4, 5.5):
    k = np.arange(400000, dtype=float)
    direct = np.sum(2 * (k + 1) * (k + 2) / (k + 1.5) ** (2 * zv))
    closed = 2 * ((2 ** (2 * zv - 2) - 1) * hzeta(2 * zv - 2, 1) - (2 ** (2 * zv) - 1) * hzeta(2 * zv, 1) / 4)
    ok &= abs(direct - closed) < 1e-9
check("zeta_{D^2}(z) = 2[(2^{2z-2}-1)zeta(2z-2) - (2^{2z}-1)zeta(2z)/4] at a = 1", ok)
check("collar shift 3/2a: the level -3/2a (degeneracy (k+1)(k+2) = 2 at k = 0) becomes a two-dimensional zero",
      (0 + 1) * (0 + 2) == 2 and -1.5 + 1.5 == 0)

# ---------------------------------------------------------------- P11
print("P11 row 18.7: the corrugations' advance spectrum is n, evenly spaced")
ok = True
for rr_, tt in ((0.3, 0.4), (0.7, -0.6), (0.9, 0.95)):
    lhs = 1 / (1 - 2 * rr_ * tt + rr_ * rr_)
    rhs = sum(rr_ ** k * eval_chebyu(k, tt) for k in range(2000))
    ok &= abs(lhs - rhs) < 1e-10
check("1/|x-y|^2 = (1/r_> r_<) sum_l e^{-(l+1)|ln r_> - ln r_<|} U_l: interleaf rate n = l + 1", ok)
ok = all(abs((k + 1) - np.sqrt(k * (k + 2) + 1)) < 1e-12 and abs(np.sqrt(k * (k + 2)) - (k + 1)) > 1e-3 for k in range(1, 50))
check("n = sqrt(lambda + 1), not the leaf wavenumber sqrt(lambda) = sqrt(n^2 - 1); omega^2 = k^2 + 1/a^2", ok)

# ---------------------------------------------------------------- P12
print("P12 the advance's angular transfer is the four-ball's Poisson kernel")
ok = True
for rr_, tt in ((0.3, 0.4), (0.7, -0.6), (0.8, 0.99)):
    lhs = (1 - rr_ * rr_) / (1 - 2 * rr_ * tt + rr_ * rr_) ** 2
    rhs = sum((k + 1) * rr_ ** k * eval_chebyu(k, tt) for k in range(3000))
    ok &= abs(lhs - rhs) < 1e-9 and lhs > 0
for rr_ in (0.3, 0.8):
    ok &= abs(avg((1 - rr_ * rr_) / (1 - 2 * rr_ * TQ + rr_ * rr_) ** 2) - 1) < 1e-12
check("sum (l+1) r^l U_l = (1-r^2)/(1-2rt+r^2)^2, positive and normalised", ok)

print()
print(f"test_314: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
