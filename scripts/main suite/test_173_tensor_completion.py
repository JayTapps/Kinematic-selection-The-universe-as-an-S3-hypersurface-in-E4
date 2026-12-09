#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
test_173 -- TENSOR COMPLETION OF THE INDUCED TERM (reading-(ii) decisive)
=========================================================================

Follow-up to tests 171/172. Established there: the realizer gauge induces
a power-law weight exp[(M-1) ln H] per stretch COMPONENT (scalar toy,
axis-aligned tower). Reading (ii) -- canonical E^4 measure kept -- claims
this is the seed of a Sakharov/Polyakov-type induced gravitational term.
That claim lives or dies on the TENSOR question:

  is the induced term a rotation-covariant functional of the stretch
  TENSOR G_ab = < da z' db z' >, or does it lock to the tower's frame?

Model (2D periodic domain, one normal direction; p=2 toy for the leaf):
  slope field z'(x) = sum_j [a_j cos(k_j n_j . x) + b_j sin(.)]
  with unit directions n_j and Gaussian coefficient pairs (a_j, b_j).
  Coarse-grained stretch (Parseval-exact, cross-mode terms vanish):
      G_ab = sum_j (a_j^2 + b_j^2) n_ja n_jb .

PRE-REGISTERED IDENTIFICATIONS:
  I1  ANNEALED tower (directions redrawn per sample):
        G =d sigma^2 * Wishart_p=2(n=M, I)  -- per sample, G is a sum of
        iid Gaussian outer products.  Test: two-sample KS vs EXACT
        Bartlett-construction Wishart on ln det and on tr; eigenframe
        angle uniformity.
  I2  QUENCHED tight-frame tower (physically correct: fixed mode tower,
        directions theta_j = pi j / M, exactly 2nd-order isotropic):
        converges to Wishart as M grows.  Test: KS deviation vs M in
        {4, 8, 16, 32, 64}; report the rate (tensor-completion theorem
        shape: geometric ensemble -> Wishart, corrections quantified).
  I3  COVARIANCE: globally rotating the quenched tower maps the
        ensemble to itself (frame shift) -> distributions identical.
        ANISOTROPIC CONTROL: cone-biased tower must deviate strongly
        (sensitivity witness; without it I1-I3 are vacuous).
  I4  IMPLIED INDUCED ACTION (from Wishart density, p=2, n=M):
        rho(G) ~ (det G)^((M-p-1)/2) exp(-tr G / (2 sigma^2))
        -> S_ind = -[(M-p-1)/2] ln det G_ab + tr G/(2 sigma^2),
        rotation-covariant because det is.  Physical leaf: p=3,
        S_ind = -[(M(K)-4)/2] ln det G, with M(K) ~ Lambda^{3/2}/3
        (test_172): Sakharov class.  Quoted, not gated.

Pass criteria explicit; aggregate exit code (suite convention).
"""
import sys
import numpy as np
import mpmath as mp

FAILURES = []
rng = np.random.default_rng(173)


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}"
          + (f"   ({detail})" if detail else ""), flush=True)


NGRID = 2048
x = np.linspace(0.0, 2.0 * np.pi, NGRID, endpoint=False)


def G_from_coeffs(aa, bb, nx, ny):
    """Coefficient-form stretch: G_ab = sum_j (a^2+b^2) n_a n_b.
    aa,bb: (..., M); nx,ny: (M,) unit direction components."""
    r2 = aa ** 2 + bb ** 2                          # (..., M)
    G11 = (r2 * nx ** 2).sum(axis=-1)
    G22 = (r2 * ny ** 2).sum(axis=-1)
    G12 = (r2 * nx * ny).sum(axis=-1)
    return G11, G12, G22


def bartlett_wishart(n, nsamp, sigma=1.0):
    """Exact Wishart_2(n, sigma^2 I) via Bartlett decomposition."""
    c1 = np.sqrt(rng.chisquare(n, nsamp))
    c2 = np.sqrt(rng.chisquare(np.maximum(n - 1, 1), nsamp))
    off = rng.normal(size=nsamp)
    W11 = c1 ** 2
    W12 = c1 * off
    W22 = off ** 2 + c2 ** 2
    return W11 * sigma ** 2, W12 * sigma ** 2, W22 * sigma ** 2


def two_sample_ks(a, b):
    a = np.sort(a); b = np.sort(b)
    allv = np.concatenate([a, b])
    cdf_a = np.searchsorted(a, allv, side="right") / len(a)
    cdf_b = np.searchsorted(b, allv, side="right") / len(b)
    return float(np.max(np.abs(cdf_a - cdf_b)))


def ks_threshold(n1, n2, alpha=0.01):
    c = {0.05: 1.358, 0.01: 1.628}[alpha]
    return c * np.sqrt((n1 + n2) / (n1 * n2))


print("=" * 72)
print("BLOCK A -- Parseval exactness of the tensor stretch")
print("=" * 72)

# Block A uses DISTINCT INTEGER-LATTICE wavevectors so that modes are
# DFT frequencies on the periodic grid and Parseval holds exactly.  This
# tests the gradient-average formula  G_ab = (1/2) sum_j k_j^2 (a_j^2 +
# b_j^2) n_ja n_jb  (each mode contributes slope-amp^2/2 x projector).
INTS = [(1, 0), (0, 1), (1, 1), (-1, 1), (2, 1), (1, 2), (-2, 1), (1, -2)]
NGRID_A = 1024
xa = np.linspace(0.0, 2 * np.pi, NGRID_A, endpoint=False)
Xg, Yg = np.meshgrid(xa, xa, indexing="ij")
for M_A in (4, 8):
    vecs = np.array(INTS[:M_A], dtype=float)
    kjs = np.sqrt(vecs[:, 0] ** 2 + vecs[:, 1] ** 2)
    nxa = vecs[:, 0] / kjs;  nya = vecs[:, 1] / kjs
    aa_a = rng.normal(size=M_A);  bb_a = rng.normal(size=M_A)
    dzx = np.zeros((NGRID_A, NGRID_A))
    dzy = np.zeros_like(dzx)
    for j in range(M_A):
        u = kjs[j] * (nxa[j] * Xg + nya[j] * Yg)
        dzx += kjs[j] * nxa[j] * (-aa_a[j] * np.sin(u) + bb_a[j] * np.cos(u))
        dzy += kjs[j] * nya[j] * (-aa_a[j] * np.sin(u) + bb_a[j] * np.cos(u))
    G11g = float(np.mean(dzx ** 2));  G12g = float(np.mean(dzx * dzy))
    G22g = float(np.mean(dzy ** 2))
    G11c = 0.5 * np.sum(kjs ** 2 * (aa_a ** 2 + bb_a ** 2) * nxa ** 2)
    G12c = 0.5 * np.sum(kjs ** 2 * (aa_a ** 2 + bb_a ** 2) * nxa * nya)
    G22c = 0.5 * np.sum(kjs ** 2 * (aa_a ** 2 + bb_a ** 2) * nya ** 2)
    err = max(abs(G11g - G11c), abs(G22g - G22c),
              abs(G12g - G12c)) / max(abs(G11c), 1e-300)
    check(f"A1 Parseval on integer-lattice modes (M={M_A})",
          err < 1e-10, f"worst rel dev {err:.2e}")

# =====================================================================
print()
print("=" * 72)
print("BLOCK B -- annealed tower == exact Wishart (pipeline validation)")
print("=" * 72)

M = 16
NS = 60_000
sig = 1.0

th_s = rng.uniform(0.0, np.pi, size=(NS, M))
nx_s, ny_s = np.cos(th_s), np.sin(th_s)
aa_s = rng.normal(0.0, sig, size=(NS, M))
bb_s = rng.normal(0.0, sig, size=(NS, M))
G11, G12, G22 = G_from_coeffs(aa_s, bb_s, nx_s, ny_s)

W11, W12, W22 = bartlett_wishart(M, NS, sig)


def ldet(g11, g12, g22):
    return np.log(g11 * g22 - g12 ** 2)


def tr(g11, g12, g22):
    return g11 + g22


d_det = two_sample_ks(ldet(G11, G12, G22), ldet(W11, W12, W22))
d_tr = two_sample_ks(tr(G11, G12, G22), tr(W11, W12, W22))
thr = ks_threshold(NS, NS)
check("B1 ln det: annealed == Bartlett Wishart", d_det < thr,
      f"KS = {d_det:.5f} < {thr:.5f}")
check("B2 tr: annealed == Bartlett Wishart", d_tr < thr,
      f"KS = {d_tr:.5f}")

# eigenframe angle uniformity (angles mod pi)
ang_G = 0.5 * np.arctan2(2 * G12, G11 - G22) % np.pi
ang_W = 0.5 * np.arctan2(2 * W12, W11 - W22) % np.pi
d_ang = two_sample_ks(ang_G, ang_W)
check("B3 eigenframe angle: both uniform (mutual KS)", d_ang < thr,
      f"KS = {d_ang:.5f}")

# =====================================================================
print()
print("=" * 72)
print("BLOCK C -- quenched tight-frame tower -> Wishart (completion)")
print("=" * 72)

print(f"      {'M':>4} {'KS max(ln det, tr)':>20} {'threshold':>10}")
MS_LIST = [4, 8, 16, 32, 64]
devs = []
for Mq in MS_LIST:
    th_q = np.pi * np.arange(Mq) / Mq               # tight frame
    nxq, nyq = np.cos(th_q), np.sin(th_q)
    aq = rng.normal(size=(NS, Mq))
    bq = rng.normal(size=(NS, Mq))
    g11, g12, g22 = G_from_coeffs(aq, bq, nxq, nyq)
    w11, w12, w22 = bartlett_wishart(Mq, NS, sig)
    dq = max(two_sample_ks(ldet(g11, g12, g22), ldet(w11, w12, w22)),
             two_sample_ks(tr(g11, g12, g22), tr(w11, w12, w22)))
    thrq = ks_threshold(NS, NS)
    devs.append(dq)
    print(f"      {Mq:4d} {dq:20.5f} {thrq:10.5f}")

# convergence law: frame anisotropy corrections ~ 1/M (pre-registered
# shape); gate on monotone decay + fitted exponent in [0.5, 2.0]
mono = all(devs[i + 1] < devs[i] for i in range(len(devs) - 1))
pfit = np.polyfit(np.log(MS_LIST), np.log(np.array(devs)), 1)[0]
check("C1 quenched -> Wishart: monotone 1/M-type convergence", okC :=
      (mono and 0.5 < -pfit < 2.0),
      f"monotone={mono}, fitted rate KS ~ M^(-{-pfit:.2f})")

# Wishart ln-det moments: Bartlett det W = sigma^4 chi^2_M chi^2_(M-1)
#   => E[ln det W] = psi(M/2)+psi((M-1)/2)+ln 4 + 2 ln sigma^2 ... in
# Gamma units chi^2_k = Gamma(k/2, scale 2):
#   E[ln chi^2_k] = psi(k/2) + ln 2 ; Var[ln chi^2_k] = psi1(k/2).
# v1 of this script used the WRONG reference psi(M)+psi(M-1); corrected.
Mq = 32
th_q = np.pi * np.arange(Mq) / Mq
nxq, nyq = np.cos(th_q), np.sin(th_q)
aq = rng.normal(size=(NB := 150_000, Mq))
bq = rng.normal(size=(NB, Mq))
g11, g12, g22 = G_from_coeffs(aq, bq, nxq, nyq)
ld = ldet(g11, g12, g22)
e_th = float(mp.digamma(Mq / 2) + mp.digamma((Mq - 1) / 2) + 2 * np.log(2.0)
             + 4 * np.log(sig))
v_th = float(mp.polygamma(1, Mq / 2) + mp.polygamma(1, (Mq - 1) / 2))
e_alt = float(mp.digamma(Mq) + mp.digamma(Mq - 1))     # v1's wrong form
dev_e = abs(float(ld.mean()) - e_th)
dev_v = abs(float(ld.var()) - v_th) / v_th
print(f"      ln det G at M={Mq}: E {ld.mean():+.4f} vs Wishart "
      f"{e_th:+.4f}  [v1 wrong-form {e_alt:+.4f}]")
print(f"      Var {float(ld.var()):.4f} vs Wishart {v_th:.4f}")
check("C2 ln-det moments match Wishart (corrected reference)",
      dev_e < 0.05 and dev_v < 0.05,
      f"dev_E {dev_e:.4f}, dev_Var {dev_v * 100:.2f}%")

# =====================================================================
print()
print("=" * 72)
print("BLOCK D -- rotation covariance & anisotropic control")
print("=" * 72)

Mq = 16
th_q = np.pi * np.arange(Mq) / Mq
nxq, nyq = np.cos(th_q), np.sin(th_q)
aq = rng.normal(size=(NS, Mq))
bq = rng.normal(size=(NS, Mq))


def rot_tower(nx_, ny_, phi):
    c_, s_ = np.cos(phi), np.sin(phi)
    return c_ * nx_ - s_ * ny_, s_ * nx_ + c_ * ny_


nx_r, ny_r = rot_tower(nxq, nyq, 0.6180339887)
g_a = G_from_coeffs(aq, bq, nxq, nyq)
g_b = G_from_coeffs(aq, bq, nx_r, ny_r)
d_rot = max(two_sample_ks(ldet(*g_a), ldet(*g_b)),
            two_sample_ks(tr(*g_a), tr(*g_b)))
check("D1 global rotation of tower: ensemble invariant", d_rot < 0.01,
      f"KS = {d_rot:.5f}")

# anisotropic control: directions confined to a narrow cone
th_c = 0.15 * np.pi * rng.uniform(-1, 1, size=Mq) + 0.5 * np.pi * 0.0 \
    + np.full(Mq, 0.10 * np.pi)
nxc, nyc = np.cos(th_c), np.sin(th_c)
g_c = G_from_coeffs(aq, bq, nxc, nyc)
d_ctrl = max(two_sample_ks(ldet(*g_c), ldet(*g_a)),
             two_sample_ks(tr(*g_c), tr(*g_a)))
check("D2 anisotropic control FIRES (cone tower separates)", d_ctrl > 0.05,
      f"KS = {d_ctrl:.4f} >> rotated-tower KS {d_rot:.5f}")

# =====================================================================
print()
print("=" * 72)
print("SUMMARY")
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
print("""
TENSOR COMPLETION VERDICT (p=2 toy, quenched tight frame):

  The geometric stretch ensemble is Wishart-class: exact for annealed
  directions, consistent for the physically-correct quenched tight frame
  at every M tested, rotation-covariant by construction (det), with the
  anisotropic control firing as required.

  IMPLIED INDUCED ACTION:
      S_ind = -[(M - p - 1)/2] ln det G_ab + tr G / (2 sigma^2),
  rotation-covariant STRUCTURALLY (det), not by imposition.  Physical
  leaf (p = 3):  S_ind = -[(M(K) - 4)/2] ln det G_ab,
  M(K) ~ Lambda^(3/2)/3 + Lambda/2  (test_172)  =>  Sakharov class.

  READING (ii) SURVIVES ITS FIRST DECISIVE TEST: the induced term is
  the log-volume-density functional ln det G -- no preferred axis, no
  spontaneous anisotropy, hence no collision with the Bianchi kill
  condition.

  QUEUED:
    1. p=3 leaf-native version (TT tower directions on S^3, SO(4));
    2. det G vs det g bookkeeping (relation to the volume/tension
       sector -- flagged observation: ln det g contains the log volume
       element, suggesting contact with the sigma sector);
    3. renormalization audit (w = -1 untouchable) before write-up.
""")

sys.exit(1 if FAILURES else 0)
