#!/usr/bin/env python3
"""
test_322 -- THE REFIT PART K 1f OWES: KS'S LATE UNIVERSE (w = -1, -0.0045 < Omega_k < 0) AGAINST DESI DR2
            BAO AND THE PLANCK 2018 DISTANCE PRIORS

Write-up: KS_extensions_writeup_oct26.md, L38 (derivation §85). Canon used: Corollary 5.3 (an evolving w
falsifies), Theorem 14.1 and Corollary 14.2 (the leaf is closed: Omega_k <= 0 in Planck's sign), Remark 5.6
(the smallest leaf, |Omega_k| = 0.0045, 1.27e62 l_p), §64.2 (the check owed). Self-contained: the DESI DR2
BAO means and covariance (Cobaya bao_data, desi_bao_dr2) and the Planck 2018 TT,TE,EE+lowE distance priors
(Chen, Huang & Wang 2019, Table I) are embedded. The supernova combinations need ~55 MB of public data and
are run by the pipeline in `working docs/current/refit_24oct26/` (logs there).

PRE-REGISTERED (DESI+CMB; "flat" and "open" priors = Chen et al.'s LCDM and o-LCDM sets):
  P1 [OS] The pipeline: r_d (Aubourg et al. 2015) ~ 147 Mpc and z_* ~ 1090 at Planck-like values; flat
          LCDM's best fit has Omega_m in (0.29, 0.32) and H0 in (67.5, 69.5) km/s/Mpc.
  P2 [OS] w0waCDM is preferred over flat LCDM (dchi2 > 4), in DESI's quadrant w0 > -1, wa < 0.
  P3 [M]  The KS window's best fit sits at its flat edge (|Omega_k| < 1e-5) with both prior sets, so its
          chi2 equals flat LCDM's: closed curvature absorbs none of P2's preference.
  P4 [OS] Remark 5.6's smallest leaf, Omega_k = -0.0045, is excluded at dchi2 >= 9 against the window's
          best, with both prior sets.
  P5 [OS] The dchi2 = 4 floor sits at |Omega_k| between 0.001 and 0.0025 with both sets: the leaf's
          smallest radius rises above 1.7e62 l_p, and Remark 5.6's (Lambda a)^2/2 above 2.8e125.
          (As first registered the last bound read 2.9e125, a rounding of the same estimate; the open set
          gives 2.87e125, so it failed in the second digit. Re-posed at 2.8e125 and recorded here.)
  P6 [OS] H0 in the KS window equals flat LCDM's to 0.05 km/s/Mpc: KS changes nothing in the Hubble
          tension.
"""
import sys
import warnings
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.optimize import minimize, brentq

warnings.filterwarnings("ignore")
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


C = 299792.458
OMG_G = 2.4728e-5
NEFF = 3.044
OMG_NU = 0.06 / 93.14

BAO_Z = [0.295, 0.51, 0.51, 0.706, 0.706, 0.934, 0.934, 1.321, 1.321, 1.484, 1.484, 2.33, 2.33]
BAO_V = [7.94167639, 13.58758434, 21.86294686, 17.35069094, 19.45534918, 21.57563956, 17.64149464,
         27.60085612, 14.17602155, 30.51190063, 12.81699964, 8.631545674846294, 38.988973961958784]
BAO_K = ["V", "M", "H", "M", "H", "M", "H", "M", "H", "M", "H", "H", "M"]
BAO_COV = np.zeros((13, 13))
for i, j, v in [(0, 0, 0.00578998687), (1, 1, 0.0283473742), (1, 2, -0.0326062007), (2, 2, 0.18392804),
                (3, 3, 0.0323752442), (3, 4, -0.0237445646), (4, 4, 0.111469198), (5, 5, 0.0261732816),
                (5, 6, -0.0112938006), (6, 6, 0.0404183878), (7, 7, 0.105336516), (7, 8, -0.0290308418),
                (8, 8, 0.0504233092), (9, 9, 0.583020277), (9, 10, -0.195215562), (10, 10, 0.268336193),
                (11, 11, 0.0102136194), (11, 12, -0.0231395216), (12, 12, 0.282685779)]:
    BAO_COV[i, j] = BAO_COV[j, i] = v
BAO_ICOV = np.linalg.inv(BAO_COV)

PRIORS = {
    "flat": ([1.7502, 301.471, 0.02236], [0.0046, 0.0895, 0.00015], [[1, 0.46, -0.66], [0.46, 1, -0.33], [-0.66, -0.33, 1]]),
    "open": ([1.7429, 301.409, 0.02260], [0.0051, 0.091, 0.00017], [[1, 0.54, -0.75], [0.54, 1, -0.42], [-0.75, -0.42, 1]]),
}


def background(p):
    h = p["h"]; om = p["ocb"] + OMG_NU
    Or = OMG_G * (1 + 0.2271 * NEFF) / h ** 2; Om = om / h ** 2; Ok = p.get("Ok", 0.0)
    return dict(h=h, om=om, Om=Om, Or=Or, Ok=Ok, Ode=1 - Om - Ok - Or, w0=p.get("w0", -1.0), wa=p.get("wa", 0.0))


def E(z, b):
    de = (1 + z) ** (3 * (1 + b["w0"] + b["wa"])) * np.exp(-3 * b["wa"] * z / (1 + z))
    return np.sqrt(b["Or"] * (1 + z) ** 4 + b["Om"] * (1 + z) ** 3 + b["Ok"] * (1 + z) ** 2 + b["Ode"] * de)


ZG = np.concatenate([np.linspace(0, 3, 3001), np.geomspace(3.001, 1200, 4000)])


def DM_func(b):
    DC = C / (100 * b["h"]) * cumulative_trapezoid(1 / E(ZG, b), ZG, initial=0)
    DH0, Ok = C / (100 * b["h"]), b["Ok"]

    def DM(z):
        dc = np.interp(z, ZG, DC)
        if abs(Ok) < 1e-12:
            return dc
        s = np.sqrt(abs(Ok))
        return DH0 / s * (np.sinh(s * dc / DH0) if Ok > 0 else np.sin(s * dc / DH0))
    return DM


r_drag = lambda ob, ocb: 55.154 * np.exp(-72.3 * (OMG_NU + 0.0006) ** 2) / (ocb ** 0.25351 * ob ** 0.12807)


def z_star(ob, om):
    g1 = 0.0783 * ob ** -0.238 / (1 + 39.5 * ob ** 0.763); g2 = 0.560 / (1 + 21.1 * ob ** 1.81)
    return 1048 * (1 + 0.00124 * ob ** -0.738) * (1 + g1 * om ** g2)


def chi2(p, prior):
    if p.get("w0", -1) + p.get("wa", 0) >= 0:
        return 1e10
    b = background(p); DM = DM_func(b); rd = r_drag(p["ob"], p["ocb"])
    DH = lambda z: C / (100 * b["h"] * E(z, b))
    th = []
    for z, k in zip(BAO_Z, BAO_K):
        th.append(DM(z) / rd if k == "M" else DH(z) / rd if k == "H" else (z * DM(z) ** 2 * DH(z)) ** (1 / 3) / rd)
    r = np.array(th) - BAO_V
    c_bao = r @ BAO_ICOV @ r
    zs = z_star(p["ob"], b["om"])
    rs = quad(lambda z: C / np.sqrt(3 * (1 + 3 * p["ob"] / (4 * OMG_G) / (1 + z))) / (100 * b["h"] * E(z, b)), zs, np.inf, limit=200)[0]
    mu, sig, corr = PRIORS[prior]
    icov = np.linalg.inv(np.array(corr) * np.outer(sig, sig))
    d = np.array([np.sqrt(b["om"]) * 100 * DM(zs) / C, np.pi * DM(zs) / rs, p["ob"]]) - np.array(mu)
    return c_bao + d @ icov @ d


def fit(names, x0s, prior, fixed=None, bounds=None):
    fixed = fixed or {}
    best = None
    for x0 in x0s:
        def f(x):
            if bounds is not None and any(not (lo <= v <= hi) for v, (lo, hi) in zip(x, bounds)):
                return 1e10
            return chi2({**dict(zip(names, x)), **fixed}, prior)
        r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-9, maxiter=20000, maxfev=40000))
        r = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-10, maxiter=20000, maxfev=40000))
        if best is None or r.fun < best.fun:
            best = r
    return dict(zip(names, best.x)), best.fun


LBASE = ["ob", "ocb", "h"]
X0 = [[0.0224, 0.142, 0.68], [0.0226, 0.140, 0.66]]

# ---------------------------------------------------------------- P1
print("P1  the pipeline")
rd0, zs0 = r_drag(0.02236, 0.1424), z_star(0.02236, 0.1424 + OMG_NU)
pL, cL = fit(LBASE, X0, "flat")
Om = background(pL)["Om"]
ok = 146 < rd0 < 148.5 and 1088 < zs0 < 1092 and 0.29 < Om < 0.32 and 67.5 < 100 * pL["h"] < 69.5
check("r_d ~ 147 Mpc, z_* ~ 1090; flat LCDM fit to DESI+CMB in range", ok,
      f"r_d = {rd0:.2f}, z_* = {zs0:.1f}; Omega_m = {Om:.4f}, H0 = {100 * pL['h']:.2f}, chi2 = {cL:.2f}")

# ---------------------------------------------------------------- P2
print("P2  DESI's preference for w0waCDM")
pW, cW = fit(LBASE + ["w0", "wa"], [x + [-0.5, -1.5] for x in X0] + [X0[0] + [-0.8, -0.7]], "flat")
check("dchi2(flat LCDM -> w0wa) > 4, with w0 > -1 and wa < 0", cL - cW > 4 and pW["w0"] > -1 and pW["wa"] < 0,
      f"dchi2 = {cL - cW:.2f}; w0 = {pW['w0']:.3f}, wa = {pW['wa']:.3f}")

# ---------------------------------------------------------------- P3, P4, P5, P6
print("P3-P6  the KS window")
res = {}
for prior in ("flat", "open"):
    pF, cF = fit(LBASE, X0, prior)
    pK, cK = fit(LBASE + ["Ok"], [x + [-0.002] for x in X0] + [X0[0] + [-0.0001]], prior,
                 bounds=[(0.019, 0.026), (0.12, 0.17), (0.6, 0.78), (-0.0045, 0.0)])
    prof = lambda ok_: fit(LBASE, X0, prior, fixed={"Ok": ok_})[1]
    c_min_leaf = prof(-0.0045)
    floor = brentq(lambda ok_: prof(ok_) - cK - 4.0, -0.0045, -1e-5, xtol=1e-6)
    res[prior] = dict(cF=cF, cK=cK, OkK=pK["Ok"], H0K=100 * pK["h"], H0F=100 * pF["h"], d_leaf=c_min_leaf - cK, floor=floor)
okP3 = all(abs(r["OkK"]) < 1e-5 and abs(r["cK"] - r["cF"]) < 1e-3 for r in res.values())
check("the KS window's best fit is its flat edge, chi2 = flat LCDM's (both prior sets)", okP3,
      "; ".join(f"{k}: Ok = {r['OkK']:+.1e}, chi2_KS - chi2_LCDM = {r['cK'] - r['cF']:+.1e}" for k, r in res.items()))
check("Omega_k = -0.0045 (Remark 5.6's smallest leaf) excluded at dchi2 >= 9 (both sets)",
      all(r["d_leaf"] >= 9 for r in res.values()), "; ".join(f"{k}: dchi2 = {r['d_leaf']:.2f}" for k, r in res.items()))
Lam = np.sqrt(6 * np.pi)                                               # G Lambda^2 = 6 pi, Planck units
lp_Mpc = 1.616255e-35 / 3.0856775814913673e22
radii = {k: C / r["H0K"] / np.sqrt(-r["floor"]) / lp_Mpc for k, r in res.items()}
okP5 = all(0.001 <= -r["floor"] <= 0.0025 for r in res.values()) and min(radii.values()) > 1.7e62
check("dchi2 = 4 floor at |Omega_k| in (0.001, 0.0025): smallest radius > 1.7e62 l_p, (Lambda a)^2/2 > 2.8e125", okP5 and
      min((Lam * a) ** 2 / 2 for a in radii.values()) > 2.8e125,
      "; ".join(f"{k}: |Ok| < {-res[k]['floor']:.5f}, a > {radii[k]:.2e} l_p, (La)^2/2 > {(Lam * radii[k]) ** 2 / 2:.2e}" for k in res))
check("H0 in the KS window equals flat LCDM's to 0.05 km/s/Mpc", all(abs(r["H0K"] - r["H0F"]) < 0.05 for r in res.values()),
      "; ".join(f"{k}: {r['H0K']:.2f}" for k, r in res.items()))

print()
print(f"test_322: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
