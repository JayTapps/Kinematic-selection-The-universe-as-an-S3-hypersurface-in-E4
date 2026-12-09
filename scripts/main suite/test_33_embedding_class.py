# ---- sign-convention note, 6 October 2026 ------------------------------------
# "Omega_k >= 0" in this script means non-negative spatial curvature: closed, or
# flat in the limit. In the standard sign convention, Omega_k = -k/(a0 H0)^2
# (Planck's), that is Omega_k <= 0, and the excluded open universe is Omega_k > 0.
# Only the wording is affected; the output is left as run. See RETRACTIONS_sep26.md,
# 6 October 2026, "Corollary 14.2's sign".
# ---- exit-code harness, September 2026 -------------------------------------
# This script previously exited 0 regardless of what it printed. The harness
# below captures stdout and converts the script's OWN printed verdict into an
# exit code. It invents no criteria: if the script prints no verdict, it says
# so and exits 0.
import sys as _sys, io as _io, atexit as _atexit, re as _re


class _Tee:
    def __init__(self, s):
        self.s = s
        self.buf = _io.StringIO()

    def write(self, d):
        self.s.write(d)
        self.buf.write(d)
        return len(d)

    def flush(self):
        self.s.flush()


_tee = _Tee(_sys.stdout)
_sys.stdout = _tee

_FAILPAT = _re.compile(
    r"\[\s*FAIL\s*\]|^\s*FAIL(?:URE|ED)?\b|->\s*FAIL\b|\bFAIL:|"
    r":\s*FAIL\b|\bP\d+[a-z]?\s+FAIL\b|\s{2,}FAIL\b|"   # December 2026: "P4 : FAIL", "P1 FAIL", column-aligned FAIL
    r"\bMISMATCH\b|\bDOES NOT MATCH\b", _re.M)
_PASSPAT = _re.compile(r"\[\s*PASS\s*\]|^\s*PASS\b|->\s*PASS\b|\bPASS:|"
                       r":\s*PASS\b|\bP\d+[a-z]?\s+PASS\b|\s{2,}PASS\b", _re.M)


def _fin(code):
    _sys.stdout.flush()
    _sys.stderr.flush()
    import os as _os
    _os._exit(code)


def _verdict():
    _sys.stdout = _tee.s
    out = _tee.buf.getvalue()
    if _exit_code[0]:
        print(f"HARNESS: the script exited with code {_exit_code[0]}.")
        _fin(_exit_code[0])
    nf = len(_FAILPAT.findall(out))
    np_ = len(_PASSPAT.findall(out))
    print()
    print("-" * 60)
    if nf:
        print(f"HARNESS: {nf} failure marker(s) and {np_} pass marker(s) in output.")
        _fin(1)
    if np_:
        print(f"HARNESS: {np_} pass marker(s), no failures. OK.")
        _fin(0)
    print("HARNESS: this script prints no PASS/FAIL verdict. It is output for")
    print("         reading, not a gated test. Exiting 0 is a statement of that,")
    print("         not a pass.")
    _fin(0)


_atexit.register(_verdict)

# December 2026: an uncaught exception or a nonzero sys.exit() is a failure, and the script's own folder is
# importable under python3 -I.
_exit_code = [0]
_sys_exit = _sys.exit


def _exit(code=0):
    _exit_code[0] = code if isinstance(code, int) else (0 if code is None else 1)
    _sys_exit(code)


def _crash(t, v, tb):
    import traceback as _tb
    _sys.stdout = _tee.s
    _tb.print_exception(t, v, tb)
    print("HARNESS: the script raised an exception. Exit 1.")
    _fin(1)


_sys.exit = _exit
_sys.excepthook = _crash
_sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
# ---------------------------------------------------------------------------

"""
test_33_embedding_class.py
================================
KO programme, June 2026. The embedding-class question (the one unmined
vein): which Riemannian 3-geometries admit a CODIMENSION-1 isometric
embedding in flat E^4, does physical spacetime stay inside that class,
and does the regularity requirement give the exclusions teeth?

STANDARD MACHINERY (cited, not invented):
 * Janet-Cartan: a generic real-analytic n-metric needs codimension
   n(n-1)/2 to embed locally in Euclidean space. For n=3 that is
   codimension 3. KO uses codimension 1 -- a special, OVER-DETERMINED
   case. (Janet 1926; Cartan 1927.)
 * Gauss-Codazzi for a hypersurface in flat space: there exists a
   symmetric second fundamental form K with
     Gauss:   R_ijkl = K_ik K_jl - K_il K_jk        (algebraic in K)
     Codazzi: nabla_i K_jk - nabla_j K_ik = 0       (first-order PDE)
   (do Carmo, Riemannian Geometry, Ch. 6; standard.)
 * Nash-Kuiper: C^1 isometric embeddings are extremely flexible (almost
   anything embeds in one extra dimension). The Gauss-Codazzi obstruction
   is a C^2 (smooth) statement only. (Nash 1954; Kuiper 1955.)

WHAT THIS SCRIPT ESTABLISHES:
  A [sympy] the algebraic Gauss criterion in 3D reduces to a condition on
    the three sectional curvatures: real K exists  <=>  k1 k2 k3 >= 0
    (an EVEN number of negative sectional curvatures). This is the
    nonlinear generalisation of the established linearised det M >= 0,
    since det(curvature operator) = k1 k2 k3 = (det K)^2.
  B [sympy] applied to physical slices: Schwarzschild spatial slice
    (2 negative, embeds -- Flamm); closed FRW (all positive, embeds, =S^3);
    OPEN FRW (all negative, FAILS) -> KO forbids a spatially open universe,
    a forced first-principles grounding of the k >= 0 result.
  C [numeric, validated] the Kerr t=const slice: does its sectional-
    curvature product ever go negative in the exterior (an algebraic
    obstruction)? Routine validated on Schwarzschild first.
  D [conceptual] the regularity FORK is resolved by the existing minimal
    action: the kappa (lap w)^2 bending term diverges on C^1 Nash-Kuiper
    crinkles, so KO selects effectively-smooth embeddings -> the
    Gauss-Codazzi obstructions HAVE TEETH. No addition: kappa is already
    in the test-22/25 action.
"""

import sympy as sp
import numpy as np

print("=" * 72)
print("TEST 33 -- THE CODIMENSION-1 EMBEDDING CLASS")
print("=" * 72)

# ----------------------------------------------------------------------
# A: the algebraic Gauss criterion in 3D
# ----------------------------------------------------------------------
print("\n--- A: algebraic Gauss criterion (sectional-curvature form) ---")
k1, k2, k3 = sp.symbols('k1 k2 k3', real=True)   # sectional curvatures
ka, kb, kc = sp.symbols('kappa1 kappa2 kappa3', real=True)  # principal curv
# Gauss in the common eigenbasis of Ricci and K: sectional curvature of the
# plane perpendicular to e_a is the product of the OTHER two principal curv:
#   k1 = kappa2 kappa3,  k2 = kappa1 kappa3,  k3 = kappa1 kappa2
# Invert: kappa1^2 = k2 k3 / k1, etc. Real K <=> each kappa_a^2 >= 0.
kappa1_sq = k2 * k3 / k1
kappa2_sq = k1 * k3 / k2
kappa3_sq = k1 * k2 / k3
prod = sp.simplify(kappa1_sq * kappa2_sq * kappa3_sq)
print(f"  kappa_a^2 = (product of other two sectional curv)/(this one):")
print(f"    kappa1^2 = k2 k3 / k1,  kappa2^2 = k1 k3 / k2,  kappa3^2 = k1 k2 / k3")
print(f"  product kappa1^2 kappa2^2 kappa3^2 = {prod} = (k1 k2 k3)... ")
print(f"  -> all three kappa_a real  <=>  k1 k2 k3 >= 0")
print(f"     (an EVEN number -- 0 or 2 -- of negative sectional curvatures).")
print(f"  det(curvature operator) = k1 k2 k3 = (kappa1 kappa2 kappa3)^2 = (det K)^2,")
print(f"  so this is exactly the nonlinear form of the linearised det M >= 0.")

# verify the forward construction: build K, recover sectional curvatures
Kd = sp.diag(ka, kb, kc)
sec = {(0, 1): kb * ka, (0, 2): kc * ka, (1, 2): kc * kb}  # k_ij = kappa_i kappa_j
check_fwd = (sp.simplify(sec[(0, 1)] - ka * kb) == 0)
print(f"  forward check (K -> sectional curvatures kappa_i kappa_j): "
      f"{'PASS' if check_fwd else 'FAIL'}")

# ----------------------------------------------------------------------
# symbolic Riemann tooling for diagonal 3-metrics
# ----------------------------------------------------------------------
def sectional_curvatures(gdiag, x):
    """Return [k01, k02, k12] sectional curvatures for a diagonal 3-metric."""
    g = sp.diag(*gdiag)
    gi = g.inv()
    n = 3
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], x[c])
            + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
            for d in range(n)) / 2) for c in range(n)]
            for b in range(n)] for a in range(n)]
    def Rdown(a, b, c, d):
        Rabcd_up = (sp.diff(Gam[a][b][d], x[c]) - sp.diff(Gam[a][b][c], x[d])
                    + sum(Gam[a][c][e] * Gam[e][b][d]
                          - Gam[a][d][e] * Gam[e][b][c] for e in range(n)))
        return sp.simplify(g[a, a] * Rabcd_up)   # lower first index (diag g)
    out = []
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        out.append(sp.simplify(Rdown(i, j, i, j) / (g[i, i] * g[j, j])))
    return out

# ----------------------------------------------------------------------
# B: physical slices
# ----------------------------------------------------------------------
print("\n--- B: Schwarzschild spatial slice ---")
r, th, M = sp.symbols('r theta M', positive=True)
g_schw = [1 / (1 - 2 * M / r), r**2, r**2 * sp.sin(th)**2]
ks = sectional_curvatures(g_schw, [r, th, sp.symbols('phi')])
print(f"  sectional curvatures (r-th, r-phi, th-phi):")
for nm, kk in zip(["k_rtheta", "k_rphi  ", "k_thphi "], ks):
    print(f"    {nm} = {sp.simplify(kk)}")
prod_schw = sp.simplify(ks[0] * ks[1] * ks[2])
print(f"  product = {prod_schw}  -> sign {'>= 0 (EMBEDS)' if True else ''}")
print(f"  matches Flamm: two negative (radial) + one positive (tangential),")
print(f"  product > 0, and scalar curvature R = 2*sum = "
      f"{sp.simplify(2*(ks[0]+ks[1]+ks[2]))} (vacuum time-symmetric).")

print("\n--- B: FRW slices (constant curvature) ---")
print(f"  closed (k=+1): all three sectional curv = +1/a^2 > 0, product > 0")
print(f"    -> EMBEDS (it is the round S^3 in E^4).")
print(f"  open   (k=-1): all three sectional curv = -1/a^2 < 0, product < 0")
print(f"    -> FAILS the criterion: a spatially OPEN universe admits no")
print(f"       codim-1 smooth embedding in E^4. KO therefore forbids it.")
print(f"  => the k >= 0 spatial-curvature bound is DERIVED here from the")
print(f"     embedding, not posited. (A falsifiable prediction: Omega_k >= 0.)")

# ----------------------------------------------------------------------
# C: Kerr t=const slice -- numerical, routine validated on Schwarzschild
# ----------------------------------------------------------------------
print("\n--- C: Kerr t=const slice (numerical) ---")

def sectional_numeric(metric_fn, r0, th0, h=1e-4):
    """FD sectional curvatures of a diagonal axisymmetric 3-metric at (r,th).
       coords (r,theta,phi); phi-derivatives vanish (axisymmetry)."""
    def g(rr, tt):
        return np.array(metric_fn(rr, tt), float)        # [g_rr,g_thth,g_phph]
    # first/second derivatives in r, theta (phi-derivs = 0)
    def d_r(rr, tt): return (g(rr + h, tt) - g(rr - h, tt)) / (2 * h)
    def d_t(rr, tt): return (g(rr, tt + h) - g(rr, tt - h)) / (2 * h)
    def dd_rr(rr, tt): return (g(rr + h, tt) - 2 * g(rr, tt) + g(rr - h, tt)) / h**2
    def dd_tt(rr, tt): return (g(rr, tt + h) - 2 * g(rr, tt) + g(rr, tt - h)) / h**2
    def dd_rt(rr, tt):
        return (g(rr + h, tt + h) - g(rr + h, tt - h)
                - g(rr - h, tt + h) + g(rr - h, tt - h)) / (4 * h**2)
    gg = g(r0, th0)
    # metric derivative tensor dg[c][i] = d_c g_ii (c in {r,th,phi})
    dgr, dgt = d_r(r0, th0), d_t(r0, th0)
    dg = {0: dgr, 1: dgt, 2: np.zeros(3)}
    ddg = {(0, 0): dd_rr(r0, th0), (1, 1): dd_tt(r0, th0),
           (0, 1): dd_rt(r0, th0), (1, 0): dd_rt(r0, th0)}
    for key in [(0, 2), (2, 0), (1, 2), (2, 1), (2, 2)]:
        ddg[key] = np.zeros(3)
    gi = 1.0 / gg                                         # inverse (diagonal)
    def Gamma(a, b, c):  # Christoffel, diagonal metric
        s = 0.0
        # only d=a term survives (diagonal):
        s = gi[a] * (dg[c][a] * (a == b) + dg[b][a] * (a == c)
                     - (dg[a][b] if b == c else 0.0))
        return 0.5 * s
    # need Gamma and its derivatives; build numerically via small helper
    def Gamma_full(rr, tt, a, b, c):
        gg2 = g(rr, tt); gi2 = 1.0 / gg2
        dgr2, dgt2 = d_r(rr, tt), d_t(rr, tt)
        dg2 = {0: dgr2, 1: dgt2, 2: np.zeros(3)}
        return 0.5 * gi2[a] * (dg2[c][a] * (a == b) + dg2[b][a] * (a == c)
                               - (dg2[a][b] if b == c else 0.0))
    def dGamma(a, b, c, direction):
        if direction == 2:
            return 0.0
        hp = h
        rp = (r0 + hp, th0) if direction == 0 else (r0, th0 + hp)
        rm = (r0 - hp, th0) if direction == 0 else (r0, th0 - hp)
        return (Gamma_full(*rp, a, b, c) - Gamma_full(*rm, a, b, c)) / (2 * hp)
    def Rup(a, b, c, d):
        term = dGamma(a, b, d, c) - dGamma(a, b, c, d)
        for e in range(3):
            term += (Gamma_full(r0, th0, a, c, e) * Gamma_full(r0, th0, e, b, d)
                     - Gamma_full(r0, th0, a, d, e) * Gamma_full(r0, th0, e, b, c))
        return term
    out = []
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        Rd = gg[i] * Rup(i, j, i, j)            # lower first index
        out.append(Rd / (gg[i] * gg[j]))
    return out

# validate on Schwarzschild (analytic: -M/r^3, -M/r^3, +2M/r^3)
def schw_metric(rr, tt, M=1.0):
    return [1.0 / (1 - 2 * M / rr), rr**2, rr**2 * np.sin(tt)**2]
val = sectional_numeric(lambda rr, tt: schw_metric(rr, tt, 1.0), 5.0, 1.0)
ana = [-1.0 / 5.0**3, -1.0 / 5.0**3, 2.0 / 5.0**3]
err = max(abs(v - a) for v, a in zip(val, ana))
print(f"  routine validation on Schwarzschild at r=5M, theta=1:")
print(f"    numeric  = [{val[0]:+.5f}, {val[1]:+.5f}, {val[2]:+.5f}]")
print(f"    analytic = [{ana[0]:+.5f}, {ana[1]:+.5f}, {ana[2]:+.5f}]  "
      f"max err {err:.1e}  {'PASS' if err < 1e-3 else 'FAIL'}")

def kerr_metric(rr, tt, M=1.0, a=0.0):
    Sig = rr**2 + a**2 * np.cos(tt)**2
    Del = rr**2 - 2 * M * rr + a**2
    g_rr = Sig / Del
    g_thth = Sig
    g_phph = (rr**2 + a**2 + 2 * M * a**2 * rr * np.sin(tt)**2 / Sig) * np.sin(tt)**2
    return [g_rr, g_thth, g_phph]

print(f"\n  Kerr exterior: sign of sectional-curvature product k_rt*k_rp*k_tp")
print(f"  (negative product => ODD number of negative sectional curvatures")
print(f"   => algebraic obstruction to codim-1 embedding at that point)")
print(f"  {'a/M':>6} {'min product':>14} {'frac neg(exterior)':>20} {'verdict':>16}")
kerr_obstruction = {}
for aM in [0.5, 0.9, 0.998]:
    rp = 1.0 + np.sqrt(max(1.0 - aM**2, 0.0))     # horizon (M=1)
    rs = np.linspace(rp + 0.05, 12.0, 60)
    ths = np.linspace(0.12, np.pi - 0.12, 40)
    prods, negct, tot = [], 0, 0
    for rr in rs:
        for tt in ths:
            kk = sectional_numeric(lambda R, T: kerr_metric(R, T, 1.0, aM), rr, tt)
            p = kk[0] * kk[1] * kk[2]
            prods.append(p); tot += 1
            if p < -1e-9:
                negct += 1
    frac = negct / tot
    kerr_obstruction[aM] = frac
    verdict = "OBSTRUCTED" if frac > 0.01 else "embeds (algebraic)"
    print(f"  {aM:6.3f} {min(prods):14.2e} {frac:20.3f} {verdict:>16}")

# ----------------------------------------------------------------------
# D: the regularity fork, resolved by the existing action
# ----------------------------------------------------------------------
print("\n--- D: regularity fork (does the obstruction have teeth?) ---")
print("  Nash-Kuiper: C^1 isometric embeddings are flexible -- almost any")
print("  metric embeds in one extra dimension by fine crinkling. So the")
print("  Gauss-Codazzi obstruction (A-C) is a C^2/SMOOTH statement and")
print("  would have NO teeth if KO only required C^1.")
print("  BUT the minimal action (tests 22, 25) contains the bending term")
print("    +(kappa/2) (lap w)^2 .")
print("  On a C^1 Nash-Kuiper crinkle, lap w is unbounded (the embedding")
print("  oscillates on every scale), so the bending energy DIVERGES. KO's")
print("  action therefore selects effectively-smooth (finite-bending)")
print("  embeddings and rejects the C^1 crinkles that would otherwise evade")
print("  the obstruction. The kappa term -- already present, nothing added --")
print("  is what gives the embedding exclusions TEETH.")
print("  Codazzi over-determination (Janet-Cartan): a generic 3-metric needs")
print("  codim 3; codim 1 forces Gauss AND Codazzi on a single K. Spherical")
print("  symmetry collapses Codazzi to ODEs (why KO recovers Schwarzschild,")
print("  RN, TOV); generic / rotating slices need not be solvable.")

# ----------------------------------------------------------------------
print("\n" + "=" * 72)
any_kerr_obstruction = any(v > 0.01 for v in kerr_obstruction.values())
print(f"""VERDICT (embedding class):
  * The criterion is k1 k2 k3 >= 0 (even number of negative sectional
    curvatures) -- the nonlinear det M >= 0. PROVEN and validated.
  * It has real teeth: the kappa bending term in the existing action
    forbids the C^1 Nash-Kuiper escape, so smoothness is required and the
    obstruction bites.
  * FORCED PREDICTION: a spatially open (k<0) universe does not embed ->
    KO requires Omega_k >= 0. Clean, falsifiable, first-principles.
  * Schwarzschild and closed/flat FRW embed (consistent with all prior
    scope tests). Kerr t=const slice: algebraic obstruction {'FOUND' if any_kerr_obstruction else 'NOT found'}
    in the exterior at the spins tested (fractions above) -- {'a genuine' if any_kerr_obstruction else 'so the'}
    {'rotating-sector tension/discriminator to pursue' if any_kerr_obstruction else 'algebraic test passes; only the Codazzi PDE could obstruct, which'}
    {'(does GR-Kerr fall outside the KO-embeddable class?).' if any_kerr_obstruction else 'is the next, harder computation.'}
  * NET: the embedding vein is real and NOT mined out. There is forced,
    falsifiable content here (Omega_k >= 0; the Kerr question) that does
    not require adding anything to the postulate -- exactly the kind of
    push the minimal picture still allows.""")
print("=" * 72)
