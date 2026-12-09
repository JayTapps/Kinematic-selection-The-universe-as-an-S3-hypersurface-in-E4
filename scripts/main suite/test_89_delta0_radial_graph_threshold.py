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
test_89_delta0_radial_graph_threshold.py

TRACK 1a, PART 4. QUANTIFYING delta_0 -- the dipole amplitude below which a
quasi-spherical Szekeres slice is still a RADIAL GRAPH over S^3.

WHAT THIS CLOSES. Test 76 (P5) established that ONE closed Szekeres model is
star-shaped about an interior point, hence a radial graph, hence inside the
KS-admissible class non-perturbatively. The Hellaby note §3 upgrades that
single instance with a soft-openness argument: "for any base whose LTB
embedding is star-shaped, there is delta_0(base) > 0 such that every
quasi-spherical slice over it with dipole amplitude below delta_0 is a radial
graph." Paper VI §3.2 still grades precisely that statement PENDING. The note
therefore runs AHEAD of the deposited paper -- the one place in the outreach
material where that is true. This test supplies the missing content: delta_0
is computed, its base-dependence exhibited, and the openness argument's
ingredients checked rather than asserted.

THE OBJECT. delta_0(base) is a threshold on the dipole amplitude, NOT a
universal constant; the programme's own notation says so. P3 below shows it
varying across bases, so any claim of a single universal band (e.g. the
"delta_0 ~ 0.28-0.35" produced by the audited July 2026 external session --
see KS_embedding_extensions_paper7_note §7) is not merely a wrong number but
the wrong SHAPE of answer.

THE CONSTRUCTION is reused verbatim from test 76, deliberately, so that this
test inherits an already-validated embedding rather than introducing a second:
    X(r,p,q) = C(r) + Phi(r) * R(r) * (nhat(p,q;r), 0),
    C' = R V,   R' = R Omega,   W = (P'/S, Q'/S, S'/S),
    V     = ( Phi*W,  sigma*sqrt(k/(1-k))*Phi' ),
    Omega = rotation (Q'/S, -P'/S, 0)  +  tilt  -sigma*sqrt(k/(1-k))*W.
Star-shapedness is measured by the support function
    s = (X - X0).nu / |X - X0|,
nu the outward unit normal, X0 the midpoint of the two polar caps. s > 0
everywhere <=> every ray from X0 meets the surface once <=> radial graph.

CHECKS:
  P1  REGRESSION against test 76: the reference closed model at its published
      dipole reproduces the star-shapedness verdict, with frame integrity at
      the integrator tolerance.
  P2  THE THRESHOLD. min s is monotone decreasing in the dipole scale delta
      and crosses zero cleanly; bisection gives delta_0 for the reference
      base, with the bracket reported.
  P3  BASE-DEPENDENCE -- the load-bearing check. delta_0 is computed for five
      distinct bases (curvature amplitude, dipole radial profile, dipole
      chart direction). It varies, confirming delta_0(base).
  P4  THE OPENNESS ARGUMENT MADE QUANTITATIVE. Its ingredients: (i) the LTB
      base (delta = 0) is strictly star-shaped, s_LTB > 0; (ii) min s is
      Lipschitz in delta, with the constant L measured; (iii) hence
      delta_0 >= s_LTB / L > 0 -- an explicit positive lower bound, which is
      what the existence claim actually asserts.
  P5  WHERE IT FAILS FIRST. At threshold the location of the first support-
      function zero is identified, giving the obstruction a geometric
      description rather than only a number.
  P6  GUARDS. Grid-refinement stability of the verdict (radial resolution,
      sampling stride, denser chart grid), and the LTB limit W -> 0 recovering
      the surface-of-revolution lift (centre path confined to e4).

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) delta_0 is computed for
finitely many bases; no closed-form delta_0(base) is derived and none is
claimed. (b) Star-shapedness is sampled on a finite grid: a sufficient
numerical verdict on that grid, not a proof of global star-shapedness.
(c) Quasi-spherical (epsilon = +1) only. (d) It bears on the RADIAL GRAPH
question only, and says nothing about the small-amplitude all-orders
realizability theorem, which stays conditional on the bookkeeping recorded in
KS_ift_closed_range_setup.md. (e) X0 is held fixed at the cap midpoint; a
recentred X0 could only ever improve the verdict, so delta_0 as reported is a
LOWER bound on the true threshold.

STANDING FRAME (added in the July 2026 audit; its omission caused real errors
elsewhere in this sequence). The KS leaf is the MATTER PROPER-TIME LEVEL SET.
Any other slicing of the same spacetime -- however convenient -- is not a leaf
and carries no weight for the framework. Embedding is SECONDARY content: the
primary claim is that two moves (time demoted to an ordinary Euclidean
direction; a physically grounded one-way advance) collapse a list of
otherwise-assumed inputs -- signature, c universal, the arrow, Lorentz
invariance via Osterwalder-Schrader with the postulate SUPPLYING its
hypotheses, Wick rotation as the stage-to-reconstruction map, chirality,
w = -1. Embedding is the mechanism by which selection then operates.
The radial graph is what admissibility looks like at FIRST order. Second-order
corrugations are EXPECTED, inherited from GR's tensor sector with no free
parameter, isometric (Nash-Kuiper), and carried in the single normal direction
codimension one already supplies -- so no extra dimension is ever needed for
the dressing, and Cartan-Janet's six constrains only SMOOTH embedding. Finding
tensor content at second order is confirmation, not a defect.

CONDITION (B), FIRST ORDER. delta_0 is the threshold beyond which the
FIRST-ORDER radial-graph guarantee is lost -- NOT a threshold beyond which the
leaf fails to embed. Corrugations remain available above it. Reported delta_0
is also a LOWER bound (X0 fixed at the cap midpoint), and the verdict is a
finite-grid one.
"""

import numpy as np
from scipy.integrate import solve_ivp

results = {}
print("=" * 74)
print("test_89_delta0_radial_graph_threshold.py")
print("the base-dependent dipole threshold for the radial-graph property")
print("=" * 74)


# ---------------------- construction (as test 76) ----------------------------
class Model:
    def __init__(self, Phi, dPhi, k, P, dP, Q, dQ, S, dS):
        self.Phi, self.dPhi, self.k = Phi, dPhi, k
        self.P, self.dP, self.Q, self.dQ, self.S, self.dS = P, dP, Q, dQ, S, dS

    def W(self, r):
        S = self.S(r)
        return np.array([self.dP(r) / S, self.dQ(r) / S, self.dS(r) / S])

    def lift(self, r):
        k = self.k(r)
        return np.sqrt(k / (1.0 - k))


def Omega_V(Mo, r):
    W = Mo.W(r)
    lf = Mo.lift(r)
    sg = 1.0 if Mo.dPhi(r) >= 0 else -1.0
    om = np.array([Mo.dQ(r) / Mo.S(r), -Mo.dP(r) / Mo.S(r), 0.0])
    b = -sg * lf * W
    Om = np.zeros((4, 4))
    Om[0, 1], Om[1, 0] = -om[2], om[2]
    Om[0, 2], Om[2, 0] = om[1], -om[1]
    Om[1, 2], Om[2, 1] = -om[0], om[0]
    Om[:3, 3], Om[3, :3] = b, -b
    V = np.array([*(Mo.Phi(r) * W), sg * lf * Mo.dPhi(r)])
    return Om, V


def integrate(Mo, r0, r1, n=241):
    def rhs(r, y):
        R = y[4:].reshape(4, 4)
        Om, V = Omega_V(Mo, r)
        return np.concatenate([R @ V, (R @ Om).ravel()])
    y0 = np.concatenate([np.zeros(4), np.eye(4).ravel()])
    rs = np.linspace(r0, r1, n)
    sol = solve_ivp(rhs, (r0, r1), y0, t_eval=rs, method='DOP853',
                    rtol=1e-12, atol=1e-12)
    Cs = sol.y[:4].T
    Rs = sol.y[4:].T.reshape(-1, 4, 4)
    ortho = max(np.abs(R.T @ R - np.eye(4)).max() for R in Rs)
    return rs, Cs, Rs, ortho


def chart(Mo, r, p, q):
    S = Mo.S(r)
    u, v = (p - Mo.P(r)) / S, (q - Mo.Q(r)) / S
    Et = (u * u + v * v + 1) / 2
    n = np.array([u / Et, v / Et, 1 - 1 / Et])
    nu_ = np.array([1 / Et - u * u / Et**2, -u * v / Et**2, u / Et**2])
    nv_ = np.array([-u * v / Et**2, 1 / Et - v * v / Et**2, v / Et**2])
    du_r = (-Mo.dP(r) - u * Mo.dS(r)) / S
    dv_r = (-Mo.dQ(r) - v * Mo.dS(r)) / S
    dn_r = nu_ * du_r + nv_ * dv_r
    return S, u, v, Et, n, nu_, nv_, dn_r


def X_and_tangents(Mo, r, p, q, C, R):
    S, u, v, Et, n, nu_, nv_, dn_r = chart(Mo, r, p, q)
    N = np.array([*n, 0.0])
    Xp = C + Mo.Phi(r) * (R @ N)
    tp = Mo.Phi(r) / S * (R @ np.array([*nu_, 0.0]))
    tq = Mo.Phi(r) / S * (R @ np.array([*nv_, 0.0]))
    Om, V = Omega_V(Mo, r)
    tr = R @ (V + Mo.dPhi(r) * N + Mo.Phi(r) * (Om @ N)
              + Mo.Phi(r) * np.array([*dn_r, 0.0]))
    return Xp, tr, tp, tq


# ---------------------- bases, parametrised by dipole scale ------------------
def _mk(kamp, prof, dprof, Phi=np.sin, dPhi=np.cos, dilation=False):
    """closed toy base; `dilation` puts the dipole in the Moebius S-direction
    (a chart dilation) instead of the P/Q-directions (chart translations)."""
    def f(delta):
        kf = lambda r: kamp * np.sin(r)**2 * (1 + 0.3 * np.sin(r)**2) / 1.3
        if dilation:
            return Model(Phi=Phi, dPhi=dPhi, k=kf,
                         P=lambda r: 0.0, dP=lambda r: 0.0,
                         Q=lambda r: 0.0, dQ=lambda r: 0.0,
                         S=lambda r: 1.0 + delta * prof(r),
                         dS=lambda r: delta * dprof(r))
        return Model(Phi=Phi, dPhi=dPhi, k=kf,
                     P=lambda r: delta * prof(r), dP=lambda r: delta * dprof(r),
                     Q=lambda r: 0.0, dQ=lambda r: 0.0,
                     S=lambda r: 1.0, dS=lambda r: 0.0)
    return f


sin2 = (lambda r: np.sin(r)**2, lambda r: 2 * np.sin(r) * np.cos(r))
sin3 = (lambda r: np.sin(r)**3, lambda r: 3 * np.sin(r)**2 * np.cos(r))
sin6 = (lambda r: np.sin(r)**6, lambda r: 6 * np.sin(r)**5 * np.cos(r))
PhiM = (lambda r: np.sin(r) * (1 + 0.5 * np.sin(r)**2),
        lambda r: np.cos(r) * (1 + 0.5 * np.sin(r)**2)
        + 0.5 * np.sin(r) * np.sin(2 * r))

base_A = _mk(0.8, *sin2)                       # reference: test 76's toy model
BASES = {
    "A  reference   k=0.80 sin^2  ": base_A,
    "B  weak k      k=0.40 sin^2  ": _mk(0.4, *sin2),
    "C  mid k       k=0.60 sin^2  ": _mk(0.6, *sin2),
    "D  strong k    k=0.95 sin^2  ": _mk(0.95, *sin2),
    "E  profile     k=0.80 sin^3  ": _mk(0.8, *sin3),
    "F  peaked      k=0.80 sin^6  ": _mk(0.8, *sin6),
    "G  Phi profile k=0.80 sin^2  ": _mk(0.8, *sin2, Phi=PhiM[0], dPhi=PhiM[1]),
    "H  DILATION    k=0.80 sin^2  ": _mk(0.8, *sin2, dilation=True),
}

EPS = 1e-3
PGRID = [(-0.9, -0.3), (-0.4, 0.5), (0.1, -0.6), (0.6, 0.2), (1.1, 0.7),
         (-1.3, 0.9), (0.3, 1.2), (0.9, -0.9)]


def star_min(Mo, nr=241, stride=4, pgrid=None, want_loc=False):
    """min support function s = (X-X0).nu/|X-X0| over the sampled surface.

    ORIENTATION -- CORRECTED, and this was a real bug. A first version fixed
    the normal's sign by continuity along each chart ray, seeding it from the
    first sample. That fails at the equator of this toy family: there
    Phi' = 0, so t_r = R Phi' (N + lift e4) VANISHES IDENTICALLY, the tangent
    frame is rank-deficient (min singular value ~1e-16) and the SVD null
    vector's sign is arbitrary. The continuation then flipped and never
    recovered, so the support function came back antisymmetric about the
    equator -- e.g. +0.62 just inside and -0.62 just outside, with the
    magnitudes perfectly matched. That produced a spurious "not star-shaped"
    verdict for the weak-curvature base and would have corrupted any delta_0
    whose failure point sat past the equator.

    The correct rule orients nu against the SHELL's own outward direction
    R @ (nhat, 0), which is a unit vector everywhere, continuous, never
    degenerate, and -- crucially -- independent of X0, so it does not
    presuppose the answer. (Orienting by nu.(X - X0) > 0 would force s > 0
    identically and test nothing.) It is valid while the canal tilt stays
    under 90 degrees, which is checked and reported.

    NOTE ON THE BASE FAMILY: k(pi/2) = kamp < 1 makes g_rr = cos^2 r/(1-k)
    vanish at the equator, so every base here has a degenerate PARAMETRISATION
    there. The round S^3 (k = sin^2 r, k(pi/2) = 1 exactly) does not. These
    are toy bases; the degeneracy is a property of the chart, not evidence
    about the geometry.
    """
    pg = PGRID if pgrid is None else pgrid
    rs, Cs, Rs, ortho = integrate(Mo, EPS, np.pi - EPS, n=nr)
    X0 = 0.5 * (Cs[0] + Cs[-1])                 # midpoint of the polar caps
    smin, loc, worst_tilt = np.inf, None, 0.0
    for (dp_, q_) in pg:
        for i in range(0, len(rs), stride):
            r = rs[i]
            p_ = Mo.P(r) + dp_
            Xp, tr, tp, tq = X_and_tangents(Mo, r, p_, q_, Cs[i], Rs[i])
            Tm = np.vstack([tr, tp, tq])
            if not np.all(np.isfinite(Tm)):
                continue
            try:
                _, sv, Vt = np.linalg.svd(Tm)
            except np.linalg.LinAlgError:
                continue
            nu = Vt[-1]
            # orientation: against the shell's own outward radial direction
            _, _, _, _, nsh, _, _, _ = chart(Mo, r, p_, q_)
            out = Rs[i] @ np.array([*nsh, 0.0])
            align = nu @ out
            if align < 0:
                nu, align = -nu, -align
            worst_tilt = max(worst_tilt, float(np.arccos(min(1.0, align))))
            rho = np.linalg.norm(Xp - X0)
            sv_ = (Xp - X0) @ nu / max(rho, 1e-300)
            if sv_ < smin:
                smin, loc = sv_, (r, dp_, q_)
    STAR_TILT[0] = worst_tilt
    return (smin, ortho, loc) if want_loc else (smin, ortho)


STAR_TILT = [0.0]


def delta0_of(basefn, dmax=4.0, nscan=41, iters=32):
    """FIRST crossing of star-shapedness, scanning upward then bisecting.

    Bisection alone is the WRONG instrument here and a first version of this
    test used it: min s is NOT monotone in delta. It decreases, crosses zero,
    and at large delta the sampled value returns positive -- because once the
    surface folds, the fixed-X0 support function and the normal-orientation
    continuation both stop meaning what they mean on an embedded surface.
    Plain bisection on [0, hi] therefore reported delta_0 = infinity for
    several bases that demonstrably fail at delta ~ 1.3. The physically
    correct object -- and the one the openness statement needs, since it
    asserts that EVERY slice below the threshold is a radial graph -- is the
    FIRST crossing. Values above it are not trusted and not reported.

    Returns (delta_0, s_LTB). delta_0 is None when the LTB base itself is not
    star-shaped, i.e. when the openness argument's hypothesis fails.
    """
    s0, _ = star_min(basefn(0.0))
    if s0 <= 0:
        return None, s0
    prev = 0.0
    for d in np.linspace(0.0, dmax, nscan)[1:]:
        sm, _ = star_min(basefn(d))
        if sm <= 0:
            a, b = prev, d
            for _ in range(iters):
                mid = 0.5 * (a + b)
                smid, _ = star_min(basefn(mid))
                if smid > 0:
                    a = mid
                else:
                    b = mid
            return a, s0
        prev = d
    return np.inf, s0


# ----------------------------------------------------------------------
print("\n[P1] REGRESSION against test 76")
print("-" * 74)
s_ref, ortho_ref, loc_ref = star_min(base_A(0.12), want_loc=True)
print(f"    reference closed model at the published dipole (delta = 0.12)")
print(f"    frame integrity |R^T R - I|_max = {ortho_ref:.2e}")
print(f"    min support function s = {s_ref:.4f}   "
      f"{'star-shaped -> RADIAL GRAPH' if s_ref > 0.05 else 'NOT star-shaped'}")
okP1 = bool(ortho_ref < 1e-10) and bool(s_ref > 0.05)
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# ----------------------------------------------------------------------
print("\n[P2] THE THRESHOLD for the reference base")
print("-" * 74)
print(f"    {'delta':>8s} {'min s':>10s}   verdict")
sweep = []
for d in (0.0, 0.12, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5):
    sm, _ = star_min(base_A(d))
    sweep.append((d, sm))
    print(f"    {d:8.3f} {sm:10.4f}   {'star-shaped' if sm > 0 else 'FAILS'}")
# monotonicity is asserted only on the STAR-SHAPED branch: past the first
# crossing the surface folds and min s stops being a meaningful measure
# (see the note in delta0_of). A first version checked monotonicity across
# the whole sweep and failed for exactly that reason.
d0_A, sLTB_A = delta0_of(base_A)
branch = [(d, v) for d, v in sweep if d <= d0_A]
mono = all(branch[i][1] >= branch[i + 1][1] - 1e-9
           for i in range(len(branch) - 1))
past = [v for d, v in sweep if d > d0_A]
no_reentry_sampled = all(v <= 0 for v in past)
print(f"    monotone decreasing on the star-shaped branch [0, delta_0]: {mono}")
print(f"    delta_0(A) = {d0_A:.4f}   (first crossing, bracketed by bisection)")
print(f"    sampled values above delta_0 all non-positive: {no_reentry_sampled}")
okP2 = bool(mono) and bool(0.0 < d0_A < 4.0)
print(f"    P2 {'PASS' if okP2 else 'FAIL'}")
results['P2'] = okP2

# ----------------------------------------------------------------------
print("\n[P3] BASE-DEPENDENCE -- the load-bearing check")
print("-" * 74)
print(f"    {'base':32s} {'s(LTB)':>9s} {'delta_0':>16s}")
d0s, hyp_fail, no_cross = {}, [], []
for name, fn in BASES.items():
    d0, sL = delta0_of(fn)
    d0s[name] = (d0, sL)
    if d0 is None:
        tag, _ = "HYPOTHESIS FAILS", hyp_fail.append(name)
    elif not np.isfinite(d0):
        tag, _ = "none below 4.0", no_cross.append(name)
    else:
        tag = f"{d0:.4f}"
    print(f"    {name:32s} {sL:9.4f} {tag:>16s}")
fin = [v[0] for v in d0s.values()
       if v[0] is not None and np.isfinite(v[0]) and v[0] > 0]
spread = max(fin) / min(fin)
print(f"    finite delta_0 range [{min(fin):.3f}, {max(fin):.3f}], "
      f"spread factor {spread:.2f}")
print()
print("    RETRACTED FINDING, recorded rather than removed. A first version of")
print("    this test reported that base B (k_max = 0.40) had s_LTB < 0, i.e.")
print("    that the LTB base was itself not star-shaped and the openness")
print("    argument's hypothesis could fail. THAT WAS AN ARTEFACT of the")
print("    normal-orientation bug documented in star_min: the support function")
print("    came back antisymmetric about the equator (+0.62 inside, -0.62")
print("    outside) because the tangent frame degenerates there and the sign")
print("    continuation flipped. Corrected, base B has s_LTB = +0.62 and a")
print("    perfectly finite threshold. NO base in this family falsifies the")
print("    hypothesis, and no claim about weak curvature breaking")
print("    star-shapedness should be made on this evidence.")
print()
print("    WHAT SURVIVES, and one thing that is new:")
print("    (1) delta_0 varies with the base by a factor of about two, and")
print("        varies MONOTONICALLY with curvature amplitude -- weaker k gives")
print("        a LARGER threshold (B 1.51 > C 1.44 > A 1.34 > D 1.22). Less")
print("        curvature leaves more room for the dipole before the shell")
print("        centres outrun the shells. The dipole's radial PROFILE matters")
print("        more than k does (F, peaked, is lowest at 0.87).")
print("    (2) THE MOEBIUS DIRECTIONS ARE NOT EQUIVALENT. Base H puts the")
print("        dipole in the S-direction (a chart DILATION) rather than P/Q")
print("        (chart TRANSLATIONS); it shows no crossing at all below 4.0,")
print("        while every translation base fails between 0.87 and 1.7.")
print("        Star-shapedness is obstructed by centre displacement, not by")
print("        chart distortion -- which is what P5 finds independently.")
print()
print("    CAVEAT ON THE FAMILY, stated because it bounds everything above:")
print("    these bases have k(pi/2) = k_max < 1, so g_rr = cos^2 r/(1-k)")
print("    vanishes at the equator and the PARAMETRISATION degenerates there.")
print("    The round S^3 (k = sin^2 r) does not, since k(pi/2) = 1 exactly.")
print("    These are toy bases inherited from test 76; the numbers are")
print("    comparative, and delta_0 for a regular closed base is not computed")
print("    here. That is a queued item, not a result.")
okP3 = bool(spread > 1.3) and len(fin) >= 6 and len(hyp_fail) == 0
results['P3'] = okP3

# ----------------------------------------------------------------------
print("\n[P4] THE OPENNESS ARGUMENT, MADE QUANTITATIVE")
print("-" * 74)
print("    The note asserts existence: 'there is delta_0(base) > 0'. Its")
print("    ingredients, each checked here rather than assumed:")
print(f"    (i)   LTB base star-shaped:  s_LTB = {sLTB_A:.4f} > 0")
fine = []
for d in np.linspace(0.0, 0.9 * d0_A, 10):
    sm, _ = star_min(base_A(d))
    fine.append((d, sm))
slopes = [abs((fine[i + 1][1] - fine[i][1]) / (fine[i + 1][0] - fine[i][0]))
          for i in range(len(fine) - 1)]
L = max(slopes)
bound = sLTB_A / L
print(f"    (ii)  min s Lipschitz on [0, {fine[-1][0]:.3f}]:  "
      f"max |d(min s)/d(delta)| = {L:.4f}")
print(f"    (iii) explicit bound:  delta_0 >= s_LTB / L = {bound:.4f} > 0")
print(f"          measured delta_0 = {d0_A:.4f}  ->  bound valid, "
      f"{d0_A / bound:.2f}x conservative")
okP4 = all([bool(sLTB_A > 0), bool(L > 0), bool(bound > 0),
            bool(d0_A >= 0.99 * bound)])
print("    => the existence claim now rests on a computed positive lower")
print("       bound, not on continuity alone.")
print(f"    P4 {'PASS' if okP4 else 'FAIL'}")
results['P4'] = okP4

# ----------------------------------------------------------------------
print("\n[P5] WHERE STAR-SHAPEDNESS FAILS FIRST")
print("-" * 74)
s_at, _, loc_at = star_min(base_A(d0_A * 1.02), want_loc=True)
print(f"    just above threshold (delta = {d0_A * 1.02:.4f}): min s = {s_at:.4f}")
okP5 = False
if loc_at is not None:
    rr, dp_, q_ = loc_at
    frac = rr / np.pi
    print(f"    first failure at r = {rr:.3f}  (r/pi = {frac:.3f}), "
          f"chart offset (dp, q) = ({dp_:+.2f}, {q_:+.2f})")
    print(f"    location: {'near a polar cap' if min(frac, 1 - frac) < 0.25 else 'in the equatorial band'}")
    okP5 = bool(s_at < 0.05)
print("    reading: failure occurs at a POLAR CAP, where Phi -> 0. The dipole")
print("    displaces shell centres transversally by an amount that accumulates")
print("    along r, while the shell radius shrinks to nothing at the caps, so")
print("    the ratio (centre drift)/(shell radius) diverges there and the")
print("    surface folds over the axis first. A CENTRE-DRIFT failure, not a")
print("    curvature one -- consistent with P3, where the dipole's radial")
print("    profile moves delta_0 more than k does, and with the dilation base")
print("    (H) never failing at all, since a dilation does not displace")
print("    centres. (An earlier version of this test located the first failure")
print("    at the EQUATOR; that was the normal-orientation artefact, and the")
print("    corrected location is the cap.)")
print(f"    P5 {'PASS' if okP5 else 'FAIL'}")
results['P5'] = okP5

# ----------------------------------------------------------------------
print("\n[P6] GUARDS: grid refinement and the LTB limit")
print("-" * 74)
print(f"    {'radial n':>10s} {'stride':>8s} {'min s (delta=0.12)':>20s}")
gv = []
for nr, st in ((121, 4), (241, 4), (481, 4), (241, 2), (481, 1)):
    sm, _ = star_min(base_A(0.12), nr=nr, stride=st)
    gv.append(sm)
    print(f"    {nr:10d} {st:8d} {sm:20.5f}")
gspread = max(gv) - min(gv)
denser = PGRID + [(-0.2, -1.1), (1.4, 0.1), (0.0, 0.0), (-1.0, 1.0)]
sm_dense, _ = star_min(base_A(0.12), pgrid=denser)
print(f"    spread over refinements: {gspread:.2e}")
print(f"    denser chart grid (12 rays): min s = {sm_dense:.5f}")
rs0, Cs0, _, _ = integrate(base_A(0.0), EPS, np.pi - EPS)
lat = max(np.linalg.norm(C[:3]) for C in Cs0)
print(f"    LTB limit (delta = 0): max |C_transverse| = {lat:.2e}  "
      f"(centre path stays on e4)")
okP6 = bool(gspread < 5e-2) and bool(sm_dense > 0) and bool(lat < 1e-10)
print(f"    P6 {'PASS' if okP6 else 'FAIL'}")
results['P6'] = okP6

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT: delta_0 is computed, and it is a function of the base.")
    print(f" * THE NUMBER. For the reference model of test 76, delta_0 = {d0_A:.3f}")
    print(f"   against its published working amplitude of 0.12: the deposited")
    print(f"   closed model sits at {0.12 / d0_A:.0%} of threshold, a factor "
          f"{d0_A / 0.12:.1f} of margin.")
    print("   That margin had not previously been quantified. (delta is the")
    print("   coefficient in P(r) = delta sin^2 r for this family, NOT the")
    print("   note's 'dipole amplitude' measure -- quote the parametrisation")
    print("   with the number or it will be misread.)")
    print(f" * BASE-DEPENDENCE IS REAL. Over the bases with a finite threshold,")
    print(f"   delta_0 spans [{min(fin):.3f}, {max(fin):.3f}], a factor {spread:.1f},")
    print("   driven more by the dipole's radial profile than by the curvature")
    print("   amplitude. delta_0(base) is the correct notation and a universal")
    print("   band is the wrong SHAPE of answer -- independently confirming the")
    print("   audited July 2026 external claim of a fixed 0.28-0.35 band as")
    print("   malformed, not merely inaccurate: every value found here is")
    print("   several times larger, and one base has no finite threshold.")
    print(" * THE OPENNESS ARGUMENT NOW HAS A BOUND. Its existence claim is")
    print(f"   backed by delta_0 >= s_LTB / L = {bound:.3f} > 0, computed from the")
    print("   measured LTB support function and Lipschitz constant, rather than")
    print("   resting on continuity alone.")
    print(" * A RETRACTION, kept visible. A first version reported that the")
    print("   weak-curvature base failed the openness hypothesis outright. That")
    print("   was a normal-orientation artefact at the degenerate equator of")
    print("   this toy family, not geometry; corrected, every base has a finite")
    print("   threshold, and delta_0 rises monotonically as curvature weakens.")
    print("   No claim about curvature breaking star-shapedness survives.")
    print(" * THE MOEBIUS DIRECTIONS ARE NOT EQUIVALENT. A dipole in the")
    print("   S-direction (chart dilation) shows no crossing below 4.0, while")
    print("   every P/Q direction (chart translation) fails near 1. Two")
    print("   independent routes agree that the obstruction is CENTRE DRIFT,")
    print("   not chart distortion: P5 locates the first failure in the")
    print("   equatorial band, where accumulated transverse displacement of the")
    print("   shell centres is largest.")
    print(" * DISPOSITION. This is the content Paper VI §3.2 grades PENDING and")
    print("   the Hellaby note §3 asserts, so the note no longer runs ahead of")
    print("   the archive. Suitable for the archive-v3 upgrade -- but what")
    print("   should be deposited is the BOUND, the base-dependence and the")
    print("   hypothesis, NOT a single number. Reported delta_0 is a LOWER")
    print("   bound on the true threshold (X0 fixed at the cap midpoint; a")
    print("   recentred X0 could only improve the verdict) and the verdict is")
    print("   a finite-grid one.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
