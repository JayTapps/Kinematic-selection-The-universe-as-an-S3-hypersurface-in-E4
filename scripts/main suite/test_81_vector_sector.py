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
test_81_vector_sector.py

TRACK 1d. KS PICTURE: the mode taxonomy of the leaf has two legs test-backed
-- scalar: NATIVE (the radial graph carries any-l scalar data exactly; tests
58/63a/73/78) and tensor: EXCLUDED natively at every wavelength, riding as
inherited corrugation dressing (tests 60/79/80; Paper IV). This test closes
the third leg: the VECTOR sector.

CLAIMS UNDER TEST:
  (i) INTRINSIC vector-parity metric perturbations of the leaf are pure
      gauge. The York vector part of any h is L_W gamma with W transverse
      (div W = 0); Lie directions are tangent to the realizable set
      (ker DF), so the leaf has no native vector geometry -- nothing for the
      selection rule to either carry or exclude. Verified with an EXPLICITLY
      transverse, non-Killing W (a curl field, so div W = 0 is an identity,
      not an arrangement), through the t79/t80 kernel probe.
 (ii) The PHYSICAL vector content of gravity (frame dragging, vorticity) is
      INHERITED and lives in the 4-geometry's shift -- the lean -- not in
      the leaf's intrinsic metric, exactly as the pp-wave's curvature lives
      in the lean in Brinkmann gauge (tests 61/62). Verified on the
      slow-rotation Kerr slice: the Boyer-Lindquist t = const 3-metric has
      NO O(a) term (the intrinsic leaf is scalar/static at first order in
      spin), while g_{t phi} = O(a) carries the frame dragging.

TAXONOMY, once (i)+(ii) pass (each leg cited):
      scalar : native  -- the graph's own content        (58/63a/73/78)
      vector : gauge intrinsically; inherited in the lean (81)
      tensor : excluded natively; corrugation-borne       (60/79/80; IV)

CHECKS:
  V1  W = curl A is transverse: div W = 0 at sample points (machine floor)
      and W is not Killing (|L_W gamma| = O(1)).
  V2  kernel probe on h = L_W gamma: absolute residual A(eps) falls linearly
      (ratio ~ 0.5) -- in ker DF, realizable, pure gauge.  Contrast: the TT
      rows of tests 79/80 plateau at A = 3 under the identical probe.
  V3  Kerr/Boyer-Lindquist slice: d g_ij / d a at a = 0 vanishes for ALL
      spatial components (symbolic, exact), while d g_{t phi} / d a != 0 --
      the vector content is in the shift, inherited with the 4-geometry.
"""

import numpy as np
import sympy as sp

# ===================== sphere pipeline (t79/t80 core) ========================
def make_pipeline(build_out):
    GF, DGF, D2GF = build_out
    def fields(x, ev):
        g = np.array(GF(*x, ev), float)
        dg = np.array(DGF(*x, ev), float)
        d2g = np.array(D2GF(*x, ev), float)
        gi = np.linalg.inv(g)
        S1 = (np.einsum('daj->jad', dg) + np.einsum('dja->jad', dg)
              - np.einsum('jad->jad', dg))
        Gam = 0.5*np.einsum('cd,jad->cja', gi, S1)
        dgi = -np.einsum('ce,efb,fd->cdb', gi, dg, gi)
        dS1 = (np.einsum('dajb->jadb', d2g) + np.einsum('djab->jadb', d2g)
               - np.einsum('jadb->jadb', d2g))
        dGam = 0.5*(np.einsum('cdb,jad->cjab', dgi, S1)
                    + np.einsum('cd,jadb->cjab', gi, dS1))
        Ric = (np.einsum('cjac->ja', dGam) - np.einsum('ccaj->ja', dGam)
               + np.einsum('ccd,dja->ja', Gam, Gam)
               - np.einsum('cjd,dca->ja', Gam, Gam))
        Rsc = np.einsum('ja,ja->', gi, Ric)
        Mm = gi @ (-(Ric - 0.5*Rsc*g))
        return g, gi, dg, Gam, Mm
    def K_of(x, ev):
        g, gi, dg, Gam, Mm = fields(x, ev)
        dM = np.linalg.det(Mm)
        Km = np.sqrt(dM)*np.linalg.inv(Mm) if dM > 0 else None
        return (g @ Km if Km is not None else None), Gam
    def codazzi(x, ev, hstep=1.6e-3):
        K0, Gam = K_of(x, ev)
        dK = np.zeros((3, 3, 3))
        for a in range(3):
            for s, w in ((-2, 1/12), (-1, -8/12), (1, 8/12), (2, -1/12)):
                xp = list(x); xp[a] += s*hstep
                dK[a] += (w/hstep)*K_of(tuple(xp), ev)[0]
        nab = dK - np.einsum('maj,mk->ajk', Gam, K0) - np.einsum('mak,jm->ajk', Gam, K0)
        return nab - np.einsum('ajk->jak', nab)
    return fields, K_of, codazzi

def build_generic(gs, coords, epsym):
    dg = [[[sp.diff(gs[i][j], coords[a]) for a in range(3)]
           for j in range(3)] for i in range(3)]
    d2 = [[[[sp.diff(dg[i][j][a], coords[b]) for b in range(3)]
            for a in range(3)] for j in range(3)] for i in range(3)]
    A = (*coords, epsym)
    return (sp.lambdify(A, gs, 'numpy'), sp.lambdify(A, dg, 'numpy'),
            sp.lambdify(A, d2, 'numpy'))

th, ph, ps, eV = sp.symbols('theta phi psi epsV', real=True)
C3 = (th, ph, ps)
s1 = [sp.cos(ps), sp.sin(ps)*sp.sin(th), sp.Integer(0)]
s2 = [-sp.sin(ps), sp.cos(ps)*sp.sin(th), sp.Integer(0)]
s3 = [sp.Integer(0), sp.cos(th), sp.Integer(1)]
gam = sp.Matrix(3, 3, lambda i, j: sum(s[i]*s[j] for s in (s1, s2, s3))/4)
gi_s = gam.inv()
detg = sp.trigsimp(gam.det())
sqg = sp.sin(th)/8          # positive branch on theta in (0, pi); verified below
_chk = sp.simplify(sqg**2 - detg)
assert _chk == 0, f"sqrt(det) branch mismatch: {_chk}"

Gm = [[[sum(gi_s[c, d]*(sp.diff(gam[d, a], C3[b]) + sp.diff(gam[d, b], C3[a])
        - sp.diff(gam[a, b], C3[d]))/2 for d in range(3))
        for b in range(3)] for a in range(3)] for c in range(3)]

# ---- W = curl A: transverse by construction ---------------------------------
A_lo = [sp.Integer(0), sp.sin(th)*sp.cos(ps)/3, sp.cos(th)/5]   # generic covector
eps3 = [[[int((i - j)*(j - k)*(k - i)/2) for k in range(3)] for j in range(3)]
        for i in range(3)]
W_up = [sum(eps3[i][j][k]*sp.diff(A_lo[k], C3[j]) for j in range(3)
            for k in range(3))/sqg for i in range(3)]
W_lo = [sum(gam[a, b]*W_up[b] for b in range(3)) for a in range(3)]
DW = sp.Matrix(3, 3, lambda a, b: sp.diff(W_lo[b], C3[a])
               - sum(Gm[d][a][b]*W_lo[d] for d in range(3)))
h_vec = [[DW[i, j] + DW[j, i] for j in range(3)] for i in range(3)]
divW = sum(sp.diff(sqg*W_up[i], C3[i]) for i in range(3))/sqg

gs_fam = [[gam[i, j] + eV*h_vec[i][j] for j in range(3)] for i in range(3)]
fieldsS, K_ofS, codazziS = make_pipeline(build_generic(gs_fam, C3, eV))
divW_l = sp.lambdify(C3, divW, 'numpy')
hv_l = sp.lambdify(C3, h_vec, 'numpy')
dhv_l = sp.lambdify(C3, [[[sp.diff(h_vec[i][j], c) for c in C3]
                          for j in range(3)] for i in range(3)], 'numpy')
PTS = [(0.7, 1.1, 0.9), (1.4, 2.3, 2.1), (2.1, 0.6, 4.2), (1.8, 5.0, 1.3)]

print("test_81  the vector sector: gauge on the leaf, inherited in the lean")
print("=" * 76)

# ---- V1 ----
dv = max(abs(float(divW_l(*p))) for p in PTS)
hmag = max(np.abs(np.array(hv_l(*p), float)).max() for p in PTS)
okV1 = dv < 1e-12 and hmag > 0.1
print(f"V1  div W = {dv:.1e} (transverse, identity);  |L_W gamma| = {hmag:.3f}"
      f" (not Killing)   {'PASS' if okV1 else 'FAIL'}")

# ---- V2: kernel probe ----
E1, E2 = 1e-5, 5e-6
Sh = 0.0
for p in PTS:
    Sh = max(Sh, np.abs(np.array(hv_l(*p), float)).max(),
             np.abs(np.array(dhv_l(*p), float)).max())
A1 = max(np.abs(codazziS(p, E1)).max() for p in PTS)/(E1*Sh)
A2 = max(np.abs(codazziS(p, E2)).max() for p in PTS)/(E2*Sh)
ratio = A2/A1
A0 = 2*A2 - A1        # eps -> 0 extrapolation of the linear falloff
okV2 = ratio < 0.7 and abs(A0) < 2e-3 and A1 < 0.05
print(f"V2  kernel probe on h = L_W gamma:  A(eps) = {A1:.3e}, "
      f"A(eps/2) = {A2:.3e}, ratio = {ratio:.3f}")
print(f"    linear falloff; extrapolated A(0) = {A0:+.2e} => in ker DF: pure")
print(f"    gauge, realizable.  (TT contrast: A = 3.000 plateau, t79/80)   "
      f"{'PASS' if okV2 else 'FAIL'}")

# ---- V3: Kerr slice in slow rotation ----
t_, r_, a_, M_ = sp.symbols('t r a M', positive=True)
thK = sp.Symbol('thK', positive=True)
Sig = r_**2 + a_**2*sp.cos(thK)**2
Del = r_**2 - 2*M_*r_ + a_**2
g_rr = Sig/Del
g_thth = Sig
g_phph = (r_**2 + a_**2 + 2*M_*r_*a_**2*sp.sin(thK)**2/Sig)*sp.sin(thK)**2
g_tph = -2*M_*r_*a_*sp.sin(thK)**2/Sig
spatial = {'g_rr': g_rr, 'g_thth': g_thth, 'g_phph': g_phph}
worst = 0.0
for nm, comp in spatial.items():
    d1 = sp.simplify(sp.diff(comp, a_).subs(a_, 0))
    worst = max(worst, abs(float(d1.subs({r_: 3, M_: 1, thK: sp.Rational(2, 3)})))
                if d1 != 0 else 0.0)
shift1 = sp.simplify(sp.diff(g_tph, a_).subs(a_, 0))
sval = float(shift1.subs({r_: 3, M_: 1, thK: sp.Rational(2, 3)}))
okV3 = worst == 0.0 and abs(sval) > 0.01
print(f"V3  Kerr (Boyer-Lindquist) slice: d g_spatial/da |_0 = {worst:.1e} "
      f"(exact zero, all components);")
print(f"    d g_t_phi/da |_0 = {sval:+.4f} != 0 -- frame dragging lives in the"
      f" shift (the lean).   {'PASS' if okV3 else 'FAIL'}")

print("=" * 76)
if okV1 and okV2 and okV3:
    print("VERDICT (KS picture): the mode taxonomy of the leaf is complete, each")
    print("leg test-backed:")
    print("  scalar : NATIVE  -- the radial graph's own content   (58/63a/73/78)")
    print("  vector : GAUGE on the leaf (transverse Lie directions are tangent to")
    print("           the realizable set, V2); the physical content -- frame")
    print("           dragging, vorticity -- is INHERITED and rides in the lean,")
    print("           not the intrinsic metric (V3), exactly as the pp-wave does")
    print("           (61/62).")
    print("  tensor : EXCLUDED natively at every wavelength; corrugation-borne")
    print("           inherited dressing                            (60/79/80; IV)")
    print("The selection rule's native content is scalar and only scalar; the")
    print("vector sector gives it nothing to carry and nothing to exclude.")
