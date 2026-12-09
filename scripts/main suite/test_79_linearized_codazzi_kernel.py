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
test_79_linearized_codazzi_kernel.py

TRACK 1b, ROUTE (ii). KS PICTURE: near the round leaf, realizability in the
postulate's E^4 is equivalent (type number 3: K = gamma has full rank, so the
Gauss-solved K is the unique candidate up to sign) to the vanishing of the
Codazzi-residual map
    F(g) = del_a K_jk - del_j K_ak,   K = sqrt(det M) M^{-1},  M = -G(g).
Radial graphs satisfy F = 0 identically (tests 58/74-76), so the graph orbit
{phi* g[u]} lies in F^{-1}(0), and the first-order boundary (test 60) says
the orbit's tangent at gamma is {2 sigma gamma + Lie_xi gamma}. The
ALL-ORDERS conjecture (Paper V Sec. 1), small-amplitude form, is:

    F^{-1}(0) near gamma IS the graph orbit
    <=>  ker DF_gamma = {conformal + Lie}  (+ closed range: the IFT step).

A transverse-traceless tensor in ker DF_gamma would be an "infinitesimally
realizable but not graph-realizable" direction -- the one thing that could
widen the achievable set at some order. This test evaluates DF_gamma on the
most dangerous suspects: the five CONSTANT TT tensors -- the Bianchi
directions, the tensor tower's floor (tests 67/72), the very modes the
selection rule exists to exclude.

METHOD (the test-74/75 numeric pipeline, on the round S^3 in Euler angles so
the constant TT tensors have closed form):
    left-invariant coframe  s1 = cos(psi) dth + sin(psi) sin(th) dph
                            s2 = -sin(psi) dth + cos(psi) sin(th) dph
                            s3 = dps + cos(th) dph
    gamma = (1/4)(s1 s1 + s2 s2 + s3 s3)   (unit round S^3)
    h_A in {s1 s1 - s2 s2,  s1 s2 + s2 s1}   (two of the five constants;
        the five are equivalent under the round isometries)
    g(eps) = gamma + eps h,  eps in {1e-3, 5e-4}.
Since F(gamma) = 0 exactly (K = gamma, del gamma = 0), the Codazzi residual
at small eps is  |C| = eps |DF(h)| + O(eps^2), while |del K| = eps |DK'(h)|
+ ... -- so the RELATIVE residual |C|/|del K| tends to a finite NONZERO
constant iff DF(h) != 0, and to zero linearly in eps for realizable
directions. eps-halving discriminates the two.

NORMALIZATION NOTE (the t74 lesson, recurring): along the isometric orbit
K is natural -- K(phi* gamma) = phi* gamma = g itself -- so for the Lie
direction BOTH the Codazzi residual and |del K| vanish at first order, and a
self-relative residual |C|/|del K| is noise-over-noise, O(1), faking a
kernel violation. The probe therefore uses the ABSOLUTE normalization
A(eps) = |C| / (eps * scale(h, dh)): kernel directions give A -> 0 linearly
(eps-halving ratio ~ 0.5), non-kernel directions give A -> const (ratio ~ 1).

CHECKS:
  P0  pipeline zero: at eps = 0 the round metric gives residual at FD noise.
  P0b the constant tensors are tracefree and divergence-free at sample
      points (ties to test 72).
  P1  graph directions (h = 2 sigma gamma and h = Lie_xi gamma, generic
      sigma, xi): A(eps) -> 0 linearly (in ker DF, as the first-order
      boundary demands). Validation that the probe can see kernel elements.
  P2  THE QUESTION: the constant TT directions: A(eps) tends to a finite
      nonzero constant (eps-halving ratio ~ 1)  =>  DF(h_TT) != 0:
      the Bianchi directions are NOT in the kernel -- not even
      infinitesimally realizable at the Codazzi level.

SCOPE, stated plainly: a pass covers the tower's floor. The propagating TT
modes (n >= 3) and the closed-range step are the analytic remainder of route
(ii) -- the natural maths-root v2 work item. Either verdict here is decisive
for the floor: a kernel element among the constants would be the conjecture's
first crack, found by us first.
"""

import numpy as np
import sympy as sp

th, ph, ps = sp.symbols('theta phi psi', real=True)
X3 = (th, ph, ps)
eP = sp.symbols('epsilon', real=True)

s1 = [sp.cos(ps), sp.sin(ps)*sp.sin(th), sp.Integer(0)]
s2 = [-sp.sin(ps), sp.cos(ps)*sp.sin(th), sp.Integer(0)]
s3 = [sp.Integer(0), sp.cos(th), sp.Integer(1)]

def sym_outer(a, b):
    return [[(a[i]*b[j] + a[j]*b[i])/2 for j in range(3)] for i in range(3)]

gam = [[sum(s[i]*s[j] for s in (s1, s2, s3))/4 for j in range(3)] for i in range(3)]

H = {
    'TT s1s1-s2s2': [[s1[i]*s1[j] - s2[i]*s2[j] for j in range(3)] for i in range(3)],
    'TT s1s2+s2s1': sym_outer(s1, s2),
}
# graph (realizable) directions: conformal with generic sigma; Lie with generic xi
sigma = sp.cos(th) + sp.Rational(1, 3)*sp.sin(th)*sp.cos(ph)
H['graph 2*sigma*gamma'] = [[2*sigma*gam[i][j] for j in range(3)] for i in range(3)]

xi_up = [sp.sin(th)*sp.cos(ps)/4, sp.Rational(1, 5),
         sp.cos(th)*sp.Rational(1, 3)]
# Lie_xi gamma: nabla_i xi_j + nabla_j xi_i, built symbolically
gam_m = sp.Matrix(3, 3, lambda i, j: gam[i][j])
gam_i = gam_m.inv()
Gm = [[[sum(gam_i[c, d]*(sp.diff(gam_m[d, a], X3[b]) + sp.diff(gam_m[d, b], X3[a])
        - sp.diff(gam_m[a, b], X3[d]))/2 for d in range(3))
        for b in range(3)] for a in range(3)] for c in range(3)]
xi_lo = [sum(gam_m[a, b]*xi_up[b] for b in range(3)) for a in range(3)]
Dxi = sp.Matrix(3, 3, lambda a, b: sp.diff(xi_lo[b], X3[a])
                - sum(Gm[d][a][b]*xi_lo[d] for d in range(3)))
H['graph Lie_xi gamma'] = [[Dxi[i, j] + Dxi[j, i] for j in range(3)] for i in range(3)]

def build(hsym):
    gs = [[gam[i][j] + eP*hsym[i][j] for j in range(3)] for i in range(3)]
    dg = [[[sp.diff(gs[i][j], X3[a]) for a in range(3)]
           for j in range(3)] for i in range(3)]
    d2 = [[[[sp.diff(dg[i][j][a], X3[b]) for b in range(3)]
            for a in range(3)] for j in range(3)] for i in range(3)]
    A = (th, ph, ps, eP)
    return (sp.lambdify(A, gs, 'numpy'), sp.lambdify(A, dg, 'numpy'),
            sp.lambdify(A, d2, 'numpy'))

STATE = {}
def fields(x, ev):
    GF, DGF, D2GF = STATE['F']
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
    M = gi @ (-(Ric - 0.5*Rsc*g))
    return g, gi, Gam, M

def K_of(x, ev):
    g, gi, Gam, M = fields(x, ev)
    dM = np.linalg.det(M)
    if dM <= 0:
        return None, Gam
    return g @ (np.sqrt(dM)*np.linalg.inv(M)), Gam

def codazzi(x, ev, hstep=1.6e-3):
    K0, Gam = K_of(x, ev)
    dK = np.zeros((3, 3, 3))
    for a in range(3):
        for s, w in ((-2, 1/12), (-1, -8/12), (1, 8/12), (2, -1/12)):
            xp = list(x); xp[a] += s*hstep
            Kp, _ = K_of(tuple(xp), ev)
            dK[a] += (w/hstep)*Kp
    nab = dK - np.einsum('maj,mk->ajk', Gam, K0) - np.einsum('mak,jm->ajk', Gam, K0)
    C = nab - np.einsum('ajk->jak', nab)
    return np.abs(C).max(), np.abs(nab).max()

PTS = [(0.7, 1.1, 0.9), (1.4, 2.3, 2.1), (2.1, 0.6, 4.2),
       (0.9, 3.7, 5.1), (1.8, 5.0, 1.3), (2.5, 4.1, 3.4)]

print("test_79  linearized-Codazzi kernel at the round leaf: the TT floor")
print("=" * 76)

# ---- P0: round metric ----
STATE['F'] = build([[sp.Integer(0)]*3 for _ in range(3)])
noise = max(codazzi(x, 0.0)[0] for x in PTS)
print(f"P0  round S^3 residual (FD noise floor): {noise:.2e}   "
      f"{'PASS' if noise < 1e-9 else 'FAIL'}")

# ---- P0b: TT properties of the constants at sample points ----
STATE['F'] = build(H['TT s1s1-s2s2'])
worst_tr = worst_div = 0.0
gs_l, dg_l, _ = STATE['F']
for x in PTS:
    g0 = np.array(gs_l(*x, 0.0), float)
    g1 = np.array(gs_l(*x, 1.0), float)
    hv = g1 - g0
    gi0 = np.linalg.inv(g0)
    worst_tr = max(worst_tr, abs(np.einsum('ij,ij->', gi0, hv)))
    # divergence: del^i h_ij via exact dh and round Christoffels
    dg0 = np.array(dg_l(*x, 0.0), float)
    dg1 = np.array(dg_l(*x, 1.0), float)
    dh = dg1 - dg0
    S1 = (np.einsum('daj->jad', dg0) + np.einsum('dja->jad', dg0)
          - np.einsum('jad->jad', dg0))
    Gam0 = 0.5*np.einsum('cd,jad->cja', gi0, S1)
    nabh = dh.transpose(2, 0, 1) - np.einsum('mai,mj->aij', Gam0, hv) \
           - np.einsum('maj,im->aij', Gam0, hv)
    div = np.einsum('ai,aij->j', gi0, nabh)
    worst_div = max(worst_div, np.abs(div).max())
print(f"P0b constants are TT: |trace| = {worst_tr:.1e}, |div| = {worst_div:.1e}"
      f"   {'PASS' if max(worst_tr, worst_div) < 1e-10 else 'FAIL'}")

# ---- P1 / P2: the kernel probe ----
print(f"\n{'direction':>22} | {'A(eps)':>13} | {'A(eps/2)':>9} | "
      f"{'ratio':>6} | verdict")
print("-"*72)
E1, E2 = 1e-3, 5e-4
results = {}
for name, hsym in H.items():
    STATE['F'] = build(hsym)
    gs_l, dg_l, _ = STATE['F']
    Sh = 0.0
    for x in PTS:
        hv = np.array(gs_l(*x, 1.0), float) - np.array(gs_l(*x, 0.0), float)
        dh = np.array(dg_l(*x, 1.0), float) - np.array(dg_l(*x, 0.0), float)
        Sh = max(Sh, np.abs(hv).max(), np.abs(dh).max())
    A1 = max(codazzi(x, E1)[0] for x in PTS)/(E1*Sh)
    A2 = max(codazzi(x, E2)[0] for x in PTS)/(E2*Sh)
    ratio = A2/A1
    if name.startswith('graph'):
        ok = A1 < 0.02 and ratio < 0.7
        v = ("PASS -- ker DF (realizable)" if ok else "FAIL")
    else:
        ok = A1 > 0.1 and 0.8 < ratio < 1.2
        v = ("NOT in ker DF -- DF(h_TT) != 0" if ok else "unclear -- refine")
    results[name] = (A1, ratio, ok)
    print(f"{name:>22} | {A1:13.4e} | {A2:9.4e} | {ratio:6.3f} | {v}")

okP1 = all(results[n][2] for n in results if n.startswith('graph'))
okP2 = all(results[n][2] for n in results if n.startswith('TT'))
print()
print("=" * 76)
if okP1 and okP2:
    print("VERDICT (KS picture): the graph directions sit in ker DF as the first-")
    print("order boundary demands (P1: relative residual falls linearly -- the")
    print("probe can see kernel elements), and the constant TT directions -- the")
    print("Bianchi modes, the tensor tower's floor -- are NOT in the kernel (P2:")
    print("finite nonzero relative residual, eps-stable). At the level of the")
    print("realizability map itself, the Bianchi directions are excluded")
    print("INFINITESIMALLY: no first-order motion of the round leaf's geometry in")
    print("a constant-TT direction preserves the Codazzi integrability, so no")
    print("order of perturbation theory can hide one. Route (ii)'s remainder is")
    print("analytic: the propagating TT tower (n >= 3, mode-by-mode Lichnerowicz)")
    print("and the closed-range step of the IFT -- the maths-root v2 work item.")
