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
test_74_szekeres_local_embedding.py

TRACK 1a OPENER (programme plan beyond V). QUESTION:
  Do quasi-spherical Szekeres (eps=+1) dust slices -- the matter proper-time
  foliation, t = const -- admit a LOCAL isometric embedding in E^4?

KS PICTURE: the ambient E^4 is the postulate's Euclidean four-space and the
  fourth axis is the advance; a t = const dust slice is a candidate LEAF --
  the matter proper-time level set of the foliation Papers II-IV use.
  "Embeds in E^4" is therefore the selection rule itself acting on this
  configuration: det M >= 0 is the rule's Gauss face (Paper II), Codazzi its
  integrability, and the question is whether the rule admits the most general
  known non-symmetric dust configuration -- the top item of the structure
  survey (Paper V Sec. 1's declared conjecture territory).

WHY: Szekeres is the most general known exact inhomogeneous dust solution
  with no symmetry; its constant-t slices are candidate leaves (dust is
  geodesic, so t IS proper time). It passes the Gauss sectional criterion but
  is not a concentric radial graph. The retracted void-era work (tests 18-20)
  failed by checking det M only, on profiles where Codazzi is automatic. This
  test checks the FULL local integrability: Gauss existence AND Codazzi.

SLICE METRIC (quasi-spherical Szekeres, Lambda-free slice data):
    g = A^2 dr^2 + (Phi/E)^2 (dp^2 + dq^2)
    E(r,p,q) = ((p-P)^2 + (q-Q)^2 + S^2)/(2S),   A = (Phi' - Phi E'/E)/sqrt(1-k)
  with slice gauge Phi(r) = r, curvature k(r) = k0 r^2 + k1 r^4, and dipole
  data P(r), Q(r), S(r). k1 != 0 keeps the background genuinely non-FLRW:
  on an FLRW background the entire dipole triple is pure gauge (the slice is
  the round S^3 in disguise) -- control C below documents exactly that trap,
  which a naive relative-residual run scores as a fake obstruction.

PIPELINE (Bonnet: Gauss + Codazzi on a simply connected patch <=> local embedding):
  g, dg, d2g exact (sympy->lambdify) -> Christoffel, Ricci, Einstein; M = -G
  -> Gauss existence: det M > 0  -> K = sqrt(det M) M^{-1} (unique up to sign)
  -> Codazzi residual C_{ajk} = nabla_a K_{jk} - nabla_j K_{ak}
     (dK by 4th-order central FD of the pointwise-exact K; Gamma terms exact;
      h and h/2 both run: a real obstruction is h-stable, FD noise falls)

CONTROLS:
  A (pipeline math): metric compatibility nabla g = 0 and the full Gauss
     identity Riem = K^K - K^K, checked numerically at sample points.
  B (known-embeddable): non-FLRW LTB (spherical) -- residual must sit at the
     noise floor with a MEANINGFUL denominator (|nabla K| = O(|K|)).
  C (degeneracy trap): FLRW background + dipole -- must be FLAGGED as round-
     in-disguise (M proportional to identity), never scored.
  D (sensitivity): a planted smooth perturbation that is not any surface's
     induced metric -- the pipeline MUST report an h-stable residual, or the
     clean verdicts above it mean nothing.

VERDICT-PRODUCING EITHER WAY; only silence fails.
"""

import numpy as np
import sympy as sp

# ------------------------------------------------ symbolic slice metric -----
r, p, q = sp.symbols('r p q', real=True)
k0s, k1s, eP, eQ, eS, dD = sp.symbols('k0 k1 epsP epsQ epsS delta', real=True)

Phi = r
P, Q, S = eP*r, eQ*r, 1 + eS*r
E  = ((p - P)**2 + (q - Q)**2 + S**2)/(2*S)
Ep = sp.diff(E, r)
k  = k0s*r**2 + k1s*r**4
A  = (sp.diff(Phi, r) - Phi*Ep/E)/sp.sqrt(1 - k)

# control-D planted perturbation: smooth, symmetric, off-diagonal, generic --
# added as delta * t_ij; not constructed from any embedding
t11 = r*p*q
t12 = sp.Rational(1,2) + p*q/10
t23 = r*q - p/5
gsym = [[A**2 + dD*t11, dD*t12,          0],
        [dD*t12,        (Phi/E)**2,      dD*t23],
        [0,             dD*t23,          (Phi/E)**2]]
X = (r, p, q)
ARGS = (r, p, q, k0s, k1s, eP, eQ, eS, dD)

import time as _t
_t0 = _t.time()
g_expr  = [[gsym[i][j] for j in range(3)] for i in range(3)]
dg_expr = [[[sp.diff(gsym[i][j], X[a]) for a in range(3)]
            for j in range(3)] for i in range(3)]
d2g_expr = [[[[sp.diff(dg_expr[i][j][a], X[b]) for b in range(3)]
              for a in range(3)] for j in range(3)] for i in range(3)]
G_F   = sp.lambdify(ARGS, g_expr,   'numpy')
DG_F  = sp.lambdify(ARGS, dg_expr,  'numpy')
D2G_F = sp.lambdify(ARGS, d2g_expr, 'numpy')
print(f"[build {_t.time()-_t0:.1f}s]")

K0V, K1V = 0.5, 0.15         # k = 0.5 r^2 + 0.15 r^4 : non-FLRW band
PRM = dict(k1=K1V, eP=0.0, eQ=0.0, eS=0.0, dl=0.0)

def _vals(x):
    return (x[0], x[1], x[2], K0V, PRM['k1'], PRM['eP'], PRM['eQ'], PRM['eS'], PRM['dl'])

def tensors(x, need_riem=False):
    v = _vals(x)
    g   = np.array(G_F(*v), float)
    dg  = np.array(DG_F(*v), float)
    d2g = np.array(D2G_F(*v), float)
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
    M = -(Ric - 0.5*Rsc*g)                       # (0,2)
    Mmix = gi @ M
    iso = np.abs(Mmix - (np.trace(Mmix)/3)*np.eye(3)).max()/max(np.abs(Mmix).max(), 1e-300)
    Riem = None
    if need_riem:
        Riem_up = (np.einsum('cjba->cjab', dGam) - np.einsum('cjab->cjab', dGam)
                   + np.einsum('cda,djb->cjab', Gam, Gam)
                   - np.einsum('cdb,dja->cjab', Gam, Gam))
        Riem = np.einsum('ic,cjab->ijab', g, Riem_up)
    return g, gi, dg, Gam, Mmix, iso, Riem

def K_lower(x):
    g, gi, dg, Gam, Mmix, iso, Riem = tensors(x)
    dM = np.linalg.det(Mmix)
    if dM <= 0:
        return None, dM, g, Gam, iso
    Kmix = np.sqrt(dM)*np.linalg.inv(Mmix)
    return g @ Kmix, dM, g, Gam, iso

def codazzi(x, h):
    K0, dM, g, Gam, iso = K_lower(x)
    if K0 is None:
        return None, None, None, dM, iso
    dK = np.zeros((3, 3, 3))
    for a in range(3):
        for s, w in ((-2, 1/12), (-1, -8/12), (1, 8/12), (2, -1/12)):
            xp = list(x); xp[a] += s*h
            Kp = K_lower(tuple(xp))[0]
            if Kp is None:
                return None, None, None, dM, iso
            dK[a] += (w/h)*Kp
    nab = dK - np.einsum('maj,mk->ajk', Gam, K0) - np.einsum('mak,jm->ajk', Gam, K0)
    C = nab - np.einsum('ajk->jak', nab)
    return np.abs(C).max(), np.abs(nab).max(), np.abs(K0).max(), dM, iso

def grid(eP_):
    return [(rr, eP_*rr + dp_, qq)
            for rr in (0.35, 0.55, 0.75, 0.9)
            for dp_ in (-0.5, 0.15, 0.8)
            for qq in (-0.35, 0.4)]

def set_params(**kw):
    PRM.update(kw)

H1, H2 = 1.6e-3, 0.8e-3
print("test_74  Szekeres (quasi-spherical) slices: local embedding in E^4")
print("=" * 79)

# ---- control A: pipeline math (metric compatibility + full Gauss identity) --
set_params(k1=K1V, eP=0.2, eQ=0.1, eS=0.15, dl=0.0)
worst_mc, worst_gauss = 0.0, 0.0
for x in [(0.5, 0.2, 0.1), (0.8, -0.3, 0.35), (0.4, 0.6, -0.2)]:
    g, gi, dg, Gam, Mmix, iso, Riem = tensors(x, need_riem=True)
    # nabla_a g_{jk} = d_a g_{jk} - G^m_{aj} g_{mk} - G^m_{ak} g_{jm}; dg[j,k,a]
    mc = dg - np.einsum('maj,mk->jka', Gam, g) - np.einsum('mak,jm->jka', Gam, g)
    worst_mc = max(worst_mc, np.abs(mc).max())
    K0 = K_lower(x)[0]
    GKK = np.einsum('ia,jb->ijab', K0, K0) - np.einsum('ib,ja->ijab', K0, K0)
    worst_gauss = max(worst_gauss, np.abs(Riem - GKK).max()/np.abs(Riem).max())
okA = worst_mc < 1e-11 and worst_gauss < 1e-9
print(f"control A  (nabla g = 0: {worst_mc:.1e};  Riem = KK-KK: {worst_gauss:.1e})"
      f"   {'PASS' if okA else 'FAIL'}")

hdr = (f"{'case':>22} | {'min detM':>9} | {'iso dev':>8} | "
       f"{'|C|/|nabK| (h)':>14} | {'(h/2)':>9} | verdict")
print(hdr); print("-"*len(hdr))

def run_row(label, gpts, expect=None):
    Cs, Ns, dMs, isos, C2s = [], [], [], [], []
    for x in gpts:
        c1, n1, kk, d1, i1 = codazzi(x, H1)
        c2 = codazzi(x, H2)[0]
        dMs.append(d1); isos.append(i1)
        if c1 is not None:
            Cs.append(c1); Ns.append(n1); C2s.append(c2)
    dmin, iso = min(dMs), max(isos)
    if dmin <= 0:
        print(f"{label:>22} | {dmin:9.2e} | {iso:8.1e} | {'--':>14} | {'--':>9} | "
              f"NO GAUSS SOLUTION (detM<=0)")
        return 'nogauss'
    N = max(Ns)
    if iso < 1e-8:
        print(f"{label:>22} | {dmin:9.2e} | {iso:8.1e} | {'degenerate':>14} | "
              f"{'--':>9} | ROUND IN DISGUISE (dipole is gauge here)")
        return 'degenerate'
    rel1, rel2 = max(Cs)/N, max(C2s)/N
    stable = rel2 > 0.5*rel1
    if rel1 < 1e-6:
        v = "EMBEDS LOCALLY (Codazzi at noise floor)"
        tag = 'embeds'
    elif stable:
        v = "OBSTRUCTED (h-stable Codazzi residual)"
        tag = 'obstructed'
    else:
        v = "INCONCLUSIVE (refine h)"
        tag = 'inconclusive'
    if expect:
        v = ("PASS -- " if tag == expect else "FAIL -- ") + v
    print(f"{label:>22} | {dmin:9.2e} | {iso:8.1e} | {rel1:14.3e} | {rel2:9.3e} | {v}")
    return tag

# ---- control B: non-FLRW LTB (spherical; known revolution-embeddable) -------
set_params(k1=K1V, eP=0.0, eQ=0.0, eS=0.0, dl=0.0)
tB = run_row("B: LTB (non-FLRW)", grid(0.0), expect='embeds')

# ---- control C: FLRW + dipole -> must be flagged, never scored ---------------
set_params(k1=0.0, eP=0.1, eQ=0.0, eS=0.0, dl=0.0)
tC = run_row("C: FLRW + dipole", grid(0.1))

# ---- control D: planted non-embeddable perturbation -> must be detected -----
set_params(k1=K1V, eP=0.1, eQ=0.0, eS=0.0, dl=1e-2)
tD = run_row("D: planted delta=1e-2", grid(0.1), expect='obstructed')
print("-"*len(hdr))

# ---- the question: genuine Szekeres, dipole sweep + full triple --------------
set_params(dl=0.0, k1=K1V)
verdicts = {}
for e in (0.02, 0.05, 0.1, 0.2, 0.4):
    set_params(eP=e, eQ=0.0, eS=0.0)
    verdicts[f"P'={e}"] = run_row(f"Szekeres  eP={e:g}", grid(e))
set_params(eP=0.2, eQ=0.15, eS=0.2)
verdicts['full'] = run_row("Szekeres  full P,Q,S", grid(0.2))

print()
ctrl_ok = okA and tB == 'embeds' and tC == 'degenerate' and tD == 'obstructed'
allemb  = all(v == 'embeds' for v in verdicts.values())
print(f"controls: {'ALL PASS' if ctrl_ok else 'FAILURE -- do not read main rows'}")
if ctrl_ok:
    if allemb:
        print("VERDICT: quasi-spherical Szekeres slices (general dipole data, "
              "non-FLRW background,")
        print("dipole amplitudes to 0.4) satisfy Gauss AND Codazzi -> LOCAL "
              "isometric embedding")
        print("in E^4 exists (Bonnet). The A3/1a seam closes at the local level; "
              "global/graph")
        print("structure is test_75's question. Note: the naive axial "
              "shifted-shell ansatz does")
        print("NOT reproduce the metric (checked analytically) -- the embedding "
              "exists but is")
        print("not literal displaced round shells; t75 should use the general "
              "normal-graph solve.")
    else:
        print("VERDICT: obstruction detected -- see per-row scaling; "
              "localize before interpreting.")
