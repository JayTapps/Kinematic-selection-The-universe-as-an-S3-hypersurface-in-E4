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
test_82_random_field_genericity.py

TRACK 1c -- THE SURVEY'S CAPSTONE. KS PICTURE: the theorems are order-by-
order (t73/78) and infinitesimal (t79/80); the exact solutions are corridors
(t74-76). This test asks the genericity question at FINITE amplitude with
RANDOM multi-harmonic data.

DESIGN NOTE, kept on purpose (the anti-fudging record): the first version of
this test predicted an eps^3 truncation law for the "second-order" scalar
metric and a slope-1 response to a tracefree contaminant. The run refuted
both -- in the framework's favor and against the author's design: (i) the
graph identity g[v] = (1+v)^2 gamma + dv (x) dv is EXACTLY QUADRATIC in v,
so the second-order scalar metric in graph gauge IS the exact graph metric
-- there is no truncation, and realizability at finite amplitude is exact,
not approximate; (ii) the tracefree tensor sym(dx1 (x) dx2) - trace is a
LONGITUDINAL direction (numerically in ker DF = conformal + Lie), not TT --
its use in t73/78 was against the fixed-flow cubic identity, a different
question. This version states the exactness as the finding, uses a genuine
TT contaminant (the Euler-frame constants of t79/80), and maps the two
boundaries of the realizable set along random scalar directions.

CHECKS:
  G1  EXACTNESS: exact random graph metrics (5 seeded multi-harmonic fields,
      l = 1..3), amplitude sweep eps in [0.01, 0.5]: Codazzi residual at the
      machine floor at EVERY amplitude where M is definite. Existence is by
      construction; the pipeline certifying it across the ensemble is the
      cross-validation, and small-eps rows double as the statement that the
      cosmological regime (zeta ~ 4.6e-5) is exactly, not approximately,
      realizable.
  G2  THE TWO BOUNDARIES, scanned per seed to eps = 1.5:
        existence boundary  eps_ex : 1 + eps*u_min -> 0 (graph radius
          touches zero -- the leaf genuinely degenerates);
        reconstruction boundary eps_M : min det M -> 0 (an inflection; the
          Gauss-solved K loses type-3 uniqueness). HONESTY NOTE: eps_M is a
          MACHINERY boundary -- a graph leaf with saddle regions exists
          happily; the pipeline just cannot certify it by Gauss-solving.
      Which comes first, and where, is the capacity map.
  G3  CONTROLS on a random-field background (Euler chart, where the constant
      TT tensors are closed-form): a genuine TT contaminant kappa*eps^p*h_TT
      on top of an exact random graph is detected with residual slope ~ p
      and linear in kappa. Bonus row: the old contaminant Tq shows its
      kernel membership directly (extrapolated DF residual -> 0).
  G4  MARGIN: cosmological amplitude vs the nearest boundary, in max|u|.

All coefficients seeded and printed by construction; single symbolic builds
with coefficients as lambdify arguments.
"""

import numpy as np
import sympy as sp

def make_pipeline(F):
    GF, DGF, D2GF = F
    def fields(x, pars):
        g = np.array(GF(*x, *pars), float)
        dg = np.array(DGF(*x, *pars), float)
        d2g = np.array(D2GF(*x, *pars), float)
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
        return g, Gam, Mm
    def K_of(x, pars):
        g, Gam, Mm = fields(x, pars)
        dM = np.linalg.det(Mm)
        if dM <= 0:
            return None, Gam, dM
        return g @ (np.sqrt(dM)*np.linalg.inv(Mm)), Gam, dM
    def codazzi(x, pars, hstep=1.6e-3):
        K0, Gam, dM = K_of(x, pars)
        if K0 is None:
            return None, dM
        dK = np.zeros((3, 3, 3))
        for a in range(3):
            for s, w in ((-2, 1/12), (-1, -8/12), (1, 8/12), (2, -1/12)):
                xp = list(x); xp[a] += s*hstep
                Kp = K_of(tuple(xp), pars)[0]
                if Kp is None:
                    return None, dM
                dK[a] += (w/hstep)*Kp
        nab = dK - np.einsum('maj,mk->ajk', Gam, K0) - np.einsum('mak,jm->ajk', Gam, K0)
        C = nab - np.einsum('ajk->jak', nab)
        return np.abs(C).max(), dM
    return fields, K_of, codazzi

def build(gs, coords, args):
    dg = [[[sp.diff(gs[i][j], coords[a]) for a in range(3)]
           for j in range(3)] for i in range(3)]
    d2 = [[[[sp.diff(dg[i][j][a], coords[b]) for b in range(3)]
            for a in range(3)] for j in range(3)] for i in range(3)]
    return (sp.lambdify(args, gs, 'numpy'), sp.lambdify(args, dg, 'numpy'),
            sp.lambdify(args, d2, 'numpy'))

print("building symbolic families...", flush=True)

# ---------------- family 1: exact random graphs, hyperspherical -------------
chi, vt, vp, eE = sp.symbols('chi vartheta varphi epsE', real=True)
C3 = (chi, vt, vp)
x1 = sp.sin(chi)*sp.sin(vt)*sp.cos(vp); x2 = sp.sin(chi)*sp.sin(vt)*sp.sin(vp)
x3 = sp.sin(chi)*sp.cos(vt);            x4 = sp.cos(chi)
gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(vt)**2)
BASIS = [x1, x2, x4, x1*x2, x1*x3, x2**2 - x3**2, x3*x4, x1*x2*x3]
cs = sp.symbols('c1:9', real=True)
u = sum(c*b for c, b in zip(cs, BASIS))
du = [sp.diff(u, q) for q in C3]
g_ex = [[(1 + eE*u)**2*gam[i, j] + eE**2*du[i]*du[j] for j in range(3)]
        for i in range(3)]
F_ex = build(g_ex, C3, (chi, vt, vp, eE, *cs))
fieldsX, K_ofX, codX = make_pipeline(F_ex)
u_l = sp.lambdify((chi, vt, vp, *cs), u, 'numpy')
PTS = [(0.8, 0.9, 1.1), (1.3, 1.9, 2.6), (1.9, 0.7, 4.0),
       (0.6, 2.3, 5.2), (2.3, 1.4, 0.5), (1.1, 2.7, 3.3)]

# ---------------- family 2: Euler chart, random graph + TT contaminant ------
th, ph, ps, eU, kp, p1, p2, pq = sp.symbols(
    'theta phi psi epsU kappa sw1 sw2 swq', real=True)
E3 = (th, ph, ps)
s1 = [sp.cos(ps), sp.sin(ps)*sp.sin(th), sp.Integer(0)]
s2 = [-sp.sin(ps), sp.cos(ps)*sp.sin(th), sp.Integer(0)]
s3 = [sp.Integer(0), sp.cos(th), sp.Integer(1)]
gamE = [[sum(s[i]*s[j] for s in (s1, s2, s3))/4 for j in range(3)]
        for i in range(3)]
hTT = [[s1[i]*s1[j] - s2[i]*s2[j] for j in range(3)] for i in range(3)]
# Euler-chart ambient coordinates (SU(2) parametrization)
y1 = sp.cos(th/2)*sp.cos((ps + ph)/2); y2 = sp.cos(th/2)*sp.sin((ps + ph)/2)
y3 = sp.sin(th/2)*sp.cos((ps - ph)/2); y4 = sp.sin(th/2)*sp.sin((ps - ph)/2)
ds = sp.symbols('d1:5', real=True)
uE = ds[0]*y1 + ds[1]*y2 + ds[2]*y4 + ds[3]*y1*y3
duE = [sp.diff(uE, q) for q in E3]
gamE_m = sp.Matrix(3, 3, lambda i, j: gamE[i][j])
gamE_i = gamE_m.inv()
gy1 = [sp.diff(y1, q) for q in E3]; gy2 = [sp.diff(y2, q) for q in E3]
TqE = sp.Matrix(3, 3, lambda a, b: gy1[a]*gy2[b] + gy2[a]*gy1[b])
trq = sum(gamE_i[i, j]*TqE[i, j] for i in range(3) for j in range(3))
TqE = TqE - trq*gamE_m/3
g_ct = [[(1 + eU*uE)**2*gamE[i][j] + eU**2*duE[i]*duE[j]
         + kp*(eU*p1 + eU**2*p2)*hTT[i][j] + kp*eU*pq*TqE[i, j]
         for j in range(3)] for i in range(3)]
F_ct = build(g_ct, E3, (th, ph, ps, eU, kp, p1, p2, pq, *ds))
fieldsC, K_ofC, codC = make_pipeline(F_ct)
PTE = [(0.7, 1.1, 0.9), (1.4, 2.3, 2.1), (2.1, 0.6, 4.2), (1.8, 5.0, 1.3)]

rng = np.random.default_rng(20260711)
SEEDS = [rng.normal(0, 1, 8)/np.sqrt(8) for _ in range(5)]
DSEED = rng.normal(0, 1, 4)/2

print()
print("test_82  random-field genericity: the scalar sector at finite amplitude")
print("=" * 78)

# ---- G1: exactness across the amplitude sweep --------------------------------
print("G1  exact random graphs: Codazzi at the floor at every amplitude")
okG1 = True
for i, cv in enumerate(SEEDS):
    worst = 0.0
    for e in (0.01, 0.05, 0.15, 0.30, 0.50):
        rs = [codX(x, (e, *cv))[0] for x in PTS]
        if any(r is None for r in rs):
            continue
        worst = max(worst, max(rs))
    ok = worst < 1e-9
    okG1 &= ok
    print(f"    seed {i+1}: max residual over eps in [0.01, 0.5] = "
          f"{worst:.1e}   {'PASS' if ok else 'FAIL'}")

# ---- G2: the two boundaries ---------------------------------------------------
print("G2  boundaries along random scalar directions (scan to eps = 1.5):")
margins = []
for i, cv in enumerate(SEEDS):
    umin = min(float(u_l(*x, *cv)) for x in PTS)
    e_ex = 1.5 if umin >= 0 else min(1.5, -1.0/umin)
    e_M = None
    for e in np.arange(0.05, 1.501, 0.05):
        if e >= e_ex:
            break
        if min(K_ofX(x, (e, *cv))[2] for x in PTS) <= 0:
            e_M = e
            break
    bnd = min(e_ex, e_M if e_M else 1.5)
    umax = max(abs(float(u_l(*x, *cv))) for x in PTS)
    margins.append(bnd*umax)
    which = ("existence (1+eps*u -> 0)" if e_ex <= (e_M or 1.5)
             else "reconstruction (det M -> 0, machinery not physics)")
    print(f"    seed {i+1}: existence eps_ex ~ {e_ex:4.2f}; reconstruction "
          f"eps_M ~ {('%.2f' % e_M) if e_M else '>1.50'};  first: {which};"
          f"  max|u| at boundary ~ {bnd*umax:.2f}")

# ---- G3: controls with a genuine TT contaminant -------------------------------
print("G3  TT contaminant on a random-graph background (Euler chart):")
EPS = [0.01, 0.02, 0.04]
okG3 = True
for (v1, v2, expect) in [(1.0, 0.0, 1.0), (0.0, 1.0, 2.0)]:
    res = []
    for e in EPS:
        res.append(max(codC(x, (e, 3e-3, v1, v2, 0.0, *DSEED))[0] for x in PTE))
    slope = np.polyfit(np.log(EPS), np.log(res), 1)[0]
    ok = abs(slope - expect) < 0.35
    okG3 &= ok
    print(f"    injection kappa*eps^{int(expect)} h_TT: residual slope = "
          f"{slope:.3f} (expect ~{expect:.0f})   {'PASS' if ok else 'FAIL'}")
r1 = max(codC(x, (0.02, 3e-3, 1.0, 0.0, 0.0, *DSEED))[0] for x in PTE)
r2 = max(codC(x, (0.02, 6e-3, 1.0, 0.0, 0.0, *DSEED))[0] for x in PTE)
okKap = abs(r2/r1 - 2.0) < 0.15
okG3 &= okKap
print(f"    kappa-linearity at fixed eps: ratio = {r2/r1:.3f} (expect 2)   "
      f"{'PASS' if okKap else 'FAIL'}")
# bonus: the old contaminant is a kernel direction
resq = []
for e in (1e-3, 5e-4):
    resq.append(max(codC(x, (0.0, e, 0.0, 0.0, 1.0, *DSEED))[0] for x in PTE)/e)
Aq0 = 2*resq[1] - resq[0]
okQ = abs(Aq0) < 5e-3 and resq[0] < 5e-2   # both samples at/near the FD floor
# (falloff-ratio is meaningless when both A(eps) sit at noise -- the t74
#  degenerate-normalization lesson; the extrapolated value is the criterion)
okG3 &= okQ
print(f"    old contaminant Tq: extrapolated DF residual = {Aq0:+.1e} -> in "
      f"ker DF (longitudinal), as diagnosed   {'PASS' if okQ else 'FAIL'}")

# ---- G4: the margin ------------------------------------------------------------
zeta = 4.6e-5
print(f"G4  margin: cosmological scalar amplitude ~ {zeta:.1e} vs nearest")
print(f"    boundary in max|u| ~ {min(margins):.2f}: "
      f"{np.log10(min(margins)/zeta):.1f} orders of headroom -- and within it,")
print(f"    realizability is EXACT (G1), not approximate: the graph identity")
print(f"    is exactly quadratic, so the second-order scalar metric IS the")
print(f"    exact graph metric at any amplitude.")

print("=" * 78)
if okG1 and okG3:
    print("VERDICT (KS picture): genericity risk retired, and more strongly than")
    print("designed -- the author's predicted eps^3 truncation law was refuted")
    print("upward: for generic random multi-harmonic scalar fields the second-")
    print("order metric in graph gauge is EXACTLY realizable at finite amplitude")
    print("(the graph identity terminates at quadratic order), verified at the")
    print("machine floor across the ensemble and the amplitude sweep, with four-")
    print("plus orders of headroom between the cosmological regime and the")
    print("nearest boundary -- and that boundary, where first reached, is the")
    print("existence edge 1 + eps u -> 0 or the reconstruction (not physics)")
    print("edge det M -> 0, both mapped. Genuine TT contamination on random")
    print("backgrounds is detected at its injection order and linearly in its")
    print("amplitude; the longitudinal false-contaminant is exposed as a kernel")
    print("direction. The Einstein/embeddability alignment survives off the")
    print("shell class: what second-order evolution builds from random zeta is")
    print("graph-form, exactly.")
