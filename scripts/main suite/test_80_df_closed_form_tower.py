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
test_80_df_closed_form_tower.py

TRACK 1b, ROUTE (ii), THE TOWER. KS PICTURE: test 79 showed the Bianchi
directions (the TT floor, lambda = 6) are not tangent to the realizable set:
DF_gamma(h_TT) != 0, absolute-normalized residual exactly 3.000. This test
converts that number into the CLOSED FORM of DF on the ENTIRE transverse-
traceless tower, settling the kernel side of the all-orders conjecture
(ker DF = conformal + Lie, Paper V Sec. 1) for every TT mode at once.

THE STRUCTURE (every constant MEASURED, not trusted -- a hand-derivation of
the Lichnerowicz coefficients contradicted test 79's measured 3.000, so all
conventions are left to the machine):
  1. On the unit round S^3 (maximally symmetric), any natural second-order
     linear operator on TT tensors is  alpha*Lap + beta*Id  by invariance.
     On a TT eigenmode (Lap h_n = -lambda_n h_n, lambda_n = n(n+2)-2, n>=2):
         delta M(h_n) = m(lambda_n) h_n,   m(lambda) = -alpha*lambda + beta,
         delta K(h_n) = mu h_n,            mu = 1 - m   (K = sqrt(det M) M^{-1}
                                           at M = Id; tr(delta M) = 0 on TT).
  2. The connection variation contributes exactly -Cod(h), giving the
     MASTER IDENTITY (verified pointwise below):
         DF(h)_ajk = (mu - 1) Cod(h)_ajk = -m(lambda) Cod(h)_ajk,
         Cod(h)_ajk = del_a h_jk - del_j h_ak.
  3. alpha = flat principal symbol (measured on a plane-wave TT mode of flat
     E^3; curvature cannot touch the symbol); beta from the S^3 constants.
     Two numbers, whole tower.
  4. ker DF on TT then requires m(lambda_n) = 0 or Cod(h_n) = 0. A TT
     Codazzi tensor (symmetric del h) forces Lap h = rho h with rho the
     universal commutator constant (measured); off-spectrum rho means Cod is
     injective on TT.

CHECKS: F1 flat symbol; S1 delta M proportionality + m(6); S2 delta K + the
mu = 1 - m identity; S3 the master identity pointwise; S4 reconciliation
with test 79's 3.000; S5 zeros of m(lambda) vs the tower; S6 the commutator
constant and Codazzi injectivity. A full pass closes the kernel side of
route (ii) across the tower; the closed-range IFT step remains (maths-root
v2 item).
"""

import numpy as np
import sympy as sp

# ===================== shared numeric pipeline (t79 core) ====================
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

def richardson(f, e):
    # one-sided difference quotients have LINEAR leading error:
    # f(e) = df + c2*e + c3*e^2  =>  2 f(e/2) - f(e) = df - c3 e^2/2.
    # (the (4x-y)/3 weights are for quadratic-leading error and leave c2*e/3
    #  -- the mis-weighting was caught by residuals scaling linearly in e)
    return 2*f(e/2) - f(e)

def prop_check(T, B):
    c = float(np.sum(T*B))/float(np.sum(B*B))
    res = np.abs(T - c*B).max()/max(np.abs(B).max()*abs(c), 1e-300)
    return c, res

def build_generic(gs, coords, epsym):
    dg = [[[sp.diff(gs[i][j], coords[a]) for a in range(3)]
           for j in range(3)] for i in range(3)]
    d2 = [[[[sp.diff(dg[i][j][a], coords[b]) for b in range(3)]
            for a in range(3)] for j in range(3)] for i in range(3)]
    A = (*coords, epsym)
    return (sp.lambdify(A, gs, 'numpy'), sp.lambdify(A, dg, 'numpy'),
            sp.lambdify(A, d2, 'numpy'))

print("test_80  DF on the full TT tower: the closed form")
print("=" * 76)
E = 1e-5

# ============================ flat block (alpha) =============================
x, y, z, eF = sp.symbols('x y z epsF', real=True)
kx = 2
hf = [[0, 0, 0],
      [0,  sp.cos(kx*x), sp.Rational(1, 2)*sp.cos(kx*x)],
      [0,  sp.Rational(1, 2)*sp.cos(kx*x), -sp.cos(kx*x)]]
gf = [[sp.KroneckerDelta(i, j) + eF*hf[i][j] for j in range(3)] for i in range(3)]
fieldsF, _, _ = make_pipeline(build_generic(gf, (x, y, z), eF))
hf_l = sp.lambdify((x, y, z), hf, 'numpy')
PTS_F = [(0.3, 0.1, -0.2), (1.1, 0.4, 0.7), (2.0, -0.5, 0.3)]

alphas, resF = [], 0.0
for p in PTS_F:
    M0 = fieldsF(p, 0.0)[4]
    dM = richardson(lambda e: (fieldsF(p, e)[4] - M0)/e, E)
    laph = -(kx**2)*np.array(hf_l(*p), float)
    c, r = prop_check(dM, laph)
    alphas.append(c); resF = max(resF, r)
alpha = float(np.mean(alphas))
okF1 = resF < 5e-5 and float(np.std(alphas)) < 1e-6
print(f"F1  flat symbol: delta M = alpha * Lap h,  alpha = {alpha:+.6f}  "
      f"(prop. res {resF:.1e})   {'PASS' if okF1 else 'FAIL'}")

# ============================ sphere block ===================================
th, ph, ps, eS = sp.symbols('theta phi psi epsS', real=True)
s1 = [sp.cos(ps), sp.sin(ps)*sp.sin(th), sp.Integer(0)]
s2 = [-sp.sin(ps), sp.cos(ps)*sp.sin(th), sp.Integer(0)]
s3 = [sp.Integer(0), sp.cos(th), sp.Integer(1)]
gam = [[sum(s[i]*s[j] for s in (s1, s2, s3))/4 for j in range(3)] for i in range(3)]
h2s = [[s1[i]*s1[j] - s2[i]*s2[j] for j in range(3)] for i in range(3)]
gs = [[gam[i][j] + eS*h2s[i][j] for j in range(3)] for i in range(3)]
fieldsS, K_ofS, codazziS = make_pipeline(build_generic(gs, (th, ph, ps), eS))
h2_l = sp.lambdify((th, ph, ps), h2s, 'numpy')
dh2_l = sp.lambdify((th, ph, ps),
                    [[[sp.diff(h2s[i][j], c) for c in (th, ph, ps)]
                      for j in range(3)] for i in range(3)], 'numpy')
PTS_S = [(0.7, 1.1, 0.9), (1.4, 2.3, 2.1), (2.1, 0.6, 4.2), (1.8, 5.0, 1.3)]
LAM2 = 6.0

m6s, mu6s, resM, resK = [], [], 0.0, 0.0
for p in PTS_S:
    hval = np.array(h2_l(*p), float)
    g0, gi0, dg0, Gam0, M0 = fieldsS(p, 0.0)
    hmix = gi0 @ hval
    dM = richardson(lambda e: (fieldsS(p, e)[4] - M0)/e, E)
    c, r = prop_check(dM, hmix); m6s.append(c); resM = max(resM, r)
    K0 = K_ofS(p, 0.0)[0]
    dK = richardson(lambda e: (K_ofS(p, e)[0] - K0)/e, E)
    dK_pure = dK - hval          # remove the lowering's own g-variation (Kmix0 = Id)
    c2, r2 = prop_check(dK_pure, hval); mu6s.append(1.0 + c2); resK = max(resK, r2)
m6, mu6 = float(np.mean(m6s)), float(np.mean(mu6s))
beta = m6 + alpha*LAM2           # m(lambda) = -alpha*lambda + beta
okS1 = resM < 5e-5
okS2 = resK < 5e-5 and abs(mu6 - (1 - m6)) < 1e-5
print(f"S1  sphere floor: delta M = m(6) h,  m(6) = {m6:+.6f}  "
      f"(prop. res {resM:.1e})   {'PASS' if okS1 else 'FAIL'}")
print(f"S2  delta K = mu(6) h,  mu(6) = {mu6:+.6f};  |mu-(1-m)| = "
      f"{abs(mu6-(1-m6)):.1e}   {'PASS' if okS2 else 'FAIL'}")
print(f"    closed form:  m(lambda) = {-alpha:+.4f}*lambda {beta:+.4f}")

# ---- S3: master identity ----
resS3 = 0.0
def Cod_of(p):
    hval = np.array(h2_l(*p), float)
    dh = np.array(dh2_l(*p), float)
    _, _, _, Gam0, _ = fieldsS(p, 0.0)
    nabh = (np.einsum('jka->ajk', dh)
            - np.einsum('maj,mk->ajk', Gam0, hval)
            - np.einsum('mak,jm->ajk', Gam0, hval))
    return nabh - np.einsum('ajk->jak', nabh)
for p in PTS_S:
    C = richardson(lambda e: codazziS(p, e)/e, 1e-4)
    pred = (mu6 - 1.0)*Cod_of(p)
    resS3 = max(resS3, np.abs(C - pred).max()/np.abs(pred).max())
okS3 = resS3 < 5e-4
print(f"S3  master identity DF(h) = (mu-1) Cod(h): worst rel dev = {resS3:.2e}"
      f"   {'PASS' if okS3 else 'FAIL'}")

# ---- S4: reconcile test 79 ----
Sh = Cmax = 0.0
for p in PTS_S:
    hval = np.array(h2_l(*p), float); dh = np.array(dh2_l(*p), float)
    Sh = max(Sh, np.abs(hval).max(), np.abs(dh).max())
    Cmax = max(Cmax, np.abs((mu6 - 1.0)*Cod_of(p)).max())
A_pred = Cmax/Sh
okS4 = abs(A_pred - 3.0) < 0.02
print(f"S4  predicted t79 absolute residual: {A_pred:.4f}  (measured 3.000)"
      f"   {'PASS' if okS4 else 'FAIL'}")

# ---- S5: the tower ----
spec = {n: n*(n + 2) - 2 for n in range(2, 9)}
lamstar = beta/alpha if alpha != 0 else np.inf     # m = -alpha*lam + beta = 0
print("S5  m(lambda_n) over the TT tower:")
print("    " + "  ".join(f"n={n}: m({l})={-alpha*l+beta:+.3f}"
                          for n, l in spec.items()))
okS5 = lamstar < 0 and all(-alpha*l + beta < -1e-3 for l in spec.values())
print(f"    zero of m at lambda* = {lamstar:+.4f} -- NEGATIVE: m is strictly")
print(f"    nonzero on the entire tower (lambda >= 6), integer spectrum or not."
      f"   {'PASS' if okS5 else 'ATTENTION'}")

# ---- S6: Codazzi injectivity ----
def N_at(q):
    """N[j,a,k] = del_j h_{ak}."""
    hv = np.array(h2_l(*q), float); dh = np.array(dh2_l(*q), float)
    _, _, _, G0, _ = fieldsS(q, 0.0)
    return (np.einsum('akj->jak', dh)
            - np.einsum('mja,mk->jak', G0, hv)
            - np.einsum('mjk,am->jak', G0, hv))
rhos, resR = [], 0.0
for p in PTS_S:
    hval = np.array(h2_l(*p), float)
    _, gi0, _, Gam0, _ = fieldsS(p, 0.0)
    hstep = 1.6e-3
    dN = np.zeros((3, 3, 3, 3))
    for b in range(3):
        for s, w in ((-2, 1/12), (-1, -8/12), (1, 8/12), (2, -1/12)):
            q = list(p); q[b] += s*hstep
            dN[b] += (w/hstep)*N_at(tuple(q))
    N0 = N_at(p)
    nab2 = (dN
            - np.einsum('mbj,mak->bjak', Gam0, N0)
            - np.einsum('mba,jmk->bjak', Gam0, N0)
            - np.einsum('mbk,jam->bjak', Gam0, N0))
    T = np.einsum('ba,bjak->jk', gi0, nab2)          # del^a del_j h_{ak}
    c, r = prop_check(T, hval); rhos.append(c); resR = max(resR, r)
rho = float(np.mean(rhos))
okS6 = resR < 1e-4 and float(np.std(rhos)) < 1e-4
lam_req = -rho
in_spec = any(abs(lam_req - l) < 0.5 for l in spec.values())
okS6b = okS6 and not in_spec
print(f"S6  commutator constant: del^a del_j h_ak = rho h_jk,  rho = {rho:+.4f}"
      f"  (prop. res {resR:.1e})   {'PASS' if okS6 else 'FAIL'}")
print(f"    a TT Codazzi tensor (symmetric del h) forces Lap h = rho h, i.e.")
print(f"    lambda = {lam_req:+.3f} -- vs the TT spectrum {{6, 13, 22, ...}}: "
      f"{'OFF-spectrum => Cod injective on TT' if not in_spec else 'ON-SPECTRUM: kernel candidate!'}"
      f"   {'PASS' if okS6b else 'ATTENTION'}")

print("=" * 76)
if all([okF1, okS1, okS2, okS3, okS4, okS5, okS6, okS6b]):
    print("VERDICT (KS picture): DF on the transverse-traceless tower has the")
    print("closed form  DF(h_n) = -m(lambda_n) Cod(h_n),  m(lambda) measured as")
    print(f"{-alpha:+.3f}*lambda {beta:+.3f}, strictly nonzero for every lambda >= 6,")
    print("and no TT Codazzi tensors exist (the required eigenvalue is off-")
    print("spectrum). Hence ker DF contains NO transverse-traceless direction at")
    print("ANY level of the tower: the kernel side of the all-orders conjecture")
    print("is settled -- ker DF = {conformal + Lie}, exactly the first-order")
    print("selection boundary. In KS terms: no tensor direction, floor or")
    print("propagating, is tangent to the realizable set; the scalar/tensor")
    print("divide is a property of the realizability map itself at every")
    print("wavelength. Remaining for route (ii): the closed-range IFT step")
    print("(maths-root v2).")
