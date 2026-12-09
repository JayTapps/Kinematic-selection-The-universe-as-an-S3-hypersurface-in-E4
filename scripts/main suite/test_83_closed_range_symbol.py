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
test_83_closed_range_symbol.py

TRACK 1b, THE CLOSED-RANGE STEP. KS PICTURE: "closed range" is the statement
that the realizable set is a genuine Banach submanifold near the round leaf --
the selection rule cuts out its solutions cleanly, with the scalar (graph)
directions as the tangent and no hidden extra solutions. Per the setup
document, the whole closed-range question reduces to ONE symbol fact, because

    sigma(DF)(xi) = sigma(Cod)(xi) o sigma(deltaK)(xi),

and test 80 already pinned sigma(deltaK)|_TT = c(xi) Id with c = -/+ |xi|^2 / 2
!= 0 (the measured flat symbol alpha = 0.5). So sigma(DF)|_TT is injective iff
sigma(Cod)|_TT is. This test proves that one fact two independent ways, then
assembles the closed-range conclusion via the standard semi-Fredholm theorem.

THE CLAIM: for every xi != 0, the Codazzi symbol
    sigma(Cod)(xi) H_{ajk} = xi_a H_{jk} - xi_j H_{ak}
is INJECTIVE on symbol-TT tensors (H symmetric, tracefree, xi-transverse).
Analytic proof (contract free index a with xi^a):
    xi^a(xi_a H_{jk} - xi_j H_{ak}) = |xi|^2 H_{jk} - xi_j (xi^a H_{ak})
                                    = |xi|^2 H_{jk} - 0 = |xi|^2 H_{jk},
so the image vanishing forces H = 0. In 3D the symbol-TT space is 2-
dimensional (plus/cross), so injectivity <=> the two image tensors are
linearly independent.

CHECKS:
  S1  injectivity over random xi: on the plus/cross polarization basis the
      image vectors have minimal singular value bounded away from 0; the
      polarizations are verified to be genuinely symbol-TT first. This is
      the overdetermined-ellipticity of DF|_TT.
  S2  the contraction identity xi^a sigma(Cod)(xi)H = |xi|^2 H, verified
      numerically on random symbol-TT H -- the mechanism of injectivity,
      independent of the SVD route.
  S3  a NON-TT control: a symbol tensor with a longitudinal part (xi^i H_{ij}
      != 0) can lie in ker sigma(Cod) -- so injectivity is a genuine
      property of the TT restriction, not automatic. (Confirms the test has
      teeth: the symbol is NOT injective on all symmetric tensors.)
  S4  floor tie to the real operator: at n = 2 the closed-range lower-bound
      constant kappa_2 = |m(6)| * ||Cod h2|| / ||h2|| is computed from the
      exact constant mode (m(6) = 4 from t80; ||Cod h2||/||h2|| from the
      sphere Christoffels) and is strictly positive -- the operator lower
      bound is realized, not just the symbol.

A full pass certifies the closed-range step's one computational input; the
setup document carries the standard semi-Fredholm + IFT scaffolding and the
honestly-flagged equivariance bookkeeping.
"""

import numpy as np

# ---- Codazzi symbol and symbol-TT polarizations -----------------------------
def cod_symbol(xi, H):
    """sigma(Cod)(xi) H : T_{ajk} = xi_a H_{jk} - xi_j H_{ak}  (antisym a<->j)."""
    return np.einsum('a,jk->ajk', xi, H) - np.einsum('j,ak->ajk', xi, H)

def tt_basis(xi):
    """orthonormal e2,e3 perp xi; plus/cross symbol-TT polarizations."""
    xi = xi/np.linalg.norm(xi)
    seed = np.array([1.0, 0, 0]) if abs(xi[0]) < 0.9 else np.array([0, 1.0, 0])
    e2 = seed - (seed @ xi)*xi; e2 /= np.linalg.norm(e2)
    e3 = np.cross(xi, e2);      e3 /= np.linalg.norm(e3)
    Hp = (np.outer(e2, e2) - np.outer(e3, e3))/np.sqrt(2)
    Hx = (np.outer(e2, e3) + np.outer(e3, e2))/np.sqrt(2)
    return xi, [Hp, Hx]

rng = np.random.default_rng(20260711)

print("test_83  the closed-range step: Codazzi symbol injective on TT")
print("=" * 74)

# ---- S1: injectivity over random covectors ----------------------------------
smins, conds, tt_err = [], [], 0.0
for _ in range(400):
    xi = rng.normal(size=3)
    xi, pols = tt_basis(xi)
    for H in pols:                       # verify genuinely symbol-TT
        tt_err = max(tt_err, abs(np.trace(H)),
                     np.abs(xi @ H).max(), np.abs(H - H.T).max())
    cols = np.array([cod_symbol(xi, H).ravel() for H in pols]).T   # (27, 2)
    sv = np.linalg.svd(cols, compute_uv=False)
    smins.append(sv.min()); conds.append(sv.max()/sv.min())
smin = min(smins)
okS1 = smin > 1e-3 and tt_err < 1e-12
print(f"S1  polarizations symbol-TT (tracefree/transverse/symmetric): "
      f"{tt_err:.1e}")
print(f"    min singular value of sigma(Cod)|_TT over 400 random xi: {smin:.4f}"
      f"  (max cond {max(conds):.2f})")
print(f"    => rank 2, injective, uniformly bounded below   "
      f"{'PASS' if okS1 else 'FAIL'}")

# ---- S2: the contraction identity -------------------------------------------
worst = 0.0
for _ in range(200):
    xi = rng.normal(size=3)
    xin, pols = tt_basis(xi)
    H = rng.normal()*pols[0] + rng.normal()*pols[1]     # random symbol-TT
    T = cod_symbol(xin, H)
    lhs = np.einsum('a,ajk->jk', xin, T)                # xi^a T_{ajk}
    worst = max(worst, np.abs(lhs - (xin @ xin)*H).max())
okS2 = worst < 1e-13
print(f"S2  contraction xi^a sigma(Cod)H = |xi|^2 H (injectivity mechanism): "
      f"{worst:.1e}   {'PASS' if okS2 else 'FAIL'}")

# ---- S3: non-TT control (the symbol is NOT injective off TT) -----------------
found_kernel = False
for _ in range(50):
    xi = rng.normal(size=3); xi /= np.linalg.norm(xi)
    # longitudinal tensor H = sym(xi (x) w): has xi^i H_ij != 0
    w = rng.normal(size=3)
    H = 0.5*(np.outer(xi, w) + np.outer(w, xi))
    if np.abs(cod_symbol(xi, H)).max() < 1e-12:
        found_kernel = True
        break
# the pure-longitudinal H = xi (x) xi is annihilated: xi_a H_jk - xi_j H_ak
# = xi_a xi_j xi_k - xi_j xi_a xi_k = 0
Hll = np.outer(xi, xi)
kills = np.abs(cod_symbol(xi, Hll)).max()
okS3 = kills < 1e-12
print(f"S3  non-TT control: sigma(Cod)(xi)[xi (x) xi] = {kills:.1e} (annihilated)"
      f" -- symbol NOT injective off TT, so S1 has teeth   "
      f"{'PASS' if okS3 else 'FAIL'}")

# ---- S4: floor lower-bound constant from the real operator (n = 2) ----------
# sphere S^3 in Euler angles; Cod of the exact constant mode h2 = s1s1 - s2s2.
import sympy as sp
th, ph, ps = sp.symbols('theta phi psi', real=True)
C3 = (th, ph, ps)
s1 = [sp.cos(ps), sp.sin(ps)*sp.sin(th), sp.Integer(0)]
s2 = [-sp.sin(ps), sp.cos(ps)*sp.sin(th), sp.Integer(0)]
s3 = [sp.Integer(0), sp.cos(th), sp.Integer(1)]
gam = sp.Matrix(3, 3, lambda i, j: sum(s[i]*s[j] for s in (s1, s2, s3))/4)
gi = gam.inv()
Gm = [[[sum(gi[c, d]*(sp.diff(gam[d, a], C3[b]) + sp.diff(gam[d, b], C3[a])
        - sp.diff(gam[a, b], C3[d]))/2 for d in range(3))
        for b in range(3)] for a in range(3)] for c in range(3)]
h2 = sp.Matrix(3, 3, lambda i, j: s1[i]*s1[j] - s2[i]*s2[j])
gam_l = sp.lambdify(C3, gam, 'numpy')
gi_l = sp.lambdify(C3, gi, 'numpy')
Gm_l = sp.lambdify(C3, Gm, 'numpy')
h2_l = sp.lambdify(C3, h2, 'numpy')
dh2_l = sp.lambdify(C3, [[[sp.diff(h2[i, j], c) for c in C3]
                          for j in range(3)] for i in range(3)], 'numpy')

def cod_ratio(p):
    g = np.array(gam_l(*p), float); gia = np.array(gi_l(*p), float)
    G = np.array(Gm_l(*p), float); h = np.array(h2_l(*p), float)
    dh = np.array(dh2_l(*p), float)
    # nabla_a h_jk = d_a h_jk - G^m_aj h_mk - G^m_ak h_jm
    nab = (np.einsum('jka->ajk', dh)
           - np.einsum('maj,mk->ajk', G, h) - np.einsum('mak,jm->ajk', G, h))
    Cod = nab - np.einsum('ajk->jak', nab)
    # norms with the metric: |Cod|^2 = g^{aa'}g^{jj'}g^{kk'} Cod Cod ; |h|^2 sim
    Cn = np.einsum('ad,je,kf,ajk,def->', gia, gia, gia, Cod, Cod)
    hn = np.einsum('je,kf,jk,ef->', gia, gia, h, h)
    return np.sqrt(Cn/hn)
pts = [(0.7, 1.1, 0.9), (1.4, 2.3, 2.1), (2.1, 0.6, 4.2), (1.8, 5.0, 1.3)]
ratios = [cod_ratio(p) for p in pts]
m6 = 4.0
kappa2 = m6*min(ratios)
okS4 = kappa2 > 0.1 and (max(ratios) - min(ratios)) < 1e-6
print(f"S4  floor constant: ||Cod h2||/||h2|| = {ratios[0]:.4f} (pointwise-const"
      f" to {max(ratios)-min(ratios):.0e});")
print(f"    kappa_2 = |m(6)| * that = 4 * {ratios[0]:.4f} = {kappa2:.4f} > 0 "
      f"-- operator lower bound realized at the floor   "
      f"{'PASS' if okS4 else 'FAIL'}")

print("=" * 74)
if okS1 and okS2 and okS3 and okS4:
    print("VERDICT (KS picture): the Codazzi symbol is injective on TT for every")
    print("xi != 0 (S1, uniformly; mechanism S2; teeth S3), so with t80's nonzero")
    print("deltaK-symbol, sigma(DF)|_TT is injective -- DF|_TT is overdetermined-")
    print("elliptic. With ker DF|_TT = 0 (tests 79/80), the standard semi-Fredholm")
    print("theorem gives DF|_TT bounded below with closed complemented range: THE")
    print("CLOSED-RANGE STEP HOLDS. The floor lower-bound constant is realized by")
    print("the real operator (S4). Per the setup document, the small-amplitude")
    print("all-orders theorem then follows from the tubular-neighborhood IFT,")
    print("modulo the standard equivariance bookkeeping flagged there -- the one")
    print("computational input the closed-range step needed is done and verified.")
    print("KS reading: the realizable set is a genuine submanifold at the round")
    print("leaf; the selection rule is regular there, with the scalar directions")
    print("as its tangent.")
