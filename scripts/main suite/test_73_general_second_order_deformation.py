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
test_73_general_second_order_deformation.py

CLAIM UNDER TEST (Paper V appendix remark; red-team pass 2, N5):
  A general second-order deformation of the round S^3 in E^4,

      X = n_hat + eps*V + eps^2*W,   V = v n_hat + c^a e_a,   W = w n_hat + b^a e_a,

  does not widen the achievable set of second-order intrinsic content beyond
  the radial graph's. Precisely:

  (1) STRUCTURE IDENTITY (exact): the O(eps^2) induced metric is
        h2_ab = (d_a v - c_a)(d_b v - c_b) + v^2 g_ab
                + v (D_a c_b + D_b c_a) + D_a c^e D_b c^f g_ef
                + 2 w g_ab + D_a b_b + D_b b_a
      -- every term is a scalar-square, conformal, or gauge-type object.
      [D = Levi-Civita of the round metric g; d = partial.]

  (2) GRAPH REDUCTION (exact): with c = 0 the deformation IS the radial graph
      X = (1 + eps v + eps^2 w) n_hat up to the relabeling b:
        h2 = d v ⊗ d v + (v^2 + 2w) g + (D b + D b^T),
      i.e. traceless content beyond gauge = tracefree(dv ⊗ dv), the graph's
      (test 63a with f1 = v, f2 = w).

  (3) DIFFEO ABSORPTION (the theorem): the tangential first-order part c is
      pure relabeling through second order. Composing X with the explicit
      coordinate change theta -> theta' with theta = theta' - eps c(theta')
      yields a deformation with
        O(eps):   exactly v(theta') n_hat(theta')   (no tangential part; v unchanged)
        O(eps^2): w~ n_hat + b~^a e_a               (some scalar + tangential)
      whose induced metric satisfies the c-free identity of (2) with (w~, b~).
      Hence every general deformation is, through O(eps^2), a reparametrization
      of a radial graph with the same normal scalar v, and its beyond-gauge
      traceless content is tracefree(dv ⊗ dv). The achievable set is the graph's.

  (4) CONTROL (sensitivity): the identity (1) has no fitted parameters, so a
      hand-injected extraneous tensor kappa*T added to h2 must appear in the
      residual at full size; the test recovers kappa. A genuine widening would
      be detected the same way.

METHOD NOTES (house rules):
  - Exact rational coefficients and exact rational evaluation points; residuals
    are exact-symbolic-through-evalf (mpmath, 40 digits), NOT float arithmetic,
    and NOT sympy.simplify (test_60 false-negative lesson: do not trust a
    symbolic zero-check alone; evaluate).
  - Deterministic: fixed evaluation points (no RNG).
  - Fields are generic low harmonics (ambient harmonic polynomials restricted
    to the sphere) plus a Killing field, chosen with unrelated rational
    coefficients so no accidental cancellations can fake a pass.
  - Set-up follows the ambient formalism of tests 58/60/63a.

PASS CRITERIA (all must hold; thresholds are generous -- the identities are
exact and residuals land at the ~1e-170 level, i.e. exact-through-evalf):
  P0: |h1 - (2 v g + D c + D c^T)|                      < 1e-12 at all points
  P1: |h2 - RHS(structure identity)|                    < 1e-12 at all points
  P2: c=0: |h2 - (dv⊗dv + (v^2+2w) g + Db + Db^T)|      < 1e-12 at all points
  P3a: composed map, O(eps): |tangential| and |normal - v|  < 1e-12
  P3b: composed map, O(eps^2) metric: c-free identity with extracted (w~, b~)
                                                         < 1e-12 at all points
  P4: control: |residual - kappa*T| < 1e-12 and recovered kappa within 1e-10
"""

import sympy as sp

# ---------------------------------------------------------------- geometry --
chi, th, ph, eps = sp.symbols('chi theta phi epsilon', real=True)
u = (chi, th, ph)

# unit S^3 in E^4
n = sp.Matrix([sp.sin(chi)*sp.sin(th)*sp.cos(ph),
               sp.sin(chi)*sp.sin(th)*sp.sin(ph),
               sp.sin(chi)*sp.cos(th),
               sp.cos(chi)])

e = [sp.Matrix([sp.diff(n[m], q) for m in range(4)]) for q in u]   # e_a = d_a n

g = sp.Matrix(3, 3, lambda a, b: (e[a].T*e[b])[0, 0])              # round metric
g = sp.Matrix(3, 3, lambda a, b: sp.trigsimp(g[a, b]))
ginv = g.inv()

# Christoffels of the round metric
Gam = [[[sp.simplify(sum(ginv[c, d]*(sp.diff(g[d, a], u[b]) + sp.diff(g[d, b], u[a])
        - sp.diff(g[a, b], u[d]))/2 for d in range(3)))
        for b in range(3)] for a in range(3)] for c in range(3)]

def grad(f):                       # covariant components d_a f
    return [sp.diff(f, q) for q in u]

def raise_idx(w_lo):               # w^a = g^{ab} w_b
    return [sum(ginv[a, b]*w_lo[b] for b in range(3)) for a in range(3)]

def lower_idx(w_up):
    return [sum(g[a, b]*w_up[b] for b in range(3)) for a in range(3)]

def covD_lower(w_up):
    """D_a w_b (matrix), from contravariant input w^a."""
    w_lo = lower_idx(w_up)
    return sp.Matrix(3, 3, lambda a, b:
                     sp.diff(w_lo[b], u[a]) - sum(Gam[d][a][b]*w_lo[d] for d in range(3)))

# ambient coordinates restricted to the sphere (harmonic building blocks)
x1, x2, x3, x4 = n[0], n[1], n[2], n[3]

# ------------------------------------------------------------------ fields --
# generic, unrelated rationals; degree-1 and degree-2 ambient harmonics
v_s = sp.Rational(2, 5)*x4 + sp.Rational(3, 7)*x1*x3           # normal, O(eps)
w_s = sp.Rational(1, 3)*x2 + sp.Rational(2, 11)*x2*x4          # normal, O(eps^2)

chi_c = sp.Rational(1, 2)*x1 + sp.Rational(2, 9)*x2*x4         # potential for c
chi_b = sp.Rational(3, 8)*x3 + sp.Rational(1, 6)*x1*x2         # potential for b

K_up = [sp.Integer(0), sp.Integer(0), sp.Integer(1)]           # d/dphi Killing

c_up = [raise_idx(grad(chi_c))[a] + sp.Rational(1, 4)*K_up[a] for a in range(3)]
b_up = [raise_idx(grad(chi_b))[a] + sp.Rational(1, 5)*K_up[a] for a in range(3)]
c_lo = lower_idx(c_up)

# ------------------------------------------------------------- deformation --
V4 = v_s*n + sum((c_up[a]*e[a] for a in range(3)), sp.zeros(4, 1))
W4 = w_s*n + sum((b_up[a]*e[a] for a in range(3)), sp.zeros(4, 1))
X  = n + eps*V4 + eps**2*W4

dX = [sp.Matrix([sp.diff(X[m], q) for m in range(4)]) for q in u]
G  = sp.Matrix(3, 3, lambda a, b: sp.expand((dX[a].T*dX[b])[0, 0]))

h1 = sp.Matrix(3, 3, lambda a, b: G[a, b].coeff(eps, 1))
h2 = sp.Matrix(3, 3, lambda a, b: G[a, b].coeff(eps, 2))

# ------------------------------------------------- evaluation infrastructure --
PTS = [(sp.Rational(7, 9),  sp.Rational(5, 8),  sp.Rational(13, 11)),
       (sp.Rational(11, 8), sp.Rational(9, 7),  sp.Rational(3, 5)),
       (sp.Rational(2, 3),  sp.Rational(13, 9), sp.Rational(29, 13)),
       (sp.Rational(17, 10), sp.Rational(4, 9), sp.Rational(41, 17)),
       (sp.Rational(5, 4),  sp.Rational(11, 6), sp.Rational(1, 2)),
       (sp.Rational(9, 11), sp.Rational(15, 8), sp.Rational(23, 7))]

def maxabs(M):
    m = sp.Integer(0)
    best = 0.0
    for (a, b, c) in PTS:
        s = M.subs({chi: a, th: b, ph: c})
        for i in range(3):
            for j in range(3):
                val = abs(sp.N(s[i, j], 40))
                if val > best:
                    best = float(val)
    return best

def report(name, val, tol=1e-12):
    ok = val < tol
    print(f"  {name:58s} max|res| = {val:.3e}   {'PASS' if ok else 'FAIL'}")
    return ok

print("test_73  general second-order deformation of S^3: the set is the graph's")
print("=" * 78)
allpass = True

# -------------------------------------------------------- P0: first order --
Dc = covD_lower(c_up)
rhs1 = 2*v_s*g + Dc + Dc.T
allpass &= report("P0  h1 = 2 v g + Dc + Dc^T  (test_60 structure)",
                  maxabs(sp.expand(h1 - rhs1)))

# ------------------------------------------------- P1: structure identity --
dv = grad(v_s)
Db = covD_lower(b_up)
Sq  = sp.Matrix(3, 3, lambda a, b: (dv[a] - c_lo[a])*(dv[b] - c_lo[b]))
# D_a c^e D_b c^f g_ef  (Dc holds the lowered D_a c_b; raise the inner pair)
DcDc = sp.Matrix(3, 3, lambda a, b:
                 sum(Dc[a, i]*ginv[i, j]*Dc[b, j] for i in range(3) for j in range(3)))
rhs2 = (Sq + v_s**2*g + v_s*(Dc + Dc.T) + DcDc + 2*w_s*g + Db + Db.T)
allpass &= report("P1  h2 = structure identity (scalar-sq + conformal + gauge)",
                  maxabs(sp.expand(h2 - rhs2)))

# ------------------------------------------- P2: c = 0 is the radial graph --
X0 = n + eps*(v_s*n) + eps**2*W4                     # c = 0, b kept (relabel)
dX0 = [sp.Matrix([sp.diff(X0[m], q) for m in range(4)]) for q in u]
G0  = sp.Matrix(3, 3, lambda a, b: sp.expand((dX0[a].T*dX0[b])[0, 0]))
h20 = sp.Matrix(3, 3, lambda a, b: G0[a, b].coeff(eps, 2))
Sq0 = sp.Matrix(3, 3, lambda a, b: dv[a]*dv[b])
rhs20 = Sq0 + (v_s**2 + 2*w_s)*g + Db + Db.T
allpass &= report("P2  c=0: h2 = dv⊗dv + (v^2+2w) g + gauge  (graph, 63a form)",
                  maxabs(sp.expand(h20 - rhs20)))

# --------------------------- P3: explicit diffeo absorbs c through O(eps^2) --
# theta = theta' - eps c(theta');  X~(theta') = X(theta(theta'))
sub_back = {chi: chi - eps*c_up[0], th: th - eps*c_up[1], ph: ph - eps*c_up[2]}
Xt = sp.Matrix([sp.series(X[m].subs(sub_back, simultaneous=True), eps, 0, 3
                          ).removeO() for m in range(4)])

A1 = sp.Matrix([sp.expand(Xt[m]).coeff(eps, 1) for m in range(4)])
A2 = sp.Matrix([sp.expand(Xt[m]).coeff(eps, 2) for m in range(4)])

# O(eps): tangential parts vanish; normal part equals v  (v is untouched)
tan1 = maxabs(sp.Matrix(3, 3, lambda a, b: (e[a].T*A1)[0, 0] if b == 0 else 0))
nor1 = maxabs(sp.Matrix(3, 3, lambda a, b: ((n.T*A1)[0, 0] - v_s) if a == b == 0 else 0))
p3a = max(tan1, nor1)
allpass &= report("P3a composed map at O(eps): tangential = 0, normal = v", p3a)

# O(eps^2): read off (w~, b~) and verify the c-free identity for X~ directly
w_t   = (n.T*A2)[0, 0]
bt_lo = [(e[a].T*A2)[0, 0] for a in range(3)]
bt_up = raise_idx(bt_lo)
Dbt   = covD_lower(bt_up)

dXt = [sp.Matrix([sp.diff(Xt[m], q) for m in range(4)]) for q in u]
Gt  = sp.Matrix(3, 3, lambda a, b: sp.expand((dXt[a].T*dXt[b])[0, 0]))
h2t = sp.Matrix(3, 3, lambda a, b: Gt[a, b].coeff(eps, 2))
h1t = sp.Matrix(3, 3, lambda a, b: Gt[a, b].coeff(eps, 1))

rhs2t = Sq0 + (v_s**2 + 2*w_t)*g + Dbt + Dbt.T
resA = maxabs(sp.expand(h1t - 2*v_s*g))            # first order now pure conformal
resB = maxabs(sp.expand(h2t - rhs2t))
allpass &= report("P3b reparametrized: h1 = 2 v g;  h2 = c-free identity (w~, b~)",
                  max(resA, resB))

# ------------------------------------------------------------- P4: control --
kappa = sp.Rational(1, 1000)
p_s, q_s = x1, x2
T = sp.Matrix(3, 3, lambda a, b: grad(p_s)[a]*grad(q_s)[b] + grad(q_s)[a]*grad(p_s)[b])
trT = sum(ginv[i, j]*T[i, j] for i in range(3) for j in range(3))
T = sp.expand(T - sp.Rational(1, 3)*trT*g)                       # tracefree, extraneous
res_doct = sp.expand((h2 + kappa*T) - rhs2)
mismatch = maxabs(sp.expand(res_doct - kappa*T))
size     = maxabs(res_doct)
Tsize    = maxabs(T)
kap_rec  = size / Tsize
okP4 = (mismatch < 1e-12) and (abs(kap_rec - float(kappa)) < 1e-10)
print(f"  P4  control: residual = kappa*T exactly; kappa recovered = "
      f"{kap_rec:.6e}  (true {float(kappa):.1e})           "
      f"{'PASS' if okP4 else 'FAIL'}")
allpass &= okP4

print("=" * 78)
print("VERDICT:", "PASS -- every second-order deformation is, through O(eps^2), a"
      if allpass else "FAIL")
if allpass:
    print("        reparametrization of a radial graph with the same normal scalar;")
    print("        beyond-gauge traceless content = tracefree(dv (x) dv). The")
    print("        achievable set is not widened beyond the graph's.")
