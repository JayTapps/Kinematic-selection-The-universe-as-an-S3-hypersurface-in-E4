# Classification: REPLACED BY test_340_second_order_general_bases.py
# Note: MA_bundle README & TEST_INDEX: superseded by test_340_second_order_general_bases.py (which restores the full r-dependent beta(r), mu(r) double root).
# Its module `lib` was never committed; the helpers are restored inline and its three cases are gated (7 December 2026).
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

"""Concrete test of the predicted drift on a NON-ROUND base.
   prediction:  beta = -Phi A^2 lambda / Phi'   (lambda = 1 here)
   metric: h_rr = 2 A^2 cos(th),  h_rth = beta sin(th),  eps^2 term mu."""
import sympy as sp, time, sys
# The session module `lib` was never committed. Its helpers, as test_100 defines T, TM and mul, with C and CM the
# exact O(eps^2) truncation of a rational function (self-tested below), restored 7 December 2026.
r, th, ph, eps = sp.symbols('r theta phi epsilon', real=True)
X = (r, th, ph)


def T(e):
    e = sp.expand(sp.sympify(e))
    return e.coeff(eps, 0) + e.coeff(eps, 1)*eps + e.coeff(eps, 2)*eps**2


def TM(M): return M.applyfunc(T)


def mul(*Ms):
    o = Ms[0]
    for m in Ms[1:]: o = TM(o*m)
    return o


def C(e):
    """the series of a rational function in eps to O(eps^2), each coefficient cancelled"""
    n, d = sp.fraction(sp.together(sp.sympify(e)))
    d = sp.expand(d); d0, d1, d2 = d.coeff(eps, 0), d.coeff(eps, 1), d.coeff(eps, 2)
    inv = 1/d0 - d1/d0**2*eps + (d1**2/d0**3 - d2/d0**2)*eps**2
    v = T(T(n)*inv)
    return sum(sp.cancel(v.coeff(eps, k))*eps**k for k in range(3))


def CM(M): return M.applyfunc(C)


assert sp.expand(C(1/(1 + eps)) - (1 - eps + eps**2)) == 0, "C: truncation self-test"
A=(1+r**2)/2; Pp=(1-r**2)/2; P=r/2-r**3/6
cprime = sp.cancel(A**2/Pp)                      # c' that produces lapse amplitude 1
beta_pred = sp.cancel(-P*cprime)
mu_pred   = sp.cancel(cprime**2)
CASES = [sys.argv[1]] if len(sys.argv) > 1 else ['pred', 'zero', 'half']
FAILED = []
for case in CASES:
    if   case=='pred': beta, mu, lbl = beta_pred, mu_pred, "beta = PREDICTED"
    elif case=='zero': beta, mu, lbl = sp.Integer(0), mu_pred, "beta = 0 (pure lapse)"
    elif case=='half': beta, mu, lbl = sp.cancel(beta_pred/2), mu_pred, "beta = HALF the prediction"
    print(f"{lbl}"); print(f"   beta_pred = {beta_pred}")
    t0=time.time()
    g=sp.zeros(3,3)
    g[0,0]=T(A**2*(1+2*eps*sp.cos(th)) + eps**2*mu)
    g[0,1]=g[1,0]=T(eps*beta*sp.sin(th))
    g[1,1]=P**2; g[2,2]=P**2*sp.sin(th)**2
    g=TM(g)
    g0=g.applyfunc(lambda e:e.coeff(eps,0)); g1=g.applyfunc(lambda e:e.coeff(eps,1))
    g2=g.applyfunc(lambda e:e.coeff(eps,2)); g0i=g0.inv()
    gi=CM(TM(g0i-eps*mul(g0i,g1,g0i)+eps**2*(mul(g0i,g1,g0i,g1,g0i)-mul(g0i,g2,g0i))))
    Gam=[[[C(sum(gi[i,d]*(sp.diff(g[d,j],X[k])+sp.diff(g[d,k],X[j])
          -sp.diff(g[j,k],X[d])) for d in range(3))/2) for k in range(3)]
          for j in range(3)] for i in range(3)]
    def Ric(b,dd):
        s=0
        for i in range(3):
            s+=sp.diff(Gam[i][b][dd],X[i])-sp.diff(Gam[i][b][i],X[dd])
            for e_ in range(3): s+=T(Gam[i][i][e_]*Gam[e_][b][dd])-T(Gam[i][dd][e_]*Gam[e_][b][i])
        return C(s)
    Rc=sp.Matrix(3,3,lambda i,j:Ric(i,j))
    Rs=C(sum(gi[i,j]*Rc[i,j] for i in range(3) for j in range(3)))
    Mm=CM(TM(-mul(gi,CM(TM(Rc-sp.Rational(1,2)*Rs*g)))))
    print(f"   [M built {time.time()-t0:.0f}s]",flush=True)
    M0=sp.diag(*[sp.cancel(Mm[i,i].coeff(eps,0)) for i in range(3)])
    M1=Mm.applyfunc(lambda e:e.coeff(eps,1)); M2=Mm.applyfunc(lambda e:e.coeff(eps,2))
    M0i=sp.diag(*[sp.cancel(1/M0[i,i]) for i in range(3)])
    Xm=(M0i*M1).applyfunc(sp.cancel); Ym=(M0i*M2).applyfunc(sp.cancel)
    trX=sp.cancel(sum(Xm[i,i] for i in range(3))); trY=sp.cancel(sum(Ym[i,i] for i in range(3)))
    trX2=sp.cancel(sum((Xm*Xm)[i,i] for i in range(3)))
    d0=sp.cancel(M0[0,0]*M0[1,1]*M0[2,2]); d1=sp.cancel(d0*trX)
    d2=sp.cancel(d0*(trY+(trX**2-trX2)/2))
    s0=sp.cancel(48/(-r**8+6*r**4+8*r**2+3) * 12/(3+2*r**2-r**4))
    chk=[abs(complex((s0**2-d0).subs(r,v)))for v in (sp.Rational(1,3),sp.Rational(1,2),sp.Rational(4,5))]
    assert max(chk)<1e-9, f"sqrt(detM0) mismatch {chk}"
    sq=C(s0*(1+sp.Rational(1,2)*(eps*d1+eps**2*d2)/d0-sp.Rational(1,8)*(eps*d1)**2/d0**2))
    Mi=CM(TM(M0i-eps*mul(M0i,M1,M0i)+eps**2*(mul(M0i,M1,M0i,M1,M0i)-mul(M0i,M2,M0i))))
    K=CM(mul(g,TM(sq*Mi)))
    print(f"   [K built {time.time()-t0:.0f}s]",flush=True)
    def cod(i,j,k):
        e=sp.diff(K[j,k],X[i])-sp.diff(K[i,k],X[j])
        for m in range(3): e+=-T(Gam[m][i][k]*K[j,m])+T(Gam[m][j][k]*K[i,m])
        return T(e)
    nm={0:'r',1:'th',2:'ph'}; anynz=False
    for key in [(0,1,0),(0,1,1),(1,2,2)]:
        v=cod(*key); c1=sp.simplify(sp.cancel(v.coeff(eps,1)))
        c2=sp.cancel(v.coeff(eps,2)); c2n=sp.simplify(c2.subs({r:sp.Rational(1,2),th:1}))
        anynz = anynz or c2n!=0
        print(f"   C_{nm[key[0]]}{nm[key[1]]}{nm[key[2]]:3s} O(e)={c1}   O(e^2) at r=1/2,th=1: {sp.N(c2n,8)}")
    print(f"   => O(eps^2) nonzero somewhere: {anynz}    [{time.time()-t0:.0f}s]")
    want_zero = (case == 'pred')
    ok = (not anynz) if want_zero else anynz
    if not ok: FAILED.append(case)
    print(f"[{'PASS' if ok else 'FAIL'}] case {case}: the O(eps^2) Codazzi residual "
          f"{'vanishes (the predicted drift removes the obstruction)' if want_zero else 'is nonzero (control)'}")
sys.exit(1 if FAILED else 0)
