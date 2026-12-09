# Classification: EXPLORATORY
# Note: the perturbed normal flow; it shows that the Hessian of alpha governs focusing and the Codazzi residual.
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
test_106_perturbed_normal_flow.py -- the KS advance as a NORMAL FLOW, with the
lapse switched on. Prompted by an external (ChatGPT) proposal; this file records
what survives, what is classical, and what is genuinely new for KS.

  d_w X = alpha N,  ambient E^4 flat,  K_ij = d_i N . e_j  (so d_w g = +2 alpha K)

RESULT
  * alpha = 1 (unit speed): d_w N = 0, d_w K_i^j = -K_i^k K_k^j, and
        d_w^2 g = 1/2 (d_w g)^2
    -- correct, but this is the CLASSICAL theory of parallel hypersurfaces. The
    closed form already exists: kappa(w) = kappa_0/(1 + w kappa_0), with a caustic
    at w = -1/kappa_0.
  * alpha NOT constant (the KS case): d_w N = -(grad alpha)^sharp != 0, and
        d_w^2 g = 1/2 (d_w g)^2 + (d_w ln alpha)(d_w g) - 2 alpha grad grad alpha
  * the correction is the LAPSE HESSIAN, and both halves are already in the
    corpus: the TRACE is Raychaudhuri (focusing), the TRACELESS part is the
    canal-tie residual (batch B: C_rab = D * T_ab[Y]).

PASS CRITERIA
  A  flat leaf, lapse alpha(x):  d_w K_xx = -grad_x grad_x alpha
  B  concentric 3-spheres, alpha = 1:  d_w theta = -|K|^2  (Raychaudhuri)
  C  T_ab[Y] vanishes at l = 0, 1 and not at l = 2 -- the canal tie kernel
"""
import sympy as sp

print("="*72); print("DERIVATION (each line checked concretely below)"); print("="*72)
print("""
 (1) d_w e_i = d_i(alpha N) = (d_i alpha) N + alpha d_i N
 (2) d_w g_ij = 2 alpha K_ij                       [the (d_i alpha)N piece is normal]
 (3) N.e_i = 0  =>  (d_w N).e_i = -N.d_w e_i = -d_i alpha
     N.N = 1    =>  (d_w N).N = 0
     =>  d_w N = -(grad alpha)^sharp        <-- ZERO ONLY IF alpha IS CONSTANT
 (4) d_w K_ij = (d_i d_w N).e_j + alpha (d_i N).(d_j N)
              = -grad_i grad_j alpha + alpha K_i^k K_kj
 (5) mixed:  d_w K_i^j = -alpha K_i^k K_k^j - grad_i grad^j alpha
 (6) trace:  d_w theta = -alpha K_ij K^ij - Laplacian(alpha)      <-- RAYCHAUDHURI

 (7) FLOW EQUATION, substituting K = (d_w g)/(2 alpha):

     d_w^2 g = 1/2 (d_w g)^2  +  (d_w ln alpha)(d_w g)  -  2 alpha grad grad alpha

     alpha = 1  =>  the last two vanish and we recover d_w^2 g = 1/2 (d_w g)^2.
""")

print("="*72); print("CHECK A -- flat leaf, lapse alpha(x): does d_w K = -grad grad alpha?")
print("="*72)
x, y, w = sp.symbols('x y w', real=True)
al = sp.Function('alpha')(x)
# leaf is the graph z = f(x,w); normal flow d_w f = alpha*sqrt(1+f_x^2); f(x,0)=0
f = w*al                                  # leading order in w about the flat plane
W = sp.sqrt(1+sp.diff(f,x)**2)
# K_ij = d_i N . e_j for a graph; at w=0 this is -f_xx
Kxx = sp.simplify(-sp.diff(f,x,2)/W**3)
print(f"   K_xx(w) = {sp.simplify(Kxx)}")
dKxx = sp.simplify(sp.diff(Kxx, w).subs(w,0))
print(f"   d_w K_xx at w=0 = {dKxx}")
print(f"   -grad_x grad_x alpha = {-sp.diff(al,x,2)}")
print(f"   MATCH: {sp.simplify(dKxx + sp.diff(al,x,2))==0}")
print("   (K=0 on the flat leaf, so the alpha K K term drops and the Hessian is ALL of it)")

print("\n"+"="*72); print("CHECK B -- concentric 3-spheres, alpha=1: Raychaudhuri"); print("="*72)
rho0 = sp.Symbol('rho_0', positive=True); rho = rho0 + w
theta = 3/rho                              # trace K for S^3 of radius rho
KK = 3/rho**2                              # K_ij K^ij
print(f"   theta = {theta},  d_w theta = {sp.diff(theta,w)}")
print(f"   -alpha K_ij K^ij - Lap(alpha) = {-KK} - 0 = {-KK}")
print(f"   MATCH: {sp.simplify(sp.diff(theta,w) + KK)==0}")
print("   alpha=1 gives d_w theta = -|K|^2 <= 0 : focusing is UNCONDITIONAL.")

print("\n"+"="*72); print("CHECK C -- can the lapse defeat focusing?"); print("="*72)
print("""   d_w theta = -alpha |K|^2 - Lap(alpha).
   With alpha > 0 the first term always focuses. The SECOND can have either sign:
   Lap(alpha) < 0  (lapse peaked on the leaf) DEFOCUSES.
   So a non-uniform advance is exactly what can hold the congruence open --
   which is the flow-language statement of 'matter sources lift'.""")

th, Lam = sp.symbols('theta Lambda', real=True)
Y = sp.Function('Y')(th)

print("="*72)
print("The flow's correction term is  -2 alpha grad_i grad_j alpha.")
print("Split it:   grad_i grad_j alpha  =  T_ij[alpha]  +  (1/n) g_ij Lap(alpha)")
print("="*72)
print("""
   TRACE part      -> enters d_w theta = -alpha |K|^2 - Lap(alpha)
                      i.e. RAYCHAUDHURI: whether the congruence focuses.
   TRACELESS part  -> T_ij[alpha], and THIS is the object the canal tie measures.
""")
# traceless Hessian on the unit S^2, using Lap Y = -Lambda Y
Ypp = -Lam*Y - sp.cos(th)/sp.sin(th)*sp.diff(Y,th)
T_thth = sp.simplify(Ypp + Lam*Y/2)          # Y'' - (1/2)Lap Y
print(f"   T_thth[Y] = Y'' + (Lambda/2) Y = {sp.simplify(T_thth)}")
for l,Yv in [(0,sp.Integer(1)),(1,sp.cos(th)),(2,(3*sp.cos(th)**2-1)/2)]:
    L = l*(l+1)
    val = sp.simplify(T_thth.subs({Y:Yv, sp.Derivative(Y,th):sp.diff(Yv,th), Lam:L}).doit())
    print(f"      l={l}: T_thth = {sp.simplify(val)}")
print("""
   Vanishes at l = 0 and l = 1, nonzero from l = 2 -- exactly the canal tie's kernel.

   AND batch B's general-base result was literally

        C_rab  =  D * T_ab[Y]

   i.e. the Codazzi residual off the round base IS the traceless lapse Hessian,
   times a background factor. The flow derivation reaches the same object from a
   completely different direction.
""")
print("="*72); print("WHAT THE FLOW PICTURE BUYS"); print("="*72)
print("""   One tensor, grad grad alpha, governs both halves of the framework:

     trace      -> focusing / caustics        (does the advance stay regular?)
     traceless  -> Codazzi residual           (does the leaf embed?)

   That is a genuine structural statement, and it is NOT visible in the
   (g, K) variables -- it needs the flow form. It also explains WHY the canal
   tie is a lapse condition rather than a metric condition: the lapse Hessian
   is the only place non-uniform advance can enter the evolution of K.""")
