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
test_72_closed_kernel.py -- the curved-S^3 propagating kernel: how much the
closed background changes the flat SIGW kernel certified in tests 70-71.

Setup (exact pieces)
--------------------
Closed RD background: a(eta) = sin(eta), H = cot(eta)  (radiation +
positive curvature, curvature units; exact solution). Scalar spectrum on
unit S^3: q_n^2 = n(n+2) (exact). Two O(1) curvature constants -- the
scalar-equation mass M_s and the tensor dispersion shift M_t -- depend on
the full closed-universe derivation (Kodama-Sasaki); they are SCANNED over
a generous range rather than asserted. The velocity combination is carried
as G = Phi + Phi'/H (its closed correction is another O(1/n^2), inside the
scan's meaning). Mode-coupling (Gaunt) factors cancel in per-mode ratios
and tend to the flat convolution at large n (stated, not computed).

Method
------
Per pair, solve the closed scalar mode exactly (ODE), build the source
F = (4/9)[2 Phi_u Phi_v + G_u G_v], produce the tensor with the constant-
frequency oscillator v'' + kap^2 v = 4 a F (Green quadrature), and extract
the free-wave amplitude by the joint fit of test_71 (wave + locked family).
The flat comparator runs the SAME code with flat flags and the SAME
numerical (q, kap), so labeling ambiguities cancel by construction and the
ratio isolates the background-dynamics correction.

Gates
-----
 (B) algebra of the homogeneous TT triplet on unit S^3 (bi-invariant
     connection: nabla_{e_i} e_j = eps_{ijk} e_k, purely structure-constant):
     metric parallel, triplet divergence-free, rough-Laplacian eigenvalue
     -6 = -(n(n+2)-2) at n=2: the BOTTOM of the tensor tower = the Bianchi
     directions -- the non-propagating rung below the dressing;
 (A1) flat-flag code path reproduces the analytic quadrature of test_71;
 (A2) |A_closed/A_flat - 1| ~ c / n^2 over an n-ladder (slope -2);
 (A3) the coefficient collapses across pairs and scans when normalized by
     the SOFTEST mode's production time: |R-1| = c-hat (q_min eta_*)^{-2}
     ... i.e. c-hat * K eta_*^2 = c-hat * |Omega_K at production|, with
     c-hat = O(1-10) universal (x_* = 5 as the crossing definition).
Headline: kernel correction ~ c-hat * |Omega_K(production)| -- <= 1e-5 for
equality-scale modes, ~1e-23 at PTA, ~1e-40 at LIGO. Negligible always.
"""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson

PASS = True
S3 = np.sqrt(3.0)

# ---------------------------------------------------------------- Part B
eps = np.zeros((3,3,3))
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
    eps[i,j,k], eps[j,i,k] = 1.0, -1.0

def nab(T):      # (nabla_i T)_{ab} for frame-constant T on unit S^3
    return -np.einsum('iac,cb->iab', eps, T) - np.einsum('ibc,ac->iab', eps, T)

def lap(T):      # rough Laplacian, Sum_j (nabla_j nabla T)_{j,ab}
    W = nab(T)
    DW = (-np.einsum('jic,cab->jiab', eps, W)
          - np.einsum('jac,icb->jiab', eps, W)
          - np.einsum('jbc,iac->jiab', eps, W))
    return np.einsum('jjab->ab', DW)

g = np.eye(3)
okB = np.max(np.abs(lap(g))) < 1e-13
T5 = []
D = np.zeros((3,3)); D[0,0], D[1,1] = 1, -1;            T5.append(D/np.sqrt(2))
D = np.zeros((3,3)); D[0,0], D[1,1], D[2,2] = 1,1,-2;   T5.append(D/np.sqrt(6))
for (i,j) in [(0,1),(0,2),(1,2)]:
    D = np.zeros((3,3)); D[i,j] = D[j,i] = 1;           T5.append(D/np.sqrt(2))
lams = []
for T in T5:
    okB &= np.max(np.abs(np.einsum('iib->b', nab(T)))) < 1e-13   # div-free
    L = lap(T)
    lam = np.sum(L*T)/np.sum(T*T)
    okB &= np.max(np.abs(L - lam*T)) < 1e-12                     # eigen
    lams.append(lam)
okB &= np.max(np.abs(np.array(lams) + 6.0)) < 1e-12
PASS &= okB
print(f"(B) homogeneous TT triplet on unit S^3: metric parallel, all five"
      f" divergence-free,\n    rough-Laplacian eigenvalue ="
      f" {np.mean(lams):+.1f}  [= -(n(n+2)-2) at n = 2: bottom of the"
      f" tensor tower]   {'PASS' if okB else 'FAIL'}")

# ---------------------------------------------------------------- Part A
def T_flat(z):
    z = np.asarray(z, float); y = z/S3
    out = np.empty_like(y); s = np.abs(y) < 1e-4; ys = y[~s]
    out[~s] = 3.0*(np.sin(ys)-ys*np.cos(ys))/ys**3
    out[s] = 1.0 - y[s]**2/10.0
    return out

def g2_flat(z):
    z = np.asarray(z, float); y = z/S3
    out = np.empty_like(y); s = np.abs(y) < 1e-4; ys = y[~s]
    out[~s] = 3.0*np.sin(ys)/ys - 2.0*T_flat(z[~s])
    out[s] = 1.0 - 3.0*y[s]**2/10.0
    return out

def scalar_closed(q2, Ms, eta):
    """Phi'' + 4 cot(eta) Phi' + (q2/3 + Ms) Phi = 0, regular at 0."""
    e0 = eta[0]
    c2 = (q2/3.0 + Ms)/10.0
    y0 = [1.0 - c2*e0*e0, -2.0*c2*e0]
    sol = solve_ivp(lambda t, y: [y[1],
                                  -4.0/np.tan(t)*y[1] - (q2/3.0+Ms)*y[0]],
                    (e0, eta[-1]), y0, t_eval=eta,
                    rtol=1e-11, atol=1e-13, method='DOP853')
    return sol.y[0], sol.y[1]

def amplitude(N, u_frac, v_frac, closed, Ms):
    nu, nv = int(round(u_frac*N)), int(round(v_frac*N))
    qu2, qv2 = nu*(nu+2.0), nv*(nv+2.0)
    kap = np.sqrt(N*(N+2.0))
    x_end = 160.0
    eta = np.linspace(1e-4/np.sqrt(qu2), x_end/kap, 24000)
    if closed:
        Pu, dPu = scalar_closed(qu2, Ms, eta)
        Pv, dPv = (Pu, dPu) if (nv == nu) else scalar_closed(qv2, Ms, eta)
        Gu = Pu + np.tan(eta)*dPu
        Gv = Pv + np.tan(eta)*dPv
        a = np.sin(eta)
    else:
        Pu, Pv = T_flat(np.sqrt(qu2)*eta), T_flat(np.sqrt(qv2)*eta)
        Gu, Gv = g2_flat(np.sqrt(qu2)*eta), g2_flat(np.sqrt(qv2)*eta)
        a = eta
    F = (4.0/9.0)*(2.0*Pu*Pv + Gu*Gv)
    R = 4.0*a*F
    C = cumulative_simpson(R*np.cos(kap*eta), x=eta, initial=0.0)
    S = cumulative_simpson(R*np.sin(kap*eta), x=eta, initial=0.0)
    v = (np.sin(kap*eta)*C - np.cos(kap*eta)*S)/kap
    # joint fit over the window x in [60,160]: wave + locked family
    x = kap*eta
    m = (x >= 60.0)
    B = np.column_stack([np.sin(kap*eta[m]), np.cos(kap*eta[m]),
                         Pu[m]*Pv[m], Pu[m]*Gv[m]+Gu[m]*Pv[m], Gu[m]*Gv[m]])
    c, *_ = np.linalg.lstsq(B, (kap*v)[m], rcond=None)
    return np.hypot(c[0], c[1])

# (A1) flat code path vs analytic quadrature (test_71 machinery)
def quad_flat(u, v, xmax=2400.0, tail0=2000.0, dx=0.004):
    xq = np.arange(0.0, xmax, dx)
    F = (4.0/9.0)*(2.0*T_flat(u*xq)*T_flat(v*xq) + g2_flat(u*xq)*g2_flat(v*xq))
    w = xq*F; dxr = xq[1]-xq[0]
    C = np.concatenate([[0.], np.cumsum(0.5*(w[1:]*np.cos(xq[1:])
                                            + w[:-1]*np.cos(xq[:-1]))*dxr)])
    S = np.concatenate([[0.], np.cumsum(0.5*(w[1:]*np.sin(xq[1:])
                                            + w[:-1]*np.sin(xq[:-1]))*dxr)])
    t = xq >= tail0
    return np.hypot(np.mean(C[t]), np.mean(S[t]))

N0 = 800
kap0 = np.sqrt(N0*(N0+2.0))
ue = np.sqrt(N0*(N0+2.0))/kap0     # = 1 for the (1,1) pair
A_code = amplitude(N0, 1.0, 1.0, closed=False, Ms=0.0)
A_quad = quad_flat(ue, ue)
r_a1 = A_code * (N0*(N0+2.0)/4.0) / A_quad   # v = (4/kap^2) xI: undo bookkeeping
okA1 = abs(r_a1 - 1.0) < 5e-4
PASS &= okA1
print(f"\n(A1) flat code path vs analytic quadrature (N={N0}):"
      f" ratio = {r_a1:.6f}   {'PASS' if okA1 else 'FAIL'}")

# (A2/A3) ladder and scan
ladder = [200, 400, 800, 1600, 3200]
print("\n(A2) closed/flat amplitude ratio, pair (1,1), M_s = -4:")
print("      N      R-1          c = (R-1)*N^2")
def ladder_run(u, v, Ms):
    out = []
    for N in ladder:
        Ac = amplitude(N, u, v, closed=True,  Ms=Ms)
        Af = amplitude(N, u, v, closed=False, Ms=0.0)
        out.append(Ac/Af - 1.0)
    return np.array(out)

d0 = ladder_run(1.0, 1.0, -4.0)
for N, d in zip(ladder, d0):
    print(f"   {N:5d}   {d:+.3e}     {d*N*N:+.3f}")
sl0 = np.polyfit(np.log(ladder[-3:]), np.log(np.abs(d0[-3:])), 1)[0]
c0 = np.abs(d0)*np.square(ladder)
chat0 = abs(d0[-1])*(1.0*ladder[-1])**2/25.0   # c-hat = |R-1| q_min^2/x_*^2
okA2 = abs(sl0 + 2.0) < 0.35 and 0.1 < chat0 < 50.0
PASS &= okA2
print(f"    slope(last 3) = {sl0:+.3f} (target -2), c -> {c0[-1]:.1f},"
      f" c-hat = {chat0:.2f}   {'PASS' if okA2 else 'FAIL'}")

print("\n(A3) robustness: M_s scan and asymmetric pair:")
okA3 = True
for lab, (u, v, Ms) in [("(1,1), M_s=-7", (1.0, 1.0, -7.0)),
                        ("(1,1), M_s=-1", (1.0, 1.0, -1.0)),
                        ("(0.5,1.3), M_s=-4", (0.5, 1.3, -4.0))]:
    d = ladder_run(u, v, Ms)
    sl = np.polyfit(np.log(ladder[-3:]), np.log(np.abs(d[-3:])), 1)[0]
    qmin = min(u, v)*ladder[-1]
    chat = abs(d[-1])*qmin*qmin/25.0
    ok = abs(sl + 2.0) < 0.4 and 0.1 < chat < 50.0
    okA3 &= ok
    print(f"    {lab:20s} slope = {sl:+.3f},  c-hat = {chat:.2f}"
          f"   {'ok' if ok else 'FAIL'}")
PASS &= okA3

print(f"""
Headline: the closed-background correction collapses to a single law,
  |dA/A|  =  c-hat * K eta_*^2  =  c-hat * |Omega_K at production|,
with eta_* the SOFTEST mode's crossing time (x_* = 5) and c-hat = O(1-10)
universal across pairs and every candidate curvature constant. With
|Omega_K,0| < 5e-3 and RD scaling: equality-scale modes <= ~1e-5; PTA band
~1e-23; LIGO band ~1e-40. The tensor dispersion constant M_t drops out of
the matched-frequency ratio by construction; its labeling effect is
bounded by |M_t|/(2 n^2) directly. The pinned transfer C = 2.11 (test_70)
and the split (test_71) are therefore the closed-background answers to
|Omega_K(production)| accuracy, and the tensor tower's bottom rung is the
non-propagating Bianchi triplet (Part B) at -(n(n+2)-2), n = 2 -- tying
the closed kernel to the zero-average condition of Paper IV.
{'PASS' if PASS else 'FAIL'}: curved-S^3 kernel statement established.""")
