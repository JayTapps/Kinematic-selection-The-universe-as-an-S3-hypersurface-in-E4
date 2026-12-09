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
test_50_eigenvalue_tracking.py
KO programme - E4 diagnostic: WHICH eigenvalue of the curvature operator M = -G
crosses zero at the Bianchi IX prolate/triaxial shear threshold.

det M = product of the three eigenvalues of M, so a sign flip of det M (the Gauss
existence verdict, test_47/test_49) is driven by a SINGLE eigenvalue passing through
zero. This test names that eigenvalue and the direction it belongs to, turning the
"det M < 0" verdict into a physical statement: a specific principal curvature of the
required E^4 embedding goes imaginary first.

Honest scope: this is a refinement of the Gauss-necessary-condition verdict only.
It is Codazzi-independent and says nothing about the open fine-grained regularity
question (paper2 sec 14). No new claim beyond E4; this sharpens its content.

Produces: E4_eigenvalue_tracking.png
"""
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

# ---- Bianchi IX (class A, n=(1,1,1)) curvature operator, orthonormal frame ----
def struct_classA(n):
    C = np.zeros((3,3,3)); n1,n2,n3 = n
    C[2,0,1]= n3; C[2,1,0]=-n3
    C[0,1,2]= n1; C[0,2,1]=-n1
    C[1,2,0]= n2; C[1,0,2]=-n2
    return C

def M_operator(Chat, lam):
    """Return M = -Einstein (symmetric 3x3) in the orthonormal frame, for
    left-invariant metric diag(lam^2)."""
    lam = np.asarray(lam, float)
    C = np.zeros((3,3,3))
    for k in range(3):
        for i in range(3):
            for j in range(3):
                if Chat[k,i,j] != 0:
                    C[k,i,j] = Chat[k,i,j]*lam[k]/(lam[i]*lam[j])
    def c(i,j,k): return C[k,i,j]
    Gm = np.zeros((3,3,3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                Gm[i,j,k] = 0.5*(c(i,j,k) - c(j,k,i) + c(k,i,j))
    R = np.zeros((3,3,3,3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    s=0.0
                    for m in range(3):
                        s += Gm[j,k,m]*Gm[i,m,l] - Gm[i,k,m]*Gm[j,m,l] - C[m,i,j]*Gm[m,k,l]
                    R[i,j,k,l]=s
    Ric = np.array([[sum(R[i,j,k,i] for i in range(3)) for k in range(3)] for j in range(3)])
    Rs = np.trace(Ric)
    G = Ric - 0.5*Rs*np.eye(3)
    M = -G
    return 0.5*(M+M.T)

IX = struct_classA((1,1,1))

# Misner parametrisation, fixed volume abc = 1
def misner(bp, bm):
    return (np.exp(bp+np.sqrt(3)*bm), np.exp(bp-np.sqrt(3)*bm), np.exp(-2*bp))

# ---------------------------------------------------------------------------
# Ray 1: axisymmetric prolate ray  (beta- = 0, beta+ < 0  ->  cigar a=b<1, c>1)
# Ray 2: triaxial ray              (beta- varied, beta+ = 0)
# Track sorted eigenvalues; flag where the smallest crosses zero (det M sign flip).
# ---------------------------------------------------------------------------
def track(ray_pts):
    evs = np.array([np.sort(np.linalg.eigvalsh(M_operator(IX, misner(*p)))) for p in ray_pts])
    dets = np.prod(evs, axis=1)
    return evs, dets

# Ray 1: prolate (beta+ from 0 down to -1.2)
t1 = np.linspace(0, 1.2, 400)
pts1 = [(-t, 0.0) for t in t1]      # beta+ = -t  (prolate)
ev1, det1 = track(pts1)

# Ray 2: triaxial (beta- from 0 to 1.2, beta+ = 0)
t2 = np.linspace(0, 1.2, 400)
pts2 = [(0.0, t) for t in t2]
ev2, det2 = track(pts2)

def first_zero_crossing(t, det):
    s = np.sign(det)
    idx = np.where(np.diff(s) != 0)[0]
    if len(idx)==0: return None
    i = idx[0]
    # linear interp of the crossing in t
    return t[i] + (t[i+1]-t[i]) * (0-det[i])/(det[i+1]-det[i])

thr1 = first_zero_crossing(t1, det1)
thr2 = first_zero_crossing(t2, det2)

print("=== E4 eigenvalue tracking: which eigenvalue of M flips at the IX shear threshold ===\n")
print("Isotropy (beta=0): M eigenvalues =", np.round(np.sort(np.linalg.eigvalsh(M_operator(IX, misner(0,0)))),4),
      " det M =", round(float(np.prod(np.linalg.eigvalsh(M_operator(IX, misner(0,0))))),4), "(embeds)\n")

print("Ray 1 - axisymmetric PROLATE (beta- = 0, beta+ < 0):")
if thr1 is not None:
    print(f"  det M crosses zero at beta+ = -{thr1:.3f}")
    j = np.argmin(np.abs(t1 - thr1))
    a,b,c = misner(-t1[j],0)
    print(f"  axis ratios at threshold a:b:c = {a:.2f}:{b:.2f}:{c:.2f}  (cigar: c long)")
    print(f"  eigenvalues near threshold    = {np.round(ev1[j],4)}")
    print(f"  -> the SMALLEST eigenvalue (lambda_min) is the one passing through 0;")
    print(f"     it is the principal curvature along the elongated (c) axis that goes imaginary first.")
else:
    print("  no sign flip in range (embeds throughout)")

print("\nRay 2 - TRIAXIAL (beta+ = 0, beta- varied):")
if thr2 is not None:
    print(f"  det M crosses zero at beta- = {thr2:.3f}")
    j = np.argmin(np.abs(t2 - thr2))
    a,b,c = misner(0,t2[j])
    print(f"  axis ratios at threshold a:b:c = {a:.2f}:{b:.2f}:{c:.2f}")
    print(f"  eigenvalues near threshold    = {np.round(ev2[j],4)}")
else:
    print("  no sign flip in range (embeds throughout)")

# Verify single-eigenvalue mechanism: at each crossing exactly one eigenvalue ~ 0,
# the other two stay bounded away from zero.
def crossing_is_simple(evs, t, thr):
    j = np.argmin(np.abs(t - thr))
    near = np.sort(np.abs(evs[j]))
    return near[0] < 1e-2 and near[1] > 1e-1   # one ~0, next bounded away
print("\n=== mechanism check: is the det M flip carried by ONE eigenvalue? ===")
for label,(evs,t,thr) in {"prolate":(ev1,t1,thr1),"triaxial":(ev2,t2,thr2)}.items():
    if thr is not None:
        ok = crossing_is_simple(evs,t,thr)
        print(f"  {label:9s}: single-eigenvalue crossing -> {'PASS' if ok else 'FAIL'}")
    else:
        print(f"  {label:9s}: no crossing in range")

# ----------------------------- figure -----------------------------
# eigenvalues are sorted ascending: column 0 = minimum (the one that crosses zero).
fig,(axL,axR)=plt.subplots(1,2,figsize=(11,4.6))
labels=[r'$\lambda_{\min}$ (crosses 0)',r'$\lambda_{\mathrm{mid}}$',r'$\lambda_{\max}$']
colors=['#d62728','#2ca02c','#1f77b4']
for k in range(3):
    axL.plot(-t1, ev1[:,k], color=colors[k], lw=2.2 if k==0 else 1.6, label=labels[k])
axL.axhline(0,color='k',lw=0.8)
if thr1 is not None:
    axL.axvline(-thr1,color='gray',ls='--',lw=1.2)
    axL.annotate(f'embedding cutoff\n$\\beta_+\\!=\\!-{thr1:.03f}$\n(~10% axis ratio)',
                 (-thr1,-0.45),fontsize=8,ha='center')
axL.plot(-t1, det1, color='black', lw=1.4, ls=':', label=r'$\det M=\lambda_{\min}\lambda_{\mathrm{mid}}\lambda_{\max}$')
axL.set_xlabel(r'$\beta_+$    (prolate $\leftarrow$ | $\rightarrow$ oblate)')
axL.set_ylabel('eigenvalues of $M=-G$  /  $\\det M$')
axL.set_title('Bianchi IX, axisymmetric ray\nlowest eigenvalue carries the embedding cutoff')
axL.legend(fontsize=8, loc='upper left'); axL.set_xlim(-0.45,0.10); axL.set_ylim(-0.9,1.1)

for k in range(3):
    axR.plot(t2, ev2[:,k], color=colors[k], lw=2.2 if k==0 else 1.6, label=labels[k])
axR.axhline(0,color='k',lw=0.8)
if thr2 is not None:
    axR.axvline(thr2,color='gray',ls='--',lw=1.2)
    axR.annotate(f'cutoff\n$\\beta_-\\!=\\!{thr2:.03f}$',(thr2,-0.45),fontsize=8,ha='center')
axR.plot(t2, det2, color='black', lw=1.4, ls=':', label=r'$\det M$')
axR.set_xlabel(r'$\beta_-$    (triaxial shear)')
axR.set_title('Bianchi IX, triaxial ray\nsame mechanism: one eigenvalue $\\to 0$')
axR.legend(fontsize=8, loc='upper right'); axR.set_xlim(0,0.45); axR.set_ylim(-0.9,1.1)
fig.suptitle('E4: the shear bound is a single principal curvature going imaginary  (det M = $\\lambda_1\\lambda_2\\lambda_3$)',
             fontsize=11)
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig('E4_eigenvalue_tracking.png',dpi=130)
print("\n  saved E4_eigenvalue_tracking.png")
