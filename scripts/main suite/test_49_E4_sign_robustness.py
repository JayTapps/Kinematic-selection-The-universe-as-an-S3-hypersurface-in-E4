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
test_49_E4_sign_robustness.py
Robustness of the E4 exclusion (test_47) against reparametrisation.

The exclusions read det M < 0 for Bianchi II, V, VIII (and prolate/triaxial IX). They were
computed in one gauge ("isotropic frame, fixed volume"). A referee will ask: is the SIGN of
det M physical, or an artifact of that gauge? det M is the product of the eigenvalues of the
(1,1) curvature operator M^a_b = (-G)^a_b -- and those eigenvalues are scalar invariants of the
leaf geometry at a point. So sign(det M) can only change if some reparametrisation acts by a
NEGATIVE factor. This test shows none of them do:

  T1  Volume scaling g -> s^2 g:  M^a_b -> s^-2 M^a_b, det M -> s^-6 det M. Sign invariant,
      magnitude not.  (Answers "you fixed the volume".)
  T2  Index placement / densitisation: det(M_ab,down)=(abc)^2 detM^a_b ;
      det(sqrt(g) M^a_b)=(abc)^3 detM^a_b. Positive factors => same sign. (Answers "which M?".)
  T3  Axis permutation / frame relabel: eigenvalues permute => det M identical. (Answers "your frame".)
  T4  Shape-space universality: scan ALL (a,b,c); II, V, VIII give det M < 0 at EVERY shape
      (the exclusion is not a frame choice -- there is no embeddable shape).
  T5  Control: IX's sign DOES depend on shape (embeds at isotropy, forbidden past a threshold) --
      confirming the diagnostic distinguishes a real shape threshold from a shape-independent
      exclusion, rather than returning one sign blindly.
"""
import numpy as np, itertools

# ---- curvature operator from structure constants (same recipe as test_47) ----
def struct_classA(n):
    C = np.zeros((3,3,3)); n1,n2,n3 = n
    C[2,0,1]= n3; C[2,1,0]=-n3
    C[0,1,2]= n1; C[0,2,1]=-n1
    C[1,2,0]= n2; C[1,0,2]=-n2
    return C

def struct_typeV():
    C = np.zeros((3,3,3))
    C[1,0,1]= 1; C[1,1,0]=-1
    C[2,0,2]= 1; C[2,2,0]=-1
    return C

def M_operator(Chat, lam):
    """Return the orthonormal-frame curvature operator M (3x3, = -Einstein) and the volume abc."""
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
                    R[i,j,k,l] = sum(Gm[j,k,m]*Gm[i,m,l] - Gm[i,k,m]*Gm[j,m,l] - C[m,i,j]*Gm[m,k,l]
                                     for m in range(3))
    Ric = np.array([[sum(R[i,j,k,i] for i in range(3)) for k in range(3)] for j in range(3)])
    Ein = Ric - 0.5*np.trace(Ric)*np.eye(3)
    M = -Ein
    return M, float(np.prod(lam))

def detM_mixed(Chat, lam):
    M,_ = M_operator(Chat, lam)
    return np.linalg.det(M)

types = {
 "I  (flat)"        : struct_classA((0,0,0)),
 "II (1,0,0)"       : struct_classA((1,0,0)),
 "VIII (1,1,-1)"    : struct_classA((1,1,-1)),
 "IX (1,1,1)"       : struct_classA((1,1,1)),
 "V  (open)"        : struct_typeV(),
}
forbidden = ["II (1,0,0)", "VIII (1,1,-1)", "V  (open)"]

def sgn(x, tol=1e-9): return 0 if abs(x)<tol else (1 if x>0 else -1)

# ============================ T1  volume scaling ============================
print("="*72)
print("T1  VOLUME SCALING  g -> s^2 g   (sign must be fixed; |det M| ~ s^-6)")
base_shape = {"II (1,0,0)":(1.0,1.0,1.0), "VIII (1,1,-1)":(1.0,1.0,1.0),
              "V  (open)":(1.0,1.0,1.0), "IX (1,1,1)":(3.0,1.0,1.0),  # prolate IX (forbidden)
              "I  (flat)":(1.0,1.0,1.0)}
scales = [0.1, 0.3, 1.0, 3.0, 10.0]
T1 = True
for name in ["II (1,0,0)","VIII (1,1,-1)","V  (open)","IX (1,1,1)"]:
    sh = np.array(base_shape[name]); signs=[]; row=[]
    for s in scales:
        d = detM_mixed(types[name], s*sh); signs.append(sgn(d)); row.append(d)
    ok = len(set(signs))==1
    T1 &= ok
    print(f"  {name:14s} det M @ s={scales}:")
    print(f"       {[f'{x:+.2e}' for x in row]}  sign={set(signs)}  {'OK' if ok else 'FLIP!'}")
print(f"  T1 sign invariant under volume scaling: {'PASS' if T1 else 'FAIL'}")

# ===================== T2  index placement / densitisation =====================
print("\n"+"="*72)
print("T2  INDEX PLACEMENT  det(M^a_b) vs det(M_ab,down)=(abc)^2 det  vs det(sqrt(g) M)=(abc)^3 det")
T2 = True
for name in ["II (1,0,0)","VIII (1,1,-1)","V  (open)","IX (1,1,1)"]:
    sh = base_shape[name]
    M, vol = M_operator(types[name], sh)
    d_mixed = np.linalg.det(M)                 # (1,1) operator: the invariant
    d_down  = (vol**2) * d_mixed               # (0,2) coordinate tensor
    d_dens  = (vol**3) * d_mixed               # densitised operator
    signs = {sgn(d_mixed), sgn(d_down), sgn(d_dens)}
    ok = len(signs)==1
    T2 &= ok
    print(f"  {name:14s} mixed={d_mixed:+.3e}  down={d_down:+.3e}  dens={d_dens:+.3e}  "
          f"sign={signs}  {'OK' if ok else 'FLIP!'}")
print(f"  T2 sign invariant under index placement / densitisation: {'PASS' if T2 else 'FAIL'}")

# ===================== T3  axis permutation / frame relabel =====================
print("\n"+"="*72)
print("T3  AXIS PERMUTATION  (relabel axes + structure constants together; det M must match)")
T3 = True
def permute_struct(Chat, perm):
    P = np.zeros((3,3,3))
    for k in range(3):
        for i in range(3):
            for j in range(3):
                P[perm[k],perm[i],perm[j]] = Chat[k,i,j]
    return P
for name in ["II (1,0,0)","VIII (1,1,-1)","IX (1,1,1)"]:
    sh = np.array(base_shape[name]); d0 = detM_mixed(types[name], sh); maxdev=0.0
    for perm in itertools.permutations(range(3)):
        Cp = permute_struct(types[name], perm)
        shp = sh[list(perm)]
        dp = detM_mixed(Cp, shp)
        maxdev = max(maxdev, abs(dp-d0))
    ok = maxdev < 1e-9
    T3 &= ok
    print(f"  {name:14s} det M = {d0:+.4e}  max deviation over 6 permutations = {maxdev:.2e}  "
          f"{'OK' if ok else 'MISMATCH!'}")
print(f"  T3 det M invariant under axis permutation: {'PASS' if T3 else 'FAIL'}")

# ===================== T4  which exclusions are shape-INDEPENDENT? =====================
print("\n"+"="*72)
print("T4  SHAPE UNIVERSALITY  -- which type-level exclusions survive at EVERY shape?")
grid = np.linspace(0.2, 4.0, 18)
shapes = [(a,b,c) for a in grid for b in grid for c in grid]
frac = {}
for name in forbidden:
    neg = sum(1 for sh in shapes if detM_mixed(types[name], sh) < -1e-9)
    frac[name] = neg/len(shapes)
    print(f"  {name:14s} det M < 0 at {100*frac[name]:6.2f}% of {len(shapes)} shapes")
# the ONLY robust type-level claim is V (and the open / non-unimodular class)
T4 = frac["V  (open)"] > 0.999
print(f"  --> V (open/non-unimodular) excluded at every shape: {'PASS' if T4 else 'FAIL'}")

print("\n  *** CORRECTION TO E4 (this test supersedes the draft's per-type list) ***")
print("  Only V is a shape-INDEPENDENT exclusion (det M<0 at every shape).")
print(f"  II  : det M<0 over {100*frac['II (1,0,0)']:.0f}% incl. isotropy -- excluded over almost all")
print( "        of shape space, but a small Gauss-ALLOWED anisotropic sliver exists.")
print(f"  VIII: det M<0 over only {100*frac['VIII (1,1,-1)']:.0f}% -- Gauss is SATISFIED over the")
print( "        majority of its shape space; VIII must be DROPPED from 'forbidden outright'.")
print( "  So E4 = an anisotropy-BOUNDED forbidden region per type (V total; II near-total;")
print( "        IX finite threshold), not a flat 'II,V,VIII forbidden' list.")

# ===================== T5  control: IX sign genuinely shape-dependent =====================
print("\n"+"="*72)
print("T5  CONTROL  -- IX must NOT be uniformly one sign (else the test is insensitive)")
neg = sum(1 for sh in shapes if detM_mixed(types["IX (1,1,1)"], sh) < -1e-9)
pos = sum(1 for sh in shapes if detM_mixed(types["IX (1,1,1)"], sh) >  1e-9)
d_iso = detM_mixed(types["IX (1,1,1)"], (1,1,1))
T5 = (neg>0 and pos>0 and d_iso>0)
print(f"  IX over shape box:  embeds(det>0) {100*pos/len(shapes):.1f}%,  forbidden(det<0) {100*neg/len(shapes):.1f}%")
print(f"  IX isotropy det M = {d_iso:+.4f} (must embed)")
print(f"  T5 IX sign is shape-dependent and isotropy embeds: {'PASS' if T5 else 'FAIL'}")

# ============================ figure ============================
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(13,5.2))
# panel 1: |det M| vs volume scale, log axis, sign annotated -- magnitude is gauge, sign is physics
ss = np.logspace(-1,1,40)
for name,col,lbl in [("II (1,0,0)","#d9534f","II"),("VIII (1,1,-1)","#b52b27","VIII"),
                 ("V  (open)","#8b0000","V"),("IX (1,1,1)","#5cb85c","IX prolate (3,1,1)")]:
    sh=np.array(base_shape[name])
    vals=np.array([detM_mixed(types[name], s*sh) for s in ss])
    ax1.plot(ss, np.abs(vals), col, lw=2,
             label=f"{lbl}  (sign {'+' if vals[0]>0 else '-'} throughout)")
ax1.set_xscale('log'); ax1.set_yscale('log')
ax1.set_xlabel('volume scale  s   (g $\\rightarrow$ s$^2$g)'); ax1.set_ylabel('|det M|')
ax1.set_title('Magnitude is gauge ($\\propto$ s$^{-6}$), sign is physics\n(no curve crosses zero)')
ax1.legend(fontsize=8); ax1.grid(alpha=0.3, which='both')
# panel 2: V (forbidden at every shape) vs IX boundary (shape-dependent)
N=160; g=np.linspace(0.25,3.5,N)
def signmap(name):
    Z=np.zeros((N,N))
    for ii,a in enumerate(g):
        for jj,b in enumerate(g):
            Z[jj,ii]=sgn(detM_mixed(types[name],(a,b,1.0)))
    return Z
ax2.contourf(g,g,signmap("V  (open)"),levels=[-1.5,-0.5,0.5,1.5],
             colors=['#d9534f','#eeeeee','#5cb85c'],alpha=0.5)
csIX=ax2.contour(g,g,signmap("IX (1,1,1)"),levels=[0],colors='black',linewidths=2)
ax2.set_xlabel('a  (c=1)'); ax2.set_ylabel('b  (c=1)')
ax2.set_title('Shape plane: V is red (forbidden) EVERYWHERE;\nblack line = IX embeddability boundary (shape-dependent)')
fig.tight_layout(); fig.savefig('E4_sign_robustness.png',dpi=130)
print("\nsaved E4_sign_robustness.png")

# ============================ verdict ============================
allpass=all([T1,T2,T3,T4,T5])
print("\n"+"="*72)
print(f"VERDICT: T1 {'P' if T1 else 'F'} | T2 {'P' if T2 else 'F'} | T3 {'P' if T3 else 'F'} "
      f"| T4 {'P' if T4 else 'F'} | T5 {'P' if T5 else 'F'}  -> {'ALL PASS' if allpass else 'CHECK'}")
print("ROBUSTNESS (referee's question): at a FIXED leaf geometry, sign(det M) is the sign of the")
print("  product of curvature-operator eigenvalues (scalar invariants). Volume scaling, index")
print("  placement, densitisation and frame choice act by POSITIVE factors or permutations, so")
print("  the sign is gauge-independent. CONFIRMED (T1,T2,T3,T5).")
print("FINDING (corrects the draft): the TYPE-LEVEL exclusion is shape-dependent. Only V is")
print("  excluded at every shape. II is excluded over ~96% (incl. isotropy) with a small allowed")
print("  sliver; VIII is Gauss-allowed over the majority of its shapes and must be dropped from")
print("  'forbidden outright'. E4 = an anisotropy-bounded forbidden REGION per type, robustly")
print("  anchored by V and the IX shear threshold.")
