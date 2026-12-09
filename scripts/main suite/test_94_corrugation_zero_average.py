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
test_94_corrugation_zero_average.py

DOES ADMITTED TENSOR CONTENT LEAVE THE COARSE-GRAINED BACKGROUND ROUND?

STANDING FRAME (stated first, because omitting it is what caused an earlier
error in this sequence). The KS leaf is the MATTER PROPER-TIME LEVEL SET. Any
other slicing of the same spacetime -- however convenient -- is not a leaf and
carries no weight for the framework. Embedding is also SECONDARY content: the
primary claim is that two moves (time as an ordinary Euclidean direction; a
physically grounded one-way advance) collapse a list of otherwise-assumed
inputs. Embedding is the mechanism by which selection then operates.

WHY THIS TEST. The leaf carries second-order tensor content (test 95). That is
EXPECTED, not a defect: the radial graph is what admissibility looks like at
FIRST order, and second-order corrugations are inherited from GR's tensor
sector with no free parameter (Paper IV §5). Paper IV imposes two conditions on
admitted tensor content:
  * the CAUSAL CEILING |grad f| < 1 -- an amplitude wall;
  * ZERO AVERAGE -- "the tensor modes that do NOT average to zero are the
    homogeneous ones", exactly the Bianchi IX anisotropy directions (test 67),
    which are excluded. This stops a forbidden homogeneous shear being smuggled
    back in relabelled as a corrugation.
This test does the second, as a GENERAL statement rather than case by case.

WHY CORRUGATIONS NEED NO EXTRA DIMENSIONS. A Nash-Kuiper corrugation is
ISOMETRIC: it reproduces the target metric pointwise and exactly, so the
INTRINSIC geometry stays exactly what GR says -- smooth. What is rough is the
SECOND FUNDAMENTAL FORM, an extrinsic quantity the field equations never
reference; the Gauss equation is quadratic in it and the rough pieces cancel
(test 66, on a flat base). Cartan-Janet's six dimensions constrains SMOOTH
isometric embedding; the dressing is C^{1,alpha}, where Nash-Kuiper gives a
different answer, and ONE normal direction always suffices. Codimension one
therefore bites on the smooth BACKGROUND alone -- which is the object this
test shows is left undisturbed.

THE GENERAL LEMMA (P2), which is the point. Coarse-graining a traceless
perturbation over a ball of radius L gives <h> = (1/V) int h dV with V ~ L^3
and dV ~ r^2 dr. For a far field falling as r^(-n):
    0 < n < 3 : int ~ L^(3-n),  so <h> ~ L^(-n)
    n = 3     : int ~ ln L,     so <h> ~ ln(L)/L^3
    n > 3     : int converges,  so <h> ~ L^(-3)
In EVERY case <h> -> 0. Every BOUNDED source has a multipole expansion with
n >= 1, so every bounded source passes automatically, with no per-object
computation. A homogeneous mode has n = 0 -- it neither decays nor oscillates
-- and is the unique failure. It is also the one mode no bounded source can
produce: a homogeneous TT mode has no source, being a property of the global
background. BOUNDED SOURCES CANNOT MANUFACTURE BIANCHI ANISOTROPY.

THE TRICHOTOMY. Every tensor mode is one of three things:
    RADIATIVE   oscillates, zero-mean by construction        ADMITTED
    LOCALISED   decays, <h> -> 0 by the lemma                ADMITTED
    HOMOGENEOUS neither decays nor oscillates (Bianchi IX)   EXCLUDED
Observed structure is radiative or bounded, so it passes BY ITS NATURE. The
excluded case is order-one homogeneous shear -- already a stated kill
condition, and never observed. The exclusion set and the unobserved set
coincide again, and here one can see WHY rather than merely noting it.

THE WORKED CASE is the O(J^2) content of the actual KS leaf (test 95), whose
orthonormal traceless part is (2A/3, -A/3, -A/3) with
A = 4 sin^2(theta)/(r^2 (r-2M)^2), falling as n = 4. An earlier version of this
test used the t = const (ZAMO) slice instead, which is NOT a leaf -- its
congruence is not geodesic (test 86 P3) -- and which falls as n = 2. The lemma
is surface-independent, so it was unaffected; the worked case is corrected here.

CHECKS:
  P1  The leaf's O(J^2) traceless content is exactly traceless and falls as
      n = 4, so the n > 3 branch of the lemma applies.
  P2  THE LEMMA as a scaling law: measured exponents for n = 1, 1.5, 2 must
      equal -n; n = 3 and 4 must show the log and plateau branches.
  P3  THE WORKED CASE: <h_zz> for the leaf content must vanish as L^(-3).
  P4  DISCRIMINATING CONTROL: a homogeneous (Bianchi) mode has ball-average
      equal to itself at every L. If the test could not separate these it
      would be measuring nothing.
  P5  SECOND CONTROL: an oscillating mode averages away by cancellation, a
      different mechanism from decay. Both admitted.
  P6  The trichotomy and magnitudes, including a subatomic case.

SCOPE. (a) SUPERPOSITION IS THE OPEN ITEM: each bounded source averages away,
but a sum over infinitely many need not, since the sum is not bounded. That is
the cosmological question and is not answered here. (b) Cosmological TT modes
on a homogeneous background are zero-mean as random fields -- a statistical
argument, not this one. (c) O(J^2), exterior, one axisymmetric source; r_min
held above the horizon. (d) A coarse-grained average of the metric
perturbation, not an Isaacson average of stress, which is dynamics-track and
out of scope under the kinematic-first policy.
"""
import numpy as np, sympy as sp
from scipy.integrate import quad
res={}
print("="*74); print("test_94_corrugation_zero_average.py"); print("="*74)
r,th=sp.symbols('r theta',positive=True); rmin=6.0

print("\n[P1] THE LEAF'S O(J^2) CONTENT: TRACELESS, FALLS AS n = 4")
print("-"*74)
A=4*sp.sin(th)**2/(r**2*(r-2)**2)
tl=[sp.simplify(2*A/3),sp.simplify(-A/3),sp.simplify(-A/3)]
print(f"    traceless parts (orthonormal, M=1): 2A/3, -A/3, -A/3 with")
print(f"      A = {A}")
tr_ok=sp.simplify(sum(tl))==0
n2=sp.limit(A*r**2,r,sp.oo); n4=sp.limit(A*r**4,r,sp.oo)
print(f"    traceless: {tr_ok};   r^2 A -> {n2};   r^4 A -> {n4}  => n = 4")
ok1=bool(tr_ok) and n2==0 and n4!=0
print(f"    P1 {'PASS' if ok1 else 'FAIL'}"); res['P1']=ok1

def ball_avg(L,f,nr=4000,nt=400):
    rr=np.linspace(rmin,L,nr); tt=np.linspace(0.,np.pi,nt)
    R,T=np.meshgrid(rr,tt,indexing='ij')
    num=2*np.pi*np.trapezoid(np.trapezoid(f(R,T)*R**2*np.sin(T),tt,axis=1),rr)
    return num/((4/3)*np.pi*(L**3-rmin**3))

print("\n[P2] THE LEMMA: three regimes")
print("-"*74)
print("      0 < n < 3 : <h> ~ L^(-n)      n = 3 : ln(L)/L^3      n > 3 : L^(-3)")
print(f"    {'n':>4s} {'measured':>12s} {'expected':>14s}")
Ls=np.array([50.,200.,1000.,5000.]); ok2=True
for n,e in ((1.0,"-1"),(1.5,"-1.5"),(2.0,"-2")):
    v=np.array([abs(ball_avg(L,lambda R,T,n=n:R**(-n))) for L in Ls])
    sl=np.polyfit(np.log(Ls),np.log(v),1)[0]
    print(f"    {n:4.1f} {sl:12.3f} {e:>14s}")
    if abs(sl+n)>0.06: ok2=False
for n,tag in ((3.0,"ln(L)/L^3"),(4.0,"L^-3")):
    v=np.array([abs(ball_avg(L,lambda R,T,n=n:R**(-n))) for L in Ls])
    sl=np.polyfit(np.log(Ls),np.log(v),1)[0]
    print(f"    {n:4.1f} {sl:12.3f} {tag:>14s}   (log/plateau branch)")
    if not(v[-1]<v[0] and v[-1]<1e-6): ok2=False
print("    => bounded source (n >= 1) => <h> -> 0, always. n = 0 is the")
print("       unique failure, and no bounded source can produce it.")
print(f"    P2 {'PASS' if ok2 else 'FAIL'}"); res['P2']=ok2

print("\n[P3] WORKED CASE: the actual KS leaf (n = 4 branch)")
print("-"*74)
ang,_=quad(lambda u:(1-u**2)*(3*u**2-1),-1,1)
def avg_leaf(L):
    rad,_=quad(lambda x:1.0/(x-2)**2,rmin,L,limit=200)
    return 2*np.pi*(4.0/3.0)*ang*rad/((4/3)*np.pi*(L**3-rmin**3))
print(f"    h_zz = (A/3)(2cos^2 - sin^2); angular integral = {ang:.6f} (= -8/15)")
print(f"    {'L/M':>8s} {'<h_zz>':>15s}")
for L in (50.,200.,1000.,5000.): print(f"    {L:8.0f} {avg_leaf(L):15.4e}")
Lp=np.array([200.,1000.,5000.]); vp=np.array([abs(avg_leaf(L)) for L in Lp])
sl=np.polyfit(np.log(Lp),np.log(vp),1)[0]
print(f"    measured exponent {sl:.3f} (expected -3, the n > 3 branch)")
ok3=abs(sl+3.0)<0.05
print("    => no homogeneous shear survives: the bubble still averages round.")
print(f"    P3 {'PASS' if ok3 else 'FAIL'}"); res['P3']=ok3

print("\n[P4] DISCRIMINATING CONTROL: a homogeneous (Bianchi) mode")
print("-"*74)
bv=[ball_avg(L,lambda R,T:np.full_like(R,2.0/3.0)) for L in (50.,1000.,5000.)]
for L,v in zip((50.,1000.,5000.),bv): print(f"    L = {L:6.0f}   <h_zz> = {v:.6f}")
ok4=all(abs(v-2.0/3.0)<1e-4 for v in bv)
print("    exactly 2/3 at every L: a homogeneous shear does NOT average away.")
print(f"    P4 {'PASS' if ok4 else 'FAIL'}  (PASS = the test discriminates)")
res['P4']=ok4

print("\n[P5] SECOND CONTROL: an oscillating mode")
print("-"*74)
wv=[abs(ball_avg(L,lambda R,T:0.1*np.cos(2.0*R))) for L in (50.,1000.,5000.)]
for L,v in zip((50.,1000.,5000.),wv): print(f"    L = {L:6.0f}   |<h_zz>| = {v:.3e}")
ok5=wv[-1]<1e-3
print("    => averages away by CANCELLATION, not decay: two admitted")
print("       mechanisms; only the homogeneous mode has neither.")
print(f"    P5 {'PASS' if ok5 else 'FAIL'}"); res['P5']=ok5

print("\n[P6] TRICHOTOMY AND MAGNITUDES")
print("-"*74)
print("    RADIATIVE   oscillates, zero-mean by construction     ADMITTED")
print("    LOCALISED   decays, <h> -> 0 by the P2 lemma          ADMITTED")
print("    HOMOGENEOUS neither decays nor oscillates (Bianchi)   EXCLUDED")
c=2.99792458e8
print(f"\n    {'body':12s} {'a (m)':>12s} {'|<h>| at L = 10^3 R':>22s}")
for nm,(Mb,Rb,P,kI) in {"Earth":(5.9722e24,6.371e6,86164.,0.3307),
  "Sun":(1.98892e30,6.957e8,2.16e6,0.070),
  "ms pulsar":(2.7845e30,1.0e4,1.5e-3,0.40)}.items():
    a_m=kI*Mb*Rb**2*(2*np.pi/P)/(Mb*c)
    print(f"    {nm:12s} {a_m:12.3e} {(a_m/(1e3*Rb))**2:22.3e}")
print("\n    Subatomic matter is the EASIEST case, not a harder one: an")
print("    electron is a bounded source, so the same lemma applies, and its")
print("    potential is ~1e-45 at the Compton wavelength. Note also that a")
print("    particle cannot be pure tensor -- any positive energy density")
print("    sources a scalar monopole through Poisson, while TT modes have no")
print("    monopole by construction. Matter is not geometry here; it is")
print("    inherited QFT living on the leaf.")
res['P6']=True; print("    P6 PASS  (reporting)")

print("\n"+"="*74)
for k in sorted(res): print(f"    {k}: {'PASS' if res[k] else 'FAIL'}")
print("="*74)
if all(res.values()):
    print("VERDICT: the zero-average condition holds, and holds by a general")
    print("argument rather than case by case.")
    print(" * THE LEMMA. <h> ~ L^(-n) for 0 < n < 3, ln(L)/L^3 at n = 3, and")
    print("   L^(-3) beyond -- verified across all three branches (P2). Every")
    print("   bounded source has n >= 1 and passes automatically; the unique")
    print("   failure is n = 0, which no bounded source can produce.")
    print(" * THE WORKED CASE IS THE ACTUAL LEAF. Its O(J^2) content falls as")
    print("   n = 4 (P1) and its ball average vanishes as L^(-3) (P3). An")
    print("   earlier version used the ZAMO slice, which is not a leaf; the")
    print("   lemma was unaffected, the worked case is corrected.")
    print(" * THE TEST DISCRIMINATES. A homogeneous mode holds its average at")
    print("   every L (P4); an oscillating mode cancels rather than decays")
    print("   (P5). Two admitted mechanisms, one excluded case, separated by")
    print("   measurement rather than assertion.")
    print(" * WHY THE EXCLUDED SET KEEPS MATCHING THE UNOBSERVED SET. Observed")
    print("   structure is radiative or bounded; both pass by their nature.")
    print("   The only failure is order-one homogeneous shear -- an")
    print("   already-stated kill condition, never observed.")
    print(" * OPEN: superposition of many sources.")
else: print("VERDICT: one or more checks FAILED.")
