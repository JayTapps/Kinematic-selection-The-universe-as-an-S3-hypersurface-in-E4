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
test_47_bianchi_embedding.py
KO embeddability of anisotropic homogeneous (Bianchi) cosmologies.

For a left-invariant 3-metric g=diag(a^2,b^2,c^2) on a Bianchi Lie group, compute the
intrinsic 3-curvature exactly from the structure constants (Koszul -> Riemann -> Ricci
-> Einstein G), form the certified curvature operator M = -G, and test the Gauss
existence inequality det M >= 0 (codim-1 C^2 embedding in Euclidean E^4).

Gates: IX isotropic (S^3) -> det M > 0 ; V isotropic (H^3, open) -> det M < 0.
New content sought: does anisotropy push any closed/flat type below det M = 0?
"""
import numpy as np
import itertools

def struct_classA(n):                    # [x1,x2]=n3 x3, [x2,x3]=n1 x1, [x3,x1]=n2 x2
    C = np.zeros((3,3,3))                 # C[k,i,j] = coeff of xi_k in [xi_i,xi_j]
    n1,n2,n3 = n
    C[2,0,1]= n3; C[2,1,0]=-n3
    C[0,1,2]= n1; C[0,2,1]=-n1
    C[1,2,0]= n2; C[1,0,2]=-n2
    return C

def struct_typeV():                      # [x1,x2]=x2, [x1,x3]=x3  (class B, open)
    C = np.zeros((3,3,3))
    C[1,0,1]= 1; C[1,1,0]=-1
    C[2,0,2]= 1; C[2,2,0]=-1
    return C

def detM(Chat, lam):
    lam = np.asarray(lam, float)
    # orthonormal structure constants: e_i = xi_i/lam_i
    C = np.zeros((3,3,3))
    for k in range(3):
        for i in range(3):
            for j in range(3):
                if Chat[k,i,j] != 0:
                    C[k,i,j] = Chat[k,i,j]*lam[k]/(lam[i]*lam[j])
    # c_{ijk} = C[k,i,j] (orthonormal); Gamma_{ijk}=<grad_{e_i} e_j, e_k>
    def c(i,j,k): return C[k,i,j]
    G_ = np.zeros((3,3,3))                # Gamma_{ijk}
    for i in range(3):
        for j in range(3):
            for k in range(3):
                G_[i,j,k] = 0.5*(c(i,j,k) - c(j,k,i) + c(k,i,j))
    # Riemann R_{ijkl}=sum_m[Gam_{jkm}Gam_{iml} - Gam_{ikm}Gam_{jml} - C[m,i,j]Gam_{mkl}]
    R = np.zeros((3,3,3,3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    s=0.0
                    for m in range(3):
                        s += G_[j,k,m]*G_[i,m,l] - G_[i,k,m]*G_[j,m,l] - C[m,i,j]*G_[m,k,l]
                    R[i,j,k,l]=s
    Ric = np.zeros((3,3))                 # Ric_{jk}=sum_i R_{i j k i}
    for j in range(3):
        for k in range(3):
            Ric[j,k]=sum(R[i,j,k,i] for i in range(3))
    Rs = np.trace(Ric)
    G_ein = Ric - 0.5*Rs*np.eye(3)
    M = -G_ein
    return np.linalg.det(M), np.linalg.eigvalsh(0.5*(M+M.T)), Rs

types = {
 "I  (flat, abelian)"      : struct_classA((0,0,0)),
 "II (n=1,0,0)"            : struct_classA((1,0,0)),
 "VI_0 (n=1,-1,0)"         : struct_classA((1,-1,0)),
 "VII_0 (n=1,1,0)"         : struct_classA((1,1,0)),
 "VIII (n=1,1,-1) SL2R"    : struct_classA((1,1,-1)),
 "IX (n=1,1,1) S^3/SU2"    : struct_classA((1,1,1)),
 "V  (open, class B)"      : struct_typeV(),
}

print("=== ISOTROPIC GATES & per-type verdict (a=b=c=1) ===")
for name,Ch in types.items():
    d,ev,Rs = detM(Ch,(1,1,1))
    verdict = "EMBEDS (detM>0)" if d>1e-9 else ("FORBIDDEN (detM<0)" if d<-1e-9 else "marginal (detM=0)")
    print(f"  {name:26s} detM={d:+.4f}  Meig=[{ev[0]:+.2f},{ev[1]:+.2f},{ev[2]:+.2f}]  3R={Rs:+.2f}  -> {verdict}")

print("\n=== GATE CHECK ===")
dIX,_,_=detM(types['IX (n=1,1,1) S^3/SU2'],(1,1,1))
dV,_,_ =detM(types['V  (open, class B)'],(1,1,1))
print(f"  IX isotropic (should be S^3, detM>0): detM={dIX:+.4f}  {'PASS' if dIX>0 else 'FAIL'}")
print(f"  V  isotropic (should be H^3, detM<0): detM={dV:+.4f}  {'PASS' if dV<0 else 'FAIL'}")

print("\n=== ANISOTROPY SCAN: does closed Bianchi IX ever fail det M>=0? ===")
Ch = types['IX (n=1,1,1) S^3/SU2']
fail=0; tot=0; worst=(1e9,None)
grid=np.linspace(0.2,3.0,25)
for a in grid:
    for b in grid:
        for cc in grid:
            d,_,_=detM(Ch,(a,b,cc)); tot+=1
            if d<worst[0]: worst=(d,(a,b,cc))
            if d<-1e-9: fail+=1
print(f"  scanned {tot} (a,b,c) configs; det M<0 in {fail} ({100*fail/tot:.1f}%)")
print(f"  most negative det M = {worst[0]:+.4f} at (a,b,c)={tuple(round(x,2) for x in worst[1])}")

# locate the anisotropy threshold along a simple ray b=c=1, vary a
print("\n  IX along (a,1,1): detM sign vs anisotropy a:")
for a in [0.3,0.5,0.7,0.9,1.0,1.5,2.0,3.0,4.0]:
    d,_,_=detM(Ch,(a,1,1)); print(f"     a={a:4.1f}  detM={d:+.4f}  {'FORBIDDEN' if d<0 else 'embeds'}")

# ================= Misner shape-space map of the embeddable region (Bianchi IX) =========
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
Ch = types['IX (n=1,1,1) S^3/SU2']
def misner(bp, bm):                       # fixed volume abc=1
    return (np.exp(bp+np.sqrt(3)*bm), np.exp(bp-np.sqrt(3)*bm), np.exp(-2*bp))
N=240; B=1.2
bp = np.linspace(-B,B,N); bm = np.linspace(-B,B,N)
Z = np.zeros((N,N))
for ii,p in enumerate(bp):
    for jj,m in enumerate(bm):
        d,_,_ = detM(Ch, misner(p,m)); Z[jj,ii]=d

emb = (Z>0).mean()
# threshold along beta- = 0 (axisymmetric)
print("\n=== Bianchi IX embeddable region in Misner shape space (fixed volume) ===")
print(f"  fraction of shape-box |beta|<{B} that embeds (detM>0): {100*emb:.1f}%")
# isotropy at origin
d0,_,_=detM(Ch,misner(0,0)); print(f"  isotropy (beta=0): detM={d0:+.4f} (embeds, as required)")
# find axisymmetric threshold beta+ (beta-=0): prolate (beta+>0) vs oblate (beta+<0)
for sign,label in [(+1,'oblate-ish beta+>0'),(-1,'prolate-ish beta+<0')]:
    thr=None
    for t in np.linspace(0,B,400):
        d,_,_=detM(Ch,misner(sign*t,0))
        if d<0: thr=sign*t; break
    print(f"  axisymmetric threshold ({label}): beta+ = {thr if thr is not None else 'none in range'}")
# axis-ratio at a representative threshold
if True:
    # walk beta- with beta+=0 too
    for t in np.linspace(0,B,400):
        d,_,_=detM(Ch,misner(0,t))
        if d<0:
            a,b,c=misner(0,t); print(f"  threshold along beta- : beta-={t:.3f}, axis ratios a:b:c = {a:.2f}:{b:.2f}:{c:.2f}"); break

fig,ax=plt.subplots(figsize=(6.8,6))
ax.contourf(bp,bm,(Z>0).astype(float),levels=[-0.5,0.5,1.5],colors=['#d9534f','#5cb85c'],alpha=0.55)
cs=ax.contour(bp,bm,Z,levels=[0],colors='black',linewidths=2)
ax.plot(0,0,'k*',ms=14)
ax.annotate('isotropy (S$^3$)\nembeds',(0,0),textcoords='offset points',xytext=(10,10),fontsize=9)
ax.set_xlabel(r'$\beta_+$  (anisotropy)'); ax.set_ylabel(r'$\beta_-$  (anisotropy)')
ax.set_title('Bianchi IX: KO-embeddable region (fixed volume)\n'
             'green = det M $\\geq$ 0 (embeds) ; red = det M < 0 (forbidden)')
ax.text(0.62,0.92,f'{100*emb:.0f}% of shape box embeds',transform=ax.transAxes,fontsize=9,
        bbox=dict(boxstyle='round',fc='white',alpha=0.8))
fig.tight_layout(); fig.savefig('bianchi_ix_embeddable.png',dpi=130)
print("  saved bianchi_ix_embeddable.png")

print("\n=== SUMMARY (candidate exclusion E4: anisotropy/shear bound) ===")
print("  FORBIDDEN outright (isotropic frame): Bianchi II, V, VIII")
print("  ALLOWED: Bianchi I (flat), VII_0 (marginal), VI_0, IX near isotropy")
print("  IX (closed S^3) forbidden beyond an O(1) anisotropy threshold -> KO bounds shear")
