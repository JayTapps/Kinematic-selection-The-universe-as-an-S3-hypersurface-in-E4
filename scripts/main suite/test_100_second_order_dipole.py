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
test_100_second_order_dipole.py -- LEDGER ITEM 7

Settles: (a) audit finding 8.6 -- Cor 24.4 proves the ANGULAR half of the canal
tie but not the AMPLITUDE half, because a first-order computation that annihilates
the whole l=1 sector cannot select an amplitude within it; (b) the canal-tie sec 6
tension -- the "l=1 acts as a rigid motion" reading versus the MEASURED quadratic
response. The quadratic response is now DERIVED in closed form, not measured.

GEOMETRIC SETTING. A spherically symmetric leaf in E^4 is a surface of revolution
    X(r,th,ph) = ( Phi(r) nhat(th,ph), Z(r) ),   g_rr = Phi'^2 + Z'^2 = A^2,
so Z' = sqrt(A^2 - Phi'^2): the canal-tie box factor is the height-function
derivative, and Q>0 <=> A>|Phi'| <=> Z' real. Letting the shell CENTRES drift,
    X = ( c(r) zhat + Phi nhat, Z ),  c = eps*chat(r),
still gives an embedded surface, hence zero Codazzi residual at EVERY order.

Round base A=1, Phi=sin r (unit S^3, M0 = identity). All series truncated at O(eps^2).

PASS CRITERIA
  P1  pure l=1 lapse: O(eps) residual = 0        (first-order kernel confirmed)
  P2  pure l=1 lapse: O(eps^2) residual != 0     (NOT a symmetry -- quadratic response)
  P3  exact drifting-centre surface: residual = 0 at BOTH orders, arbitrary chat
  P4  parametrised (lapse 1, drift beta free): O(eps) = 0 for ARBITRARY beta
      => the first-order l=1 kernel is TWO-parameter
  P5  O(eps^2) obstruction is the PERFECT SQUARE -(beta+tan r)^2/tan^2 r,
      so beta = -tan r uniquely -- and that is exactly the drift value
  P6  beta = -tan r annihilates every second-order component

CORRECTION LINEAGE
  - the truncation helper originally ended with sp.together(), which merges the
    eps-polynomial into a single fraction so .coeff(eps,k) silently returns 0 and
    M0 came out singular. Removed. The geometry was correct throughout (R = 6,
    Ric = 2g, M0 = I); only the bookkeeping was broken.
"""
import sympy as sp, time
t0=time.time()
r, th, ph, eps = sp.symbols('r theta phi epsilon', real=True)
X=(r,th,ph)

def T(e):
    e=sp.expand(sp.sympify(e))
    return e.coeff(eps,0)+e.coeff(eps,1)*eps+e.coeff(eps,2)*eps**2
def TM(M): return M.applyfunc(T)
def mul(*Ms):
    o=Ms[0]
    for m in Ms[1:]: o=TM(o*m)
    return o

def residual(g):
    """full KS chain: g -> M=-G -> K~=sqrt(detM)M^-1 -> K -> Codazzi, to O(eps^2)"""
    g=TM(g)   # expand+truncate on entry so .coeff(eps,k) is meaningful
    g0=g.applyfunc(lambda e:e.coeff(eps,0)); g1=g.applyfunc(lambda e:e.coeff(eps,1))
    g2=g.applyfunc(lambda e:e.coeff(eps,2)); g0i=g0.inv()
    gi=TM(g0i-eps*mul(g0i,g1,g0i)+eps**2*(mul(g0i,g1,g0i,g1,g0i)-mul(g0i,g2,g0i)))
    Gam=[[[T(sum(gi[i,d]*(sp.diff(g[d,j],X[k])+sp.diff(g[d,k],X[j])-sp.diff(g[j,k],X[d]))
          for d in range(3))/2) for k in range(3)] for j in range(3)] for i in range(3)]
    def Ric(b,d):
        t=0
        for i in range(3):
            t+=sp.diff(Gam[i][b][d],X[i])-sp.diff(Gam[i][b][i],X[d])
            for e_ in range(3): t+=T(Gam[i][i][e_]*Gam[e_][b][d])-T(Gam[i][d][e_]*Gam[e_][b][i])
        return T(t)
    Rc=sp.Matrix(3,3,lambda i,j:Ric(i,j))
    Rs=T(sum(gi[i,j]*Rc[i,j] for i in range(3) for j in range(3)))
    G=TM(Rc-sp.Rational(1,2)*Rs*g); Mm=TM(-mul(gi,G))
    M0=Mm.applyfunc(lambda e:sp.simplify(e.coeff(eps,0)))
    M1=Mm.applyfunc(lambda e:e.coeff(eps,1)); M2=Mm.applyfunc(lambda e:e.coeff(eps,2))
    dM=T(Mm.det()); d0=sp.simplify(dM.coeff(eps,0))
    sq=T(sp.sqrt(d0)*(1+sp.Rational(1,2)*(eps*dM.coeff(eps,1)+eps**2*dM.coeff(eps,2))/d0
                      -sp.Rational(1,8)*(eps*dM.coeff(eps,1))**2/d0**2))
    M0i=M0.inv()
    Mi=TM(M0i-eps*mul(M0i,M1,M0i)+eps**2*(mul(M0i,M1,M0i,M1,M0i)-mul(M0i,M2,M0i)))
    K=mul(g,TM(sq*Mi))
    def cod(i,j,k):
        e=sp.diff(K[j,k],X[i])-sp.diff(K[i,k],X[j])
        for m in range(3): e+=-T(Gam[m][i][k]*K[j,m])+T(Gam[m][j][k]*K[i,m])
        return T(e)
    return {k:cod(*k) for k in [(0,1,0),(0,1,1),(0,2,2),(1,2,2)]}

nm={0:'r',1:'th',2:'ph'}
S=sp.sin(r)

# ---- P1/P2 : pure l=1 lapse, the canal-tie class -------------------------
gl=sp.diag((1+eps*sp.cos(th))**2, S**2, S**2*sp.sin(th)**2)
Rl=residual(gl)
o1=[sp.simplify(v.coeff(eps,1)) for v in Rl.values()]
o2=[sp.simplify(v.coeff(eps,2)) for v in Rl.values()]
P1=all(x==0 for x in o1); P2=any(x!=0 for x in o2)
print(f"P1  pure l=1 lapse, O(eps) residual all zero : {'PASS' if P1 else 'FAIL'}")
print(f"P2  pure l=1 lapse, O(eps^2) residual NONZERO: {'PASS' if P2 else 'FAIL'}")
for k,v in Rl.items():
    c2=sp.simplify(v.coeff(eps,2))
    if c2!=0: print(f"      C_{nm[k[0]]}{nm[k[1]]}{nm[k[2]]} = {c2}")
print(f"[{time.time()-t0:.0f}s]")

# ---- P3 : exact drifting-centre surface ----------------------------------
chat=sp.Function('chat')(r); cp=sp.diff(eps*chat,r)
gd=sp.zeros(3,3)
gd[0,0]=T(cp**2+2*cp*sp.cos(r)*sp.cos(th)+1)
gd[0,1]=gd[1,0]=T(-S*cp*sp.sin(th))
gd[1,1]=S**2; gd[2,2]=S**2*sp.sin(th)**2
Rd=residual(gd)
P3=all(sp.simplify(v.coeff(eps,1))==0 and sp.simplify(v.coeff(eps,2))==0 for v in Rd.values())
print(f"P3  exact drifting-centre surface, zero at BOTH orders (any chat): "
      f"{'PASS' if P3 else 'FAIL'}")
print(f"[{time.time()-t0:.0f}s]")

# ---- P4/P5/P6 : parametrised lapse + free drift --------------------------
beta=sp.Function('beta')(r); mu=sp.Function('mu')(r)
gp=sp.zeros(3,3)
gp[0,0]=1+2*eps*sp.cos(th)+eps**2*mu
gp[0,1]=gp[1,0]=eps*beta*sp.sin(th)
gp[1,1]=S**2; gp[2,2]=S**2*sp.sin(th)**2
Rp=residual(gp)
P4=all(sp.simplify(v.coeff(eps,1))==0 for v in Rp.values())
print(f"P4  O(eps) vanishes for ARBITRARY drift beta  => 2-parameter l=1 kernel: "
      f"{'PASS' if P4 else 'FAIL'}")

b=sp.Symbol('b')
brk=sp.simplify(Rp[(0,1,0)].coeff(eps,2)/(2*sp.sin(th)*sp.cos(th)/S**4)).subs(beta,b)
sq_form=-(b+sp.tan(r))**2/sp.tan(r)**2
P5=(sp.simplify(brk-sq_form)==0) and (sp.solve(sp.Eq(brk,0),b)==[-sp.tan(r)])
print(f"P5  obstruction = -(beta + tan r)^2 / tan^2 r, unique root beta = -tan r: "
      f"{'PASS' if P5 else 'FAIL'}")
print(f"      at beta = 0 (pure lapse, no drift) the bracket is {brk.subs(b,0)} != 0")

sub={beta:-sp.tan(r), sp.Derivative(beta,r):-sp.diff(sp.tan(r),r),
     mu:1/sp.cos(r)**2, sp.Derivative(mu,r):sp.diff(1/sp.cos(r)**2,r)}
P6=True
for k,v in Rp.items():
    c2=sp.simplify(sp.expand_trig(sp.simplify(v.coeff(eps,2).subs(sub))))
    P6 = P6 and (c2==0)
print(f"P6  beta = -tan r (with mu = sec^2 r) annihilates every O(eps^2) component: "
      f"{'PASS' if P6 else 'FAIL'}")

print("\n"+"="*72)
if P1 and P2 and P3 and P4 and P5 and P6:
    print("RESULT -- ledger item 7 discharged")
    print("""
  At l = 1 the FIRST-ORDER kernel is TWO-dimensional: the lapse amplitude and the
  shell-centre drift amplitude are independent, and every combination is annihilated.
  This is precisely why Cor 24.4 cannot fix the amplitude (audit finding 8.6).

  SECOND order locks them together. The obstruction is a PERFECT SQUARE in the
  drift amplitude,
                       -(beta + tan r)^2 / tan^2 r ,
  vanishing iff beta = -tan r -- a double root, so the admissible drift is UNIQUE,
  and it is exactly the value produced by the exact drifting-centre surface.

  ==> The amplitude half of Theorem 22.1 is a SECOND-ORDER condition, invisible at
      first order, and it is the statement that an l=1 lapse must be accompanied by
      the matching drift of the shell centres.

  The sec 6 tension is resolved WITHOUT appeal to a rigid motion: the l=1 direction
  is TANGENT to the admissible set (first-order kernel) but the admissible set CURVES
  away from the naive straight-line extension g_rr = A^2(1+eps Y)^2. Hence a genuine
  quadratic response for the naive extension and exactly zero for the drift, which
  IS an embedded surface at all orders. Nothing here is a rigid motion of E^4.""")
else:
    print("FAILURE -- see above")
print(f"\n[{time.time()-t0:.0f}s total]")
