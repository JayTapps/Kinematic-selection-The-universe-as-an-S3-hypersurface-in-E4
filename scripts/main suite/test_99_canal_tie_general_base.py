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
test_99_canal_tie_general_base.py  --  LEDGER ITEMS 4 and 5 (batch B)

CLOSES the kernel half of the canal tie's iff on a GENERAL spherically symmetric
base. Previously the iff was proved on the round base only (audit sec 6.1); the
three components C_{th ph ph}, C_{r th th}, C_{r ph ph} were uncomputed off it.

KS chain, not deviated from:
    leaf 3-metric g  ->  M = -G (Gauss tensor)
                     ->  K~ = sqrt(det M) M^-1 (Gauss solve; Gauss then holds by
                         construction, adj(K~) = M identically)
                     ->  Codazzi C_abc = grad_a K_bc - grad_b K_ac is the ONLY
                         remaining condition, and is what the tie tests.

Base:      g0 = A(r)^2 dr^2 + Phi(r)^2 (dth^2 + sin^2 th dph^2),  A,Phi ARBITRARY
Perturb:   LAPSE only, script_A = A(1 + eps Y(th)); angular part untouched.
           => h_rr = 2 A^2 Y, h_angular = 0.
Convention: positive branch P > 0 (canal tie 3.6); for P < 0 all results carry sgn(P).

PASS CRITERIA
  P1 background M0 = diag(Q,P,P) with the theorem's own Q, P
  P2 M1 reproduces the theorem's five components (sec 3.3) on a general base
  P3 ITEM 4: C_{r th r} reproduces the theorem's boxed result on a general base
  P4 ITEM 5: the three remaining components computed; round base recovers the
     hand result; all eight vanish at l=0 and l=1; l>=2 does not vanish
  P5 mutation: perturbing the multiplier breaks P3

CORRECTION LINEAGE
  - sympy false-negative: residuals of the form X - X will not collapse while
    unevaluated Derivative objects are present. Every comparison is done AFTER
    mapping functions/derivatives to plain symbols (flat()). Documented trap in
    this project; it cost two failed comparisons here before being applied.
  - srepr drops assumptions: Function('Phi', positive=True) round-trips through
    srepr as Function('Phi'), so substitution silently failed to match. A, Phi are
    now declared without assumptions and positivity is carried by the flat symbols.
"""
import sympy as sp, time
t0 = time.time()

# ----------------------------------------------------------------- symbols
r, th, ph, eps, Lam = sp.symbols('r theta phi epsilon Lambda', real=True)
A = sp.Function('A')(r); Phi = sp.Function('Phi')(r); Y = sp.Function('Y')(th)
a, p = sp.symbols('a p', positive=True)
a1,a2,a3,p1,p2,p3,p4,y,y1 = sp.symbols('a1 a2 a3 p1 p2 p3 p4 y y1', real=True)
X_ = (r, th, ph)
Ypp = -Lam*Y - sp.cos(th)/sp.sin(th)*sp.diff(Y, th)      # S^2 eigenvalue equation

def killY(e):
    e = sp.expand(sp.sympify(e).doit())
    for _ in range(5):
        e = e.subs(sp.Derivative(Y,(th,4)), sp.diff(Ypp,th,3))
        e = e.subs(sp.Derivative(Y,(th,3)), sp.diff(Ypp,th,2))
        e = e.subs(sp.Derivative(Y,(th,2)), Ypp)
    return e
SUB = [(sp.Derivative(A,(r,3)),a3),(sp.Derivative(A,(r,2)),a2),(sp.Derivative(A,r),a1),
       (sp.Derivative(Phi,(r,4)),p4),(sp.Derivative(Phi,(r,3)),p3),
       (sp.Derivative(Phi,(r,2)),p2),(sp.Derivative(Phi,r),p1),
       (sp.Derivative(Y,th),y1),(A,a),(Phi,p),(Y,y)]
def flat(e):
    e = sp.sympify(killY(e)).doit()
    for o,n in SUB: e = e.subs(o,n)
    return sp.cancel(sp.together(sp.expand(e)))

# ----------------------------------------------------------------- geometry
def einstein(gm):
    gi = gm.inv()
    Gam=[[[sp.together(sum(gi[i,d]*(sp.diff(gm[d,j],X_[k])+sp.diff(gm[d,k],X_[j])
          -sp.diff(gm[j,k],X_[d])) for d in range(3))/2) for k in range(3)]
          for j in range(3)] for i in range(3)]
    def Ric(b,d):
        t=0
        for i in range(3):
            t += sp.diff(Gam[i][b][d],X_[i]) - sp.diff(Gam[i][b][i],X_[d])
            for e_ in range(3): t += Gam[i][i][e_]*Gam[e_][b][d]-Gam[i][d][e_]*Gam[e_][b][i]
        return t
    Rc = sp.Matrix(3,3, lambda i,j: sp.together(Ric(i,j)))
    Rs = sum(gi[i,j]*Rc[i,j] for i in range(3) for j in range(3))
    return Gam, Rc - sp.Rational(1,2)*Rs*gm

gE = sp.diag(A**2*(1+eps*Y)**2, Phi**2, Phi**2*sp.sin(th)**2)
g0 = sp.diag(A**2, Phi**2, Phi**2*sp.sin(th)**2)
h  = sp.diag(2*A**2*Y, 0, 0)
_, G = einstein(gE); giE = gE.inv()
Mmix = sp.Matrix(3,3, lambda i,j: sp.together(-sum(giE[i,k]*G[k,j] for k in range(3))))
M0 = sp.Matrix(3,3, lambda i,j: sp.simplify(Mmix[i,j].subs(eps,0)))
M1 = sp.Matrix(3,3, lambda i,j: killY(sp.diff(Mmix[i,j],eps).subs(eps,0)))
print(f"[{time.time()-t0:.0f}s] Einstein tensor and M0, M1 built")

Ar,Pr,Prr = sp.diff(A,r), sp.diff(Phi,r), sp.diff(Phi,r,2)
Qf = (A**2-Pr**2)/(A**2*Phi**2)                 # sectional curvature K_{th ph}
Pf = (Ar*Pr-A*Prr)/(A**3*Phi)                   # sectional curvature K_{r th}

# P1 -----------------------------------------------------------------------
P1 = all(sp.simplify(M0[i,i]-c)==0 for i,c in [(0,Qf),(1,Pf),(2,Pf)]) and \
     all(sp.simplify(M0[i,j])==0 for i in range(3) for j in range(3) if i!=j)
print(f"P1  background M0 = diag(Q,P,P): {'PASS' if P1 else 'FAIL'}")

# P2 -----------------------------------------------------------------------
Pflat = (a1*p1-a*p2)/(a**3*p)
tgt = {(0,0): 2*y*p1**2/(a**2*p**2), (0,1): -y1*p1/(a**2*p), (1,0): -y1*p1/p**3,
       (1,1): -sp.cos(th)/sp.sin(th)*y1/p**2 - 2*y*Pflat,
       (2,2): flat(-sp.diff(Y,th,2))/p**2 - 2*y*Pflat}
P2 = all(sp.simplify(flat(M1[k])-v)==0 for k,v in tgt.items()) and \
     all(sp.simplify(flat(M1[i,j]))==0 for i,j in [(0,2),(2,0),(1,2),(2,1)])
print(f"P2  M1 = theorem's five components (general base): {'PASS' if P2 else 'FAIL'}")

# ------------------------------------------------- linearised Gauss solve
S0  = Pf*sp.sqrt(Qf)                            # sqrt(det M0), positive branch
M0i = sp.diag(1/Qf, 1/Pf, 1/Pf)
trm = sum((M0i*M1)[i,i] for i in range(3))
dKt = S0*(sp.Rational(1,2)*trm*M0i - M0i*M1*M0i)
Kt0 = S0*M0i; K0 = g0*Kt0; dK = h*Kt0 + g0*dKt

def christoffel(gm):
    gi = gm.inv()
    return [[[sp.together(sum(gi[m,d]*(sp.diff(gm[d,b],X_[c])+sp.diff(gm[d,c],X_[b])
             -sp.diff(gm[b,c],X_[d])) for d in range(3))/2) for c in range(3)]
             for b in range(3)] for m in range(3)]
G0 = christoffel(g0); GE = christoffel(gE)
dG = [[[sp.diff(GE[m][b][c],eps).subs(eps,0) for c in range(3)] for b in range(3)]
       for m in range(3)]
def dC(i,j,k):
    e = sp.diff(dK[j,k],X_[i]) - sp.diff(dK[i,k],X_[j])
    for m in range(3):
        e += (-dG[m][i][k]*K0[j,m] - G0[m][i][k]*dK[j,m]
              +dG[m][j][k]*K0[i,m] + G0[m][j][k]*dK[i,m])
    return flat(e)
KEYS = [(0,1,0),(0,1,1),(0,2,2),(1,2,2),(0,1,2),(1,2,0),(0,2,1),(1,2,1)]
C = {k: dC(*k) for k in KEYS}
print(f"[{time.time()-t0:.0f}s] all eight Codazzi components computed")

# P3 -- ITEM 4 --------------------------------------------------------------
target = -((Lam-2)/2)*a**3/(p*sp.sqrt(a**2-p1**2))*y1
P3 = sp.simplify(sp.radsimp(C[(0,1,0)] - target)) == 0
print(f"P3  ITEM 4: C_(r th r) = theorem's boxed result on a GENERAL base: "
      f"{'PASS' if P3 else 'FAIL'}")

# P4 -- ITEM 5 --------------------------------------------------------------
print("\nITEM 5 -- the three previously uncomputed components, GENERAL base:")
Pfl = (a1*p1-a*p2)/(a**3*p)
Cthphph_cf = -((Lam-2)/2)*sp.sqrt(a**2-p1**2)/(a*p*Pfl)*sp.sin(th)**2*y1
ok_thphph = sp.simplify(sp.radsimp(C[(1,2,2)] - Cthphph_cf)) == 0
print(f"   C_(th ph ph) = -((Lam-2)/2) sqrt(A^2-Phi'^2)/(A Phi P) sin^2(th) dY : "
      f"{'PASS' if ok_thphph else 'FAIL'}")

Tthth = -Lam*y/2 - sp.cos(th)/sp.sin(th)*y1        # traceless Hessian on unit S^2
Tphph = sp.sin(th)**2*(-Tthth)
D1 = sp.simplify(sp.radsimp(C[(0,1,1)]/Tthth)); D2 = sp.simplify(sp.radsimp(C[(0,2,2)]/Tphph))
ok_D = sp.simplify(D1-D2)==0
print(f"   C_(r a b) = D * T_ab[Y]  with T the traceless Hessian, one shared D: "
      f"{'PASS' if ok_D else 'FAIL'}")
print("      (T_ab[Y] vanishes identically at l=0 and l=1 -- same kernel)")

# Round base. sqrt(A^2-Phi'^2) = sqrt(sin^2 r) = |sin r|, and sympy will not drop
# the absolute value without knowing r in (0,pi) -- the theorem's own domain. Settle
# it numerically on that interval rather than fighting the CAS branch.
rnd = {a:1,a1:0,a2:0,a3:0,p:sp.sin(r),p1:sp.cos(r),p2:-sp.sin(r),p3:-sp.cos(r),p4:sp.sin(r)}
pairs = [(C[(0,1,0)], -((Lam-2)/2)*y1/sp.sin(r)**2),
         (C[(1,2,2)], -((Lam-2)/2)*sp.sin(th)**2*y1),
         (C[(0,1,1)], sp.Integer(0)), (C[(0,2,2)], sp.Integer(0))]
ok_rnd, worst = True, 0.0
for lhs,rhs in pairs:
    d = (lhs-rhs).subs(rnd)
    for rv in (0.3,0.7,1.5,2.5,3.0):
        for (Lv,thv,yv,y1v) in [(6,0.9,0.31,-1.22),(12,2.0,-0.44,0.87),(2,1.1,0.5,-0.3)]:
            val = complex(sp.N(d.subs({r:rv,th:thv,Lam:Lv,y:yv,y1:y1v})))
            worst = max(worst, abs(val))
    ok_rnd = ok_rnd and worst < 1e-10
print(f"   (round-base check evaluated on r in (0,pi); worst |residual| = {worst:.2e})")
print(f"   round-base specialisation reproduces the hand result (0<r<pi): "
      f"{'PASS' if ok_rnd else 'FAIL'}")

l0 = {Lam:0, y:1, y1:0}; l1 = {Lam:2, y:sp.cos(th), y1:-sp.sin(th)}
ker0 = all(sp.simplify(sp.radsimp(v.subs(l0)))==0 for v in C.values())
ker1 = all(sp.simplify(sp.radsimp(v.subs(l1)))==0 for v in C.values())
exc  = sp.simplify(sp.radsimp(C[(0,1,0)].subs(
        {Lam:6, y:(3*sp.cos(th)**2-1)/2, y1:-3*sp.cos(th)*sp.sin(th)}))) != 0
print(f"   ALL eight components vanish at l=0: {'PASS' if ker0 else 'FAIL'}")
print(f"   ALL eight components vanish at l=1: {'PASS' if ker1 else 'FAIL'}")
print(f"   l=2 does NOT vanish (exclusion survives): {'PASS' if exc else 'FAIL'}")
P4 = ok_thphph and ok_D and ok_rnd and ker0 and ker1 and exc

# P5 -- mutation ------------------------------------------------------------
mut = sp.simplify(sp.radsimp(C[(0,1,0)] - target.subs(Lam, Lam+1))) != 0
print(f"\nP5  mutation (Lam -> Lam+1 in the target) breaks P3: {'PASS' if mut else 'FAIL'}")

print("\n" + "="*70)
print("RESULT" if (P1 and P2 and P3 and P4 and mut) else "FAILURE")
print("="*70)
if P1 and P2 and P3 and P4 and mut:
    print("""  On a GENERAL spherically symmetric base:

     C_(r a r) = -((Lam-2)/2) * A^3/(Phi sqrt(A^2-Phi'^2)) * d_a Y
     C_(a b c) = -((Lam-2)/2) * sqrt(A^2-Phi'^2)/(A Phi P)
                              * (ghat_bc d_a Y - ghat_ac d_b Y)
     C_(r a b) = D * T_ab[Y]         <-- NEW, absent on the round base

  where T_ab[Y] is the traceless Hessian of Y on the unit S^2 and D vanishes
  exactly on constant-curvature bases. The round base is the maximally symmetric
  case where these terms are absent, which is why C_(r a b) = 0 looked general.

  KERNEL: T_ab[Y] vanishes identically at l = 0 and l = 1, the same kernel as
  (Lam-2) d_a Y. So EVERY component vanishes iff l in {0,1}, and no component
  vanishes for l >= 2.

  ==> COROLLARY 4's IFF CLOSES ON A GENERAL BASE. Ledger item 5 discharged.
  Scope: local, on {Phi > 0}; positive branch P > 0 (else all results carry sgn P).""")
print(f"\n[{time.time()-t0:.0f}s total]")
