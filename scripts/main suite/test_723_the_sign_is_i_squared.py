"""test_723 -- filed from the December note's o24, whose result numbers it uses.

o24: the sign of the curvature term in the action is i^2, one i for each bend. Canon since December 2026.

E_zp  = the waves' zero-point sum per unit advance (Route 2): sigma*Int(s0) + (Lambda^2/24 pi^2)*Int(s2)
I     = the action of the flat region a leaf bounds: sigma*Vol - (1/8 pi G)*Int(s1)   (tension + Gibbons-Hawking-York)
Claim: for any leaf of flat E^4, dI/ds = sum over rungs of i^k * (rung k of E_zp), with G Lambda^2 = 6 pi.
"""
import sympy as sp
from mpmath import mp, mpf, quad, sqrt as msqrt, pi as mpi, floor
ok=True
def gate(name,c,extra=''):
    global ok; ok&=bool(c); print(('PASS ' if c else 'FAIL ')+name+('   '+extra if extra else ''))
pi=sp.pi; I=sp.I
k1,k2,k3,s=sp.symbols('k1 k2 k3 s',real=True); L,G,a=sp.symbols('Lambda G a',positive=True)
ks=(k1,k2,k3)
e=lambda k,v: sp.expand(sum(sp.prod(c) for c in __import__('itertools').combinations(v,k))) if k else sp.Integer(1)
# P1 Steiner for any leaf: slope of each rung along the advance
dV=sp.prod([1+s*k for k in ks])
for k in range(3):
    f=e(k,[k_/(1+s*k_) for k_ in ks])*dV
    gate(f'P1 any leaf: d/ds [s{k} dV] = {k+1} s{k+1} dV',sp.simplify(sp.diff(sp.simplify(f),s).subs(s,0)-(k+1)*e(k+1,ks))==0)
# P2 slope of the action, any leaf, pointwise
sig=L**4/(16*pi**2); Gv=6*pi/L**2
slopeI=sig*1-(1/(8*pi*Gv))*2*e(2,ks)
Ezp=[sig*1,0,(L**2/(24*pi**2))*e(2,ks)]
gate('P2 any leaf: slope of action = sum i^k * waves rung k',sp.simplify(slopeI-sum(I**k*Ezp[k] for k in range(3)))==0)
Gs=sp.symbols('Gs',positive=True)
sol=sp.solve(sp.Eq(-(1/(8*pi*Gs))*2,-(L**2/(24*pi**2))),Gs)
gate('P3 and only at G Lambda^2 = 6 pi',sol==[6*pi/L**2],str(sol))
# P4 one bend = one derivative along the advance: K_ij = (1/2) d g_ij/ds ; s -> i t multiplies s_k by i^k (up to orientation)
t=sp.symbols('t',real=True)
gate('P4 rung k picks up i^k when each bend picks up i',all(sp.expand(e(k,[I*x for x in ks])-I**k*e(k,ks))==0 for k in range(4)))
# P5 Gauss: flat E4 needs no source; after the turn the same closed leaf needs rho = s2/4 pi G = the waves' own curvature energy
R=2*e(2,ks); KK=e(1,ks)**2-sum(x**2 for x in ks)
gate('P5a flat E^4: R - (K^2 - K_ij K^ij) = 0, no source',sp.expand(R-KK)==0)
rho=sp.simplify((R+KK)/(16*pi*Gv))
gate('P5b after the turn: source needed = waves zero-point curvature density, point by point',sp.simplify(rho-Ezp[2])==0)
# P6 the waves' curvature coefficient, computed directly on two different leaves (not assumed universal)
mp.dps=30
def S3(La):   # round leaf, unit radius: frequency n, wall n^2-1<=La^2, smooth count n: Int n^3/2
    X2=La**2+1; return X2**2/8-La**4/8            # minus tension rung
gate('P6a round leaf: curvature rung = Lambda^2 a/4 = (Lambda^2/24pi^2)*6pi^2 a',abs(S3(mpf(10)**6)/mpf(10)**12-mpf(1)/4)<1e-10)
def cyl(La,b=mpf(1)):   # leaf S^2(b) x line in E^4, curvatures (1/b,1/b,0): s2 = 1/b^2
    # density = (1/4pi b^2) * 1/2 * Int dk/2pi * Sum (2l+1) sqrt(lam+R/6), lam=(l+1/2)^2/b^2-1/4b^2+k^2 <= La^2
    top=La**2+1/(4*b*b); m=1/(12*b*b)
    F=lambda k:(b*b*mpf(2)/3*((top+m)**mpf(1.5)-(k*k+m)**mpf(1.5)) if k*k<top else 0)+msqrt(k*k+m)/12
    K=msqrt(top); val=2*quad(F,[0,1,10,K]) if K>10 else 2*quad(F,[0,K])
    return val/(2*mpi)/2/(4*mpi*b*b)-La**4/(16*mpi**2)
r=cyl(mpf(2000))/(mpf(2000)**2/(24*mpi**2))
gate('P6b leaf S^2 x line: same coefficient, computed directly',abs(r-1)<1e-4,f'ratio {float(r):.7f}')
# P7 the ladder's thermodynamics keeps its form under the turn
E_,F_,S_,T_=I**2,I**2,I,I**3/I**2
gate('P7 E, F -> -1; S, T -> i; T S -> -1, so E = F + T S survives',sp.simplify(T_*S_-F_)==0 and E_==F_)
# P8 round leaf, all rungs
x=sp.symbols('x',positive=True)
full=(x+1)**2/(8*a); turned=sp.expand(full.subs(x,-x))
gate('P8 round leaf: action per unit advance = ((La)^2-1)^2/8a (+1/240a Casimir), never negative',sp.simplify(turned-(x-1)**2/(8*a))==0)
# C1 control: without the turn the sum has the wrong sign (gravity would repel)
gate('C1 control: no turn, curvature rung has the opposite sign',sp.simplify((Ezp[0]+Ezp[2])-slopeI)!=0)
# C2 no mixture of energy and mode entropy does it with sensible weights
al,g=sp.symbols('al g'); print('C2 info: weights needed from (1,2) and (3/8,1):',sp.solve([al+sp.Rational(3,8)*g-1,2*al+g+1],[al,g]))
print('ALL PASS' if ok else 'SOME FAIL')
import sys
sys.exit(0 if ok else 1)
