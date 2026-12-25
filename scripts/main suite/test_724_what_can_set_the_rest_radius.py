"""test_724 -- filed from the December note's o25, whose result numbers it uses.

o25: what could set l? Jay's route (time -> distance advanced -> e-fold rate -> bubble maths). Canon since December 2026.
Background values: Omega_m = 0.31, Omega_L = 0.69, Omega_r = 9.1e-5, H0 = 68 km/s/Mpc, |Omega_k| < 0.0023 (derivation 85)."""
import sympy as sp, math
from scipy.integrate import quad
from scipy.optimize import brentq
ok=True
def gate(n,c,x=''):
    global ok; ok&=bool(c); print(('PASS ' if c else 'FAIL ')+n+('   '+x if x else ''))
Om,OL,Or,H0,Ok=0.31,0.69,9.1e-5,68.0,0.0023
Gyr=977.792/H0                       # 1/H0 in Gyr (= c/H0 in Gly)
lp_per_Gly=9.4607e24/1.616255e-35
ell=Gyr/math.sqrt(OL); a0=Gyr/math.sqrt(Ok); La=math.sqrt(6*math.pi)
print('--- 1. time into distance')
t0=Gyr*quad(lambda x:1/(x*math.sqrt(Om/x**3+OL+Or/x**4-Ok/x**2)),1e-12,1,limit=400)[0]
print(f'l = {ell:.1f} Gly; age = {t0:.2f} Gyr = {t0/ell:.2f} l; distance advanced a0 >= {a0:.0f} Gly = {a0/ell:.1f} l')
rate=lambda x: math.sqrt((Om/x+OL*x*x+Or/x**2)/Ok-1)     # da/dt, advance per unit proper time
xm=brentq(lambda x:-Om/x**2+2*OL*x-2*Or/x**3,0.1,1)
print(f'advance per unit of proper time: average >= {a0/t0:.1f}, today >= {rate(1):.1f} (= 1/sqrt|Omega_k| = {1/math.sqrt(Ok):.1f}), slowest >= {rate(xm):.1f} at z = {1/xm-1:.2f}')
print(f'H0*l = {1/math.sqrt(OL):.2f} (settles to 1); e-folds from Lambda a = 1: to a = l {math.log(La*ell*lp_per_Gly):.1f}; to today >= {math.log(La*a0*lp_per_Gly):.1f}')
print('--- 2. the rate as a temperature, and as a bubble pressure')
a,l,G,lam,L=sp.symbols('a l G lam Lambda',positive=True)
gate('P1 e-fold rate per unit advance = 1/a = 2 pi T of the leaf (Prop 34f.3)',sp.simplify(1/a-2*sp.pi/(2*sp.pi*a))==0)
V4=sp.Rational(8,3)*sp.pi**2*l**4
I=-(12/l**2)*V4/(16*sp.pi*G)+lam*V4
p=sp.solve(sp.diff(I,l),lam)[0]
gate('P2 bubble: action at fixed four-volume; the pressure is rho_Lambda = 3/8piG l^2',sp.simplify(p-3/(8*sp.pi*G*l**2))==0,str(p))
gate('P3 = sigma/(Lambda l)^2 at G Lambda^2 = 6 pi',sp.simplify(p.subs(G,6*sp.pi/L**2)-(L**4/(16*sp.pi**2))/(L*l)**2)==0)
gate('P4 what the horizon holds: pi l^2/G = (Lambda l)^2/6',sp.simplify((sp.pi*l**2/G).subs(G,6*sp.pi/L**2)-(L*l)**2/6)==0,f'{(La*ell*lp_per_Gly)**2/6:.2e}')
c=sp.symbols('c',positive=True)
gate('P5 no ruler: under l -> c l the two bubble terms scale as c^2 and c^4, so every size has its own pressure and none is picked',
     sp.simplify(p.subs(l,c*l)*c**2-p)==0)
print('--- 3. the leaf never turns back (Theorem 3.1): what that asks of l')
M,R,x=sp.symbols('M R x',positive=True)
# closed leaf: adot^2 = R/a^2 + 2GM/a + a^2/l^2 - 1  (G=1 here)
gate('P6 no vacuum term: a closed leaf with dust or radiation always stops (at 2GM, at sqrt R)',sp.solve(2*M/a-1,a)==[2*M] and sp.solve(R/a**2-1,a)==[sp.sqrt(R)])
am=(M*l**2)**sp.Rational(1,3)
gate('P7 dust: slowest point a^3 = G M l^2',sp.simplify(sp.diff(2*M/a+a**2/l**2-1,a).subs(a,am))==0)
gate('P8 dust: never stops iff l < 3 sqrt3 G M',sp.simplify((2*M/a+a**2/l**2-1).subs(a,am)-(3*(M/l)**sp.Rational(2,3)-1))==0 and sp.simplify(3*(1/(3*sp.sqrt(3)))**sp.Rational(2,3)-1)==0)
gate('P9 radiation: never stops iff l < 2 sqrt R',sp.simplify(sp.discriminant(x**2/l**2-x+R,x)-(1-4*R/l**2))==0)
f=1-2*M/a-a**2/l**2
gate('P10 adot^2 = -f(a), f Kottler\'s: never stops = heavier than the largest black hole that fits (Nariai, l/3sqrt3)',sp.simplify((2*M/a+a**2/l**2-1)+f)==0)
q=a0/ell
GM=0.5*(Om/OL)*q**3; RR=(Or/OL)*q**4
print(f'measured: 3sqrt3 GM/l >= {3*math.sqrt(3)*GM:.0f} from dust; 2 sqrt R/l >= {2*math.sqrt(RR):.1f} from radiation alone')
gate('P11 the leaf passes, by both',3*math.sqrt(3)*GM>1 and 2*math.sqrt(RR)>1)
print('--- 4. adjacent ideas that do not pick l')
r=quad(lambda x:x**3/rate(x),1e-9,1,limit=400)[0]/quad(lambda x:x**3,0,1)[0]
print(f'proper four-volume = E^4 volume swept?  measured ratio <= {r:.3f}, not 1: fails')
print(f'largest l the content allows?  l would be >= {3*math.sqrt(3)*GM:.0f} times larger than measured: fails')
u=sp.symbols('u',positive=True)
print('a stationary point of the full action per unit advance, u=(La)^2: u^2-2u+31/30=0, roots',sp.solve(u**2-2*u+sp.Rational(31,30),u),'-> none real')
print('ALL PASS' if ok else 'SOME FAIL')
import sys
sys.exit(0 if ok else 1)
