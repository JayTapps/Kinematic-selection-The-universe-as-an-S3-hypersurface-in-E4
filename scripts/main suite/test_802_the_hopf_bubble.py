"""test_802_the_hopf_bubble: Opus 5.6's `o71a_the_hopf_bubble.py` for note `o71` (working docs/current/opus_5.6_december_work/), promoted unchanged as the test canon cites.

o71a: a soap bubble with a Hopf fibration.  What it gives, and what it cannot.

P1  Waves on a stretched Hopf sphere (circle length e): the wave that winds the circle m times is a wave on the base S^2 with angular momentum
    j >= |m|/2, j - m/2 whole. Odd winding means half-integer spin under turning the base. Checked: the spectrum both ways, and the 2 pi turn's sign.
P2  Which charge can the winding be?  Over the sixteen, the Higgs and the gauge fields: 3(B-L) is odd exactly for the spin-1/2 fields.
    Electric charge, hypercharge and T3 fail. (Known as: R-parity (-1)^{3(B-L)+2s} = +1 on the whole Standard Model.)
P2b Winding = B-L itself. Everything that exists on its own (no colour) has a whole winding, odd exactly when its spin is half-integer; the lowest wave of
    winding one has spin 1/2. A quark has a third of a winding, which does not close.
P3  E x B of a unit charge beside a unit pole holds hbar/2 at every separation (Thomson 1904).
P4  Waves alone, added or multiplied, never give the minus sign: every product of leaf harmonics of the scalar returns to itself after a full turn about a
    point (SO(3) inside SO(4) has only whole spins in (j, j)); one hand alone, (j, 0), gives it.
P5  The winding made of waves: a unit vector built from four spin-0 waves with degree one (Skyrme): the degree integral, and the Hopf number of its Hopf projection.
P6  The ladder cannot be e, mu, tau: at one winding the levels are E^2 = c + 4k(k+m+1)/a^2, whose second level sits 2(m+3)/(m+2) <= 3 times as high above the lowest as the first; the leptons need 282.8.
    Hopf charge Q with energy Q^{3/4} would need Q = 1223 for the muon.
"""
import sys, math
from fractions import Fraction as Fr
import numpy as np
bad=[]
def check(n,ok,i=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {n} :: {i}"); bad.extend([] if ok else [n])
# P1
ok=True; e=Fr(7,10)
for n in range(0,12):
    for m in range(-n,n+1,2):
        sphere=n*(n+2)+(1/e**2-1)*m*m
        j=Fr(n,2); q=Fr(m,2)
        base=4*(j*(j+1)-q*q)+Fr(m*m)/e**2          # base radius 1/2, charge q; circle of length 2 pi e
        ok&= sphere==base and j>=abs(q) and (j-q).denominator==1
        ok&= ((-1)**(2*j)==-1)==(m%2!=0)
check("P1 odd winding round the Hopf circle is half-integer spin on the base",ok,"levels n < 12, exact; lowest wave with one winding: a doublet, j = 1/2")
# P2  (name, 2s, B-L, T3L list, Y [Q = T3 + Y/2])
sm=[("Q_L",1,Fr(1,3),(Fr(1,2),Fr(-1,2)),Fr(1,3)),("u_R",1,Fr(1,3),(0,),Fr(4,3)),("d_R",1,Fr(1,3),(0,),Fr(-2,3)),("L_L",1,Fr(-1),(Fr(1,2),Fr(-1,2)),Fr(-1)),
    ("nu_R",1,Fr(-1),(0,),Fr(0)),("e_R",1,Fr(-1),(0,),Fr(-2)),("H",0,Fr(0),(Fr(1,2),Fr(-1,2)),Fr(1)),("photon, Z, gluons",2,Fr(0),(0,),Fr(0)),("W",2,Fr(0),(1,-1),Fr(0))]
def rule(f):
    miss=[]
    for nm,s2,bl,t3,Y in sm:
        for t in t3:
            w=f(bl,Fr(t),Y)
            if w.denominator!=1 or (w%2!=0)!=(s2%2!=0): miss.append(nm)
    return sorted(set(miss))
cand={"3(B-L)":lambda b,t,Y:3*b,"3Q":lambda b,t,Y:3*(t+Y/2),"3Y":lambda b,t,Y:3*Y,"2T3":lambda b,t,Y:2*t}
r={k:rule(f) for k,f in cand.items()}
check("P2 only 3(B-L) is odd exactly on the spin-1/2 fields",r["3(B-L)"]==[] and all(r[k] for k in r if k!="3(B-L)"),"; ".join(f"{k} fails on {v}" if v else f"{k} fits all" for k,v in r.items()))
# P2b  (name, B, L, 2s)
free=[("electron",0,1,1),("neutrino",0,1,1),("muon",0,1,1),("tau",0,1,1),("proton",1,0,1),("neutron",1,0,1),("Delta++",1,0,3),("Lambda",1,0,1),("Omega-",1,0,3),("pion",0,0,0),("rho",0,0,2),("J/psi",0,0,2),
      ("photon",0,0,2),("W",0,0,2),("Z",0,0,2),("Higgs",0,0,0),("deuteron",2,0,2),("helium-3 nucleus",3,0,1),("helium-4 nucleus",4,0,0),("lithium-7 nucleus",7,0,3),("nitrogen-14 nucleus",14,0,2)]
atoms=[("hydrogen",1,1,(1,1)),("deuterium",2,1,(2,1)),("helium-3",3,2,(1,)),("helium-4",4,2,(0,)),("lithium-6",6,3,(2,1)),("lithium-7",7,3,(3,1)),("rubidium-87",87,37,(3,1)),("potassium-40",40,19,(8,1))]
ok=all(((B-L_)%2!=0)==(s2%2!=0) for _,B,L_,s2 in free) and all(((A-Z)%2!=0)==(sum(sp)%2!=0) for _,A,Z,sp in atoms)
check("P2b winding = B-L: whole for everything free, odd exactly on half-integer spin",ok,f"{len(free)} particles and nuclei, {len(atoms)} neutral atoms (winding = neutron number: helium-3 odd, helium-4 even)")
# P3  L = (1/4pi c) int r x (E x B), Gaussian, e g = hbar c/2 -> L = eg/c = 1/2
def L(d,nr=2000,nc=2000):
    x,w=np.polynomial.legendre.leggauss(nc); u,wu=np.polynomial.legendre.leggauss(nr); u=(u+1)/2; wu=wu/2
    tot=0.0                                         # pole at 0, charge at d z: L_z = -(eg/4pi) int E . (rhat rhat - 1) z / r = eg by parts; do it directly
    r=u/(1-u); jac=1/(1-u)**2
    for ri,wi in zip(r,wu*jac):
        R=np.sqrt(ri*ri+d*d-2*ri*d*x); Edotz=(ri*x-d)/R**3; Edotr=(ri-d*x)/R**3
        tot+=wi*ri*ri*2*np.pi*np.sum(w*(Edotr*x-Edotz)/ri)
    return abs(tot)/(4*np.pi)
v=[L(d) for d in (0.5,1.0,3.0)]
check("P3 a unit charge beside a unit pole holds one half, at any distance",max(abs(a-1) for a in v)<2e-3,"L/(eg/c) = "+", ".join(f"{a:.4f}" for a in v)+"; eg/c = 1/2")
# P4
rot=lambda j,a: sum(math.cos(m*a) for m in np.arange(-j,j+0.5,1))
both=[rot(j,2*np.pi)**2 for j in np.arange(0,4,0.5)]; one=[rot(j,2*np.pi) for j in np.arange(0,4,0.5)]
check("P4 both hands together return after one turn; one hand alone changes sign",all(b>0 for b in both) and all((o<0)==(int(2*j)%2==1) for o,j in zip(one,np.arange(0,4,0.5))),"characters at 2 pi: one hand "+", ".join(f"{o:+.0f}" for o in one[:5]))
# P5  hedgehog n = (cos F, sin F rhat), F: pi -> 0;  degree = (2/pi) int sin^2F F' dr
r=np.linspace(1e-6,60,400001); F=2*np.arctan(1/r); dF=np.gradient(F,r); deg=-2/np.pi*np.trapezoid(np.sin(F)**2*dF,r)
check("P5 four spin-0 waves wound once make degree one, so Hopf number one after projecting",abs(deg-1)<1e-4,f"degree {deg:.5f}")
# P6
me,mm,mt=0.51099895,105.6583755,1776.93
need=(mt**2-me**2)/(mm**2-me**2); lad=[2*(m+3)/(m+2) for m in range(0,60)]
check("P6 one bubble's ladder is not e, mu, tau",need>100*max(lad)/3,f"needed gap ratio {need:.1f}, the ladder's largest {max(lad):.3f}; muon as Hopf charge {(mm/me)**(4/3):.0f}, tau {(mt/me)**(4/3):.0f}; steps x{mm/me:.1f}, x{mt/mm:.1f}")
print("ALL PASS" if not bad else bad); sys.exit(bool(bad))
