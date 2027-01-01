# test_810_the_pair_is_behind_its_own_horizon: Opus 5.6's `o30_the_pair_is_behind_its_own_horizon.py` for note `o30` (working docs/current/opus_5.6_december_work/), promoted as the test canon cites (paths only changed).
#!/usr/bin/env python3
"""o30: does the lift change the two-seas calculation? (Jay, 26 December: "mass sources a lift".) Working note, not canon.

o27 to o29 put the lattice on a flat leaf. Canon's numbers for a mass on a leaf at rest: horizon radius 2GM,
G = 6 pi/Lambda^2 (§34j, §34k); a leaf at rest turns edge-on when the hoop is 4 pi G M (Proposition 76.6);
ceiling density sigma = 9/4 (Remark 34j.10); evaporation ends at M_end = 1/(4 Lambda) in Planck units (Prop 41.5).
Units: steps, 1/Lambda = 1. A state of energy E reaches 1/E. Regulator pair: energy 2E_b (o27).
"""
import math
import mpmath as mp
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""))
G=6*math.pi; lp=math.sqrt(G); mP=1/lp; sig=2.25/G**2; Mend=mP/(4*lp)
def pair(M):
    t=mp.mpf(3)/2*M; r=[mp.re(z) for z in mp.polyroots([4,3+2*t,8*t-36,(t-5)**2+4],maxsteps=300,extraprec=300) if abs(mp.im(z))<1e-10 and mp.re(z)>1+1e-12]
    return float(4*mp.acosh(min(r)))
MS=0.58852587
check("P1 the units agree with canon: a ball at the ceiling density has 2GM/R = (Lambda R)^2, and M_end = 0.058 m_P",abs(2*G*sig*4*math.pi/3-1)<1e-12 and abs(Mend/mP-.0576)<1e-4)
Ec=1/math.sqrt(2*G)
check("P2 a state is outside its own horizon only if 1/E > 2GE: E < m_P/sqrt 2, so its reach is over sqrt 2 Planck lengths",abs(Ec/mP-1/math.sqrt(2))<1e-12 and abs(1/Ec/lp-math.sqrt(2))<1e-12,"E < %.3f Lambda, reach > %.2f steps"%(Ec,1/Ec))
print("   M0_eff   2E_b   in m_P   reach   horizon 2GE   ratio   over ceiling in its reach   S of that hole")
R={}
for M in (.10,.133,.15,.3,.45,.58,MS):
    E=pair(M); r=2*G*E*E; R[M]=r; print("   %.3f   %.3f   %5.2f   %5.2f   %8.1f   %7.1f   %10.1f   %10.1f"%(M,E,E/mP,1/E,2*G*E,r,3*E**4/(4*math.pi)/sig,4*math.pi*G*E*E))
check("P3 every pair in the settings used (0.45 to 0.5885) is inside its own horizon by 60 to 240 times",R[.45]>59 and 230<R[MS]<245)
f=lambda M:pair(M)-Ec
a,b=.02,.3
for _ in range(60): a,b=((a+b)/2,b) if f((a+b)/2)<0 else (a,(a+b)/2)
check("P4 the line: any M0_eff over about 0.08 puts the pair behind its horizon",.07<a<.09,"%.4f"%a)
check("P5 one shared M0 for every field passes too: the quark doublet at M0_eff 0.13 to 0.15 (o29) is inside by 3 or more",R[.133]>3)
a2,b2=.02,.4
g=lambda M:pair(M)/2-Ec
for _ in range(60): a2,b2=((a2+b2)/2,b2) if g((a2+b2)/2)<0 else (a2,(a2+b2)/2)
print("   one partner alone, far from the other, is inside its own horizon for M0_eff > %.3f"%a2)
print("   Buchdahl: a star at rest needs 2GM/R < 8/9; the pair at the top has %.0f"%R[MS])
last=2*math.sqrt(3)*Mend
check("P6 evaporation cannot hand the pair back: its last quantum has 0.20 m_P, and a hole of the pair's own mass gives it all at once with weight e^-S, S = 380 and more in the settings used",abs(last/mP-.2)<2e-3 and 4*math.pi*G*pair(.45)**2>375,"last quantum %.3f Lambda against %.2f"%(last,pair(.45)))
# the lattice inside matter
hb,c,Gn=1.054571817e-34,2.99792458e8,6.6743e-11; ell=math.sqrt(hb*Gn/c**3); step=ell/lp
mp_,rp=1.67262e-27,.8409e-15; rho=mp_/(4/3*math.pi*rp**3); foc=8*math.pi*Gn*rho/c**2*step**2; pot=2*Gn*mp_/(c*c*rp)
check("P7 inside a proton the same focusing runs, at 10^-80 to 10^-78 a step: canon's R/Lambda^2 (6e-80 at nuclear density)",1e-80<foc<1e-78 and pot<1e-37,"%.1e a step, 2Gm/rc^2 = %.1e, %.1e steps across"%(foc,pot,2*rp/step))
me=9.10938e-31; mt=3.08e-25; f2=lambda m:2*(m*math.sqrt(Gn/(hb*c)))**2
print("   horizon over reach, 2Gm^2: electron %.0e, top %.0e, pair %.0f. The lift leaves every known particle's sum alone and swallows the pair."%(f2(me),f2(mt),R[MS]))
print("%d/%d"%(sum(ok),len(ok))); raise SystemExit(0 if all(ok) else 1)
