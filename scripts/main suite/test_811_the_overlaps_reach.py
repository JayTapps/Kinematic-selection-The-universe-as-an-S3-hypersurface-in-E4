# test_811_the_overlaps_reach: Opus 5.6's `o32_the_overlap_reach_against_the_planck_length.py` for note `o32` (working docs/current/opus_5.6_december_work/), promoted as the test canon cites (paths only changed).
#!/usr/bin/env python3
"""o32: the board's pick 4. Does the overlap's reach fit inside one Planck length, sqrt(6 pi) = 4.34 steps? Working note, not canon.

The kernel of sgn(g5 D_W) on the Hurwitz lattice, free, in position space, from a 4-dimensional transform: the fall-off per
step along a unit (1,0,0,0), a mixed direction (1,1,0,0) and (2,1,0,0), against E_b, half the regulator pair's energy (o27).
In real SU(3) fields at the wall's coupling the fade is a free one at a shifted M_0 (o29), so the same table reads there.
"""
import numpy as np, math
import mpmath as mp
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""))
lp=math.sqrt(6*math.pi)
def pair(M):
    t=mp.mpf(3)/2*M; r=[mp.re(z) for z in mp.polyroots([4,3+2*t,8*t-36,(t-5)**2+4],maxsteps=300,extraprec=300) if abs(mp.im(z))<1e-10 and mp.re(z)>1+1e-12]
    return float(4*mp.acosh(min(r)))
N=48; k=4*np.pi*(np.arange(N))/N; c,s=np.cos(k),np.sin(k); ch,sh=np.cos(k/2),np.sin(k/2)
ax=lambda v,m:v.reshape([-1 if i==m else 1 for i in range(4)])
C=ax(ch,0)*ax(ch,1)*ax(ch,2)*ax(ch,3)            # sum over the 8 half units: cos -> 8 C, sin -> 4 sin cos cos cos per direction
W0=4-(sum(ax(c,m) for m in range(4))+8*C)/3
S=[(ax(s,m)+4*ax(sh,m)*ax(ch,(m+1)%4)*ax(ch,(m+2)%4)*ax(ch,(m+3)%4))/3 for m in range(4)]
S2=sum(x*x for x in S); rows={}
pts=[(0,0,0,4),(0,0,0,6),(3,3,0,0),(4,4,0,0),(4,2,0,0),(6,3,0,0)]
for M in (.3,.45,.58):
    n=1/np.sqrt((W0-M)**2+S2); tot=dict.fromkeys(pts,0.)
    for x in [None]+S:
        a=np.fft.ifftn((W0-M if x is None else x)*n)
        for q in pts: tot[q]+=abs(a[tuple(2*y%N for y in q)])**2
        del a
    amp=lambda *x:math.sqrt(tot[tuple(x)])
    def rate(d,a,b): L=math.sqrt(sum(y*y for y in d)); return math.log(amp(*[a*y for y in d])/amp(*[b*y for y in d]))/((b-a)*L)
    r=(rate((0,0,0,1),4,6),rate((1,1,0,0),3,4),rate((2,1,0,0),2,3)); rows[M]=(pair(M)/2,)+r
    print("   M0 %.2f: E_b %.3f | fall-off per step: unit %.3f, (1,1,0,0) %.3f, (2,1,0,0) %.3f | reach 1/E_b %.2f steps = %.2f Planck lengths"%(M,*rows[M],1/rows[M][0],1/rows[M][0]/lp))
check("P1 the kernel falls at E_b or faster in every direction tried",all(min(v[1:])>=v[0]*.98 for v in rows.values()))
lo,hi=.05,.4
for _ in range(50): lo,hi=((lo+hi)/2,hi) if pair((lo+hi)/2)/2<1/lp else (lo,(lo+hi)/2)
check("P2 its reach is under a Planck length for M0_eff over 0.20",.19<lo<.21,"%.3f"%lo)
check("P3 1.6 steps at 0.45 and 0.9 at 0.58: a third and a fifth of a Planck length",abs(2/pair(.45)-1.58)<.02 and abs(2/pair(.58)-.91)<.02)
print("   In SU(3) fields at the wall's coupling (o29) bare 0.45 acts as 0.20 to 0.23, on the line, and bare 0.58 as about 0.37: %.1f steps."%(2/pair(.37)))
print("%d/%d"%(sum(ok),len(ok))); raise SystemExit(0 if all(ok) else 1)
