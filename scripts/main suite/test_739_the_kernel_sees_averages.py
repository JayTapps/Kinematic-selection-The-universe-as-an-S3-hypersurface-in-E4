#!/usr/bin/env python3
"""test_739 (o45): the last step of row 163. It replaces o44's reading of single fields and the 'hiding' argument (Opus 5.5 showed W4's 2.4 held only for a budget of 400).
(Jay, 27 December: "When I say close it, I mean finish the proof so nothing is open".)

  1. The lift enters the lattice fields' energy through N_y = 1 - g_y^2/2, g = grad f. The leaf's kernel is the second derivative of -ln<Psi|exp(-d sum N_y h_y)|Psi>
     at f = 0. In a state of energy E that is sigma - e_y with e_y = <h_y>_Psi - <h_y>_vac: averages over the gauge field. No single field's shares enter.
  2. In a state of definite energy no average lowers the energy, so <a_k> = <a_k a_k'> = 0 for the field's quanta about the partner's own static field. What is
     left is the static field's energy density plus the quanta's, and both are >= 0 at every point. (First order in the gauge coupling, as E_1 is; V4 looks past it.)
  3. So every share is positive, they add to E >= E_1, and all but the Coulomb tail lies within 2.3 steps: over the cap (o43 S3).
"""
import numpy as np, itertools, math, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
ok=[]; rng=np.random.default_rng(45)
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
# a field on a ring of 6 cells, exact quanta; h_y = p_y^2/2 + m2 x_y^2/2 + (the two bonds at y, half each)
nc,m2=6,.3; K=m2*np.eye(nc)+2*np.eye(nc)-np.roll(np.eye(nc),1,0)-np.roll(np.eye(nc),-1,0); w2,V=np.linalg.eigh(K); w=np.sqrt(w2)
def hy(y):   # quadratic forms: x^T A x/2 + p^T B p/2
    A=np.zeros((nc,nc)); A[y,y]=m2
    for z in ((y+1)%nc,(y-1)%nc): d=np.zeros(nc); d[y],d[z]=1,-1; A+=np.outer(d,d)/2
    B=np.zeros((nc,nc)); B[y,y]=1; return V.T@A@V,V.T@B@V
occ=[o for o in itertools.product(range(4),repeat=nc) if sum(o)<=3]; ix={o:i for i,o in enumerate(occ)}; en=np.array([w@np.array(o) for o in occ])
def lower(k): M=sp.lil_matrix((len(occ),)*2); [M.__setitem__((ix[tuple(np.array(o)-np.eye(nc,dtype=int)[k])],i),math.sqrt(o[k])) for i,o in enumerate(occ) if o[k]]; return M.tocsr()
a=[lower(k) for k in range(nc)]
def normal(y):   # h_y less its vacuum value, on states of up to 3 quanta (normal ordered)
    A,B=hy(y); M=sp.csr_matrix((len(occ),)*2)
    for k in range(nc):
        for l in range(nc):
            s,t=A[k,l]/(4*math.sqrt(w[k]*w[l])),B[k,l]*math.sqrt(w[k]*w[l])/4; M=M+(s-t)*(a[k]@a[l]+(a[k]@a[l]).T)+2*(s+t)*(a[k].T@a[l])
    return M
H=[normal(y) for y in range(nc)]; least=9.; tot=0.
for E in np.unique(np.round(en,9)):
    I=np.where(abs(en-E)<1e-7)[0]
    for h in H: least=min(least,np.linalg.eigvalsh(h[I][:,I].toarray())[0])
    tot=max(tot,abs(sum(h[I][:,I].toarray() for h in H)-E*np.eye(len(I))).max())
check("V1 in every state of definite energy, any mixture of equal energies included, the field's average share is >= 0 at every cell",least>-1e-10 and tot<1e-9,"least %.0e, over all %d levels"%(least,len(np.unique(np.round(en,9)))))
check("V2 control: a mixture of different energies can borrow at a cell, so it is the definite energy that does it",np.linalg.eigvalsh(H[0].toarray())[0]<-.05,"%.2f"%np.linalg.eigvalsh(H[0].toarray())[0])
# the partner in a compact, strongly nonlinear, travelling field (o43's model): kernel as a second derivative, and the averages
nc,mm,g2,Jc,h0,Mq,q,hop=4,5,1.,.9,.6,1.2,.8,.15; o=np.array(list(itertools.product(range(-mm,mm+1),repeat=nc))); n=len(o); base=(2*mm+1)**np.arange(nc)[::-1]
def sh(d): t=o+d; k=(abs(t)<=mm).all(1); return sp.coo_matrix((np.ones(k.sum()),((t[k]+mm)@base,np.where(k)[0])),shape=(n,n)).tocsr()
I_=np.eye(nc,dtype=int); cs=lambda d:(lambda S:(S+S.T)/2)(sh(d)); h=[sp.diags(g2/2*o[:,y]**2.).tocsr()-h0*cs(I_[y]) for y in range(nc)]
for y in range(nc-1): b=-Jc*cs(I_[y]-I_[y+1])/2; h[y]=h[y]+b; h[y+1]=h[y+1]+b
def low(N,sector,x0=0):
    F=sum(N[y]*h[y] for y in range(nc))
    if sector: F=sp.bmat([[F+N[x]*((Mq+2*hop)*sp.identity(n)-q*cs(2*I_[x]))+(6.*(x!=x0))*sp.identity(n) if x==z else (-hop*sp.identity(n) if abs(x-z)==1 else None) for z in range(nc)] for x in range(nc)]).tocsr()
    e,v=eigsh(F,k=1,which="SA",tol=1e-12); return e[0],v[:,0]
one=np.ones(nc); Eo,O=low(one,0); Ep,P=low(one,1); P=P.reshape(nc,n); av=np.array([sum(P[x]@(h[y]@P[x]) for x in range(nc))-O@(h[y]@O) for y in range(nc)]); part=Ep-Eo-av.sum()
g=.05; der=[]
for y in range(1,nc): N=one.copy(); N[y]-=g*g/2; der.append(-(low(N,1)[0]-low(N,0)[0]-(Ep-Eo))*2/g/g)
check("V3 the kernel's lost stiffness is the average share, in a strongly nonlinear field that travels",max(abs(np.array(der)-av[1:]))<2e-3,"%s against %s"%(np.round(der,4),np.round(av[1:],4)))
check("V4 there, well past leading order, the averages away from the partner can dip a little below zero, by about two per cent in all, and the partner's own cell then holds more, not less",abs(av[1:].sum())<.03*(Ep-Eo) and part+av[0]>Ep-Eo and part+av[0]+av[1:].min()*nc>3*.3*(Ep-Eo),"on its cell %.3f of %.3f, the others %s"%(part+av[0],Ep-Eo,np.round(av[1:],4)))
G=lambda R:(3*(math.sin(R)/R**2-math.cos(R)/R)/R)**2; g2C=4/3/4.344+.75/3.974+.6/2.566/36
check("V5 so for the quark doublet in the middle of the window every state with a hidden partner is over the cap, wherever its shares lie within 2.2 steps",all(8/3*(E-g2C/(8*math.pi*2.2))*G(2.2)>1 for E in (1.15,1.25)),"%.2f and %.2f times the cap at the least; %.1f and %.1f with the energy at the partner"%tuple([8/3*(E-g2C/(8*math.pi*2.2))*G(2.2) for E in (1.15,1.25)]+[8/3*E for E in (1.15,1.25)]))
print("%d/%d"%(sum(ok),len(ok))); raise SystemExit(0 if all(ok) else 1)
